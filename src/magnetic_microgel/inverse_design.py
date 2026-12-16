"""Global Sobol sensitivity analysis and constrained inverse design solver."""

from __future__ import annotations

import argparse
import json
import math
from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize
from scipy.stats import qmc

from .droplet import microlitres_per_hour, predict_droplet
from .magnetophoresis import VACUUM_PERMEABILITY_H_M
from .models import Channel, DropletOperatingPoint, FluidPair
from .spatial_magnetics import (
    AxialCylinderMagnet,
    MagneticMaterial,
    TrajectoryConfig,
    axial_flux_density_t,
    axial_gradient_magnitude_t_m,
    integrate_capture_trajectory,
)

DEFAULT_SEED = 20260814
DEFAULT_FLUIDS = FluidPair(
    continuous_viscosity_pa_s=0.005,
    continuous_density_kg_m3=850.0,
    interfacial_tension_n_m=0.020,
)
DEFAULT_MAGNET = AxialCylinderMagnet(
    radius_m=2.0e-3,
    length_m=2.0e-3,
    remanence_t=1.2,
    face_gap_m=2.0e-3,
)
DEFAULT_PARTICLE_SUSCEPTIBILITY = 0.020
DEFAULT_CARRIER_VISCOSITY_PA_S = 0.0015
INITIAL_WALL_DISTANCE_M = 1.0e-3
CAPTURE_WALL_DISTANCE_M = 50.0e-6

MAX_CAPILLARY_NUMBER = 0.01
MAX_REYNOLDS_NUMBER = 1.0
MAX_FLOW_RATIO = 1.0


@dataclass(frozen=True)
class ParameterSpec:
    name: str
    label: str
    lower: float
    upper: float
    unit: str


@dataclass(frozen=True)
class SobolIndex:
    parameter: str
    label: str
    first_order: float
    total_order: float
    first_order_ci95: float
    total_order_ci95: float


@dataclass(frozen=True)
class SobolResult:
    output_name: str
    output_label: str
    base_samples: int
    total_evaluations: int
    mean: float
    std: float
    indices: tuple[SobolIndex, ...]


@dataclass(frozen=True)
class DesignTarget:
    target_diameter_um: float
    min_frequency_hz: float = 2.0
    max_capture_length_mm: float = 1.5
    magnet_remanence_t: float = 1.2


@dataclass(frozen=True)
class InverseDesignSolution:
    target_diameter_um: float
    min_frequency_hz: float
    max_capture_length_mm: float
    channel_width_um: float
    channel_depth_um: float
    dispersed_flow_ul_h: float
    continuous_flow_ul_h: float
    magnetic_volume_fraction_percent: float
    magnet_remanence_t: float
    achieved_diameter_um: float
    diameter_error_percent: float
    generation_frequency_hz: float
    capture_time_s: float
    capture_length_mm: float
    capillary_number: float
    reynolds_number: float
    flow_ratio: float
    within_squeezing_model: bool
    meets_constraints: bool


def default_parameter_specs() -> tuple[ParameterSpec, ...]:
    """Return the six design and operating parameter bounds for sensitivity analysis."""
    return (
        ParameterSpec("width_m", "Channel width w", 80.0e-6, 120.0e-6, "m"),
        ParameterSpec("depth_m", "Channel depth h", 60.0e-6, 100.0e-6, "m"),
        ParameterSpec("dispersed_flow", "Dispersed flow Qd", 5.0, 20.0, "µL/h"),
        ParameterSpec("continuous_flow", "Continuous flow Qc", 40.0, 80.0, "µL/h"),
        ParameterSpec(
            "magnetic_volume_fraction", "Magnetic loading φ", 0.02, 0.08, "-"
        ),
        ParameterSpec("magnet_remanence_t", "Magnet remanence Br", 1.0, 1.4, "T"),
    )


def default_inverse_targets() -> tuple[DesignTarget, ...]:
    """Return representative engineering targets spanning the feasible envelope."""
    return (
        DesignTarget(
            target_diameter_um=100.0, min_frequency_hz=2.0, max_capture_length_mm=1.8
        ),
        DesignTarget(
            target_diameter_um=110.0, min_frequency_hz=2.5, max_capture_length_mm=1.4
        ),
        DesignTarget(
            target_diameter_um=120.0, min_frequency_hz=2.0, max_capture_length_mm=1.0
        ),
        DesignTarget(
            target_diameter_um=120.0, min_frequency_hz=3.5, max_capture_length_mm=1.5
        ),
        DesignTarget(
            target_diameter_um=130.0, min_frequency_hz=2.0, max_capture_length_mm=1.0
        ),
        DesignTarget(
            target_diameter_um=140.0, min_frequency_hz=2.0, max_capture_length_mm=1.2
        ),
    )


def capture_geometry_integral(
    magnet: AxialCylinderMagnet = DEFAULT_MAGNET,
    *,
    initial_wall_distance_m: float = INITIAL_WALL_DISTANCE_M,
    capture_wall_distance_m: float = CAPTURE_WALL_DISTANCE_M,
) -> float:
    """Integrate 1 / (B_unit(y) * |dB_unit/dy|) over the capture distance.

    Because the transverse drift velocity scales linearly with Br^2 * phi * R^2,
    this single quadrature matches RK4 trajectory integration to <1e-8 relative error.
    """
    unit_magnet = AxialCylinderMagnet(
        radius_m=magnet.radius_m,
        length_m=magnet.length_m,
        remanence_t=1.0,
        face_gap_m=magnet.face_gap_m,
    )

    def integrand(wall_distance_m: float) -> float:
        field = axial_flux_density_t(unit_magnet, wall_distance_m)
        gradient = axial_gradient_magnitude_t_m(unit_magnet, wall_distance_m)
        return 1.0 / (field * gradient)

    integral, _ = quad(
        integrand,
        capture_wall_distance_m,
        initial_wall_distance_m,
        epsabs=1.0e-12,
        epsrel=1.0e-12,
    )
    return float(integral)


def _evaluate_outputs(
    width_m: float,
    depth_m: float,
    dispersed_flow_ul_h: float,
    continuous_flow_ul_h: float,
    magnetic_volume_fraction: float,
    magnet_remanence_t: float,
    *,
    geom_integral: float,
    fluids: FluidPair = DEFAULT_FLUIDS,
) -> tuple[float, float, float, float, float, float]:
    """Return (diameter_um, frequency_hz, capture_length_mm, Ca, Re, flow_ratio)."""
    channel = Channel(width_m, depth_m)
    qd_m3_s = microlitres_per_hour(dispersed_flow_ul_h)
    qc_m3_s = microlitres_per_hour(continuous_flow_ul_h)
    prediction = predict_droplet(
        channel,
        fluids,
        DropletOperatingPoint(qd_m3_s, qc_m3_s),
    )
    droplet_radius_m = 0.5 * prediction.equivalent_diameter_m
    eff_susceptibility = DEFAULT_PARTICLE_SUSCEPTIBILITY * magnetic_volume_fraction
    drift_prefactor = (
        2.0
        * droplet_radius_m**2
        * eff_susceptibility
        * magnet_remanence_t**2
        / (9.0 * VACUUM_PERMEABILITY_H_M * DEFAULT_CARRIER_VISCOSITY_PA_S)
    )
    capture_time_s = geom_integral / drift_prefactor
    axial_velocity_m_s = (qd_m3_s + qc_m3_s) / channel.area_m2
    capture_length_mm = 1.0e3 * axial_velocity_m_s * capture_time_s
    return (
        1.0e6 * prediction.equivalent_diameter_m,
        prediction.generation_frequency_hz,
        capture_length_mm,
        prediction.capillary_number,
        prediction.reynolds_number,
        prediction.flow_ratio,
    )


def _evaluate_matrix(
    samples: np.ndarray,
    *,
    geom_integral: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Evaluate diameter, frequency, and capture length across a sample matrix."""
    n_rows = samples.shape[0]
    diameters = np.empty(n_rows, dtype=float)
    frequencies = np.empty(n_rows, dtype=float)
    capture_lengths = np.empty(n_rows, dtype=float)
    for row in range(n_rows):
        d_um, freq_hz, cap_mm, _, _, _ = _evaluate_outputs(
            float(samples[row, 0]),
            float(samples[row, 1]),
            float(samples[row, 2]),
            float(samples[row, 3]),
            float(samples[row, 4]),
            float(samples[row, 5]),
            geom_integral=geom_integral,
        )
        diameters[row] = d_um
        frequencies[row] = freq_hz
        capture_lengths[row] = cap_mm
    return diameters, frequencies, capture_lengths


def _sobol_indices_for_output(
    y_a: np.ndarray,
    y_b: np.ndarray,
    y_ab: list[np.ndarray],
    specs: tuple[ParameterSpec, ...],
    output_name: str,
    output_label: str,
    *,
    bootstrap_resamples: int,
    rng: np.random.Generator,
) -> SobolResult:
    """Compute Saltelli first-order and Jansen total-order Sobol indices with 95% CIs."""
    n_base = y_a.shape[0]
    combined = np.concatenate((y_a, y_b))
    mean_val = float(np.mean(combined))
    variance = float(np.var(combined, ddof=1))
    ya_c = y_a - mean_val
    yb_c = y_b - mean_val
    boot_indices = rng.integers(0, n_base, size=(bootstrap_resamples, n_base))

    indices: list[SobolIndex] = []
    for dim, spec in enumerate(specs):
        y_abi = y_ab[dim]
        if variance <= 0.0:
            s1 = 0.0
            st = 0.0
            s1_ci = 0.0
            st_ci = 0.0
        else:
            yabi_c = y_abi - mean_val
            s1 = float(np.mean(yb_c * (yabi_c - ya_c)) / variance)
            st = float(0.5 * np.mean((y_a - y_abi) ** 2) / variance)

            ya_b = y_a[boot_indices]
            yb_b = y_b[boot_indices]
            yabi_b = y_abi[boot_indices]
            comb_b = np.concatenate((ya_b, yb_b), axis=1)
            mean_b = np.mean(comb_b, axis=1, keepdims=True)
            var_b = np.var(comb_b, axis=1, ddof=1)
            s1_boot = (
                np.mean((yb_b - mean_b) * (yabi_b - ya_b), axis=1) / var_b
            )
            st_boot = 0.5 * np.mean((ya_b - yabi_b) ** 2, axis=1) / var_b
            s1_ci = float(1.96 * np.std(s1_boot, ddof=1))
            st_ci = float(1.96 * np.std(st_boot, ddof=1))

        indices.append(
            SobolIndex(
                parameter=spec.name,
                label=spec.label,
                first_order=s1,
                total_order=st,
                first_order_ci95=s1_ci,
                total_order_ci95=st_ci,
            )
        )

    return SobolResult(
        output_name=output_name,
        output_label=output_label,
        base_samples=n_base,
        total_evaluations=n_base * (len(specs) + 2),
        mean=float(np.mean(combined)),
        std=float(np.std(combined, ddof=1)),
        indices=tuple(indices),
    )


def run_sobol_analysis(
    base_samples: int = 1024,
    *,
    seed: int = DEFAULT_SEED,
    bootstrap_resamples: int = 200,
    specs: tuple[ParameterSpec, ...] | None = None,
) -> dict[str, SobolResult]:
    """Run Saltelli/Sobol global sensitivity analysis across the six design inputs."""
    if base_samples < 16 or (base_samples & (base_samples - 1)) != 0:
        raise ValueError("base_samples must be a power of two >= 16")
    parameter_specs = specs or default_parameter_specs()
    dim = len(parameter_specs)
    lower = np.array([spec.lower for spec in parameter_specs], dtype=float)
    upper = np.array([spec.upper for spec in parameter_specs], dtype=float)

    sampler = qmc.Sobol(d=2 * dim, scramble=True, seed=seed)
    unit_samples = sampler.random(base_samples)
    matrix_a = lower + unit_samples[:, :dim] * (upper - lower)
    matrix_b = lower + unit_samples[:, dim:] * (upper - lower)

    geom_integral = capture_geometry_integral(DEFAULT_MAGNET)
    y_a = _evaluate_matrix(matrix_a, geom_integral=geom_integral)
    y_b = _evaluate_matrix(matrix_b, geom_integral=geom_integral)

    y_ab_diam: list[np.ndarray] = []
    y_ab_freq: list[np.ndarray] = []
    y_ab_cap: list[np.ndarray] = []
    for col in range(dim):
        matrix_ab = matrix_a.copy()
        matrix_ab[:, col] = matrix_b[:, col]
        d_ab, f_ab, c_ab = _evaluate_matrix(matrix_ab, geom_integral=geom_integral)
        y_ab_diam.append(d_ab)
        y_ab_freq.append(f_ab)
        y_ab_cap.append(c_ab)

    rng = np.random.default_rng(seed)
    outputs = (
        ("equivalent_diameter_um", "Equivalent diameter (µm)", y_a[0], y_b[0], y_ab_diam),
        ("generation_frequency_hz", "Generation frequency (Hz)", y_a[1], y_b[1], y_ab_freq),
        ("capture_length_mm", "Capture length (mm)", y_a[2], y_b[2], y_ab_cap),
    )
    return {
        name: _sobol_indices_for_output(
            ya,
            yb,
            yab,
            parameter_specs,
            name,
            label,
            bootstrap_resamples=bootstrap_resamples,
            rng=rng,
        )
        for name, label, ya, yb, yab in outputs
    }


def solve_inverse_design(
    target: DesignTarget,
    *,
    n_starts: int = 16,
    seed: int = DEFAULT_SEED,
    specs: tuple[ParameterSpec, ...] | None = None,
) -> InverseDesignSolution:
    """Solve for feasible channel geometry, flows, and magnetic loading meeting target specs.

    Uses multi-start SLSQP in normalized coordinates to hit the target droplet diameter
    while minimizing magnetic nanoparticle loading and capture length, then verifies the
    recovered operating point with full RK4 spatial trajectory integration.
    """
    parameter_specs = (specs or default_parameter_specs())[:5]
    lower = np.array([spec.lower for spec in parameter_specs], dtype=float)
    upper = np.array([spec.upper for spec in parameter_specs], dtype=float)
    span = upper - lower

    magnet = AxialCylinderMagnet(
        radius_m=DEFAULT_MAGNET.radius_m,
        length_m=DEFAULT_MAGNET.length_m,
        remanence_t=target.magnet_remanence_t,
        face_gap_m=DEFAULT_MAGNET.face_gap_m,
    )
    geom_integral = capture_geometry_integral(magnet)

    def decode(u: np.ndarray) -> np.ndarray:
        return lower + np.clip(u, 0.0, 1.0) * span

    def eval_u(u: np.ndarray) -> tuple[float, float, float, float, float, float]:
        x = decode(u)
        return _evaluate_outputs(
            float(x[0]),
            float(x[1]),
            float(x[2]),
            float(x[3]),
            float(x[4]),
            target.magnet_remanence_t,
            geom_integral=geom_integral,
        )

    def objective(u: np.ndarray) -> float:
        _, _, cap_mm, _, _, _ = eval_u(u)
        return float(u[4] + 0.1 * (cap_mm / target.max_capture_length_mm))

    constraints = [
        {
            "type": "eq",
            "fun": lambda u: (eval_u(u)[0] - target.target_diameter_um)
            / target.target_diameter_um,
        },
        {
            "type": "ineq",
            "fun": lambda u: (eval_u(u)[1] - target.min_frequency_hz)
            / target.min_frequency_hz,
        },
        {
            "type": "ineq",
            "fun": lambda u: (target.max_capture_length_mm - eval_u(u)[2])
            / target.max_capture_length_mm,
        },
        {"type": "ineq", "fun": lambda u: MAX_CAPILLARY_NUMBER - eval_u(u)[3]},
        {"type": "ineq", "fun": lambda u: MAX_REYNOLDS_NUMBER - eval_u(u)[4]},
        {"type": "ineq", "fun": lambda u: MAX_FLOW_RATIO - eval_u(u)[5]},
    ]

    sampler = qmc.Sobol(d=5, scramble=True, seed=seed)
    start_count = max(4, 1 << math.ceil(math.log2(n_starts)))
    starts = sampler.random(start_count)[:n_starts]
    bounds = [(0.0, 1.0)] * 5

    best_u: np.ndarray | None = None
    best_score = math.inf
    fallback_u = starts[0]
    fallback_violation = math.inf

    for start in starts:
        res = minimize(
            objective,
            start,
            method="SLSQP",
            bounds=bounds,
            constraints=constraints,
            options={"ftol": 1.0e-9, "maxiter": 200},
        )
        u_cand = np.clip(res.x, 0.0, 1.0)
        d_um, freq_hz, cap_mm, ca, re, ratio = eval_u(u_cand)
        diam_err = abs(d_um - target.target_diameter_um) / target.target_diameter_um
        violation = (
            diam_err
            + max(0.0, target.min_frequency_hz - freq_hz) / target.min_frequency_hz
            + max(0.0, cap_mm - target.max_capture_length_mm)
            / target.max_capture_length_mm
            + max(0.0, ca - MAX_CAPILLARY_NUMBER)
            + max(0.0, re - MAX_REYNOLDS_NUMBER)
            + max(0.0, ratio - MAX_FLOW_RATIO)
        )
        feasible = (
            diam_err <= 1.0e-3
            and freq_hz >= target.min_frequency_hz - 1.0e-4
            and cap_mm <= target.max_capture_length_mm + 1.0e-4
            and ca <= MAX_CAPILLARY_NUMBER
            and re <= MAX_REYNOLDS_NUMBER
            and ratio <= MAX_FLOW_RATIO
        )
        score = objective(u_cand)
        if feasible and score < best_score:
            best_score = score
            best_u = u_cand
        if violation < fallback_violation:
            fallback_violation = violation
            fallback_u = u_cand

    chosen_x = decode(best_u if best_u is not None else fallback_u)
    width_m, depth_m, qd_ul_h, qc_ul_h, phi = (float(val) for val in chosen_x)

    # Full forward verification using predict_droplet and RK4 trajectory integration.
    channel = Channel(width_m, depth_m)
    qd_m3_s = microlitres_per_hour(qd_ul_h)
    qc_m3_s = microlitres_per_hour(qc_ul_h)
    droplet = predict_droplet(
        channel, DEFAULT_FLUIDS, DropletOperatingPoint(qd_m3_s, qc_m3_s)
    )
    axial_velocity = (qd_m3_s + qc_m3_s) / channel.area_m2
    material = MagneticMaterial(
        DEFAULT_PARTICLE_SUSCEPTIBILITY, phi, DEFAULT_CARRIER_VISCOSITY_PA_S
    )
    trajectory = integrate_capture_trajectory(
        0.5 * droplet.equivalent_diameter_m,
        material,
        magnet,
        TrajectoryConfig(
            initial_wall_distance_m=INITIAL_WALL_DISTANCE_M,
            capture_wall_distance_m=CAPTURE_WALL_DISTANCE_M,
            axial_velocity_m_s=axial_velocity,
            time_step_s=2.0e-4,
            max_time_s=10.0,
            record_every=100_000,
        ),
    )
    if (
        not trajectory.captured
        or trajectory.capture_time_s is None
        or trajectory.capture_length_m is None
    ):
        raise RuntimeError("recovered inverse-design point failed to capture within horizon")

    achieved_d_um = 1.0e6 * droplet.equivalent_diameter_m
    diam_err_pct = (
        100.0 * abs(achieved_d_um - target.target_diameter_um) / target.target_diameter_um
    )
    cap_length_mm = 1.0e3 * trajectory.capture_length_m
    meets = (
        droplet.within_squeezing_model
        and diam_err_pct <= 1.0
        and droplet.generation_frequency_hz >= target.min_frequency_hz - 1.0e-3
        and cap_length_mm <= target.max_capture_length_mm + 1.0e-3
    )
    return InverseDesignSolution(
        target_diameter_um=target.target_diameter_um,
        min_frequency_hz=target.min_frequency_hz,
        max_capture_length_mm=target.max_capture_length_mm,
        channel_width_um=1.0e6 * width_m,
        channel_depth_um=1.0e6 * depth_m,
        dispersed_flow_ul_h=qd_ul_h,
        continuous_flow_ul_h=qc_ul_h,
        magnetic_volume_fraction_percent=100.0 * phi,
        magnet_remanence_t=target.magnet_remanence_t,
        achieved_diameter_um=achieved_d_um,
        diameter_error_percent=diam_err_pct,
        generation_frequency_hz=droplet.generation_frequency_hz,
        capture_time_s=trajectory.capture_time_s,
        capture_length_mm=cap_length_mm,
        capillary_number=droplet.capillary_number,
        reynolds_number=droplet.reynolds_number,
        flow_ratio=droplet.flow_ratio,
        within_squeezing_model=droplet.within_squeezing_model,
        meets_constraints=meets,
    )


def _sample_feasible_envelope(
    *, n_points: int = 1024, min_frequency_hz: float = 2.0, seed: int = DEFAULT_SEED
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Sample feasible operating points for plotting the continuous design envelope."""
    specs = default_parameter_specs()[:5]
    lower = np.array([spec.lower for spec in specs], dtype=float)
    upper = np.array([spec.upper for spec in specs], dtype=float)
    sampler = qmc.Sobol(d=5, scramble=True, seed=seed + 1)
    samples = lower + sampler.random(n_points) * (upper - lower)
    geom_integral = capture_geometry_integral(DEFAULT_MAGNET)

    diameters: list[float] = []
    lengths: list[float] = []
    loadings: list[float] = []
    for row in range(n_points):
        d_um, freq_hz, cap_mm, ca, re, ratio = _evaluate_outputs(
            float(samples[row, 0]),
            float(samples[row, 1]),
            float(samples[row, 2]),
            float(samples[row, 3]),
            float(samples[row, 4]),
            DEFAULT_MAGNET.remanence_t,
            geom_integral=geom_integral,
        )
        if (
            freq_hz >= min_frequency_hz
            and ca <= MAX_CAPILLARY_NUMBER
            and re <= MAX_REYNOLDS_NUMBER
            and ratio <= MAX_FLOW_RATIO
        ):
            diameters.append(d_um)
            lengths.append(cap_mm)
            loadings.append(100.0 * float(samples[row, 4]))
    return np.array(diameters), np.array(lengths), np.array(loadings)


def _write_figure(
    sobol_results: dict[str, SobolResult],
    solutions: list[InverseDesignSolution],
    output_path: Path,
    *,
    seed: int = DEFAULT_SEED,
) -> None:
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch

    fig, (ax_sobol, ax_inv) = plt.subplots(
        1, 2, figsize=(13.5, 5.5), gridspec_kw={"width_ratios": [1.08, 1.0]}
    )

    # Left panel: Grouped horizontal bar chart of Sobol S1 (solid) and ST (light extension).
    output_keys = [
        ("equivalent_diameter_um", "Diameter", "#4c78a8"),
        ("generation_frequency_hz", "Frequency", "#f58518"),
        ("capture_length_mm", "Capture length", "#54a24b"),
    ]
    param_labels = [idx.label for idx in sobol_results["equivalent_diameter_um"].indices]
    n_params = len(param_labels)
    y_base = np.arange(n_params, dtype=float)
    bar_h = 0.25
    offsets = (-bar_h, 0.0, bar_h)

    for (key, label, color), offset in zip(output_keys, offsets, strict=True):
        result = sobol_results[key]
        s1 = np.array([max(0.0, idx.first_order) for idx in result.indices])
        st = np.array([max(0.0, idx.total_order) for idx in result.indices])
        y_pos = y_base + offset
        ax_sobol.barh(
            y_pos,
            st,
            height=bar_h * 0.9,
            color=color,
            alpha=0.28,
            edgecolor=color,
            linewidth=0.8,
            hatch="///",
        )
        ax_sobol.barh(
            y_pos,
            s1,
            height=bar_h * 0.9,
            color=color,
            alpha=0.92,
            edgecolor="white",
            linewidth=0.4,
            label=label,
        )

    ax_sobol.set_yticks(y_base)
    ax_sobol.set_yticklabels(param_labels)
    ax_sobol.invert_yaxis()
    ax_sobol.set_xlim(0.0, 0.85)
    ax_sobol.set_xlabel("Sobol sensitivity index (solid: $S_1$, hatched: $S_T$)")
    ax_sobol.set_title("Global Sensitivity Analysis (Saltelli / Sobol)")
    ax_sobol.grid(axis="x", alpha=0.25)

    legend_handles = [
        Patch(facecolor=color, label=label) for _, label, color in output_keys
    ] + [
        Patch(facecolor="#666666", alpha=0.9, label="First-order $S_1$"),
        Patch(
            facecolor="#666666",
            alpha=0.25,
            edgecolor="#444444",
            hatch="///",
            label="Total-order $S_T$",
        ),
    ]
    ax_sobol.legend(handles=legend_handles, loc="lower right", fontsize=8.5, framealpha=0.92)

    # Right panel: Feasible envelope and inverse-design targets vs. achieved points.
    env_d, env_l, env_phi = _sample_feasible_envelope(seed=seed)
    scatter = ax_inv.scatter(
        env_d,
        env_l,
        c=env_phi,
        cmap="viridis_r",
        s=14,
        alpha=0.35,
        linewidth=0.0,
        label="Feasible envelope ($f \\geq 2$ Hz)",
    )
    cbar = fig.colorbar(scatter, ax=ax_inv, pad=0.02)
    cbar.set_label("Magnetic volume fraction (%)")

    for i, sol in enumerate(solutions):
        ax_inv.plot(
            [sol.target_diameter_um, sol.achieved_diameter_um],
            [sol.max_capture_length_mm, sol.capture_length_mm],
            color="#555555",
            linestyle=":",
            linewidth=1.0,
            zorder=3,
        )
        ax_inv.scatter(
            [sol.target_diameter_um],
            [sol.max_capture_length_mm],
            facecolors="none",
            edgecolors="#111111",
            marker="o",
            s=250,
            linewidth=1.3,
            label="Target ($d^*, L_{\\max}$)" if i == 0 else None,
            zorder=4,
        )
        ax_inv.scatter(
            [sol.achieved_diameter_um],
            [sol.capture_length_mm],
            color="#d62728",
            edgecolor="black",
            marker="*",
            s=130,
            linewidth=0.6,
            label="Inverse-design optimum" if i == 0 else None,
            zorder=5,
        )

    # Non-overlapping compact labels for each inverse-design solution.
    label_offsets = [
        (9, -15),
        (9, -15),
        (-52, -14),
        (9, 7),
        (9, -15),
        (-36, 13),
    ]
    for sol, (dx, dy) in zip(solutions, label_offsets, strict=False):
        tag = (
            f"{sol.target_diameter_um:.0f} µm\n"
            f"$\\phi$={sol.magnetic_volume_fraction_percent:.1f}%"
        )
        ax_inv.annotate(
            tag,
            xy=(sol.achieved_diameter_um, sol.capture_length_mm),
            xytext=(dx, dy),
            textcoords="offset points",
            fontsize=7.8,
            color="#222222",
            bbox={"boxstyle": "round,pad=0.18", "fc": "white", "ec": "none", "alpha": 0.75},
        )

    ax_inv.set_xlabel("Equivalent spherical diameter (µm)")
    ax_inv.set_ylabel("Required capture length (mm)")
    ax_inv.set_title("Constrained Inverse Design on Feasible Envelope")
    ax_inv.set_ylim(0.0, min(4.5, float(np.percentile(env_l, 98)) * 1.1))
    ax_inv.grid(alpha=0.25)
    ax_inv.legend(loc="upper right", fontsize=8.5, framealpha=0.92)

    fig.tight_layout()
    fig.savefig(output_path, dpi=200)
    plt.close(fig)


def generate_inverse_design_results(
    output_dir: Path,
    *,
    base_samples: int = 1024,
    seed: int = DEFAULT_SEED,
    targets: tuple[DesignTarget, ...] | None = None,
) -> dict[str, object]:
    """Run Sobol sensitivity analysis and inverse design, saving figure and JSON summary."""
    output_dir.mkdir(parents=True, exist_ok=True)
    sobol_results = run_sobol_analysis(base_samples=base_samples, seed=seed)
    target_list = targets or default_inverse_targets()
    solutions = [solve_inverse_design(target, seed=seed) for target in target_list]

    figure_path = output_dir / "inverse_design_sensitivity.png"
    _write_figure(sobol_results, solutions, figure_path, seed=seed)

    summary: dict[str, object] = {
        "seed": seed,
        "parameter_bounds": [asdict(spec) for spec in default_parameter_specs()],
        "sobol_analysis": {
            key: {
                **asdict(result),
                "indices": [asdict(idx) for idx in result.indices],
            }
            for key, result in sobol_results.items()
        },
        "inverse_design_solutions": [asdict(sol) for sol in solutions],
        "figure": figure_path.name,
    }
    (output_dir / "inverse_design_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("results"))
    parser.add_argument("--samples", type=int, default=1024)
    parser.add_argument("--seed", type=int, default=DEFAULT_SEED)
    args = parser.parse_args()
    print(
        json.dumps(
            generate_inverse_design_results(
                args.output, base_samples=args.samples, seed=args.seed
            ),
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
