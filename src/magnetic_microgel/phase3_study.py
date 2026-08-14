"""Spatial magnetic capture, Pareto, and tolerance study."""

from __future__ import annotations

import argparse
import csv
import json
import math
import random
import statistics
from dataclasses import asdict, dataclass, replace
from pathlib import Path

from .design_study import DesignRow, run_design_study
from .droplet import microlitres_per_hour, predict_droplet
from .models import Channel, DropletOperatingPoint, FluidPair
from .spatial_magnetics import (
    AxialCylinderMagnet,
    MagneticMaterial,
    TrajectoryConfig,
    axial_flux_density_t,
    axial_gradient_magnitude_t_m,
    integrate_capture_trajectory,
    magnetic_drift_velocity_m_s,
)

DEFAULT_SEED = 20260814
TARGET_DIAMETER_UM = 120.0
MIN_GENERATION_FREQUENCY_HZ = 2.0


@dataclass(frozen=True)
class ParetoRow:
    channel_width_um: float
    channel_depth_um: float
    dispersed_flow_ul_h: float
    continuous_flow_ul_h: float
    magnetic_volume_fraction_percent: float
    equivalent_diameter_um: float
    diameter_error_percent: float
    generation_frequency_hz: float
    cycle_time_s: float
    axial_velocity_mm_s: float
    capture_time_s: float
    capture_length_mm: float
    meets_throughput_constraint: bool
    is_pareto: bool
    is_compromise: bool

    @property
    def objectives(self) -> tuple[float, float, float]:
        return (
            self.diameter_error_percent,
            self.capture_length_mm,
            self.magnetic_volume_fraction_percent,
        )


@dataclass(frozen=True)
class ToleranceRow:
    sample: int
    channel_width_um: float
    channel_depth_um: float
    dispersed_flow_ul_h: float
    continuous_flow_ul_h: float
    magnet_remanence_t: float
    magnet_face_gap_mm: float
    magnetic_volume_fraction_percent: float
    equivalent_diameter_um: float
    capture_time_s: float
    capture_length_mm: float


def _default_magnet() -> AxialCylinderMagnet:
    return AxialCylinderMagnet(
        radius_m=2.0e-3,
        length_m=2.0e-3,
        remanence_t=1.2,
        face_gap_m=2.0e-3,
    )


def _axial_velocity_m_s(design: DesignRow) -> float:
    total_flow = microlitres_per_hour(
        design.dispersed_flow_ul_h + design.continuous_flow_ul_h
    )
    area = design.channel_width_um * 1.0e-6 * design.channel_depth_um * 1.0e-6
    return total_flow / area


def _trajectory_config(axial_velocity_m_s: float, *, record_every: int = 20):
    return TrajectoryConfig(
        initial_wall_distance_m=1.0e-3,
        capture_wall_distance_m=50.0e-6,
        axial_velocity_m_s=axial_velocity_m_s,
        time_step_s=2.0e-4,
        max_time_s=10.0,
        record_every=record_every,
    )


def pareto_mask(rows: list[ParetoRow]) -> list[bool]:
    """Return non-dominated status for feasible three-objective candidates."""
    mask = []
    for index, row in enumerate(rows):
        if not row.meets_throughput_constraint:
            mask.append(False)
            continue
        dominated = False
        for other_index, other in enumerate(rows):
            if index == other_index or not other.meets_throughput_constraint:
                continue
            no_worse = all(
                candidate <= reference
                for candidate, reference in zip(
                    other.objectives, row.objectives, strict=True
                )
            )
            strictly_better = any(
                candidate < reference
                for candidate, reference in zip(
                    other.objectives, row.objectives, strict=True
                )
            )
            if no_worse and strictly_better:
                dominated = True
                break
        mask.append(not dominated)
    return mask


def _select_compromise(rows: list[ParetoRow]) -> int:
    indices = [index for index, row in enumerate(rows) if row.is_pareto]
    objective_columns = list(zip(*(rows[index].objectives for index in indices), strict=True))
    bounds = [(min(column), max(column)) for column in objective_columns]

    def score(index: int) -> float:
        normalized = []
        for value, (minimum, maximum) in zip(
            rows[index].objectives, bounds, strict=True
        ):
            span = maximum - minimum
            normalized.append((value - minimum) / span if span > 0.0 else 0.0)
        return math.sqrt(sum(value**2 for value in normalized) / len(normalized))

    return min(indices, key=lambda index: (score(index), rows[index].objectives))


def build_pareto_rows() -> list[ParetoRow]:
    magnet = _default_magnet()
    rows: list[ParetoRow] = []
    for design in run_design_study(DEFAULT_SEED):
        if not design.within_squeezing_model:
            continue
        axial_velocity = _axial_velocity_m_s(design)
        config = _trajectory_config(axial_velocity, record_every=100_000)
        for volume_fraction in (0.02, 0.04, 0.06, 0.08):
            material = MagneticMaterial(0.020, volume_fraction, 0.0015)
            trajectory = integrate_capture_trajectory(
                design.equivalent_diameter_um * 0.5e-6,
                material,
                magnet,
                config,
            )
            if not trajectory.captured:
                raise RuntimeError("candidate did not capture within the declared horizon")
            assert trajectory.capture_time_s is not None
            assert trajectory.capture_length_m is not None
            rows.append(
                ParetoRow(
                    channel_width_um=design.channel_width_um,
                    channel_depth_um=design.channel_depth_um,
                    dispersed_flow_ul_h=design.dispersed_flow_ul_h,
                    continuous_flow_ul_h=design.continuous_flow_ul_h,
                    magnetic_volume_fraction_percent=100.0 * volume_fraction,
                    equivalent_diameter_um=design.equivalent_diameter_um,
                    diameter_error_percent=(
                        100.0
                        * abs(design.equivalent_diameter_um - TARGET_DIAMETER_UM)
                        / TARGET_DIAMETER_UM
                    ),
                    generation_frequency_hz=design.generation_frequency_hz,
                    cycle_time_s=1.0 / design.generation_frequency_hz,
                    axial_velocity_mm_s=1.0e3 * axial_velocity,
                    capture_time_s=trajectory.capture_time_s,
                    capture_length_mm=1.0e3 * trajectory.capture_length_m,
                    meets_throughput_constraint=(
                        design.generation_frequency_hz
                        >= MIN_GENERATION_FREQUENCY_HZ
                    ),
                    is_pareto=False,
                    is_compromise=False,
                )
            )
    rows = [
        replace(row, is_pareto=status)
        for row, status in zip(rows, pareto_mask(rows), strict=True)
    ]
    compromise_index = _select_compromise(rows)
    rows[compromise_index] = replace(rows[compromise_index], is_compromise=True)
    return rows


def _positive_gaussian(rng: random.Random, nominal: float, relative_sigma: float) -> float:
    return max(0.1 * nominal, rng.gauss(nominal, relative_sigma * nominal))


def _run_tolerance(
    compromise: ParetoRow, *, samples: int, seed: int
) -> list[ToleranceRow]:
    if samples < 2:
        raise ValueError("samples must be at least two")
    rng = random.Random(seed)
    fluids = FluidPair(0.005, 850.0, 0.020)
    rows = []
    for sample in range(samples):
        width_um = _positive_gaussian(rng, compromise.channel_width_um, 0.01)
        depth_um = _positive_gaussian(rng, compromise.channel_depth_um, 0.01)
        dispersed_flow = _positive_gaussian(rng, compromise.dispersed_flow_ul_h, 0.02)
        continuous_flow = _positive_gaussian(
            rng, compromise.continuous_flow_ul_h, 0.02
        )
        remanence = _positive_gaussian(rng, 1.2, 0.03)
        face_gap_m = _positive_gaussian(rng, 2.0e-3, 0.05)
        volume_fraction = min(
            1.0,
            _positive_gaussian(
                rng, compromise.magnetic_volume_fraction_percent / 100.0, 0.10
            ),
        )
        channel = Channel(width_um * 1.0e-6, depth_um * 1.0e-6)
        prediction = predict_droplet(
            channel,
            fluids,
            DropletOperatingPoint(
                microlitres_per_hour(dispersed_flow),
                microlitres_per_hour(continuous_flow),
            ),
        )
        axial_velocity = microlitres_per_hour(dispersed_flow + continuous_flow) / (
            channel.area_m2
        )
        trajectory = integrate_capture_trajectory(
            prediction.equivalent_diameter_m / 2.0,
            MagneticMaterial(0.020, volume_fraction, 0.0015),
            AxialCylinderMagnet(2.0e-3, 2.0e-3, remanence, face_gap_m),
            _trajectory_config(axial_velocity, record_every=100_000),
        )
        if not trajectory.captured:
            raise RuntimeError("tolerance sample did not capture within the declared horizon")
        assert trajectory.capture_time_s is not None
        assert trajectory.capture_length_m is not None
        rows.append(
            ToleranceRow(
                sample=sample,
                channel_width_um=width_um,
                channel_depth_um=depth_um,
                dispersed_flow_ul_h=dispersed_flow,
                continuous_flow_ul_h=continuous_flow,
                magnet_remanence_t=remanence,
                magnet_face_gap_mm=1.0e3 * face_gap_m,
                magnetic_volume_fraction_percent=100.0 * volume_fraction,
                equivalent_diameter_um=1.0e6 * prediction.equivalent_diameter_m,
                capture_time_s=trajectory.capture_time_s,
                capture_length_mm=1.0e3 * trajectory.capture_length_m,
            )
        )
    return rows


def _quantile(values: list[float], probability: float) -> float:
    ordered = sorted(values)
    position = probability * (len(ordered) - 1)
    lower = math.floor(position)
    upper = math.ceil(position)
    if lower == upper:
        return ordered[lower]
    fraction = position - lower
    return ordered[lower] * (1.0 - fraction) + ordered[upper] * fraction


def _write_csv(rows: list[object], path: Path) -> None:
    dictionaries = [asdict(row) for row in rows]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=list(dictionaries[0]), lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(dictionaries)


def _write_field_and_trajectory(
    compromise: ParetoRow, output_dir: Path
) -> tuple[list[dict[str, float]], tuple[object, ...]]:
    magnet = _default_magnet()
    material = MagneticMaterial(
        0.020, compromise.magnetic_volume_fraction_percent / 100.0, 0.0015
    )
    radius_m = compromise.equivalent_diameter_um * 0.5e-6
    profile = []
    for index in range(101):
        distance_m = 50.0e-6 + index * (950.0e-6 / 100.0)
        field = axial_flux_density_t(magnet, distance_m)
        gradient = axial_gradient_magnitude_t_m(magnet, distance_m)
        profile.append(
            {
                "wall_distance_um": 1.0e6 * distance_m,
                "flux_density_t": field,
                "field_gradient_t_m": gradient,
                "b_grad_b_t2_m": field * gradient,
                "magnetic_velocity_mm_s": 1.0e3
                * magnetic_drift_velocity_m_s(radius_m, material, magnet, distance_m),
            }
        )
    with (output_dir / "magnetic_field_profile.csv").open(
        "w", encoding="utf-8", newline=""
    ) as handle:
        writer = csv.DictWriter(
            handle, fieldnames=list(profile[0]), lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(profile)

    trajectory = integrate_capture_trajectory(
        radius_m,
        material,
        magnet,
        _trajectory_config(compromise.axial_velocity_mm_s * 1.0e-3, record_every=5),
    )
    if not trajectory.captured:
        raise RuntimeError("compromise trajectory failed to capture")
    _write_csv(list(trajectory.points), output_dir / "capture_trajectory.csv")
    return profile, trajectory.points


def _write_figures(
    rows: list[ParetoRow],
    tolerance: list[ToleranceRow],
    profile: list[dict[str, float]],
    trajectory_points: tuple[object, ...],
    output_dir: Path,
) -> None:
    import matplotlib.pyplot as plt

    compromise = next(row for row in rows if row.is_compromise)
    pareto = [row for row in rows if row.is_pareto]
    feasible = [row for row in rows if row.meets_throughput_constraint]
    infeasible = [row for row in rows if not row.meets_throughput_constraint]

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
    distances = [point["wall_distance_um"] for point in profile]
    field_line = axes[0].plot(
        distances, [point["flux_density_t"] for point in profile], label="B"
    )[0]
    gradient_axis = axes[0].twinx()
    gradient_line = gradient_axis.plot(
        distances,
        [point["field_gradient_t_m"] for point in profile],
        color="#d62728",
        label="|dB/dy|",
    )[0]
    axes[0].set_xlabel("Distance from capture wall (µm)")
    axes[0].set_ylabel("Flux density (T)")
    gradient_axis.set_ylabel("Field gradient (T/m)", color="#d62728")
    axes[0].set_title("Analytical finite-cylinder field")
    axes[0].grid(alpha=0.25)
    axes[0].legend([field_line, gradient_line], ["B", "|dB/dy|"], loc="upper right")

    axes[1].plot(
        [point.downstream_position_m * 1.0e3 for point in trajectory_points],
        [point.wall_distance_m * 1.0e6 for point in trajectory_points],
    )
    axes[1].axhline(50.0, color="black", linestyle="--", linewidth=0.8)
    axes[1].set_xlabel("Downstream position (mm)")
    axes[1].set_ylabel("Distance from capture wall (µm)")
    axes[1].set_title("Compromise-design capture trajectory")
    axes[1].grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(output_dir / "magnetic_field_trajectory.png", dpi=180)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(8, 5.5))
    ax.scatter(
        [row.diameter_error_percent for row in infeasible],
        [row.capture_length_mm for row in infeasible],
        marker="x",
        color="#aaaaaa",
        s=28,
        linewidth=0.8,
        label="below 2 Hz constraint",
    )
    scatter = ax.scatter(
        [row.diameter_error_percent for row in feasible],
        [row.capture_length_mm for row in feasible],
        c=[row.magnetic_volume_fraction_percent for row in feasible],
        s=[25.0 + 12.0 * row.generation_frequency_hz for row in feasible],
        cmap="viridis_r",
        alpha=0.45,
        linewidth=0.0,
    )
    ax.scatter(
        [row.diameter_error_percent for row in pareto],
        [row.capture_length_mm for row in pareto],
        facecolors="none",
        edgecolors="black",
        s=80,
        linewidth=0.8,
        label="non-dominated",
    )
    ax.scatter(
        [compromise.diameter_error_percent],
        [compromise.capture_length_mm],
        marker="*",
        s=260,
        color="#d62728",
        edgecolor="black",
        label="equal-normalized compromise",
        zorder=5,
    )
    ax.set_xlabel("Diameter target error (%)")
    ax.set_ylabel("Required capture length (mm)")
    ax.set_title("Feasible three-objective study (marker size: generation frequency)")
    ax.grid(alpha=0.25)
    ax.legend()
    fig.colorbar(scatter, ax=ax, label="Magnetic volume fraction (%)")
    fig.tight_layout()
    fig.savefig(output_dir / "pareto_front.png", dpi=180)
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.3))
    axes[0].hist(
        [row.capture_length_mm for row in tolerance],
        bins=24,
        color="#4c78a8",
        edgecolor="white",
    )
    axes[0].axvline(compromise.capture_length_mm, color="#d62728", linestyle="--")
    axes[0].set_xlabel("Required capture length (mm)")
    axes[0].set_ylabel("Samples")
    axes[0].set_title("Tolerance propagation")
    axes[0].grid(alpha=0.2)
    tolerance_scatter = axes[1].scatter(
        [row.equivalent_diameter_um for row in tolerance],
        [row.capture_length_mm for row in tolerance],
        c=[row.magnet_face_gap_mm for row in tolerance],
        cmap="plasma",
        s=14,
        alpha=0.65,
    )
    axes[1].set_xlabel("Equivalent diameter (µm)")
    axes[1].set_ylabel("Required capture length (mm)")
    axes[1].set_title("Coupled geometry and magnetic variation")
    axes[1].grid(alpha=0.2)
    fig.colorbar(tolerance_scatter, ax=axes[1], label="Magnet face gap (mm)")
    fig.tight_layout()
    fig.savefig(output_dir / "tolerance_capture.png", dpi=180)
    plt.close(fig)


def generate_phase3_results(
    output_dir: Path, *, seed: int = DEFAULT_SEED, tolerance_samples: int = 500
) -> dict[str, object]:
    output_dir.mkdir(parents=True, exist_ok=True)
    rows = build_pareto_rows()
    compromise = next(row for row in rows if row.is_compromise)
    tolerance = _run_tolerance(compromise, samples=tolerance_samples, seed=seed)
    _write_csv(rows, output_dir / "pareto_designs.csv")
    _write_csv(tolerance, output_dir / "tolerance_samples.csv")
    profile, trajectory_points = _write_field_and_trajectory(compromise, output_dir)
    _write_figures(rows, tolerance, profile, trajectory_points, output_dir)

    capture_lengths = [row.capture_length_mm for row in tolerance]
    diameters = [row.equivalent_diameter_um for row in tolerance]
    summary: dict[str, object] = {
        "seed": seed,
        "candidates": len(rows),
        "minimum_generation_frequency_hz": MIN_GENERATION_FREQUENCY_HZ,
        "feasible_candidates": sum(row.meets_throughput_constraint for row in rows),
        "pareto_designs": sum(row.is_pareto for row in rows),
        "tolerance_samples": len(tolerance),
        "compromise": asdict(compromise),
        "field_model": {
            "geometry": "uniformly axially magnetized finite cylinder, on-axis",
            "magnet_radius_mm": 2.0,
            "magnet_length_mm": 2.0,
            "remanence_t": 1.2,
            "face_gap_mm": 2.0,
            "initial_wall_distance_mm": 1.0,
            "capture_wall_distance_um": 50.0,
            "field_at_initial_t": profile[-1]["flux_density_t"],
            "field_at_capture_t": profile[0]["flux_density_t"],
            "gradient_at_initial_t_m": profile[-1]["field_gradient_t_m"],
            "gradient_at_capture_t_m": profile[0]["field_gradient_t_m"],
        },
        "tolerance_assumptions_relative_sigma_percent": {
            "channel_width": 1.0,
            "channel_depth": 1.0,
            "each_flow_rate": 2.0,
            "magnet_remanence": 3.0,
            "magnet_face_gap": 5.0,
            "magnetic_volume_fraction": 10.0,
        },
        "tolerance_results": {
            "diameter_mean_um": statistics.mean(diameters),
            "diameter_cv_percent": 100.0
            * statistics.stdev(diameters)
            / statistics.mean(diameters),
            "capture_length_mean_mm": statistics.mean(capture_lengths),
            "capture_length_cv_percent": 100.0
            * statistics.stdev(capture_lengths)
            / statistics.mean(capture_lengths),
            "capture_length_p05_mm": _quantile(capture_lengths, 0.05),
            "capture_length_p50_mm": _quantile(capture_lengths, 0.50),
            "capture_length_p95_mm": _quantile(capture_lengths, 0.95),
        },
    }
    (output_dir / "phase3_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("results"))
    parser.add_argument("--seed", type=int, default=DEFAULT_SEED)
    parser.add_argument("--tolerance-samples", type=int, default=500)
    args = parser.parse_args()
    print(
        json.dumps(
            generate_phase3_results(
                args.output,
                seed=args.seed,
                tolerance_samples=args.tolerance_samples,
            ),
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
