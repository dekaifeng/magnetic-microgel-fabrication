"""Microfluidic T-junction design-space study and result generation."""

from __future__ import annotations

import argparse
import csv
import json
import random
import statistics
from dataclasses import asdict, dataclass
from pathlib import Path

from .droplet import microlitres_per_hour, predict_droplet
from .magnetophoresis import predict_capture
from .models import Channel, DropletOperatingPoint, FluidPair, MagneticCapture


@dataclass(frozen=True)
class DesignRow:
    channel_width_um: float
    channel_depth_um: float
    dispersed_flow_ul_h: float
    continuous_flow_ul_h: float
    flow_ratio: float
    capillary_number: float
    reynolds_number: float
    equivalent_diameter_um: float
    generation_frequency_hz: float
    flow_noise_cv_percent: float
    capture_velocity_um_s: float
    capture_time_s: float
    within_squeezing_model: bool
    design_score: float


def _flow_noise_cv(
    channel: Channel,
    fluids: FluidPair,
    dispersed_flow_ul_h: float,
    continuous_flow_ul_h: float,
    *,
    samples: int,
    relative_sigma: float,
    rng: random.Random,
) -> float:
    diameters = []
    for _ in range(samples):
        qd = dispersed_flow_ul_h * max(0.05, rng.gauss(1.0, relative_sigma))
        qc = continuous_flow_ul_h * max(0.05, rng.gauss(1.0, relative_sigma))
        prediction = predict_droplet(
            channel,
            fluids,
            DropletOperatingPoint(microlitres_per_hour(qd), microlitres_per_hour(qc)),
        )
        diameters.append(prediction.equivalent_diameter_m)
    return statistics.stdev(diameters) / statistics.mean(diameters)


def run_design_study(seed: int = 20260814) -> list[DesignRow]:
    """Evaluate the 36-point channel/flow grid with 2% Gaussian pump-flow noise."""
    rng = random.Random(seed)
    fluids = FluidPair(
        continuous_viscosity_pa_s=0.005,
        continuous_density_kg_m3=850.0,
        interfacial_tension_n_m=0.020,
    )
    capture = MagneticCapture(
        particle_susceptibility=0.020,
        magnetic_volume_fraction=0.050,
        carrier_viscosity_pa_s=0.0015,
        flux_density_t=0.080,
        field_gradient_t_m=5.0,
        capture_distance_m=0.001,
    )
    rows: list[DesignRow] = []
    target_diameter_um = 120.0
    for width_um in (80.0, 100.0, 120.0):
        channel = Channel(width_um * 1.0e-6, 80.0e-6)
        for continuous_flow in (40.0, 60.0, 80.0):
            for dispersed_flow in (5.0, 10.0, 15.0, 20.0):
                prediction = predict_droplet(
                    channel,
                    fluids,
                    DropletOperatingPoint(
                        microlitres_per_hour(dispersed_flow),
                        microlitres_per_hour(continuous_flow),
                    ),
                )
                robustness_cv = _flow_noise_cv(
                    channel,
                    fluids,
                    dispersed_flow,
                    continuous_flow,
                    samples=250,
                    relative_sigma=0.02,
                    rng=rng,
                )
                magnetic = predict_capture(prediction.equivalent_diameter_m / 2.0, capture)
                diameter_um = prediction.equivalent_diameter_m * 1.0e6
                score = (
                    abs(diameter_um - target_diameter_um) / target_diameter_um
                    + 5.0 * robustness_cv
                    + magnetic.capture_time_s / 30.0
                )
                rows.append(
                    DesignRow(
                        channel_width_um=width_um,
                        channel_depth_um=80.0,
                        dispersed_flow_ul_h=dispersed_flow,
                        continuous_flow_ul_h=continuous_flow,
                        flow_ratio=prediction.flow_ratio,
                        capillary_number=prediction.capillary_number,
                        reynolds_number=prediction.reynolds_number,
                        equivalent_diameter_um=diameter_um,
                        generation_frequency_hz=prediction.generation_frequency_hz,
                        flow_noise_cv_percent=100.0 * robustness_cv,
                        capture_velocity_um_s=magnetic.terminal_velocity_m_s * 1.0e6,
                        capture_time_s=magnetic.capture_time_s,
                        within_squeezing_model=prediction.within_squeezing_model,
                        design_score=score,
                    )
                )
    return rows


def _write_csv(rows: list[DesignRow], path: Path) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=list(asdict(rows[0])), lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(asdict(row) for row in rows)


def _write_summary(rows: list[DesignRow], seed: int, path: Path) -> dict[str, object]:
    valid = [row for row in rows if row.within_squeezing_model]
    best = min(valid, key=lambda row: row.design_score)
    summary: dict[str, object] = {
        "seed": seed,
        "designs_evaluated": len(rows),
        "valid_squeezing_designs": len(valid),
        "assumed_relative_flow_noise_percent": 2.0,
        "best_design": asdict(best),
        "diameter_range_um": [
            min(row.equivalent_diameter_um for row in valid),
            max(row.equivalent_diameter_um for row in valid),
        ],
        "capture_time_range_s": [
            min(row.capture_time_s for row in valid),
            max(row.capture_time_s for row in valid),
        ],
    }
    path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary


def _write_figures(rows: list[DesignRow], output_dir: Path) -> None:
    import matplotlib.pyplot as plt
    from matplotlib.patches import FancyArrowPatch, Rectangle

    valid = [row for row in rows if row.within_squeezing_model]
    best = min(valid, key=lambda row: row.design_score)

    fig, ax = plt.subplots(figsize=(8, 5))
    scatter = ax.scatter(
        [row.equivalent_diameter_um for row in valid],
        [row.generation_frequency_hz for row in valid],
        c=[row.capture_time_s for row in valid],
        s=[35.0 + row.channel_width_um / 2.0 for row in valid],
        cmap="viridis_r",
        edgecolor="black",
        linewidth=0.35,
    )
    ax.scatter(
        [best.equivalent_diameter_um],
        [best.generation_frequency_hz],
        marker="*",
        s=230,
        color="#d62728",
        edgecolor="black",
        label="lowest composite score",
        zorder=5,
    )
    ax.set_xlabel("Equivalent spherical diameter (µm)")
    ax.set_ylabel("Generation frequency (Hz)")
    ax.set_title("Synthetic microfluidic design space")
    ax.grid(alpha=0.25)
    ax.legend()
    fig.colorbar(scatter, ax=ax, label="Idealized capture time (s)")
    fig.tight_layout()
    fig.savefig(output_dir / "design_space.png", dpi=180)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(8, 5))
    for width in sorted({row.channel_width_um for row in valid}):
        selected = sorted(
            (row for row in valid if row.channel_width_um == width),
            key=lambda row: row.flow_ratio,
        )
        ax.scatter(
            [row.flow_ratio for row in selected],
            [row.flow_noise_cv_percent for row in selected],
            label=f"{width:.0f} µm channel",
            alpha=0.75,
        )
    ax.set_xlabel("Dispersed/continuous flow ratio")
    ax.set_ylabel("Diameter CV under 2% flow noise (%)")
    ax.set_title("Deterministic uncertainty propagation")
    ax.grid(alpha=0.25)
    ax.legend()
    fig.tight_layout()
    fig.savefig(output_dir / "flow_noise_robustness.png", dpi=180)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(9, 4))
    ax.add_patch(Rectangle((1.8, 1.55), 5.6, 0.9, color="#d9edf7"))
    ax.add_patch(Rectangle((0.5, 1.82), 7.8, 0.36, color="#4c78a8"))
    ax.add_patch(Rectangle((3.1, 2.15), 0.55, 1.35, color="#f2cf5b"))
    ax.text(1.0, 2.38, "continuous phase", color="#234", ha="center")
    ax.text(3.38, 3.68, "dispersed phase", color="#234", ha="center")
    for x in (4.4, 5.2, 6.0, 6.8):
        circle = plt.Circle((x, 2.0), 0.25, color="#5ab4ac", ec="#1b615d")
        ax.add_patch(circle)
        ax.add_patch(plt.Circle((x, 2.0), 0.10, color="#d73027"))
    ax.add_patch(Rectangle((7.15, 0.45), 0.7, 0.9, color="#555"))
    ax.text(7.5, 0.2, "magnet", ha="center")
    ax.add_patch(
        FancyArrowPatch((6.6, 1.65), (7.35, 1.05), arrowstyle="->", mutation_scale=16)
    )
    ax.text(5.7, 1.15, "idealized magnetic capture", ha="center")
    ax.set_xlim(0, 8.5)
    ax.set_ylim(0, 4.1)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title("Modelled T-junction generation and downstream recovery")
    fig.tight_layout()
    fig.savefig(output_dir / "system_schematic.png", dpi=180, transparent=False)
    plt.close(fig)


def generate_results(output_dir: Path, seed: int = 20260814) -> dict[str, object]:
    output_dir.mkdir(parents=True, exist_ok=True)
    rows = run_design_study(seed)
    _write_csv(rows, output_dir / "design_space.csv")
    summary = _write_summary(rows, seed, output_dir / "summary.json")
    _write_figures(rows, output_dir)
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("results"))
    parser.add_argument("--seed", type=int, default=20260814)
    args = parser.parse_args()
    print(json.dumps(generate_results(args.output, args.seed), indent=2))


if __name__ == "__main__":
    main()
