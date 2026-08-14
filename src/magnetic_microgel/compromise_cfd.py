"""Generate and analyze the Phase 3 compromise-point VOF case."""

from __future__ import annotations

import argparse
import csv
import json
from dataclasses import asdict, dataclass
from pathlib import Path

from .cfd_analysis import analyze_probe, read_case_probe, read_solver_log
from .cfd_case import CfdCaseSpec, generate_case
from .droplet import microlitres_per_hour, predict_droplet
from .models import Channel, DropletOperatingPoint, FluidPair


@dataclass(frozen=True)
class CompromiseCfdResult:
    cells: int
    cell_size_um: float
    processes: int
    completed_time_s: float
    samples: int
    rising_edges: int
    frequency_hz: float
    reduced_order_frequency_hz: float
    frequency_difference_percent: float
    meets_phase3_two_hz_constraint: bool
    equivalent_diameter_um: float
    reduced_order_diameter_um: float
    difference_from_reduced_order_percent: float
    period_cv_percent: float
    alpha_min: float
    alpha_max: float
    max_abs_cumulative_continuity: float
    execution_time_s: float


def generate_compromise_case(case_dir: Path, end_time_s: float = 2.0) -> dict[str, object]:
    return generate_case(
        case_dir,
        CfdCaseSpec(
            dispersed_flow_m3_s=microlitres_per_hour(10.0),
            continuous_flow_m3_s=microlitres_per_hour(40.0),
            cells_across_channel=20,
            end_time_s=end_time_s,
        ),
    )


def analyze_compromise_case(case_dir: Path, output_dir: Path) -> dict[str, object]:
    metadata = json.loads((case_dir / "metadata.json").read_text(encoding="utf-8"))
    specification = metadata["specification"]
    derived = metadata["derived"]
    times, values = read_case_probe(case_dir)
    probe = analyze_probe(times, values, specification["dispersed_flow_m3_s"])
    diagnostics = read_solver_log(case_dir / "log.foamRun")
    reduced = predict_droplet(
        Channel(
            specification["channel_width_m"], specification["channel_depth_m"]
        ),
        FluidPair(
            specification["continuous_dynamic_viscosity_pa_s"],
            specification["continuous_density_kg_m3"],
            specification["interfacial_tension_n_m"],
        ),
        DropletOperatingPoint(
            specification["dispersed_flow_m3_s"],
            specification["continuous_flow_m3_s"],
        ),
    )
    reduced_um = reduced.equivalent_diameter_m * 1.0e6
    result = CompromiseCfdResult(
        cells=derived["total_cells"],
        cell_size_um=derived["cell_size_m"] * 1.0e6,
        processes=int(diagnostics["processes"]),
        completed_time_s=times[-1],
        samples=len(times),
        rising_edges=len(probe.rising_edge_times_s),
        frequency_hz=probe.frequency_hz,
        reduced_order_frequency_hz=reduced.generation_frequency_hz,
        frequency_difference_percent=(
            100.0
            * (probe.frequency_hz - reduced.generation_frequency_hz)
            / reduced.generation_frequency_hz
        ),
        meets_phase3_two_hz_constraint=probe.frequency_hz >= 2.0,
        equivalent_diameter_um=probe.equivalent_diameter_um,
        reduced_order_diameter_um=reduced_um,
        difference_from_reduced_order_percent=(
            100.0 * (probe.equivalent_diameter_um - reduced_um) / reduced_um
        ),
        period_cv_percent=probe.period_cv_percent,
        alpha_min=diagnostics["alpha_min"],
        alpha_max=diagnostics["alpha_max"],
        max_abs_cumulative_continuity=diagnostics[
            "max_abs_cumulative_continuity"
        ],
        execution_time_s=diagnostics["execution_time_s"],
    )
    output_dir.mkdir(parents=True, exist_ok=True)
    with (output_dir / "cfd_compromise_metrics.csv").open(
        "w", encoding="utf-8", newline=""
    ) as handle:
        writer = csv.DictWriter(
            handle, fieldnames=list(asdict(result)), lineterminator="\n"
        )
        writer.writeheader()
        writer.writerow(asdict(result))
    summary: dict[str, object] = {
        "case": "Phase 3 equal-normalized compromise",
        "dispersed_flow_ul_h": 10.0,
        "continuous_flow_ul_h": 40.0,
        "mesh_level": "medium only",
        "result": asdict(result),
        "rising_edge_times_s": list(probe.rising_edge_times_s),
        "limitations": [
            "single medium mesh; no compromise-point mesh convergence study",
            "quasi-2D synthetic VOF benchmark",
            "no magnetic body force or two-way magnetic coupling",
        ],
    }
    (output_dir / "cfd_compromise_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )
    _write_probe_figure(times, values, probe.rising_edge_times_s, output_dir)
    return summary


def _write_probe_figure(
    times: list[float],
    values: list[float],
    rising_edges: tuple[float, ...],
    output_dir: Path,
) -> None:
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(9, 4.5))
    ax.plot(times, values, linewidth=1.0, label="outlet alpha.dispersed")
    ax.axhline(0.5, color="black", linestyle="--", linewidth=0.8, label="threshold")
    for index, edge in enumerate(rising_edges):
        ax.axvline(
            edge,
            color="#d62728",
            linewidth=0.8,
            alpha=0.7,
            label="interpolated leading edge" if index == 0 else None,
        )
    ax.set_xlabel("Simulation time (s)")
    ax.set_ylabel("Dispersed-phase volume fraction")
    ax.set_title("Phase 3 compromise-point VOF outlet signal")
    ax.grid(alpha=0.25)
    ax.legend()
    fig.tight_layout()
    fig.savefig(output_dir / "cfd_compromise_probe.png", dpi=180)
    plt.close(fig)


def generate_main() -> None:
    parser = argparse.ArgumentParser(description=generate_compromise_case.__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--end-time", type=float, default=2.0)
    args = parser.parse_args()
    print(json.dumps(generate_compromise_case(args.output, args.end_time), indent=2))


def analyze_main() -> None:
    parser = argparse.ArgumentParser(description=analyze_compromise_case.__doc__)
    parser.add_argument("--case", type=Path, required=True)
    parser.add_argument("--output", type=Path, default=Path("results"))
    args = parser.parse_args()
    print(json.dumps(analyze_compromise_case(args.case, args.output), indent=2))
