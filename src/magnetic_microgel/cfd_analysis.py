"""Analyze OpenFOAM outlet probe signals and mesh convergence."""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
import statistics
from dataclasses import asdict, dataclass
from pathlib import Path

from .droplet import predict_droplet
from .models import Channel, DropletOperatingPoint, FluidPair


@dataclass(frozen=True)
class ProbeMetrics:
    rising_edge_times_s: tuple[float, ...]
    mean_period_s: float
    frequency_hz: float
    equivalent_diameter_um: float
    period_cv_percent: float


@dataclass(frozen=True)
class MeshResult:
    mesh: str
    processes: int
    cells: int
    cell_size_um: float
    samples: int
    completed_time_s: float
    rising_edges: int
    frequency_hz: float
    equivalent_diameter_um: float
    scaling_diameter_um: float
    difference_from_scaling_percent: float
    difference_from_fine_percent: float
    period_cv_percent: float
    alpha_min: float
    alpha_max: float
    max_abs_cumulative_continuity: float
    execution_time_s: float


def read_probe(path: Path) -> tuple[list[float], list[float]]:
    times: list[float] = []
    values: list[float] = []
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line or line.lstrip().startswith("#"):
            continue
        fields = line.split()
        if len(fields) < 2:
            continue
        time = float(fields[0])
        value = float(fields[1])
        if not math.isfinite(time) or not math.isfinite(value):
            raise ValueError(f"non-finite probe sample in {path}")
        if times and time <= times[-1]:
            raise ValueError(f"probe times are not strictly increasing in {path}")
        times.append(time)
        values.append(value)
    if len(times) < 2:
        raise ValueError(f"probe file has fewer than two samples: {path}")
    return times, values


def analyze_probe(
    times: list[float],
    values: list[float],
    dispersed_flow_m3_s: float,
    *,
    threshold: float = 0.5,
) -> ProbeMetrics:
    if len(times) != len(values) or len(times) < 2:
        raise ValueError("times and values must have equal length of at least two")
    if dispersed_flow_m3_s <= 0.0:
        raise ValueError("dispersed_flow_m3_s must be positive")
    edges: list[float] = []
    for index in range(1, len(times)):
        before = values[index - 1]
        after = values[index]
        if before < threshold <= after:
            fraction = (threshold - before) / (after - before)
            edges.append(times[index - 1] + fraction * (times[index] - times[index - 1]))
    if len(edges) < 2:
        raise ValueError("at least two dispersed-phase leading edges are required")
    periods = [second - first for first, second in zip(edges, edges[1:], strict=False)]
    mean_period = statistics.mean(periods)
    period_cv = statistics.stdev(periods) / mean_period if len(periods) > 1 else 0.0
    frequency = 1.0 / mean_period
    volume = dispersed_flow_m3_s / frequency
    equivalent_diameter = (6.0 * volume / math.pi) ** (1.0 / 3.0)
    return ProbeMetrics(
        tuple(edges),
        mean_period,
        frequency,
        equivalent_diameter * 1.0e6,
        100.0 * period_cv,
    )


def read_solver_log(path: Path) -> dict[str, float]:
    text = path.read_text(encoding="utf-8")
    if not re.search(r"^End$", text, flags=re.MULTILINE):
        raise ValueError(f"solver log did not finish cleanly: {path}")
    alpha_matches = re.findall(
        r"Min\(alpha\.dispersed\) = ([^ ]+)\s+Max\(alpha\.dispersed\) = ([^\s]+)",
        text,
    )
    continuity = re.findall(r"cumulative = ([^\s]+)", text)
    execution = re.findall(r"ExecutionTime = ([^ ]+) s", text)
    processes = re.findall(r"^nProcs\s*:\s*(\d+)$", text, flags=re.MULTILINE)
    if not alpha_matches or not continuity or not execution or not processes:
        raise ValueError(f"solver log is missing required diagnostics: {path}")
    return {
        "processes": int(processes[-1]),
        "alpha_min": min(float(pair[0]) for pair in alpha_matches),
        "alpha_max": max(float(pair[1]) for pair in alpha_matches),
        "max_abs_cumulative_continuity": max(abs(float(value)) for value in continuity),
        "execution_time_s": float(execution[-1]),
    }


def read_case_probe(case_dir: Path) -> tuple[list[float], list[float]]:
    candidates = sorted(case_dir.glob("postProcessing/outletProbe/*/alpha.dispersed"))
    if not candidates:
        message = f"no outlet probe files found in {case_dir}"
        raise ValueError(message)
    combined_times: list[float] = []
    combined_values: list[float] = []
    for path in candidates:
        times, values = read_probe(path)
        for time, value in zip(times, values, strict=True):
            if combined_times and time <= combined_times[-1]:
                continue
            combined_times.append(time)
            combined_values.append(value)
    return combined_times, combined_values


def analyze_study(cases_root: Path, output_dir: Path) -> dict[str, object]:
    raw: list[
        tuple[
            str,
            dict[str, object],
            list[float],
            list[float],
            ProbeMetrics,
            dict[str, float],
        ]
    ] = []
    for mesh in ("coarse", "medium", "fine"):
        case_dir = cases_root / mesh
        metadata = json.loads((case_dir / "metadata.json").read_text(encoding="utf-8"))
        times, values = read_case_probe(case_dir)
        solver_diagnostics = read_solver_log(case_dir / "log.foamRun")
        specification = metadata["specification"]
        metrics = analyze_probe(times, values, specification["dispersed_flow_m3_s"])
        raw.append((mesh, metadata, times, values, metrics, solver_diagnostics))

    fine_diameter = raw[-1][4].equivalent_diameter_um
    rows: list[MeshResult] = []
    signals: dict[str, tuple[list[float], list[float]]] = {}
    for mesh, metadata, times, values, metrics, solver_diagnostics in raw:
        specification = metadata["specification"]
        derived = metadata["derived"]
        scaling = predict_droplet(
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
        scaling_um = scaling.equivalent_diameter_m * 1.0e6
        rows.append(
            MeshResult(
                mesh=mesh,
                processes=int(solver_diagnostics["processes"]),
                cells=derived["total_cells"],
                cell_size_um=derived["cell_size_m"] * 1.0e6,
                samples=len(times),
                completed_time_s=times[-1],
                rising_edges=len(metrics.rising_edge_times_s),
                frequency_hz=metrics.frequency_hz,
                equivalent_diameter_um=metrics.equivalent_diameter_um,
                scaling_diameter_um=scaling_um,
                difference_from_scaling_percent=(
                    100.0 * (metrics.equivalent_diameter_um - scaling_um) / scaling_um
                ),
                difference_from_fine_percent=(
                    100.0
                    * (metrics.equivalent_diameter_um - fine_diameter)
                    / fine_diameter
                ),
                period_cv_percent=metrics.period_cv_percent,
                alpha_min=solver_diagnostics["alpha_min"],
                alpha_max=solver_diagnostics["alpha_max"],
                max_abs_cumulative_continuity=solver_diagnostics[
                    "max_abs_cumulative_continuity"
                ],
                execution_time_s=solver_diagnostics["execution_time_s"],
            )
        )
        signals[mesh] = (times, values)

    output_dir.mkdir(parents=True, exist_ok=True)
    csv_path = output_dir / "cfd_mesh_convergence.csv"
    with csv_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=list(asdict(rows[0])), lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(asdict(row) for row in rows)

    medium_fine_difference = abs(rows[1].difference_from_fine_percent)
    summary: dict[str, object] = {
        "solver": "OpenFOAM 14 incompressibleVoF",
        "meshes_completed": len(rows),
        "medium_fine_diameter_difference_percent": medium_fine_difference,
        "medium_within_10_percent_of_fine": medium_fine_difference <= 10.0,
        "rows": [asdict(row) for row in rows],
    }
    (output_dir / "cfd_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )
    _write_figures(rows, signals, output_dir)
    return summary


def _write_figures(
    rows: list[MeshResult],
    signals: dict[str, tuple[list[float], list[float]]],
    output_dir: Path,
) -> None:
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(3, 1, figsize=(9, 7), sharex=True, sharey=True)
    for axis, mesh in zip(axes, ("coarse", "medium", "fine"), strict=True):
        times, values = signals[mesh]
        axis.plot(times, values, linewidth=1.0)
        axis.axhline(0.5, color="black", linestyle="--", linewidth=0.7)
        axis.set_ylabel(f"{mesh}\nalpha")
        axis.grid(alpha=0.2)
    axes[-1].set_xlabel("Simulation time (s)")
    fig.suptitle("Dispersed-phase signal at downstream probe")
    fig.tight_layout()
    fig.savefig(output_dir / "cfd_probe_signals.png", dpi=180)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(8, 5))
    ax.plot(
        [row.cells for row in rows],
        [row.equivalent_diameter_um for row in rows],
        "o-",
        label="VOF inferred from outlet period",
    )
    ax.axhline(
        rows[0].scaling_diameter_um,
        color="#d62728",
        linestyle="--",
        label="reduced-order scaling",
    )
    for row in rows:
        is_last = row.mesh == "fine"
        ax.annotate(
            row.mesh,
            (row.cells, row.equivalent_diameter_um),
            xytext=(-5 if is_last else 5, 5),
            textcoords="offset points",
            horizontalalignment="right" if is_last else "left",
        )
    ax.set_xlabel("Mesh cells")
    ax.set_ylabel("Equivalent droplet diameter (µm)")
    ax.set_title("Mesh convergence and model comparison")
    ax.grid(alpha=0.25)
    ax.legend()
    fig.tight_layout()
    fig.savefig(output_dir / "cfd_mesh_convergence.png", dpi=180)
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cases", type=Path, default=Path("cfd/cases"))
    parser.add_argument("--output", type=Path, default=Path("results"))
    args = parser.parse_args()
    print(json.dumps(analyze_study(args.cases, args.output), indent=2))


if __name__ == "__main__":
    main()
