"""Build a cross-phase validation report from retained result artifacts."""

from __future__ import annotations

import argparse
import csv
import json
import math
from dataclasses import asdict, dataclass
from pathlib import Path


@dataclass(frozen=True)
class CrossStageRow:
    operating_point: str
    dispersed_flow_ul_h: float
    continuous_flow_ul_h: float
    reduced_frequency_hz: float
    vof_frequency_hz: float
    frequency_difference_percent: float
    reduced_diameter_um: float
    vof_diameter_um: float
    diameter_difference_percent: float
    reduced_meets_two_hz: bool
    vof_meets_two_hz: bool
    vof_mesh: str


def build_cross_stage_rows(
    phase1: dict[str, object],
    phase2_cfd: dict[str, object],
    phase3: dict[str, object],
    compromise_cfd: dict[str, object],
) -> list[CrossStageRow]:
    phase1_design = phase1["best_design"]
    medium = next(row for row in phase2_cfd["rows"] if row["mesh"] == "medium")
    compromise = phase3["compromise"]
    compromise_vof = compromise_cfd["result"]
    return [
        CrossStageRow(
            operating_point="Phase 1 selected / Phase 2 benchmark",
            dispersed_flow_ul_h=phase1_design["dispersed_flow_ul_h"],
            continuous_flow_ul_h=phase1_design["continuous_flow_ul_h"],
            reduced_frequency_hz=phase1_design["generation_frequency_hz"],
            vof_frequency_hz=medium["frequency_hz"],
            frequency_difference_percent=100.0
            * (medium["frequency_hz"] - phase1_design["generation_frequency_hz"])
            / phase1_design["generation_frequency_hz"],
            reduced_diameter_um=phase1_design["equivalent_diameter_um"],
            vof_diameter_um=medium["equivalent_diameter_um"],
            diameter_difference_percent=medium["difference_from_scaling_percent"],
            reduced_meets_two_hz=phase1_design["generation_frequency_hz"] >= 2.0,
            vof_meets_two_hz=medium["frequency_hz"] >= 2.0,
            vof_mesh="medium",
        ),
        CrossStageRow(
            operating_point="Phase 3 Pareto compromise",
            dispersed_flow_ul_h=compromise["dispersed_flow_ul_h"],
            continuous_flow_ul_h=compromise["continuous_flow_ul_h"],
            reduced_frequency_hz=compromise["generation_frequency_hz"],
            vof_frequency_hz=compromise_vof["frequency_hz"],
            frequency_difference_percent=compromise_vof[
                "frequency_difference_percent"
            ],
            reduced_diameter_um=compromise["equivalent_diameter_um"],
            vof_diameter_um=compromise_vof["equivalent_diameter_um"],
            diameter_difference_percent=compromise_vof[
                "difference_from_reduced_order_percent"
            ],
            reduced_meets_two_hz=compromise["generation_frequency_hz"] >= 2.0,
            vof_meets_two_hz=compromise_vof["frequency_hz"] >= 2.0,
            vof_mesh="medium",
        ),
    ]


def mesh_screen(rows: list[dict], threshold: float = 2.0) -> dict[str, object]:
    """Retain all mesh outcomes; a medium-grid pass is not robust feasibility."""
    if not math.isfinite(threshold) or threshold <= 0:
        raise ValueError("threshold must be finite and positive")
    outcomes = {}
    for row in rows:
        frequency = float(row["frequency_hz"])
        if not math.isfinite(frequency) or frequency <= 0:
            raise ValueError("mesh frequency must be finite and positive")
        if row["mesh"] in outcomes:
            raise ValueError("duplicate mesh label")
        outcomes[row["mesh"]] = {
            "frequency_hz": frequency, "meets_threshold": frequency >= threshold,
        }
    if not outcomes:
        raise ValueError("mesh screen requires at least one result")
    decisions = {row["meets_threshold"] for row in outcomes.values()}
    status = (
        "mesh_sensitive" if len(decisions) > 1
        else "all_reported_pass" if True in decisions else "all_reported_fail"
    )
    return {
        "threshold_hz": threshold, "status": status, "meshes": outcomes,
        "robust_feasibility_established": False,
        "interpretation": "discrete mesh outcomes only; no grid or temporal uncertainty bound",
    }


def generate_phase4_report(results_dir: Path) -> dict[str, object]:
    def load(name: str) -> dict[str, object]:
        return json.loads((results_dir / name).read_text(encoding="utf-8"))

    phase1 = load("summary.json")
    phase2 = load("cfd_summary.json")
    phase3 = load("phase3_summary.json")
    compromise_cfd = load("cfd_compromise_summary.json")
    field_validation = load("field_validation_summary.json")
    rows = build_cross_stage_rows(phase1, phase2, phase3, compromise_cfd)
    screening = mesh_screen(phase2["rows"])
    with (results_dir / "cross_stage_validation.csv").open(
        "w", encoding="utf-8", newline=""
    ) as handle:
        writer = csv.DictWriter(
            handle, fieldnames=list(asdict(rows[0])), lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(asdict(row) for row in rows)
    _write_figure(rows, results_dir)
    summary: dict[str, object] = {
        "field_validation": field_validation,
        "operating_point_comparison": [asdict(row) for row in rows],
        "phase3_compromise_passes_vof_two_hz_constraint": rows[1].vof_meets_two_hz,
        "schema_version": 2,
        "phase2_mesh_screen": screening,
        "cfd_screened_candidate": {
            "dispersed_flow_ul_h": rows[0].dispersed_flow_ul_h,
            "continuous_flow_ul_h": rows[0].continuous_flow_ul_h,
            "medium_vof_frequency_hz": rows[0].vof_frequency_hz,
            "medium_vof_diameter_um": rows[0].vof_diameter_um,
        },
        "evidence_boundary": (
            f"Reported Phase 2 mesh outcomes: {screening['status']}. "
            "Robust feasibility is unresolved; "
            "longer time series and mesh assessment are needed."
        ),
    }
    (results_dir / "phase4_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )
    return summary


def _write_figure(rows: list[CrossStageRow], results_dir: Path) -> None:
    import matplotlib.pyplot as plt

    labels = ["10/80 µL/h", "10/40 µL/h"]
    positions = [0.0, 1.0]
    width = 0.34
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.4))
    axes[0].bar(
        [position - width / 2.0 for position in positions],
        [row.reduced_frequency_hz for row in rows],
        width,
        label="reduced order",
    )
    axes[0].bar(
        [position + width / 2.0 for position in positions],
        [row.vof_frequency_hz for row in rows],
        width,
        label="medium VOF",
    )
    axes[0].axhline(2.0, color="#d62728", linestyle="--", label="2 Hz constraint")
    axes[0].set_xticks(positions, labels)
    axes[0].set_ylabel("Generation frequency (Hz)")
    axes[0].set_title("Throughput screen")
    axes[0].grid(alpha=0.2, axis="y")
    axes[0].legend()

    axes[1].bar(
        [position - width / 2.0 for position in positions],
        [row.reduced_diameter_um for row in rows],
        width,
        label="reduced order",
    )
    axes[1].bar(
        [position + width / 2.0 for position in positions],
        [row.vof_diameter_um for row in rows],
        width,
        label="medium VOF",
    )
    axes[1].axhline(120.0, color="#d62728", linestyle="--", label="120 µm target")
    axes[1].set_xticks(positions, labels)
    axes[1].set_ylabel("Equivalent diameter (µm)")
    axes[1].set_title("Droplet-size comparison")
    axes[1].grid(alpha=0.2, axis="y")
    axes[1].legend()
    fig.tight_layout()
    fig.savefig(results_dir / "cross_stage_validation.png", dpi=180)
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=Path("results"))
    args = parser.parse_args()
    print(json.dumps(generate_phase4_report(args.results), indent=2))


if __name__ == "__main__":
    main()
