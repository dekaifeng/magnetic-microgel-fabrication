import json
from pathlib import Path

import pytest

from magnetic_microgel.phase4_report import build_cross_stage_rows, mesh_screen


def test_retained_fine_mesh_prevents_a_medium_only_feasibility_claim():
    source = Path(__file__).resolve().parents[1] / "results/cfd_summary.json"
    report = mesh_screen(json.loads(source.read_text())["rows"])
    assert report["status"] == "mesh_sensitive"
    assert report["meshes"]["medium"]["meets_threshold"]
    assert not report["meshes"]["fine"]["meets_threshold"]
    assert not report["robust_feasibility_established"]


@pytest.mark.parametrize("frequency", [float("nan"), float("inf"), 0, -1])
def test_mesh_screen_rejects_invalid_measurements(frequency):
    with pytest.raises(ValueError, match="finite and positive"):
        mesh_screen([{"mesh": "fine", "frequency_hz": frequency}])


def test_cross_stage_report_preserves_failed_vof_constraint() -> None:
    phase1 = {
        "best_design": {
            "dispersed_flow_ul_h": 10.0,
            "continuous_flow_ul_h": 80.0,
            "generation_frequency_hz": 3.0,
            "equivalent_diameter_um": 120.0,
        }
    }
    phase2 = {
        "rows": [
            {
                "mesh": "medium",
                "frequency_hz": 2.2,
                "equivalent_diameter_um": 134.0,
                "difference_from_scaling_percent": 11.7,
            }
        ]
    }
    phase3 = {
        "compromise": {
            "dispersed_flow_ul_h": 10.0,
            "continuous_flow_ul_h": 40.0,
            "generation_frequency_hz": 2.8,
            "equivalent_diameter_um": 124.0,
        }
    }
    compromise_cfd = {
        "result": {
            "frequency_hz": 1.86,
            "frequency_difference_percent": -33.6,
            "equivalent_diameter_um": 142.0,
            "difference_from_reduced_order_percent": 14.5,
        }
    }
    rows = build_cross_stage_rows(phase1, phase2, phase3, compromise_cfd)
    assert len(rows) == 2
    assert rows[0].vof_meets_two_hz
    assert not rows[1].vof_meets_two_hz
    assert rows[1].frequency_difference_percent == -33.6
