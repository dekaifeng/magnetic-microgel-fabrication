import csv
import json

from magnetic_microgel.phase3_study import (
    ParetoRow,
    build_pareto_rows,
    generate_phase3_results,
    pareto_mask,
)


def _row(objectives: tuple[float, float, float], *, feasible: bool = True) -> ParetoRow:
    return ParetoRow(
        channel_width_um=100.0,
        channel_depth_um=80.0,
        dispersed_flow_ul_h=10.0,
        continuous_flow_ul_h=80.0,
        magnetic_volume_fraction_percent=objectives[2],
        equivalent_diameter_um=120.0,
        diameter_error_percent=objectives[0],
        generation_frequency_hz=3.0,
        cycle_time_s=1.0 / 3.0,
        axial_velocity_mm_s=3.0,
        capture_time_s=1.0,
        capture_length_mm=objectives[1],
        meets_throughput_constraint=feasible,
        is_pareto=False,
        is_compromise=False,
    )


def test_pareto_mask_rejects_dominated_row() -> None:
    rows = [
        _row((1.0, 1.0, 1.0)),
        _row((2.0, 2.0, 2.0)),
        _row((0.5, 3.0, 1.0)),
        _row((0.1, 0.1, 0.1), feasible=False),
    ]
    assert pareto_mask(rows) == [True, False, True, False]


def test_design_study_marks_one_pareto_compromise() -> None:
    rows = build_pareto_rows()
    assert len(rows) == 144
    assert sum(row.is_pareto for row in rows) > 1
    assert sum(row.is_compromise for row in rows) == 1
    assert next(row for row in rows if row.is_compromise).is_pareto


def test_phase3_artifacts_are_complete(tmp_path) -> None:
    summary = generate_phase3_results(tmp_path, tolerance_samples=20)
    expected = {
        "pareto_designs.csv",
        "tolerance_samples.csv",
        "magnetic_field_profile.csv",
        "capture_trajectory.csv",
        "phase3_summary.json",
        "magnetic_field_trajectory.png",
        "pareto_front.png",
        "tolerance_capture.png",
    }
    assert expected == {path.name for path in tmp_path.iterdir()}
    assert summary["candidates"] == 144
    assert summary["tolerance_samples"] == 20
    with (tmp_path / "tolerance_samples.csv").open(encoding="utf-8") as handle:
        assert len(list(csv.DictReader(handle))) == 20
    persisted = json.loads((tmp_path / "phase3_summary.json").read_text())
    assert persisted == summary
