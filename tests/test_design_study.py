import json

from magnetic_microgel.design_study import generate_results, run_design_study


def test_design_study_is_deterministic() -> None:
    assert run_design_study(1234) == run_design_study(1234)


def test_design_grid_is_valid_and_bounded() -> None:
    rows = run_design_study()
    assert len(rows) == 36
    assert all(row.within_squeezing_model for row in rows)
    assert all(0.0 < row.flow_noise_cv_percent < 2.0 for row in rows)
    assert all(row.capture_time_s > 0.0 for row in rows)


def test_result_bundle_is_complete(tmp_path) -> None:
    summary = generate_results(tmp_path, seed=99)
    assert summary["designs_evaluated"] == 36
    assert summary["valid_squeezing_designs"] == 36
    for name in (
        "design_space.csv",
        "summary.json",
        "design_space.png",
        "flow_noise_robustness.png",
        "system_schematic.png",
    ):
        assert (tmp_path / name).stat().st_size > 0
    loaded = json.loads((tmp_path / "summary.json").read_text(encoding="utf-8"))
    assert loaded["seed"] == 99
