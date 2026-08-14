import json

import pytest

from magnetic_microgel.compromise_cfd import (
    analyze_compromise_case,
    generate_compromise_case,
)
from magnetic_microgel.droplet import microlitres_per_hour


def test_compromise_generator_uses_phase3_flows(tmp_path) -> None:
    metadata = generate_compromise_case(tmp_path)
    specification = metadata["specification"]
    assert specification["dispersed_flow_m3_s"] == pytest.approx(
        microlitres_per_hour(10.0)
    )
    assert specification["continuous_flow_m3_s"] == pytest.approx(
        microlitres_per_hour(40.0)
    )
    assert metadata["derived"]["total_cells"] == 2200


def test_compromise_analyzer_writes_traceable_artifacts(tmp_path) -> None:
    case_dir = tmp_path / "case"
    output_dir = tmp_path / "results"
    generate_compromise_case(case_dir)
    probe = case_dir / "postProcessing/outletProbe/0/alpha.dispersed"
    probe.parent.mkdir(parents=True)
    probe.write_text(
        "0.0 0\n0.4 0\n0.5 1\n0.6 0\n0.9 0\n1.0 1\n1.1 0\n",
        encoding="utf-8",
    )
    (case_dir / "log.foamRun").write_text(
        "nProcs : 4\n"
        "Min(alpha.dispersed) = -0.01  Max(alpha.dispersed) = 1\n"
        "time step continuity errors : cumulative = 2e-09\n"
        "ExecutionTime = 12.0 s\nEnd\n",
        encoding="utf-8",
    )
    summary = analyze_compromise_case(case_dir, output_dir)
    assert summary["mesh_level"] == "medium only"
    assert summary["result"]["frequency_hz"] == pytest.approx(2.0)
    assert summary["result"]["meets_phase3_two_hz_constraint"]
    assert {path.name for path in output_dir.iterdir()} == {
        "cfd_compromise_metrics.csv",
        "cfd_compromise_summary.json",
        "cfd_compromise_probe.png",
    }
    assert json.loads((output_dir / "cfd_compromise_summary.json").read_text()) == summary
