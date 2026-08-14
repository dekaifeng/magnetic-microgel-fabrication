import math

import pytest

from magnetic_microgel.cfd_analysis import (
    analyze_probe,
    read_case_probe,
    read_probe,
    read_solver_log,
)


def test_read_probe_ignores_comments(tmp_path) -> None:
    path = tmp_path / "alpha.dispersed"
    path.write_text("# Probe 0 (0 0 0)\n# Time\t0\n0.0 0\n0.1 1\n", encoding="utf-8")
    assert read_probe(path) == ([0.0, 0.1], [0.0, 1.0])


def test_probe_frequency_and_volume_are_recovered() -> None:
    times = [index * 0.01 for index in range(101)]
    values = [1.0 if (index // 20) % 2 else 0.0 for index in range(101)]
    flow = 2.0e-12
    result = analyze_probe(times, values, flow)
    assert result.mean_period_s == pytest.approx(0.4)
    assert result.frequency_hz == pytest.approx(2.5)
    assert result.period_cv_percent == pytest.approx(0.0)
    expected = (6.0 * (flow / 2.5) / math.pi) ** (1.0 / 3.0) * 1.0e6
    assert result.equivalent_diameter_um == pytest.approx(expected)


def test_probe_requires_two_leading_edges() -> None:
    with pytest.raises(ValueError, match="at least two"):
        analyze_probe([0.0, 0.1, 0.2], [0.0, 0.0, 1.0], 1.0e-12)


def test_probe_rejects_non_monotonic_time(tmp_path) -> None:
    path = tmp_path / "alpha.dispersed"
    path.write_text("0.0 0\n0.0 1\n", encoding="utf-8")
    with pytest.raises(ValueError, match="strictly increasing"):
        read_probe(path)


def test_case_probe_combines_restarted_segments(tmp_path) -> None:
    first = tmp_path / "postProcessing/outletProbe/0/alpha.dispersed"
    second = tmp_path / "postProcessing/outletProbe/1/alpha.dispersed"
    first.parent.mkdir(parents=True)
    second.parent.mkdir(parents=True)
    first.write_text("0.0 0\n0.5 1\n1.0 0\n", encoding="utf-8")
    second.write_text("1.0 0\n1.5 1\n2.0 0\n", encoding="utf-8")
    assert read_case_probe(tmp_path) == (
        [0.0, 0.5, 1.0, 1.5, 2.0],
        [0.0, 1.0, 0.0, 1.0, 0.0],
    )


def test_solver_log_diagnostics(tmp_path) -> None:
    path = tmp_path / "log.foamRun"
    path.write_text(
        "nProcs : 4\n"
        "Phase-1 volume fraction = 0.1  Min(alpha.dispersed) = -0.002  "
        "Max(alpha.dispersed) = 1.001\n"
        "time step continuity errors : cumulative = -3e-08\n"
        "ExecutionTime = 12.5 s  ClockTime = 13 s\nEnd\n",
        encoding="utf-8",
    )
    assert read_solver_log(path) == {
        "processes": 4,
        "alpha_min": -0.002,
        "alpha_max": 1.001,
        "max_abs_cumulative_continuity": 3.0e-08,
        "execution_time_s": 12.5,
    }
