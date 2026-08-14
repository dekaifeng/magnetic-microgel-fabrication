import json

import pytest

from magnetic_microgel.cfd_case import CfdCaseSpec, generate_case, generate_study


def test_default_spec_preserves_requested_flow_rates() -> None:
    spec = CfdCaseSpec()
    area = spec.channel_width_m * spec.channel_depth_m
    assert spec.continuous_velocity_m_s * area == pytest.approx(
        spec.continuous_flow_m3_s
    )
    assert spec.dispersed_velocity_m_s * area == pytest.approx(spec.dispersed_flow_m3_s)
    assert spec.total_cells == 2200


def test_case_generator_writes_openfoam14_boundary_contract(tmp_path) -> None:
    metadata = generate_case(tmp_path, CfdCaseSpec())
    mesh = (tmp_path / "system/blockMeshDict").read_text(encoding="utf-8")
    velocity = (tmp_path / "0/U").read_text(encoding="utf-8")
    phases = (tmp_path / "constant/phaseProperties").read_text(encoding="utf-8")
    alpha = (tmp_path / "0/alpha.dispersed").read_text(encoding="utf-8")
    control = (tmp_path / "system/controlDict").read_text(encoding="utf-8")
    decomposition = (tmp_path / "system/decomposeParDict").read_text(encoding="utf-8")
    assert mesh.count("hex (") == 4
    assert "frontAndBack" in mesh
    for patch in ("continuousInlet", "dispersedInlet", "outlet", "walls"):
        assert patch in mesh
        assert patch in velocity
    assert "phases (dispersed continuous)" in phases
    assert "type contactAngle" in alpha
    assert "theta0 180" in alpha
    assert "solver          incompressibleVoF" in control
    assert "alpha.dispersed" in control
    assert "numberOfSubdomains 4" in decomposition
    assert "method scotch" in decomposition
    assert metadata["derived"]["total_cells"] == 2200


def test_mesh_levels_are_monotonic_and_manifest_is_json(tmp_path) -> None:
    manifest = generate_study(tmp_path)
    counts = [
        manifest["mesh_levels"][level]["derived"]["total_cells"]
        for level in ("coarse", "medium", "fine")
    ]
    assert counts == sorted(counts)
    assert counts == [792, 2200, 4312]
    loaded = json.loads((tmp_path / "manifest.json").read_text(encoding="utf-8"))
    assert loaded == manifest


def test_invalid_mesh_resolution_is_rejected() -> None:
    with pytest.raises(ValueError, match="at least 8"):
        CfdCaseSpec(cells_across_channel=4)
    with pytest.raises(ValueError, match="integer multiples"):
        CfdCaseSpec(cells_across_channel=20, branch_length_m=217.0e-6)
