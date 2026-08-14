import pytest

from magnetic_microgel.cfd_snapshot import read_point_scalar


def test_ascii_vtk_point_scalar_parser(tmp_path) -> None:
    vtk = tmp_path / "field.vtk"
    vtk.write_text(
        "# vtk DataFile Version 2.0\n"
        "case\nASCII\nDATASET UNSTRUCTURED_GRID\n"
        "POINTS 2 float\n0 0 0 1e-4 2e-4 0\n"
        "POINT_DATA 2\nFIELD attributes 1\n"
        "alpha.dispersed 1 2 float\n0.25 0.75\n",
        encoding="utf-8",
    )
    assert read_point_scalar(vtk) == ([0.0, 1.0e-4], [0.0, 2.0e-4], [0.25, 0.75])


def test_ascii_vtk_parser_rejects_missing_field(tmp_path) -> None:
    vtk = tmp_path / "field.vtk"
    vtk.write_text(
        "POINTS 1 float\n0 0 0\nPOINT_DATA 1\nFIELD attributes 0\n",
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="not found"):
        read_point_scalar(vtk)
