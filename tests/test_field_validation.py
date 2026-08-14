import pytest

from magnetic_microgel.field_validation import (
    boundary_integral_field_t,
    generate_field_validation,
    make_disk_quadrature,
)
from magnetic_microgel.spatial_magnetics import (
    AxialCylinderMagnet,
    axial_flux_density_t,
)


@pytest.fixture
def magnet() -> AxialCylinderMagnet:
    return AxialCylinderMagnet(2.0e-3, 2.0e-3, 1.2, 2.0e-3)


def test_boundary_integral_matches_axis_formula(magnet) -> None:
    rule = make_disk_quadrature(magnet.radius_m, 40, 80)
    for wall_distance in (50.0e-6, 0.5e-3, 1.0e-3):
        numerical = boundary_integral_field_t(magnet, 0.0, wall_distance, rule)
        assert numerical.axial_t == pytest.approx(
            axial_flux_density_t(magnet, wall_distance), rel=2.0e-12
        )
        assert numerical.radial_t == pytest.approx(0.0, abs=2.0e-17)


def test_off_axis_field_has_expected_symmetry(magnet) -> None:
    rule = make_disk_quadrature(magnet.radius_m, 24, 48)
    positive = boundary_integral_field_t(magnet, 0.7e-3, 0.4e-3, rule)
    negative = boundary_integral_field_t(magnet, -0.7e-3, 0.4e-3, rule)
    assert positive.radial_t == pytest.approx(-negative.radial_t, rel=1.0e-12)
    assert positive.axial_t == pytest.approx(negative.axial_t, rel=1.0e-12)
    assert positive.magnitude_t == pytest.approx(negative.magnitude_t, rel=1.0e-12)


def test_validation_artifacts_and_summary(tmp_path) -> None:
    summary = generate_field_validation(
        tmp_path,
        radial_points=7,
        wall_points=5,
        radial_order=12,
        azimuthal_order=24,
    )
    assert summary["map_points"] == 35
    assert summary["axis_validation_max_relative_error"] < 1.0e-11
    assert {path.name for path in tmp_path.iterdir()} == {
        "field_axis_validation.csv",
        "field_map.csv",
        "field_validation.png",
        "field_validation_summary.json",
    }


@pytest.mark.parametrize("orders", [(1, 8), (8, 3)])
def test_invalid_quadrature_order_is_rejected(orders) -> None:
    with pytest.raises(ValueError):
        make_disk_quadrature(1.0, *orders)
