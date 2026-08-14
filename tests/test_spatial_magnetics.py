import pytest

from magnetic_microgel.spatial_magnetics import (
    AxialCylinderMagnet,
    MagneticMaterial,
    TrajectoryConfig,
    axial_flux_density_t,
    axial_gradient_magnitude_t_m,
    integrate_capture_trajectory,
    magnetic_drift_velocity_m_s,
)


@pytest.fixture
def magnet() -> AxialCylinderMagnet:
    return AxialCylinderMagnet(2.0e-3, 2.0e-3, 1.2, 2.0e-3)


@pytest.fixture
def material() -> MagneticMaterial:
    return MagneticMaterial(0.020, 0.050, 0.0015)


def test_axial_field_decays_and_gradient_matches_finite_difference(magnet) -> None:
    near = axial_flux_density_t(magnet, 0.1e-3)
    far = axial_flux_density_t(magnet, 1.0e-3)
    assert near > far > 0.0
    distance = 0.6e-3
    epsilon = 1.0e-8
    numerical = -(
        axial_flux_density_t(magnet, distance + epsilon)
        - axial_flux_density_t(magnet, distance - epsilon)
    ) / (2.0 * epsilon)
    assert axial_gradient_magnitude_t_m(magnet, distance) == pytest.approx(
        numerical, rel=1.0e-8
    )


def test_drift_is_faster_near_magnet_and_with_more_loading(magnet, material) -> None:
    radius = 60.0e-6
    far = magnetic_drift_velocity_m_s(radius, material, magnet, 1.0e-3)
    near = magnetic_drift_velocity_m_s(radius, material, magnet, 0.1e-3)
    doubled = magnetic_drift_velocity_m_s(
        radius, MagneticMaterial(0.020, 0.100, 0.0015), magnet, 1.0e-3
    )
    assert near > far > 0.0
    assert doubled == pytest.approx(2.0 * far)


def test_trajectory_captures_and_preserves_axial_kinematics(magnet, material) -> None:
    config = TrajectoryConfig(1.0e-3, 50.0e-6, 3.0e-3, time_step_s=2.0e-4)
    result = integrate_capture_trajectory(60.0e-6, material, magnet, config)
    assert result.captured
    assert result.capture_time_s is not None
    assert result.capture_length_m == pytest.approx(
        config.axial_velocity_m_s * result.capture_time_s
    )
    assert result.final_wall_distance_m == config.capture_wall_distance_m
    assert all(
        after.wall_distance_m <= before.wall_distance_m
        for before, after in zip(result.points, result.points[1:], strict=False)
    )


def test_trajectory_time_step_convergence(magnet, material) -> None:
    coarse = integrate_capture_trajectory(
        60.0e-6,
        material,
        magnet,
        TrajectoryConfig(1.0e-3, 50.0e-6, 3.0e-3, time_step_s=4.0e-4),
    )
    fine = integrate_capture_trajectory(
        60.0e-6,
        material,
        magnet,
        TrajectoryConfig(1.0e-3, 50.0e-6, 3.0e-3, time_step_s=1.0e-4),
    )
    assert coarse.capture_time_s == pytest.approx(fine.capture_time_s, rel=2.0e-4)


def test_trajectory_reports_timeout_without_fake_capture(magnet) -> None:
    result = integrate_capture_trajectory(
        60.0e-6,
        MagneticMaterial(0.020, 1.0e-6, 0.0015),
        magnet,
        TrajectoryConfig(1.0e-3, 50.0e-6, 3.0e-3, max_time_s=1.0e-3),
    )
    assert not result.captured
    assert result.capture_time_s is None
    assert result.capture_length_m is None


@pytest.mark.parametrize(
    "factory",
    [
        lambda: AxialCylinderMagnet(0.0, 1.0, 1.0, 1.0),
        lambda: MagneticMaterial(0.02, 0.0, 0.001),
        lambda: TrajectoryConfig(1.0, 1.0, 1.0),
    ],
)
def test_invalid_spatial_inputs_are_rejected(factory) -> None:
    with pytest.raises(ValueError):
        factory()
