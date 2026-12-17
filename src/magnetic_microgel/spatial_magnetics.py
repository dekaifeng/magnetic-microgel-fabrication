"""Spatial permanent-magnet field and transverse capture trajectories."""

from __future__ import annotations

import math
from dataclasses import dataclass

from .magnetophoresis import VACUUM_PERMEABILITY_H_M


@dataclass(frozen=True)
class AxialCylinderMagnet:
    """Uniformly axially magnetized finite cylinder and its wall stand-off."""

    radius_m: float
    length_m: float
    remanence_t: float
    face_gap_m: float


@dataclass(frozen=True)
class MagneticMaterial:
    particle_susceptibility: float
    magnetic_volume_fraction: float
    carrier_viscosity_pa_s: float

    @property
    def effective_susceptibility(self) -> float:
        return self.particle_susceptibility * self.magnetic_volume_fraction


@dataclass(frozen=True)
class TrajectoryConfig:
    initial_wall_distance_m: float
    capture_wall_distance_m: float
    axial_velocity_m_s: float
    time_step_s: float = 2.0e-4
    max_time_s: float = 10.0
    record_every: int = 10


@dataclass(frozen=True)
class TrajectoryPoint:
    time_s: float
    downstream_position_m: float
    wall_distance_m: float
    flux_density_t: float
    field_gradient_t_m: float
    magnetic_velocity_m_s: float


@dataclass(frozen=True)
class TrajectoryResult:
    captured: bool
    capture_time_s: float | None
    capture_length_m: float | None
    final_wall_distance_m: float
    peak_magnetic_velocity_m_s: float
    points: tuple[TrajectoryPoint, ...]


def _surface_axis_term(radius_m: float, axial_position_m: float) -> float:
    return axial_position_m / math.sqrt(radius_m**2 + axial_position_m**2)


def axial_flux_density_t(
    magnet: AxialCylinderMagnet, wall_distance_m: float
) -> float:
    """Return the on-axis external field at a distance from the channel wall."""
    z = magnet.face_gap_m + wall_distance_m
    return 0.5 * magnet.remanence_t * (
        _surface_axis_term(magnet.radius_m, z + magnet.length_m)
        - _surface_axis_term(magnet.radius_m, z)
    )


def axial_gradient_magnitude_t_m(
    magnet: AxialCylinderMagnet, wall_distance_m: float
) -> float:
    """Return ``-dB/dz`` for the monotonically decaying on-axis field."""
    z = magnet.face_gap_m + wall_distance_m
    radius_squared = magnet.radius_m**2

    def derivative_term(position_m: float) -> float:
        return radius_squared / (radius_squared + position_m**2) ** 1.5

    return 0.5 * magnet.remanence_t * (
        derivative_term(z) - derivative_term(z + magnet.length_m)
    )


def magnetic_drift_velocity_m_s(
    droplet_radius_m: float,
    material: MagneticMaterial,
    magnet: AxialCylinderMagnet,
    wall_distance_m: float,
) -> float:
    """Return terminal transverse speed from Kelvin force and Stokes drag."""
    field = axial_flux_density_t(magnet, wall_distance_m)
    gradient = axial_gradient_magnitude_t_m(magnet, wall_distance_m)
    return (
        2.0
        * droplet_radius_m**2
        * material.effective_susceptibility
        * field
        * gradient
        / (9.0 * VACUUM_PERMEABILITY_H_M * material.carrier_viscosity_pa_s)
    )


def _point(
    time_s: float,
    wall_distance_m: float,
    droplet_radius_m: float,
    material: MagneticMaterial,
    magnet: AxialCylinderMagnet,
    config: TrajectoryConfig,
) -> TrajectoryPoint:
    return TrajectoryPoint(
        time_s=time_s,
        downstream_position_m=config.axial_velocity_m_s * time_s,
        wall_distance_m=wall_distance_m,
        flux_density_t=axial_flux_density_t(magnet, wall_distance_m),
        field_gradient_t_m=axial_gradient_magnitude_t_m(magnet, wall_distance_m),
        magnetic_velocity_m_s=magnetic_drift_velocity_m_s(
            droplet_radius_m, material, magnet, wall_distance_m
        ),
    )


def integrate_capture_trajectory(
    droplet_radius_m: float,
    material: MagneticMaterial,
    magnet: AxialCylinderMagnet,
    config: TrajectoryConfig,
) -> TrajectoryResult:
    """Integrate transverse drift with fixed-step RK4 and linear capture interpolation."""
    time_s = 0.0
    distance_m = config.initial_wall_distance_m
    points = [_point(time_s, distance_m, droplet_radius_m, material, magnet, config)]
    peak_velocity = points[0].magnetic_velocity_m_s
    step = 0

    def derivative(value_m: float) -> float:
        bounded = max(config.capture_wall_distance_m, value_m)
        return -magnetic_drift_velocity_m_s(
            droplet_radius_m, material, magnet, bounded
        )

    while time_s < config.max_time_s and distance_m > config.capture_wall_distance_m:
        dt = min(config.time_step_s, config.max_time_s - time_s)
        k1 = derivative(distance_m)
        k2 = derivative(distance_m + 0.5 * dt * k1)
        k3 = derivative(distance_m + 0.5 * dt * k2)
        k4 = derivative(distance_m + dt * k3)
        next_distance = distance_m + dt * (k1 + 2.0 * k2 + 2.0 * k3 + k4) / 6.0
        next_time = time_s + dt
        step += 1

        if next_distance <= config.capture_wall_distance_m:
            traversed = distance_m - next_distance
            fraction = (
                (distance_m - config.capture_wall_distance_m) / traversed
                if traversed > 0.0
                else 1.0
            )
            capture_time = time_s + fraction * dt
            capture_point = _point(
                capture_time,
                config.capture_wall_distance_m,
                droplet_radius_m,
                material,
                magnet,
                config,
            )
            points.append(capture_point)
            peak_velocity = max(peak_velocity, capture_point.magnetic_velocity_m_s)
            return TrajectoryResult(
                captured=True,
                capture_time_s=capture_time,
                capture_length_m=capture_point.downstream_position_m,
                final_wall_distance_m=config.capture_wall_distance_m,
                peak_magnetic_velocity_m_s=peak_velocity,
                points=tuple(points),
            )

        time_s = next_time
        distance_m = next_distance
        current_velocity = -derivative(distance_m)
        peak_velocity = max(peak_velocity, current_velocity)
        if step % config.record_every == 0 or time_s >= config.max_time_s:
            points.append(
                _point(time_s, distance_m, droplet_radius_m, material, magnet, config)
            )

    if points[-1].time_s != time_s:
        points.append(_point(time_s, distance_m, droplet_radius_m, material, magnet, config))
    return TrajectoryResult(
        captured=False,
        capture_time_s=None,
        capture_length_m=None,
        final_wall_distance_m=distance_m,
        peak_magnetic_velocity_m_s=peak_velocity,
        points=tuple(points),
    )
