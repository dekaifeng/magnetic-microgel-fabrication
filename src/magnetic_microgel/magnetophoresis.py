"""Constant-field-gradient magnetophoretic capture estimate."""

from __future__ import annotations

import math

from .models import CapturePrediction, MagneticCapture

VACUUM_PERMEABILITY_H_M = 4.0e-7 * math.pi


def predict_capture(droplet_radius_m: float, capture: MagneticCapture) -> CapturePrediction:
    """Balance weak-magnetic Kelvin force with Stokes drag.

    The droplet is treated as a sphere with a dilute, uniformly distributed
    magnetic phase. Field magnitude and gradient are assumed constant over the
    requested capture distance.
    """
    if droplet_radius_m <= 0.0:
        raise ValueError("droplet_radius_m must be positive")
    effective_susceptibility = (
        capture.particle_susceptibility * capture.magnetic_volume_fraction
    )
    volume = 4.0 * math.pi * droplet_radius_m**3 / 3.0
    magnetic_force = (
        volume
        * effective_susceptibility
        * capture.flux_density_t
        * capture.field_gradient_t_m
        / VACUUM_PERMEABILITY_H_M
    )
    drag_coefficient = (
        6.0 * math.pi * capture.carrier_viscosity_pa_s * droplet_radius_m
    )
    terminal_velocity = magnetic_force / drag_coefficient
    return CapturePrediction(
        effective_susceptibility=effective_susceptibility,
        magnetic_force_n=magnetic_force,
        terminal_velocity_m_s=terminal_velocity,
        capture_time_s=capture.capture_distance_m / terminal_velocity,
    )
