"""Low-capillary-number T-junction droplet scaling model."""

from __future__ import annotations

import math

from .models import Channel, DropletOperatingPoint, DropletPrediction, FluidPair


def microlitres_per_hour(value: float) -> float:
    """Convert microlitres per hour to cubic metres per second."""
    if value <= 0.0:
        raise ValueError("flow rate must be positive")
    return value * 1.0e-9 / 3600.0


def predict_droplet(
    channel: Channel,
    fluids: FluidPair,
    operating_point: DropletOperatingPoint,
    *,
    geometry_coefficient: float = 1.0,
    max_capillary_number: float = 0.01,
    max_reynolds_number: float = 1.0,
    max_flow_ratio: float = 1.0,
) -> DropletPrediction:
    """Predict a confined plug using the Garstecki squeezing-regime scaling.

    The normalized plug length is ``L/w = 1 + alpha * Qd/Qc``. The
    equivalent spherical diameter is a reporting convenience; the actual
    confined droplet is plug-shaped.
    """
    if geometry_coefficient <= 0.0:
        raise ValueError("geometry_coefficient must be positive")
    velocity = operating_point.continuous_flow_m3_s / channel.area_m2
    capillary_number = (
        fluids.continuous_viscosity_pa_s
        * velocity
        / fluids.interfacial_tension_n_m
    )
    reynolds_number = (
        fluids.continuous_density_kg_m3
        * velocity
        * channel.hydraulic_diameter_m
        / fluids.continuous_viscosity_pa_s
    )
    flow_ratio = (
        operating_point.dispersed_flow_m3_s / operating_point.continuous_flow_m3_s
    )
    plug_length = channel.width_m * (1.0 + geometry_coefficient * flow_ratio)
    volume = plug_length * channel.area_m2
    equivalent_diameter = (6.0 * volume / math.pi) ** (1.0 / 3.0)
    frequency = operating_point.dispersed_flow_m3_s / volume
    valid = (
        capillary_number <= max_capillary_number
        and reynolds_number <= max_reynolds_number
        and flow_ratio <= max_flow_ratio
    )
    return DropletPrediction(
        capillary_number=capillary_number,
        reynolds_number=reynolds_number,
        flow_ratio=flow_ratio,
        plug_length_m=plug_length,
        equivalent_diameter_m=equivalent_diameter,
        volume_m3=volume,
        generation_frequency_hz=frequency,
        within_squeezing_model=valid,
    )
