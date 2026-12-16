"""Model inputs and outputs for the reduced-order droplet and capture models."""

from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class Channel:
    width_m: float
    depth_m: float

    @property
    def area_m2(self) -> float:
        return self.width_m * self.depth_m

    @property
    def hydraulic_diameter_m(self) -> float:
        return 2.0 * self.width_m * self.depth_m / (self.width_m + self.depth_m)


@dataclass(frozen=True)
class FluidPair:
    continuous_viscosity_pa_s: float
    continuous_density_kg_m3: float
    interfacial_tension_n_m: float


@dataclass(frozen=True)
class DropletOperatingPoint:
    dispersed_flow_m3_s: float
    continuous_flow_m3_s: float


@dataclass(frozen=True)
class DropletPrediction:
    capillary_number: float
    reynolds_number: float
    flow_ratio: float
    plug_length_m: float
    equivalent_diameter_m: float
    volume_m3: float
    generation_frequency_hz: float
    within_squeezing_model: bool


@dataclass(frozen=True)
class MagneticCapture:
    particle_susceptibility: float
    magnetic_volume_fraction: float
    carrier_viscosity_pa_s: float
    flux_density_t: float
    field_gradient_t_m: float
    capture_distance_m: float


@dataclass(frozen=True)
class CapturePrediction:
    effective_susceptibility: float
    magnetic_force_n: float
    terminal_velocity_m_s: float
    capture_time_s: float
