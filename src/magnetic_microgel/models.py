"""Typed model inputs and outputs for the reduced-order design study."""

from __future__ import annotations

from dataclasses import dataclass


def _positive(name: str, value: float) -> None:
    if value <= 0.0:
        raise ValueError(f"{name} must be positive")


@dataclass(frozen=True)
class Channel:
    width_m: float
    depth_m: float

    def __post_init__(self) -> None:
        _positive("width_m", self.width_m)
        _positive("depth_m", self.depth_m)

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

    def __post_init__(self) -> None:
        _positive("continuous_viscosity_pa_s", self.continuous_viscosity_pa_s)
        _positive("continuous_density_kg_m3", self.continuous_density_kg_m3)
        _positive("interfacial_tension_n_m", self.interfacial_tension_n_m)


@dataclass(frozen=True)
class DropletOperatingPoint:
    dispersed_flow_m3_s: float
    continuous_flow_m3_s: float

    def __post_init__(self) -> None:
        _positive("dispersed_flow_m3_s", self.dispersed_flow_m3_s)
        _positive("continuous_flow_m3_s", self.continuous_flow_m3_s)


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

    def __post_init__(self) -> None:
        _positive("particle_susceptibility", self.particle_susceptibility)
        if not 0.0 < self.magnetic_volume_fraction <= 1.0:
            raise ValueError("magnetic_volume_fraction must be in (0, 1]")
        _positive("carrier_viscosity_pa_s", self.carrier_viscosity_pa_s)
        _positive("flux_density_t", self.flux_density_t)
        _positive("field_gradient_t_m", self.field_gradient_t_m)
        _positive("capture_distance_m", self.capture_distance_m)


@dataclass(frozen=True)
class CapturePrediction:
    effective_susceptibility: float
    magnetic_force_n: float
    terminal_velocity_m_s: float
    capture_time_s: float
