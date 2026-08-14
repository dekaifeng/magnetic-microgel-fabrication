"""Reduced-order design tools for magnetic microgel fabrication."""

from .droplet import microlitres_per_hour, predict_droplet
from .magnetophoresis import predict_capture
from .models import Channel, DropletOperatingPoint, FluidPair, MagneticCapture
from .spatial_magnetics import (
    AxialCylinderMagnet,
    MagneticMaterial,
    TrajectoryConfig,
    integrate_capture_trajectory,
)

__all__ = [
    "Channel",
    "AxialCylinderMagnet",
    "DropletOperatingPoint",
    "FluidPair",
    "MagneticCapture",
    "MagneticMaterial",
    "TrajectoryConfig",
    "integrate_capture_trajectory",
    "microlitres_per_hour",
    "predict_capture",
    "predict_droplet",
]
