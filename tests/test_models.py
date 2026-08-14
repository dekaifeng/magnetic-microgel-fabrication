import math

import pytest

from magnetic_microgel import (
    Channel,
    DropletOperatingPoint,
    FluidPair,
    MagneticCapture,
    microlitres_per_hour,
    predict_capture,
    predict_droplet,
)


@pytest.fixture
def baseline_prediction():
    return predict_droplet(
        Channel(100.0e-6, 80.0e-6),
        FluidPair(0.005, 850.0, 0.020),
        DropletOperatingPoint(
            microlitres_per_hour(10.0), microlitres_per_hour(60.0)
        ),
    )


def test_flow_unit_conversion() -> None:
    assert microlitres_per_hour(3.6) == pytest.approx(1.0e-12)
    with pytest.raises(ValueError):
        microlitres_per_hour(0.0)


def test_baseline_is_low_capillary_laminar_squeezing(baseline_prediction) -> None:
    assert baseline_prediction.capillary_number < 0.01
    assert baseline_prediction.reynolds_number < 1.0
    assert baseline_prediction.flow_ratio == pytest.approx(1.0 / 6.0)
    assert baseline_prediction.within_squeezing_model


def test_volume_and_frequency_conserve_dispersed_flow(baseline_prediction) -> None:
    reconstructed_flow = (
        baseline_prediction.volume_m3 * baseline_prediction.generation_frequency_hz
    )
    assert reconstructed_flow == pytest.approx(microlitres_per_hour(10.0))


def test_more_dispersed_flow_makes_a_longer_plug() -> None:
    channel = Channel(100.0e-6, 80.0e-6)
    fluids = FluidPair(0.005, 850.0, 0.020)
    low = predict_droplet(
        channel,
        fluids,
        DropletOperatingPoint(
            microlitres_per_hour(5.0), microlitres_per_hour(60.0)
        ),
    )
    high = predict_droplet(
        channel,
        fluids,
        DropletOperatingPoint(
            microlitres_per_hour(20.0), microlitres_per_hour(60.0)
        ),
    )
    assert high.plug_length_m > low.plug_length_m
    assert high.equivalent_diameter_m > low.equivalent_diameter_m


def test_model_flags_out_of_scope_flow_ratio() -> None:
    result = predict_droplet(
        Channel(100.0e-6, 80.0e-6),
        FluidPair(0.005, 850.0, 0.020),
        DropletOperatingPoint(
            microlitres_per_hour(100.0), microlitres_per_hour(20.0)
        ),
    )
    assert not result.within_squeezing_model


def test_capture_matches_stokes_force_balance(baseline_prediction) -> None:
    capture = MagneticCapture(0.020, 0.050, 0.0015, 0.080, 5.0, 0.001)
    result = predict_capture(baseline_prediction.equivalent_diameter_m / 2.0, capture)
    radius = baseline_prediction.equivalent_diameter_m / 2.0
    drag = 6.0 * math.pi * capture.carrier_viscosity_pa_s * radius
    assert result.magnetic_force_n == pytest.approx(drag * result.terminal_velocity_m_s)
    assert result.capture_time_s == pytest.approx(
        capture.capture_distance_m / result.terminal_velocity_m_s
    )


def test_capture_is_faster_with_stronger_gradient(baseline_prediction) -> None:
    radius = baseline_prediction.equivalent_diameter_m / 2.0
    slow = predict_capture(radius, MagneticCapture(0.020, 0.050, 0.0015, 0.080, 2.0, 0.001))
    fast = predict_capture(radius, MagneticCapture(0.020, 0.050, 0.0015, 0.080, 8.0, 0.001))
    assert fast.terminal_velocity_m_s == pytest.approx(4.0 * slow.terminal_velocity_m_s)
    assert fast.capture_time_s == pytest.approx(slow.capture_time_s / 4.0)


def test_invalid_physical_inputs_are_rejected() -> None:
    with pytest.raises(ValueError):
        Channel(-1.0, 1.0)
    with pytest.raises(ValueError):
        MagneticCapture(0.02, 0.0, 0.001, 0.1, 1.0, 0.001)
    with pytest.raises(ValueError):
        predict_capture(0.0, MagneticCapture(0.02, 0.1, 0.001, 0.1, 1.0, 0.001))
