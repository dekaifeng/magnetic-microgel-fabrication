import json

import pytest

from magnetic_microgel.inverse_design import (
    DEFAULT_CARRIER_VISCOSITY_PA_S,
    DEFAULT_MAGNET,
    DEFAULT_PARTICLE_SUSCEPTIBILITY,
    DesignTarget,
    capture_geometry_integral,
    generate_inverse_design_results,
    run_sobol_analysis,
    solve_inverse_design,
)
from magnetic_microgel.magnetophoresis import VACUUM_PERMEABILITY_H_M
from magnetic_microgel.spatial_magnetics import (
    AxialCylinderMagnet,
    MagneticMaterial,
    TrajectoryConfig,
    integrate_capture_trajectory,
)


def test_capture_geometry_integral_matches_rk4_trajectory() -> None:
    geom_int = capture_geometry_integral(DEFAULT_MAGNET)
    for radius_m, phi, remanence_t in (
        (50.0e-6, 0.06, 1.2),
        (62.0e-6, 0.04, 1.0),
        (70.0e-6, 0.03, 1.4),
    ):
        magnet = AxialCylinderMagnet(
            radius_m=DEFAULT_MAGNET.radius_m,
            length_m=DEFAULT_MAGNET.length_m,
            remanence_t=remanence_t,
            face_gap_m=DEFAULT_MAGNET.face_gap_m,
        )
        material = MagneticMaterial(
            DEFAULT_PARTICLE_SUSCEPTIBILITY, phi, DEFAULT_CARRIER_VISCOSITY_PA_S
        )
        rk4 = integrate_capture_trajectory(
            radius_m,
            material,
            magnet,
            TrajectoryConfig(
                initial_wall_distance_m=1.0e-3,
                capture_wall_distance_m=50.0e-6,
                axial_velocity_m_s=2.0e-3,
                time_step_s=2.0e-4,
                max_time_s=10.0,
                record_every=100_000,
            ),
        )
        assert rk4.captured and rk4.capture_time_s is not None
        prefactor = (
            2.0
            * radius_m**2
            * material.effective_susceptibility
            * remanence_t**2
            / (9.0 * VACUUM_PERMEABILITY_H_M * DEFAULT_CARRIER_VISCOSITY_PA_S)
        )
        quad_time = geom_int / prefactor
        rel_err = abs(rk4.capture_time_s - quad_time) / quad_time
        assert rel_err < 1.0e-6


def test_sobol_indices_consistency_and_physical_ranking() -> None:
    results = run_sobol_analysis(base_samples=256, seed=20260814, bootstrap_resamples=50)

    for result in results.values():
        s1_sum = sum(idx.first_order for idx in result.indices)
        st_sum = sum(idx.total_order for idx in result.indices)
        assert 0.5 <= s1_sum <= 1.08
        assert st_sum >= 0.95
        for idx in result.indices:
            assert idx.total_order >= idx.first_order - 0.05
            assert idx.total_order >= 0.0

    # Diameter is governed by channel geometry (width #1) and independent of magnetics.
    diam_by_name = {
        idx.parameter: idx for idx in results["equivalent_diameter_um"].indices
    }
    top_diam = max(
        results["equivalent_diameter_um"].indices, key=lambda idx: idx.total_order
    )
    assert top_diam.parameter == "width_m"
    assert diam_by_name["magnetic_volume_fraction"].total_order == 0.0
    assert diam_by_name["magnet_remanence_t"].total_order == 0.0

    # Frequency is governed by dispersed flow and channel geometry, independent of magnetics.
    freq_by_name = {
        idx.parameter: idx for idx in results["generation_frequency_hz"].indices
    }
    top_freq = max(
        results["generation_frequency_hz"].indices, key=lambda idx: idx.total_order
    )
    assert top_freq.parameter == "dispersed_flow"
    assert freq_by_name["magnetic_volume_fraction"].total_order == 0.0
    assert freq_by_name["magnet_remanence_t"].total_order == 0.0

    # Capture length is dominated by magnetic volume fraction with clear interaction effects.
    cap_res = results["capture_length_mm"]
    top_cap = max(cap_res.indices, key=lambda idx: idx.total_order)
    assert top_cap.parameter == "magnetic_volume_fraction"
    assert sum(idx.total_order for idx in cap_res.indices) > sum(
        idx.first_order for idx in cap_res.indices
    )


def test_sobol_rejects_invalid_sample_count() -> None:
    with pytest.raises(ValueError, match="power of two"):
        run_sobol_analysis(base_samples=100)


@pytest.mark.parametrize(
    "target",
    [
        DesignTarget(target_diameter_um=100.0, min_frequency_hz=2.0, max_capture_length_mm=1.8),
        DesignTarget(target_diameter_um=120.0, min_frequency_hz=2.0, max_capture_length_mm=1.0),
        DesignTarget(target_diameter_um=140.0, min_frequency_hz=2.0, max_capture_length_mm=1.2),
    ],
)
def test_inverse_design_hits_target_within_tolerance(target: DesignTarget) -> None:
    sol = solve_inverse_design(target, n_starts=8)
    assert sol.within_squeezing_model
    assert sol.meets_constraints
    assert sol.diameter_error_percent < 1.0
    assert sol.generation_frequency_hz >= target.min_frequency_hz - 1.0e-3
    assert sol.capture_length_mm <= target.max_capture_length_mm + 1.0e-3
    assert sol.capillary_number <= 0.01
    assert sol.reynolds_number <= 1.0
    assert sol.flow_ratio <= 1.0


def test_generate_inverse_design_artifacts(tmp_path) -> None:
    targets = (
        DesignTarget(target_diameter_um=110.0, min_frequency_hz=2.0, max_capture_length_mm=1.5),
        DesignTarget(target_diameter_um=130.0, min_frequency_hz=2.0, max_capture_length_mm=1.2),
    )
    summary = generate_inverse_design_results(
        tmp_path, base_samples=64, targets=targets
    )
    assert (tmp_path / "inverse_design_sensitivity.png").exists()
    assert (tmp_path / "inverse_design_summary.json").exists()
    persisted = json.loads((tmp_path / "inverse_design_summary.json").read_text())
    assert persisted == summary
    assert len(persisted["inverse_design_solutions"]) == 2
