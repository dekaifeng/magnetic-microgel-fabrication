# Magnetic Microgel Fabrication

Reduced-order modeling, two-phase OpenFOAM VOF benchmarking, and spatial magnetic capture analysis for a droplet microfluidic T-junction with downstream magnetophoretic recovery.

The package links channel geometry and phase flow rates to confined droplet size and generation frequency, propagates pump-flow and geometric tolerances, evaluates three-objective Pareto tradeoffs with a finite-cylinder magnetic field, and cross-checks reduced-order predictions against OpenFOAM 14 `incompressibleVoF` runs and a surface-charge boundary-integral field calculation.

![System schematic](results/system_schematic.png)

## Reduced-Order Design Space

The screening model couples a low-capillary-number Garstecki T-junction squeezing correlation (`L/w = 1 + alpha * Qd/Qc`) with a Kelvin-force / Stokes-drag capture estimate. The baseline grid evaluates 36 combinations of channel width (80–120 µm, depth 80 µm), continuous flow (40–80 µL/h), and dispersed flow (5–20 µL/h), with 250-sample Monte Carlo propagation of 2% Gaussian pump-flow noise.

![Design space](results/design_space.png)

All 36 operating points satisfy the screening limits (`Ca <= 0.01`, `Re <= 1`, `Qd/Qc <= 1`). Across the grid, equivalent spherical diameter spans 101.28–148.88 µm and constant-gradient capture time spans 3.83–8.27 s. The lowest composite-score point (balancing target error from 120 µm, flow-noise CV, and capture time) is:

| Quantity | Value |
|---|---:|
| Channel width × depth | 100 × 80 µm |
| Dispersed / continuous flow | 10 / 80 µL/h |
| Capillary number | 6.94 × 10⁻⁴ |
| Reynolds number | 0.0420 |
| Equivalent diameter | 119.79 µm |
| Generation frequency | 3.09 Hz |
| Diameter CV (2% pump-flow noise) | 0.103% |
| Constant-gradient capture velocity | 169.17 µm/s |
| Constant-gradient 1 mm capture time | 5.91 s |

![Flow-noise robustness](results/flow_noise_robustness.png)

## Two-Phase OpenFOAM VOF Benchmark

The 100 × 80 µm, 10/80 µL/h operating point was modeled as a parameterized quasi-2D T-junction in OpenFOAM 14 (`incompressibleVoF`). Three structured orthogonal meshes were run to 2.0 s, and generation frequency was extracted from linearly interpolated upward 0.5 crossings of `alpha.dispersed` at a downstream probe.

![CFD probe signals](results/cfd_probe_signals.png)

| Mesh | Cells | Cell size (µm) | Frequency (Hz) | Equivalent diameter (µm) | Difference from fine |
|---|---:|---:|---:|---:|---:|
| Coarse | 792 | 8.33 | 2.316 | 131.82 | -5.16% |
| Medium | 2,200 | 5.00 | 2.215 | 133.79 | -3.75% |
| Fine | 4,312 | 3.57 | 1.976 | 139.00 | 0.00% |

The medium-to-fine diameter shift is 3.75%, and the fine-mesh VOF diameter is 16.04% above the 119.79 µm reduced-order estimate (with two complete inter-event periods captured on the fine mesh).

![CFD mesh study](results/cfd_mesh_convergence.png)

![Medium-mesh VOF interface](results/cfd_interface_medium.png)

The interface plot above is rendered from the medium-mesh OpenFOAM point field at 1.90 s. Case setup, probe extraction, solver-log diagnostics, and reproduction steps are detailed in [docs/cfd.md](docs/cfd.md).

## Spatial Magnetic Capture & Pareto Tradeoff

To move beyond a constant field gradient, the recovery stage models the on-axis field of a uniformly magnetized finite cylinder (`R = 2 mm`, `L = 2 mm`, `Br = 1.2 T`, 2 mm wall stand-off) and integrates the transverse droplet trajectory with fixed-step RK4. Axial carrier velocity converts capture time into required downstream channel length.

![Spatial field and trajectory](results/magnetic_field_trajectory.png)

Evaluating the 36 microfluidic points across magnetic volume fractions of 2%, 4%, 6%, and 8% yields 144 candidates. Applying a 2 Hz minimum generation-frequency constraint leaves 116 feasible designs, of which 20 are Pareto-optimal across target-diameter error, required capture length, and magnetic loading. The equal-normalized compromise point is:

| Quantity | Value |
|---|---:|
| Channel width × depth | 100 × 80 µm |
| Dispersed / continuous flow | 10 / 40 µL/h |
| Magnetic volume fraction | 4% |
| Equivalent diameter | 124.07 µm |
| Generation frequency | 2.778 Hz |
| Capture time | 0.691 s |
| Required downstream length | 1.199 mm |

![Pareto study](results/pareto_front.png)

A 500-sample Monte Carlo tolerance study around this compromise (1% channel dimensions, 2% flow rates, 3% remanence, 5% magnet stand-off, 10% magnetic volume fraction) gives a median capture length of 1.199 mm (5th–95th percentile: 0.882–1.659 mm). Capture-length CV is 19.54% compared with 0.771% for diameter, indicating that the magnetic subsystem dominates overall tolerance sensitivity. See [docs/spatial_magnetics.md](docs/spatial_magnetics.md) for the field equations and full tolerance breakdown.

![Tolerance propagation](results/tolerance_capture.png)

## Cross-Stage Verification

Two independent checks test key assumptions in the reduced-order workflow:

1. **Magnetic field verification:** Recomputing the cylinder field by direct Gauss-Legendre / periodic surface-charge integration over both end disks agrees with the closed-form axial expression to `1.01e-13` relative error. A 2,501-point 2D field map (`results/field_map.csv`) also quantifies the off-axis decay omitted by the 1D trajectory (88.67% of center field at 1.2 mm radial offset near the capture wall).
2. **Compromise-point VOF check:** Running the 10/40 µL/h Pareto compromise on the same medium-mesh OpenFOAM VOF setup drops its frequency below the 2 Hz constraint:

![Independent magnetic-field validation](results/field_validation.png)

| Operating point | Method | Frequency | Diameter | 2 Hz screen |
|---|---|---:|---:|---:|
| 10/80 µL/h | Medium VOF | 2.215 Hz | 133.79 µm | Pass |
| 10/40 µL/h | Reduced order | 2.778 Hz | 124.07 µm | Pass |
| 10/40 µL/h | Medium VOF | 1.857 Hz | 141.89 µm | **Fail** |

![Cross-stage validation](results/cross_stage_validation.png)

As a result, the 10/80 µL/h operating point is retained as the CFD-screened fallback. Full diagnostics are in [docs/phase4_validation.md](docs/phase4_validation.md).

## Global Sensitivity & Inverse Design

To move from grid screening to direct specification-driven synthesis, `magnetic_microgel.inverse_design` combines quasi-Monte Carlo Saltelli/Sobol variance decomposition (1,024 base samples, 8,192 evaluations across channel width, depth, flow rates, magnetic loading, and magnet remanence) with a multi-start SLSQP constrained inverse-design solver verified against full RK4 spatial trajectories.

![Global sensitivity and inverse design](results/inverse_design_sensitivity.png)

Sobol first-order ($S_1$) and total-order ($S_T$) indices quantify which inputs govern each output across the continuous operating domain (`w` 80–120 µm, `h` 60–100 µm, `Qd` 5–20 µL/h, `Qc` 40–80 µL/h, `φ` 2–8%, `Br` 1.0–1.4 T):

| Parameter | Diameter ($S_1$ / $S_T$) | Frequency ($S_1$ / $S_T$) | Capture length ($S_1$ / $S_T$) |
|---|---:|---:|---:|
| Channel width $w$ | 0.668 / 0.670 | 0.319 / 0.356 | 0.171 / 0.230 |
| Channel depth $h$ | 0.265 / 0.266 | 0.127 / 0.146 | 0.134 / 0.188 |
| Dispersed flow $Q_d$ | 0.048 / 0.049 | 0.495 / 0.531 | 0.002 / 0.001 |
| Continuous flow $Q_c$ | 0.016 / 0.017 | 0.007 / 0.011 | 0.079 / 0.098 |
| Magnetic loading $\phi$ | 0.000 / 0.000 | 0.000 / 0.000 | 0.407 / 0.483 |
| Magnet remanence $B_r$ | 0.000 / 0.000 | 0.000 / 0.000 | 0.077 / 0.123 |

Droplet diameter is almost purely additive and controlled by channel geometry ($w$ and $h$ account for >93% of variance), frequency is led by $Q_d$ and $w$, and downstream capture length is dominated by magnetic loading $\phi$ with notable nonlinear interactions ($\sum S_1 = 0.871$, $\sum S_T = 1.122$).

Given target diameter $d^*$, minimum frequency $f_{\min}$, and maximum capture length $L_{\max}$, `solve_inverse_design` minimizes required magnetic loading $\phi$ subject to squeezing-regime limits (`Ca <= 0.01`, `Re <= 1`, `Qd/Qc <= 1`). All six benchmark targets converge to `< 10⁻⁹%` diameter error when verified with RK4 trajectory integration:

| Target ($d^*$, $f_{\min}$, $L_{\max}$) | Width × depth (µm) | $Q_d$ / $Q_c$ (µL/h) | $\phi$ (%) | Achieved $d$ (µm) | $f$ (Hz) | $L_{\text{cap}}$ (mm) |
|---|---:|---:|---:|---:|---:|---:|
| 100 µm, ≥2.0 Hz, ≤1.8 mm | 80.0 × 72.7 | 5.0 / 40.0 | 5.08 | 100.00 | 2.65 | 1.800 |
| 110 µm, ≥2.5 Hz, ≤1.4 mm | 80.0 × 94.1 | 6.3 / 40.0 | 4.28 | 110.00 | 2.50 | 1.400 |
| 120 µm, ≥2.0 Hz, ≤1.0 mm | 88.2 × 100.0 | 6.5 / 40.0 | 4.33 | 120.00 | 2.00 | 1.000 |
| 120 µm, ≥3.5 Hz, ≤1.5 mm | 83.9 × 100.0 | 11.4 / 40.0 | 3.35 | 120.00 | 3.50 | 1.500 |
| 130 µm, ≥2.0 Hz, ≤1.0 mm | 97.6 × 100.0 | 8.3 / 40.0 | 3.46 | 130.00 | 2.00 | 1.000 |
| 140 µm, ≥2.0 Hz, ≤1.2 mm | 106.8 × 100.0 | 10.3 / 40.0 | 2.37 | 140.00 | 2.00 | 1.200 |

## Quick Start

```bash
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -e '.[dev]'

microgel-design-study --output results
microgel-phase3-study --output results
microgel-field-validate --output results
microgel-phase4-report --results results
python -m magnetic_microgel.inverse_design --output results

ruff check .
pytest -q
```

To regenerate and run the OpenFOAM 14 VOF benchmarks (tested on Ubuntu 22.04):

```bash
FOAM_BASHRC=/opt/openfoam14/etc/bashrc CFD_NPROCS=4 bash scripts/verify_cfd.sh
FOAM_BASHRC=/opt/openfoam14/etc/bashrc CFD_NPROCS=4 bash scripts/verify_compromise_cfd.sh
```

## Physical References

- P. Garstecki et al., "Formation of droplets and bubbles in a microfluidic T-junction—scaling and mechanism of break-up," *Lab on a Chip* (2006), [doi:10.1039/B510841A](https://doi.org/10.1039/B510841A).
- S. S. Shevkoplyas et al., "The force acting on a superparamagnetic bead due to an applied magnetic field," *Lab on a Chip* (2007), [doi:10.1039/B705045C](https://doi.org/10.1039/B705045C).

Model equations and parameter ranges are documented in [docs/model.md](docs/model.md).

## Scope & Limitations

All parameters, fluid properties, and channel geometries are generic engineering inputs without experimental calibration or wet-lab data. The reduced-order sizing model treats confined plugs via an equivalent spherical diameter, and flow-noise CV reflects pump perturbations only (excluding wetting, surfactant, or pinch-off effects). The OpenFOAM benchmark is quasi-2D with a static 180° contact angle and no magnetic body force, and the trajectory solver uses an on-axis linear-susceptibility model without magnetic saturation, particle interactions, or wall-corrected drag.
