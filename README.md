# Magnetic Microgel Fabrication Design Study

Reduced-order microfluidic design, VOF checks, and spatial magnetic capture.
[Reproduce](#reproduce) · [cross-stage evidence](docs/phase4_validation.md).

**Current decision:** neither reported candidate establishes robust 2 Hz
feasibility. The 10/40 compromise fails medium-grid VOF; the 10/80 candidate
passes the medium grid but fails the fine grid.

## Project timeline and provenance

| Milestone | Date | Scope |
|---|---|---|
| Research experience | Aug 2024 | I contributed device design and CAD work related to magnetic microgel fabrication and cellular targeted delivery. |
| Public implementation and extension | Aug 2026 | I independently built this reduced-order modeling and OpenFOAM study with generic geometry and synthetic or idealized parameters. |

The repository builds on my 2024 research contribution while keeping the public implementation independent: it contains no confidential lab code, data, geometry, formulation, documents, or other proprietary IP.

Building on that research experience, this repository is a reduced-order
engineering implementation of a droplet
microfluidic generator with downstream magnetic recovery. The project connects
channel geometry and phase flow rates to confined droplet size and generation
frequency, propagates pump-flow uncertainty, and estimates idealized magnetic
capture using a Kelvin-force/Stokes-drag balance.

> **My contribution and validation boundary:** I implemented the unit-explicit
> models, 36-point design study, uncertainty propagation, magnetic capture
> analysis, OpenFOAM VOF benchmark, mesh study, tests, and documentation in the
> public version. It uses synthetic and idealized parameters; specific patented
> geometry or formulations, wet-lab and cell data, manufacturing validation, and
> clinical claims are outside the repository scope.

![System schematic](results/system_schematic.png)

## Phase 1 scope

- Typed, unit-explicit channel, fluid, operating-point, and magnetic inputs.
- Low-capillary-number T-junction squeezing model.
- Capillary and Reynolds number validity checks.
- Equivalent droplet diameter, plug volume, and volume-conserving frequency.
- Dilute magnetic-loading model with terminal capture velocity and time.
- Deterministic 36-point design study and 2% pump-noise propagation.
- CSV/JSON evidence plus three publication-ready figures.
- Unit, physics-invariant, determinism, and artifact tests.

![Design space](results/design_space.png)

## Phase 1 result

All 36 grid points satisfy the deliberately conservative screening limits
(`Ca <= 0.01`, `Re <= 1`, and `Qd/Qc <= 1`). Across that grid, equivalent
diameter spans 101.28–148.88 µm and idealized capture time spans 3.83–8.27 s.
The lowest composite-score point is:

| Quantity | Result |
|---|---:|
| Channel width × depth | 100 × 80 µm |
| Dispersed / continuous flow | 10 / 80 µL/h |
| Capillary number | 6.94 × 10⁻⁴ |
| Reynolds number | 0.0420 |
| Equivalent diameter | 119.79 µm |
| Generation frequency | 3.09 Hz |
| Diameter CV under assumed 2% flow noise | 0.103% |
| Idealized capture velocity | 169.17 µm/s |
| Idealized 1 mm capture time | 5.91 s |

![Flow-noise robustness](results/flow_noise_robustness.png)

These are deterministic model outputs, not measurements. In particular, the
small reported CV includes pump-flow perturbations only and must not be read as
experimental monodispersity.

## Phase 2: two-phase CFD benchmark

The selected 100 x 80 µm design was rebuilt as a parameterized quasi-2D
T-junction benchmark for OpenFOAM 14 `incompressibleVoF`. Three structured
meshes ran to 2.0 s, and droplet frequency was extracted from upward 0.5
crossings of the actual dispersed-phase signal at a downstream probe.

![CFD probe signals](results/cfd_probe_signals.png)

| Mesh | Cells | Cell size (µm) | Frequency (Hz) | Equivalent diameter (µm) | Difference from fine |
|---|---:|---:|---:|---:|---:|
| Coarse | 792 | 8.33 | 2.316 | 131.82 | -5.16% |
| Medium | 2,200 | 5.00 | 2.215 | 133.79 | -3.75% |
| Fine | 4,312 | 3.57 | 1.976 | 139.00 | 0.00% |

The medium-to-fine diameter change is 3.75%. The fine-mesh VOF result is
16.04% above the 119.79 µm reduced-order estimate, exposing model-form and
discretization uncertainty instead of hiding it through calibration. Because
the fine run contains only two complete periods, this is a compact numerical
benchmark rather than a claim of strict grid independence.

![CFD mesh study](results/cfd_mesh_convergence.png)

![Medium-mesh VOF interface](results/cfd_interface_medium.png)

The interface image is rendered from the actual OpenFOAM point field written
at 1.90 s. Case generation, signal extraction, solver-log diagnostics, and the
full reproduction procedure are documented in [the CFD note](docs/cfd.md).

## Phase 3: spatial magnetic capture and Pareto design

The constant-gradient capture estimate was extended with the on-axis field of
an openly parameterized finite cylindrical magnet and an RK4 transverse
trajectory. Axial carrier motion converts capture time into required downstream
channel length.

![Spatial field and trajectory](results/magnetic_field_trajectory.png)

The study evaluates 144 combinations: the 36 reduced-order microfluidic points
at 2%, 4%, 6%, and 8% magnetic volume fraction. A 2 Hz generation-frequency
constraint leaves 116 feasible candidates; 20 are non-dominated in diameter
error, required capture length, and magnetic loading.

| Equal-normalized Pareto compromise | Result |
|---|---:|
| Channel width x depth | 100 x 80 µm |
| Dispersed / continuous flow | 10 / 40 µL/h |
| Magnetic volume fraction | 4% |
| Equivalent diameter | 124.07 µm |
| Generation frequency | 2.778 Hz |
| Capture time | 0.691 s |
| Required downstream length | 1.199 mm |

![Pareto study](results/pareto_front.png)

A deterministic 500-sample assumed-tolerance study gives a median capture
length of 1.199 mm and a 5th-to-95th percentile interval of 0.882-1.659 mm.
Capture-length CV is 19.54%, much larger than the 0.771% diameter CV, showing
that the magnetic subsystem is the more tolerance-sensitive part of this
synthetic design.

![Tolerance propagation](results/tolerance_capture.png)

The Pareto compromise differs from the Phase 2 point. Its later Phase 4 VOF
check rejects the 2 Hz prediction. Field equations, assumed tolerances,
selection rules, and limitations are documented in
[the spatial magnetics note](docs/spatial_magnetics.md).

## Phase 4: independent checks and model rejection

The finite-cylinder axial field was independently recomputed by integrating
the two equivalent magnetic-charge end disks. The maximum axial discrepancy is
1.01e-13 relative, and a retained 2,501-point map exposes the off-axis field
decay that the Phase 3 one-dimensional trajectory omits.

![Independent magnetic-field validation](results/field_validation.png)

The Phase 3 10/40 µL/h compromise was then run through the same medium-mesh VOF
method used in Phase 2. This higher-fidelity check rejects the reduced-order
2 Hz feasibility prediction:

| Operating point | Method | Frequency | Diameter | 2 Hz screen |
|---|---|---:|---:|---:|
| 10/80 µL/h | Medium VOF | 2.215 Hz | 133.79 µm | Pass |
| 10/40 µL/h | Reduced order | 2.778 Hz | 124.07 µm | Pass |
| 10/40 µL/h | Medium VOF | 1.857 Hz | 141.89 µm | **Fail** |

![Cross-stage validation](results/cross_stage_validation.png)

The 10/80 µL/h point passes only the medium-grid screen: the fine-grid frequency
is 1.976 Hz, below 2 Hz. Its feasibility is mesh-sensitive and unresolved.
The failed Phase 3 compromise and all original results remain visible; no
post-hoc refitting was used to make the optimization appear successful. Full
diagnostics and the boundary between numerical checks and physical validation
are in [the Phase 4 note](docs/phase4_validation.md).

## Reproduce

```bash
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -e '.[dev]'
microgel-design-study --output results
ruff check .
pytest -q
microgel-phase3-study --output results
microgel-field-validate --output results
microgel-phase4-report --results results
```

Generate and run the full OpenFOAM benchmark separately on Ubuntu:

```bash
FOAM_BASHRC=/opt/openfoam14/etc/bashrc CFD_NPROCS=4 bash scripts/verify_cfd.sh
```

Run the separate Phase 3 compromise-point VOF check with:

```bash
FOAM_BASHRC=/opt/openfoam14/etc/bashrc CFD_NPROCS=4 \
  bash scripts/verify_compromise_cfd.sh
```

The default study uses fabricated engineering inputs rather than laboratory or
patent data. It evaluates channel widths of 80–120 µm, continuous flow of
40–80 µL/h, and dispersed flow of 5–20 µL/h. The selected design is the valid
point with the lowest transparent composite score: target-diameter error,
diameter variation under specified pump noise, and idealized capture time.

## Physical basis

The plug-length relationship follows the low-capillary-number squeezing
mechanism reported by Garstecki et al. for microfluidic T-junctions. Magnetic
recovery uses the conventional weak-magnetic force balanced by Stokes drag;
the code reports its exact assumptions and does not calibrate against hidden
experimental data.

- P. Garstecki et al., “Formation of droplets and bubbles in a microfluidic
  T-junction—scaling and mechanism of break-up,” *Lab on a Chip* (2006),
  [doi:10.1039/B510841A](https://doi.org/10.1039/B510841A).
- S. S. Shevkoplyas et al., “The force acting on a superparamagnetic bead due
  to an applied magnetic field,” *Lab on a Chip* (2007),
  [doi:10.1039/B705045C](https://doi.org/10.1039/B705045C).

Detailed equations and validity boundaries are in [the model note](docs/model.md).

## Evidence boundary

The public model intentionally uses generic geometry and idealized inputs rather
than any specific patented device, confidential geometry, formulation, field map,
or wet-lab result. It contains no cell data,
clinical data, claims of targeted delivery efficacy, or manufacturing
validation. The equivalent sphere is a reporting abstraction for a confined
plug. Phase 1 uses constant magnetic field and gradient inputs; Phases 3–4 add
a finite-cylinder spatial field and numerical field checks. Interactions
and saturation are omitted, and the uncertainty result represents assumed pump
noise—not measured polydispersity. It is intended for engineering design
screening; it is not presented as a fabrication recipe, medical device, or
experimental validation.
