# Two-phase CFD benchmark

## Purpose

Phase 2 tests the reduced-order sizing model against a transient, laminar
volume-of-fluid calculation. It is a numerical benchmark, not a validated
fabrication simulation. The cases target OpenFOAM 14 and use the installed
`incompressibleVoF` solver through `foamRun`.

## Parameterized geometry

The generator creates a planar T-junction with one empty-direction cell:

- 100 µm main and dispersed-inlet width;
- 80 µm extrusion depth for flow-rate conversion;
- one-width upstream section, three-width downstream section;
- half-width dispersed-phase branch to limit initialization dead volume;
- structured orthogonal coarse/medium/fine meshes with 12/20/28 cells across
  the channel.

The branch length is deliberately a standardized formation-zone benchmark,
not a claim about a fabricated device. Every dimensional input and derived
velocity is written to each generated `metadata.json`.

## Boundary and physical assumptions

- Continuous inlet: 80 µL/h, fixed streamwise velocity.
- Dispersed inlet: 10 µL/h, fixed downward velocity.
- Pressure outlet and no-slip walls.
- Ideal non-wetting dispersed phase: static 180° contact angle.
- Continuous phase: 850 kg/m³ and 5 mPa·s.
- Dispersed phase: 1000 kg/m³ and 10 mPa·s.
- Interfacial tension: 20 mN/m; gravity disabled.
- Explicit VOF interface compression, adaptive time step, maximum bulk and
  interface Courant number 0.25.

The contact angle and material properties are synthetic screening assumptions.
No hidden formulation, patent geometry, or experimental calibration is used.

## Completed discretization study

All cases reached 2.0 s and terminated with `End` in the solver log. The coarse
and medium cases ran serially; the fine case used four MPI processes. Runtime
therefore should not be used as a mesh-scaling comparison.

| Mesh | Cells | Leading edges | Frequency (Hz) | Diameter (µm) | Difference from scaling | Difference from fine |
|---|---:|---:|---:|---:|---:|---:|
| Coarse | 792 | 4 | 2.3159 | 131.82 | +10.05% | -5.16% |
| Medium | 2,200 | 4 | 2.2154 | 133.79 | +11.69% | -3.75% |
| Fine | 4,312 | 3 | 1.9755 | 139.00 | +16.04% | 0.00% |

The medium-to-fine change is 3.75%, but the monotonic diameter increase means
the study is not presented as formal asymptotic convergence. The fine result
contains two complete inter-event periods. Its period CV is 0.019%, which is a
deterministic timing diagnostic only and is not experimental monodispersity.

Across all logs, the largest absolute cumulative continuity diagnostic is
2.10e-9. The bounded VOF field reaches a minimum of -0.0171 and maximum of
1.0000001; the small numerical undershoot is retained and reported rather than
clipped during analysis.

## Extraction method

An outlet-center probe records `alpha.dispersed` every solver step. A leading
edge is the linearly interpolated upward crossing of 0.5. Mean edge period gives
frequency; conservation of imposed dispersed flow gives volume per event and
its equal-volume spherical diameter. At least two leading edges are required,
so an incomplete or non-breaking run fails analysis instead of returning a
fabricated value.

A representative medium-mesh interface at 1.90 s is exported by OpenFOAM's
`foamToVTK -ascii` and rendered from the actual point field. This retained time
shows dispersed-phase occupancy during plug formation; it was selected from
the solver's regular 0.05 s write intervals rather than synthesized or
interpolated. Solver directories and raw VTK files are reproducible but
excluded from version control; summary CSV/JSON and PNG evidence are retained.

## Reproduce on Ubuntu 22.04

```bash
. .venv/bin/activate
FOAM_BASHRC=/opt/openfoam14/etc/bashrc bash scripts/verify_cfd.sh
```

Set `CFD_NPROCS=4` to use the generated Scotch decomposition and
`KEEP_CFD_WORK=1` to preserve the generated cases and raw solver fields.
The full three-mesh run is intentionally separate from GitHub Actions because
the standard hosted runner does not contain OpenFOAM 14 and the transient study
takes substantial CPU time.

## Limitations

This is a quasi-2D mesh, not a resolved rectangular 3D channel. Interface
thickness, static contact angle, numerical compression, outlet location, and
mesh resolution affect pinch-off. It omits surfactant transport, dynamic
wetting, crosslinking kinetics, non-Newtonian rheology, particles, magnetic
force, thermal effects, manufacturing tolerances, and experimental validation.
