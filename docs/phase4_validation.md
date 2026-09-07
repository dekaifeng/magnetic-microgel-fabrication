# Phase 4 independent field and cross-stage CFD validation

## Scope

Phase 4 challenges two assumptions left open by earlier phases:

1. whether the finite-cylinder axial field implementation agrees with an
   independently evaluated numerical integral; and
2. whether the Phase 3 Pareto compromise actually satisfies its 2 Hz
   throughput constraint when evaluated with the Phase 2 VOF method.

No result in this phase is experimental validation.

## Magnetic boundary-integral check

A uniformly magnetized cylinder is represented by opposite magnetic surface
charges on its two circular end faces. The external field is computed directly
from

```text
B(r) = Br / (4 pi) integral_A sign * (r - r') / |r - r'|^3 dA
```

Radial integration uses Gauss-Legendre quadrature and azimuthal integration
uses an equally spaced periodic rule. This calculation does not call the
closed-form axial expression used in Phase 3.

The retained 61 x 41 map uses 24 radial and 48 azimuthal points per disk.
Separate 48 x 96 validation quadrature gives:

| Diagnostic | Result |
|---|---:|
| Axial formula vs integral, maximum relative error | 1.01e-13 |
| Maximum spurious radial field on the axis | 9.30e-18 T |
| Off-axis 32x64 vs 48x96 maximum relative difference | 1.32e-14 |
| Field change from axis to 50 µm channel half-width | 0.0177% |
| Field at 1.2 mm radial offset / center field near capture wall | 88.67% |

The first three results are numerical implementation checks under identical
uniform-magnetization assumptions. They do not establish the accuracy of the
assumed 1.2 T remanence or of a real magnet. The last result quantifies the
downstream off-axis decay omitted by the Phase 3 one-dimensional trajectory.

## Phase 3 compromise VOF case

The 10/40 µL/h Phase 3 compromise was regenerated with the same synthetic
fluid properties, quasi-2D geometry, contact angle, OpenFOAM 14
`incompressibleVoF` solver, and outlet threshold method used in Phase 2.
The single medium mesh has 2,200 cells at 5 µm nominal spacing. It ran with
four MPI processes to 2.0 s, passed `checkMesh`, exited cleanly, and produced
three leading edges.

| Quantity | Reduced order | Medium VOF | Difference |
|---|---:|---:|---:|
| Frequency | 2.7778 Hz | 1.8573 Hz | -33.14% |
| Equivalent diameter | 124.07 µm | 141.89 µm | +14.36% |

The VOF result does **not** satisfy the Phase 3 2 Hz constraint. The original
Pareto output is retained unchanged because it correctly records what the
reduced-order screen predicted; Phase 4 adds the failed higher-fidelity check
rather than rewriting history.

The completed solver log reports a maximum absolute cumulative continuity
diagnostic of 1.07e-9, dispersed-phase bounds of -0.0145 to 1.0, and a
three-edge period CV of 0.024%. That CV is a deterministic signal-period
diagnostic, not measured monodispersity.

## Cross-stage decision

The earlier 10/80 µL/h medium VOF result reaches 2.215 Hz, but its fine-grid
result is 1.976 Hz and fails the same 2 Hz threshold. This is a mesh-sensitive
candidate, not a verified feasible fallback. Neither candidate currently
establishes robust feasibility. The fine run contains only two full periods;
extend the simulation, discard startup, and assess frequency and mesh sensitivity
before selecting a design against the threshold.

Report schema 2 replaces the misleading `cfd_verified_fallback` key with
`cfd_screened_candidate`, and adds `phase2_mesh_screen` with all mesh outcomes.
The existing medium-grid comparison remains a like-for-like comparison, but
is not the final feasibility decision. Historical solver measurements are unchanged.

## Reproduce

```bash
. .venv/bin/activate
microgel-field-validate --output results
FOAM_BASHRC=/opt/openfoam14/etc/bashrc CFD_NPROCS=4 \
  bash scripts/verify_compromise_cfd.sh
microgel-phase4-report --results results
```

The field validation runs in ordinary CI. The full VOF command remains outside
hosted CI because it requires OpenFOAM 14 and several minutes of CPU time.

## Limitations

- The boundary integral and analytical formula share the same ideal uniform
  magnetization, geometry, and remanence assumptions.
- No finite-element magnetostatic solution or measured gaussmeter map is
  claimed.
- The compromise VOF check uses one medium mesh, not a new convergence study.
- Magnetic force is not coupled into the VOF solver.
- No fabrication, microscopy, field measurement, material characterization,
  biological experiment, or clinical evidence is present.
