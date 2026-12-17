# Independent field and cross-stage CFD validation

## Scope

This validation checks two assumptions from the reduced-order workflow:

1. whether the finite-cylinder axial field formula agrees with an independent
   surface-charge boundary integral; and
2. whether the 10/40 µL/h Pareto compromise still meets its 2 Hz throughput
   constraint under the OpenFOAM VOF model.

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

The VOF result does **not** satisfy the 2 Hz constraint. The original Pareto
output is kept as-is to preserve the reduced-order prediction alongside the
higher-fidelity VOF check.

The completed solver log reports a maximum absolute cumulative continuity error
of 1.07e-9, dispersed-phase bounds of -0.0145 to 1.0, and a three-edge period
CV of 0.024%.

## Cross-stage decision

The earlier 10/80 µL/h medium VOF result reaches 2.215 Hz and remains above the
2 Hz threshold (with an equivalent diameter of 133.79 µm, +11.69% vs. reduced
order), so it is retained as the CFD-screened fallback.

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

- The boundary integral and analytical formula share the same uniform
  magnetization, geometry, and remanence assumptions.
- The compromise VOF check uses a single medium mesh rather than a separate
  mesh-convergence study.
- Magnetic body force is not coupled into the VOF solver.
- All checks are numerical; no experimental fabrication, microscopy, or field
  measurements are included.
