# Spatial magnetic capture and multi-objective study

## Purpose

Phase 3 replaces the constant `B` and `grad(B)` capture estimate with a spatial
field and a time-resolved transverse trajectory. It is still a synthetic
design-screening model: no magnet was measured, no field map was fitted, and no
particle or microgel trajectory was observed experimentally.

## Finite-cylinder field

The magnet is an openly parameterized, uniformly and axially magnetized finite
cylinder. For magnet radius `R`, length `L`, remanence `Br`, and axial distance
`z` from its face, the on-axis external field is

```text
B(z) = Br/2 [(z + L)/sqrt(R^2 + (z + L)^2) - z/sqrt(R^2 + z^2)]
G(z) = -dB/dz
```

The default synthetic geometry uses `R = 2 mm`, `L = 2 mm`, `Br = 1.2 T`, and
a 2 mm gap between the magnet face and the capture wall. The tracked droplet
moves from 1 mm to 50 µm from that wall. Across this path, the model field rises
from 0.0579 to 0.1085 T and the gradient magnitude rises from 35.84 to
76.12 T/m.

Analytical treatments of uniformly magnetized finite cylinders are described
by Taniguchi, *Journal of Magnetism and Magnetic Materials* (2018),
[doi:10.1016/j.jmmm.2017.11.078](https://doi.org/10.1016/j.jmmm.2017.11.078).
The implemented expression is restricted to the symmetry axis; it is not a
general three-dimensional field solver.

## Trajectory equation

With droplet radius `r`, effective dilute susceptibility `chi_eff`, carrier
viscosity `eta`, and vacuum permeability `mu0`, Kelvin force balanced by Stokes
drag gives

```text
v_mag(y) = 2 r^2 chi_eff B(y) G(y) / (9 mu0 eta)
dy/dt = -v_mag(y)
dx/dt = U
```

The transverse equation is integrated with fixed-step fourth-order
Runge-Kutta. The capture event is linearly interpolated within the final step;
failure to reach the threshold before 10 s is reported as failure rather than
assigned a penalty result. Unit tests compare the analytical gradient with a
centered finite difference and compare trajectory results at multiple time
steps.

The weak-magnetic force model follows the same public force balance used in
Phase 1 and is consistent with Shevkoplyas et al., *Lab on a Chip* (2007),
[doi:10.1039/B705045C](https://doi.org/10.1039/B705045C).

## Pareto study

The study evaluates 36 reduced-order microfluidic designs at magnetic volume
fractions of 2%, 4%, 6%, and 8%, giving 144 candidates. A minimum generation
frequency of 2 Hz is a hard feasibility constraint. The 116 feasible candidates
are compared on three minimized objectives:

1. absolute error from the 120 µm diameter target;
2. downstream channel length required for capture;
3. magnetic volume fraction.

Twenty candidates are non-dominated. The highlighted compromise minimizes the
root-mean-square of the three min-max-normalized objectives on that Pareto set;
this is an equal-weight visualization choice, not a universal optimum.

| Compromise quantity | Result |
|---|---:|
| Channel width x depth | 100 x 80 µm |
| Dispersed / continuous flow | 10 / 40 µL/h |
| Magnetic volume fraction | 4% |
| Equivalent diameter | 124.07 µm |
| Generation frequency | 2.778 Hz |
| Capture time | 0.691 s |
| Required downstream length | 1.199 mm |

This compromise was evaluated with the reduced-order droplet model. It is not
the 10/80 µL/h operating point used in the Phase 2 CFD benchmark and has not
been independently verified by VOF simulation.

## Tolerance propagation

Five hundred deterministic Monte Carlo samples independently apply the
following relative Gaussian standard deviations: channel width/depth 1%, each
flow rate 2%, remanence 3%, magnet face gap 5%, and magnetic volume fraction
10%. These are assumed engineering tolerances, not measured process capability.

| Output | Result |
|---|---:|
| Mean equivalent diameter | 124.03 µm |
| Diameter CV | 0.771% |
| Mean capture length | 1.217 mm |
| Capture-length CV | 19.54% |
| Capture-length 5th / 50th / 95th percentile | 0.882 / 1.199 / 1.659 mm |

All 500 samples captured within the declared 10 s horizon. This only means the
synthetic samples satisfied this mathematical model.

## Limitations

The model omits off-axis field components, magnet manufacturing tolerances
beyond the assumed scalar inputs, magnetic saturation and hysteresis, droplet
deformation, wall-corrected drag, Brownian motion, inter-particle interaction,
particle redistribution, carrier-flow profiles, two-way fluid coupling, and
measured material properties. Instantaneous terminal velocity is assumed. The
result is not a magnet specification, fabrication recipe, delivery-efficacy
claim, or experimental validation.
