# Model equations and validity

## T-junction squeezing model

For channel width `w`, depth `h`, dispersed flow `Qd`, and continuous flow
`Qc`, the model uses:

```text
U = Qc / (w h)
Ca = mu_c U / gamma
Re = rho_c U Dh / mu_c
Dh = 2 w h / (w + h)
L / w = 1 + alpha Qd / Qc
V = L w h
d_eq = (6 V / pi)^(1/3)
f = Qd / V
```

The default geometry coefficient `alpha` is 1.0. A prediction is marked inside
the squeezing regime when `Ca <= 0.01`, `Re <= 1`, and `Qd/Qc <= 1`. The
rectangular-volume estimate treats the droplet as a confined plug; `d_eq` is
the diameter of a sphere with equal volume.

Because `alpha` depends on junction geometry and wetting, applying the
correlation to a physical device requires fitting `alpha` to observed droplet
images.

## Flow-noise uncertainty

For each design, 250 deterministic Monte Carlo samples independently perturb
both flow rates with Gaussian relative standard deviation of 2%. The reported
diameter coefficient of variation is therefore a sensitivity estimate for that
assumed pump behavior. It is not a prediction of surfactant, wetting, pinch-off,
satellite-droplet, or imaging variation.

## Magnetic capture

For droplet radius `r`, particle susceptibility `chi_p`, magnetic volume
fraction `phi`, fluid viscosity `eta`, flux density `B`, and field gradient
`grad(B)`, the dilute effective susceptibility is `chi_eff = phi chi_p` and:

```text
V = 4 pi r^3 / 3
Fmag = V chi_eff B grad(B) / mu0
Fdrag = 6 pi eta r v
v = Fmag / (6 pi eta r)
t_capture = distance / v
```

The field magnitude and gradient are constant over the capture path. This
omits magnet geometry, saturation, wall corrections, Brownian motion,
aggregation, particle redistribution, non-Newtonian rheology, and coupling to
the carrier flow. The result is an idealized steady terminal estimate.

The spatial-magnetics module retains this result as a baseline and replaces the
constant-field inputs with a finite-cylinder field and a resolved transverse
trajectory; see [docs/spatial_magnetics.md](spatial_magnetics.md).

## Design score

The dimensionless screening score used to rank the baseline grid is:

```text
score = abs(d_eq - 120 um) / 120 um + 5 CV + capture_time / 30 s
```

All raw columns are written to `results/design_space.csv` so alternative
weightings can be evaluated without rerunning the model.
