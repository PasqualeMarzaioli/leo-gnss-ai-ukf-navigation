# GNSS and AI-Feature UKF Navigation for LEO Spacecraft

**Author:** Pasquale Marzaioli

A MATLAB study that compares two scaled Unscented Kalman Filters (UKFs) for
low-Earth-orbit (LEO) navigation over an eleven-hour arc. Both filters estimate
the same six-dimensional Earth-centred inertial (ECI) state against a common
SPICE ephemeris truth. They differ only in the measurement model:

1. **GNSS UKF** — continuous simulated three-dimensional position updates at
   every five-second epoch.
2. **AI-feature UKF** — sparse updates from image-processing observables
   (geocentric radius, longitude, and latitude) expressed in an Earth-fixed
   frame.

The repository is self-contained aside from the third-party NAIF MICE toolbox,
which is excluded from version control and must be installed locally (see
[Prerequisites](#prerequisites-and-repository-layout)).

Quantitative outputs of a verified run are archived in [`results.md`](results.md).
Figures live in [`plots/`](plots/).

---

## Motivation

Spacecraft navigation filters must remain consistent when the observation
schedule and noise characteristics change. GNSS can provide dense, metre-class
position fixes, whereas optical or image-processing pipelines typically deliver
sparser, coarser geolocation products. The central question of this study is
therefore not merely which filter has smaller root-mean-square error, but
whether each filter’s predicted covariance remains statistically compatible with
its realised error under its own measurement model.

A common dynamical model (point-mass gravity plus $`J_2`$), a common initial
condition, and a common SPICE truth trajectory isolate the effect of the
measurement channel. Consistency is assessed with normalised innovation squared
(NIS), normalised estimation error squared (NEES), and componentwise
three-sigma coverage in the orbital normal–tangential–crosstrack (NTC) frame.

---

## Problem Statement

At each epoch $`t_k`$ on a uniform grid with step

```math
\Delta t = 5\,\mathrm{s},\qquad
t_0 = \text{2027-05-02T01:00:00 UTC},\qquad
t_N = \text{2027-05-02T12:00:00 UTC}
```

($`N+1 = 7921`$ epochs), the filter state is the Cartesian ECI vector

```math
\mathbf{x} =
\begin{bmatrix}
\mathbf{r} \\
\mathbf{v}
\end{bmatrix}
\in \mathbb{R}^{6},
\qquad
\mathbf{r}\in\mathbb{R}^{3}\;[\mathrm{km}],
\quad
\mathbf{v}\in\mathbb{R}^{3}\;[\mathrm{km}\,\mathrm{s}^{-1}].
```

Truth states $`\mathbf{x}^{\star}(t_k)`$ are obtained from the SPICE SPK kernel
`kernels/future_j2.bsp` for target ID $`-10003001`$, in the J2000 frame relative
to Earth. Both UKFs share the same prior

```math
\hat{\mathbf{x}}_{0} =
\begin{bmatrix}
-436.489 \\
872.269 \\
-6904.868 \\
7.126589 \\
2.598426 \\
-0.131473
\end{bmatrix},
\qquad
\mathbf{P}_{0} =
\mathrm{diag}\bigl(25,\,25,\,25,\,0.005,\,0.005,\,0.005\bigr),
```

with position variances in $`\mathrm{km}^{2}`$ and velocity variances in
$`\mathrm{km}^{2}\,\mathrm{s}^{-2}`$.

---

## Orbital Dynamics

### Force model

The continuous-time dynamics used for sigma-point propagation are Earth
point-mass gravity plus the classical $`J_2`$ perturbation. With gravitational
parameter $`\mu`$, equatorial radius $`R_e`$, and second zonal harmonic $`J_2`$,

```math
\mu = 398600.4418\,\mathrm{km}^{3}\,\mathrm{s}^{-2},\quad
R_e = 6378.137\,\mathrm{km},\quad
J_2 = 1.08262668\times 10^{-3},
```

the acceleration is

```math
\ddot{\mathbf{r}}
=
-\frac{\mu}{r^{3}}\,\mathbf{r}
+
\frac{3}{2}\,J_2\,\mu\,\frac{R_e^{2}}{r^{5}}
\begin{bmatrix}
x\bigl(5\,z^{2}/r^{2}-1\bigr) \\
y\bigl(5\,z^{2}/r^{2}-1\bigr) \\
z\bigl(5\,z^{2}/r^{2}-3\bigr)
\end{bmatrix},
```

where $`r=\lVert\mathbf{r}\rVert`$ and $`\mathbf{r}=(x,y,z)^{\mathsf{T}}`$. The
first term is Newtonian central gravity; the second is the leading oblateness
correction in inertial Cartesian coordinates. Higher-degree harmonics, drag,
third-body gravity, and solar radiation pressure are omitted intentionally so
that process noise remains a transparent proxy for unmodelled acceleration.

### Numerical integration

Sigma points (and open-loop comparison trajectories) are advanced one step with
classical fourth-order Runge–Kutta (RK4):

```math
\begin{aligned}
\mathbf{k}_{1} &= \mathbf{f}(\mathbf{x}), \\
\mathbf{k}_{2} &= \mathbf{f}\bigl(\mathbf{x}+\tfrac{\Delta t}{2}\mathbf{k}_{1}\bigr), \\
\mathbf{k}_{3} &= \mathbf{f}\bigl(\mathbf{x}+\tfrac{\Delta t}{2}\mathbf{k}_{2}\bigr), \\
\mathbf{k}_{4} &= \mathbf{f}\bigl(\mathbf{x}+\Delta t\,\mathbf{k}_{3}\bigr), \\
\mathbf{x}^{+} &= \mathbf{x}
+\frac{\Delta t}{6}\bigl(\mathbf{k}_{1}+2\mathbf{k}_{2}+2\mathbf{k}_{3}+\mathbf{k}_{4}\bigr).
\end{aligned}
```

Here $`\mathbf{f}`$ stacks velocity and the $`J_2`$ acceleration above.

### Process noise

Discrete process noise is synthesised from an isotropic white-acceleration
model with standard deviation
$`\sigma_a = 3\times 10^{-7}\,\mathrm{km}\,\mathrm{s}^{-2}`$
per five-second step. With the kinematic mapping

```math
\mathbf{\Gamma}
=
\begin{bmatrix}
\tfrac{1}{2}(\Delta t)^{2}\,\mathbf{I}_{3} \\
\Delta t\,\mathbf{I}_{3}
\end{bmatrix},
```

the process-noise covariance added after each prediction is

```math
\mathbf{Q} = \sigma_a^{2}\,\mathbf{\Gamma}\,\mathbf{\Gamma}^{\mathsf{T}}.
```

This injects uncertainty into both position and velocity in a physically
coupled way, rather than treating the six state components as independent random
walks.

---

## Measurement Models

### GNSS position

Simulated GNSS measurements are generated as

```math
\mathbf{z}_{\mathrm{GNSS},k}
=
\mathbf{r}^{\star}_{k}
+
\mathbf{w}_{k},
\qquad
\mathbf{w}_{k}\sim\mathcal{N}\bigl(\mathbf{0},\sigma_{\mathrm{GNSS}}^{2}\mathbf{I}_{3}\bigr),
```

with $`\sigma_{\mathrm{GNSS}} = 0.020\,\mathrm{km}`$ (20 m) and reproducible
noise from seed 42. The measurement function is linear in the state,

```math
h_{\mathrm{GNSS}}(\mathbf{x})=\mathbf{r},
```

so the UKF update coincides with the Kalman update for this channel, while the
prediction still uses the nonlinear $`J_2`$ dynamics on sigma points.

### AI image-processing observables

The AI-feature channel provides sparse geocentric radius, longitude, and
latitude in the `IAU_EARTH` body-fixed frame. Let
$`\mathbf{R}_k = \mathbf{R}_{\mathrm{J2000}\to\mathrm{IAU\_EARTH}}(t_k)`$ be the
SPICE rotation matrix and $`\mathbf{r}_{\mathrm{f}} = \mathbf{R}_k\,\mathbf{r}`$.
Then

```math
h_{\mathrm{AI}}(\mathbf{x})
=
\begin{bmatrix}
\rho \\
\lambda \\
\varphi
\end{bmatrix}
=
\begin{bmatrix}
\lVert\mathbf{r}_{\mathrm{f}}\rVert \\
\mathrm{atan2}(y_{\mathrm{f}},x_{\mathrm{f}}) \\
\arcsin\bigl(z_{\mathrm{f}}/\rho\bigr)
\end{bmatrix},
```

with $`\rho`$ in km and $`(\lambda,\varphi)`$ in degrees. The
measurement-noise covariance is diagonal,

```math
\mathbf{R}_{\mathrm{AI}}
=
\mathrm{diag}\bigl(
\sigma_{\rho}^{2},\,
\sigma_{\lambda}^{2},\,
\sigma_{\varphi}^{2}
\bigr),
\qquad
\sigma_{\rho}=10.12\,\mathrm{km},
\quad
\sigma_{\lambda}=\sigma_{\varphi}=0.07^{\circ}.
```

Longitude is treated as a circular quantity: innovations and sigma-point
deviations in $`\lambda`$ are wrapped to $`(-180^{\circ},180^{\circ}]`$ before the
weighted statistics are formed.

**Frame choice.** Direct residual checks against truth are unbiased in
`IAU_EARTH` for the supplied CSV. An ITRF-style Earth-fixed frame introduces a
systematic bias relative to these products; the analysis therefore uses
`cspice_pxform('J2000','IAU_EARTH',...)`.

Pass-through RMS residuals of the uploaded measurements versus SPICE truth in
`IAU_EARTH` are $`10.15\,\mathrm{km}`$, $`0.068^{\circ}`$, and $`0.067^{\circ}`$,
in agreement with the configured $`\sigma`$ values (see
[`results.md`](results.md)).

---

## Scaled Unscented Kalman Filter

The implementation follows the scaled Julier–Uhlmann UKF. For state dimension
$`n=6`$ and parameters $`\alpha=0.01`$, $`\beta=2`$, $`\kappa=0`$,

```math
\lambda = \alpha^{2}(n+\kappa)-n,
\qquad
c = n+\lambda.
```

The $`2n+1`$ sigma points are

```math
\begin{aligned}
\boldsymbol{\chi}_{0} &= \hat{\mathbf{x}}, \\
\boldsymbol{\chi}_{i} &= \hat{\mathbf{x}} + \bigl[\sqrt{c\,\mathbf{P}}\bigr]_{i},
\quad i=1,\ldots,n, \\
\boldsymbol{\chi}_{i+n} &= \hat{\mathbf{x}} - \bigl[\sqrt{c\,\mathbf{P}}\bigr]_{i},
\quad i=1,\ldots,n.
\end{aligned}
```

with weights

```math
\begin{aligned}
W_{0}^{(m)} &= \frac{\lambda}{c}, &
W_{0}^{(c)} &= \frac{\lambda}{c}+1-\alpha^{2}+\beta, \\
W_{i}^{(m)} &= W_{i}^{(c)} = \frac{1}{2c}, &
i&=1,\ldots,2n.
\end{aligned}
```

The matrix square root is obtained by Cholesky factorisation when $`\mathbf{P}`$
is numerically positive definite; otherwise a spectral repair is applied that
clips only roundoff-level negative eigenvalues, then asserts that any deeper
indefiniteness is rejected.

**Predict.** Propagate every sigma point with RK4, reassemble mean and
covariance with the weights above, then add $`\mathbf{Q}`$.

**Update.** Map sigma points through $`h`$, form the predicted measurement
$`\hat{\mathbf{z}}`$, innovation covariance $`\mathbf{S}`$, and cross-covariance
$`\mathbf{P}_{xz}`$. The Kalman gain and corrected moments are

```math
\begin{aligned}
\mathbf{K} &= \mathbf{P}_{xz}\,\mathbf{S}^{-1}, \\
\hat{\mathbf{x}}^{+} &= \hat{\mathbf{x}}^{-} + \mathbf{K}\,(\mathbf{z}-\hat{\mathbf{z}}), \\
\mathbf{P}^{+} &= \mathbf{P}^{-} - \mathbf{K}\,\mathbf{S}\,\mathbf{K}^{\mathsf{T}}.
\end{aligned}
```

The GNSS filter updates at every epoch. The AI-feature filter updates only at
the 905 CSV epochs that fall on the five-second grid; between acquisitions it
propagates open-loop under the $`J_2`$ model and process noise.

---

## Reference Frames and Error Metrics

### Ground track

Inertial positions are rotated into `IAU_EARTH` and converted to geocentric
latitude and longitude for visualisation. Acquisition windows of the AI channel
are shaded on the corresponding plots.

### Norm errors

Position and velocity estimation errors are reported as Euclidean norms
$`\lVert\Delta\mathbf{r}\rVert`$ and $`\lVert\Delta\mathbf{v}\rVert`$.
Conservative three-sigma envelopes are plotted as

```math
3\sqrt{\mathrm{tr}(\mathbf{P}_{rr})}
\quad\text{and}\quad
3\sqrt{\mathrm{tr}(\mathbf{P}_{vv})},
```

which bound the RMS magnitude under a Gaussian assumption.

### NTC decomposition

Cartesian errors and covariances are rotated into a local orbital frame with
unit axes

```math
\begin{aligned}
\hat{\mathbf{n}} &= \frac{\mathbf{r}^{\star}}{\lVert\mathbf{r}^{\star}\rVert}
\quad\text{(radial / normal)}, \\
\hat{\mathbf{c}} &= \frac{\mathbf{r}^{\star}\times\mathbf{v}^{\star}}
{\lVert\mathbf{r}^{\star}\times\mathbf{v}^{\star}\rVert}
\quad\text{(crosstrack)}, \\
\hat{\mathbf{t}} &= \hat{\mathbf{c}}\times\hat{\mathbf{n}}
\quad\text{(tangential)}.
\end{aligned}
```

Diagonal NTC standard deviations are extracted after the congruent
transformation of $`\mathbf{P}`$. This frame makes along-track growth during
coast intervals immediately readable.

### Consistency statistics

At update epochs with measurement dimension $`m`$,

```math
\mathrm{NIS}_{k}
=
\boldsymbol{\nu}_{k}^{\mathsf{T}}\,\mathbf{S}_{k}^{-1}\,\boldsymbol{\nu}_{k},
\qquad
\mathbb{E}[\mathrm{NIS}]=m
```

for a consistent filter ($`m=3`$ here). Over the full state,

```math
\mathrm{NEES}_{k}
=
\mathbf{e}_{k}^{\mathsf{T}}\,\mathbf{P}_{k}^{-1}\,\mathbf{e}_{k},
\qquad
\mathbb{E}[\mathrm{NEES}]=n=6.
```

Componentwise coverage counts the fraction of NTC error components exceeding
three local standard deviations; the analysis requires this fraction to remain
below 1%.

---

## Prerequisites and Repository Layout

```
gnss_ai_ukf_navigation/
├── gnss_ai_ukf_navigation.m   # Main analysis script (entry point)
├── ai_ip_measurements.csv     # Sparse AI radius / lon / lat products
├── functions/                 # Modular copies of helpers (reference library)
├── kernels/                   # SPICE leap seconds, PCK, and truth SPK
├── plots/                     # Exported PNG figures (300 DPI)
├── results.md                 # Quantitative run log
├── README.md                  # This document
├── .gitignore
└── mice/                      # NAIF MICE (local only; gitignored)
```

| Path | Role |
|------|------|
| `gnss_ai_ukf_navigation.m` | Runnable study: loads kernels, runs both UKFs, plots, asserts |
| `functions/` | Standalone `.m` helpers matching the local functions in the main script; the main entry does **not** `addpath` this folder |
| `kernels/` | Required: `naif0012.tls`, `pck00010.tpc`, `future_j2.bsp` |
| `plots/` | Output directory (`saveFigures = true`) |
| `mice/` | MATLAB Interface to CSPICE — **not** tracked by git |

### Installing MICE

1. Download MICE from the [NAIF toolkit page](https://naif.jpl.nasa.gov/naif/toolkit.html).
2. Place the distribution so that `mice/src/mice` and `mice/lib` sit under the
   project root (the main script adds these paths automatically).
3. Ensure a platform-matched MEX library exists in `mice/lib`
   (e.g. `mice.mexmaca64` / `mice.mexmaci64` on macOS). Rebuild with
   `mice/makeall.csh` if needed.

### MATLAB requirements

- MATLAB R2019b or newer recommended (`exportgraphics`, `tiledlayout`, string
  arrays).
- Mapping Toolbox coastlines (`load coastlines`) for ground-track maps.

---

## How to Run

From the project root in MATLAB:

```matlab
gnss_ai_ukf_navigation
```

Or non-interactively:

```bash
matlab -batch "cd('/path/to/gnss_ai_ukf_navigation'); gnss_ai_ukf_navigation"
```

The script prints SPK usage, AI pass-through RMS, filter progress, consistency
lines, and a final verification message. With `saveFigures = true`, figures are
written into `plots/`.

---

## Results

The figures below were regenerated by a complete verified run. Numerical tables
and the console transcript appear in [`results.md`](results.md).

### Ground tracks

Open-loop $`J_2`$ propagation from the **supplied** initial state:

![Ground track from the supplied initial state](plots/supplied_state_ground_track.png)

Open-loop $`J_2`$ propagation from the **SPK truth** initial state:

![Ground track from the SPK initial state](plots/spk_initialized_ground_track.png)

Shaded regions mark AI acquisition windows. Comparing the two tracks shows how
the supplied prior differs from truth at $`t_0`$ and how that difference evolves
under the shared force model.

### GNSS measurement residuals

![GNSS pass-through residuals](plots/gnss_measurement_residuals.png)

Synthetic GNSS position residuals (metres) against the designed
$`3\sigma = 60\,\mathrm{m}`$ band. Sample means and variances are asserted to be
compatible with $`\mathcal{N}(0,\sigma_{\mathrm{GNSS}}^{2})`$.

### Norm errors: GNSS UKF vs AI-feature UKF

![UKF norm errors and three-sigma bounds](plots/ukf_norm_errors.png)

Dense metre-class GNSS updates keep both position and velocity errors tightly
bounded. The AI-feature filter, updated only 905 times over eleven hours,
exhibits larger excursions and growth between acquisitions, as expected from a
coarser and sparser measurement model.

### NTC errors

![GNSS UKF errors in NTC](plots/gnss_ukf_ntc_errors.png)

![AI-feature UKF errors in NTC](plots/ai_ukf_ntc_errors.png)

NTC components reveal the orbital structure of the error: tangential (along-track)
components typically dominate during coast intervals for the AI filter, while the
GNSS filter remains near the noise floor in all three axes.

### Consistency summary (verified run)

| Filter | Mean NIS (expected 3) | Mean NEES (expected 6) | Outside $`3\sigma`$ |
|--------|----------------------:|-----------------------:|--------------------:|
| GNSS UKF | 3.027 | 7.399 | 0.408% |
| AI-feature UKF | 2.880 | 1.976 | 0.000% |

Both filters satisfy the script’s consistency gates (NIS within a factor of two
of $`m`$, NEES in $`[1.5, 24]`$, componentwise $`3\sigma`$ violations below 1%).
The GNSS NEES near six indicates a well-tuned covariance. The AI NEES below six
indicates a **conservative** covariance: predicted uncertainty is slightly larger
than the realised error—an acceptable property when measurements are infrequent
and process noise must cover long prediction arcs.

---

## Interpretation

**Why GNSS outperforms in RMS.** Update rate and measurement SNR dominate. A
20 m fix every five seconds continuously resets the along-track error that
otherwise secularly grows under imperfect dynamics and initial conditions.

**Why the AI-feature filter remains useful.** Even with
$`\sigma_{\rho}\approx 10\,\mathrm{km}`$ and degree-level angles, the nonlinear
Earth-fixed observables still provide absolute position information. When
updates arrive, the UKF folds them into the ECI state through the rotated
measurement function. Between updates, $`J_2`$ dynamics and $`\mathbf{Q}`$ keep
the covariance from collapsing—an essential property for integrity.

**Why UKF rather than EKF for the AI channel.** The AI measurement map involves
norm, two-argument arctangent, and arcsine after a time-varying rotation. The
scaled UKF propagates and transforms sigma points without analytic Jacobians and
handles longitude wrapping at the residual level. The GNSS channel is linear in
$`\mathbf{r}`$, but sharing one UKF implementation keeps both experiments
comparable.

**Why `IAU_EARTH`.** The uploaded image-processing products were generated in
that body-fixed convention. Matching the measurement frame removes a
frame-mismatch bias that would otherwise inflate NIS and degrade the update.

---

## Reproducibility

| Item | Setting |
|------|---------|
| Entry point | `gnss_ai_ukf_navigation.m` |
| GNSS noise seed | `rng(42,"twister")` |
| Truth SPK / ID | `kernels/future_j2.bsp`, $`-10003001`$ |
| Leap seconds / PCK | `kernels/naif0012.tls`, `kernels/pck00010.tpc` |
| AI CSV columns | `timetag`, `range`, `lon`, `lat` |
| Figure DPI | 300 via `exportgraphics` |

Rerunning the main script with the same kernels, CSV, and MICE build regenerates
the plots and reprints the consistency lines archived in [`results.md`](results.md).

---

## Acknowledgements

SPICE kernels and the MICE MATLAB interface are products of NASA’s Navigation
and Ancillary Information Facility (NAIF / JPL).

---

## License note

Third-party material under `mice/` (when present locally) and NAIF kernels
retain their upstream licenses and redistribution terms. Project MATLAB sources
and documentation in this repository are authored by Pasquale Marzaioli.
