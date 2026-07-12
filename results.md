# Results Log — GNSS and AI-Feature UKF Navigation

**Author:** Pasquale Marzaioli

This file records the quantitative outputs of a complete end-to-end run of
`gnss_ai_ukf_navigation.m`. Figures were regenerated into `plots/` during the
same execution. All verification assertions in the main script passed.

---

## Scenario

| Quantity | Value |
|----------|-------|
| Initial epoch | 2027-05-02T01:00:00.000 UTC |
| Final epoch | 2027-05-02T12:00:00.000 UTC |
| Time step | $5\,\mathrm{s}$ |
| Number of epochs | $7921$ |
| Truth SPK | `kernels/future_j2.bsp` |
| Truth target ID | $-10003001$ |
| Truth frame | J2000, relative to Earth |
| AI measurement file | `ai_ip_measurements.csv` |
| AI updates | $905$ (sparse acquisition windows) |
| Random seed (GNSS noise) | $42$ |

---

## Dynamics and Filter Tuning

| Parameter | Symbol | Value |
|-----------|--------|-------|
| Earth gravitational parameter | $\mu$ | $398600.4418\,\mathrm{km}^{3}\,\mathrm{s}^{-2}$ |
| Second zonal harmonic | $J_{2}$ | $1.08262668\times 10^{-3}$ |
| Earth equatorial radius | $R_{e}$ | $6378.137\,\mathrm{km}$ |
| GNSS position noise (1σ) | $\sigma_{\mathrm{GNSS}}$ | $0.020\,\mathrm{km}$ ($20\,\mathrm{m}$) |
| AI radius noise (1σ) | $\sigma_{\rho}$ | $10.12\,\mathrm{km}$ |
| AI angular noise (1σ) | $\sigma_{\lambda}=\sigma_{\varphi}$ | $0.07^{\circ}$ |
| Process acceleration noise (per step) | $\sigma_{a}$ | $3\times 10^{-7}\,\mathrm{km}\,\mathrm{s}^{-2}$ |
| UKF spread | $\alpha$ | $0.01$ |
| UKF prior kurtosis parameter | $\beta$ | $2$ |
| UKF secondary scaling | $\kappa$ | $0$ |

**Initial mean** (ECI position in $\mathrm{km}$, velocity in $\mathrm{km}\,\mathrm{s}^{-1}$):

$$
\hat{\mathbf{x}}_{0} =
\begin{bmatrix}
-436.489 & 872.269 & -6904.868 &
7.126589 & 2.598426 & -0.131473
\end{bmatrix}^{\mathsf{T}}
$$

**Initial covariance** (diagonal):

$$
\mathbf{P}_{0} = \mathrm{diag}\bigl(
25,\,25,\,25,\,0.005,\,0.005,\,0.005
\bigr)
\quad
\bigl[\mathrm{km}^{2},\,\mathrm{km}^{2}\,\mathrm{s}^{-2}\bigr]
$$

---

## AI Measurement Pass-Through Validation

Before filtering, observed AI image-processing measurements were compared with
SPICE truth mapped into `IAU_EARTH`. The empirical RMS residuals match the
configured measurement noise model:

| Component | Pass-through RMS | Configured $\sigma$ |
|-----------|------------------|---------------------|
| Geocentric radius | $10.1464\,\mathrm{km}$ | $10.12\,\mathrm{km}$ |
| Longitude | $0.0683^{\circ}$ | $0.07^{\circ}$ |
| Geocentric latitude | $0.0674^{\circ}$ | $0.07^{\circ}$ |

---

## Filter Consistency Statistics

Normalized innovation squared (NIS) is evaluated at measurement-update epochs.
Normalized estimation error squared (NEES) is evaluated over the full state
history ($n=6$). Componentwise three-sigma coverage uses normal–tangential–
crosstrack (NTC) error components.

### GNSS UKF

| Metric | Value | Expected / threshold |
|--------|-------|----------------------|
| Mean NIS | $3.027$ | $3.0$ (measurement dimension) |
| Mean NEES | $7.399$ | $6$ (state dimension) |
| Fraction outside componentwise $3\sigma$ | $0.408\,\%$ | $<1\,\%$ |
| Maximum $|e_{i}|/\sigma_{i}$ | $3.702$ | — |

### AI-feature UKF

| Metric | Value | Expected / threshold |
|--------|-------|----------------------|
| Mean NIS | $2.880$ | $3.0$ |
| Mean NEES | $1.976$ | $6$ |
| Fraction outside componentwise $3\sigma$ | $0.000\,\%$ | $<1\,\%$ |
| Maximum $|e_{i}|/\sigma_{i}$ | $1.948$ | — |

**Interpretation (brief).** The GNSS filter innovations are statistically
consistent with a three-dimensional measurement model. Its mean NEES is close
to the six-dimensional expectation, with rare componentwise $3\sigma$
excursions. The AI-feature filter innovations are also consistent; its mean
NEES lies below six, indicating a conservative (slightly pessimistic)
covariance relative to the realised state error—compatible with sparse,
lower-precision updates separated by long open-loop prediction intervals.

---

## Verification Status

All built-in assertions completed successfully:

- SPK coverage of the full analysis interval
- AI CSV epoch grid alignment and physical ranges
- IAU_EARTH pass-through noise consistency
- GNSS noise sample mean / standard deviation checks
- Finite states and innovations for both filters
- Symmetry and positive-semidefiniteness of covariance histories
- NIS / NEES / $3\sigma$ coverage thresholds

**Final message from the run:**

> UKF navigation verification passed: truth coverage, statistics, and covariance checks.

---

## Generated Figures

All plots were written to `plots/` at 300 DPI PNG:

| File | Description |
|------|-------------|
| [`plots/supplied_state_ground_track.png`](plots/supplied_state_ground_track.png) | Ground track from the supplied initial state (J2 RK4) |
| [`plots/spk_initialized_ground_track.png`](plots/spk_initialized_ground_track.png) | Ground track from the SPK truth initial state |
| [`plots/gnss_measurement_residuals.png`](plots/gnss_measurement_residuals.png) | Simulated GNSS position residuals vs $3\sigma$ |
| [`plots/ukf_norm_errors.png`](plots/ukf_norm_errors.png) | GNSS vs AI position/velocity norm errors and $3\sigma$ bounds |
| [`plots/gnss_ukf_ntc_errors.png`](plots/gnss_ukf_ntc_errors.png) | GNSS UKF errors in the NTC frame |
| [`plots/ai_ukf_ntc_errors.png`](plots/ai_ukf_ntc_errors.png) | AI-feature UKF NTC errors (acquisition windows shaded) |

---

## Console Transcript (abbreviated)

```
Using SPK truth target -10003001 from .../kernels/future_j2.bsp.
AI pass-through RMS in IAU_EARTH: 10.1464 km, 0.0683 deg, 0.0674 deg.
Running the GNSS UKF over 7921 five-second epochs...
Running the AI-feature UKF over 7921 epochs and 905 updates...
GNSS consistency: mean NIS 3.027 (expected 3.0), mean NEES 7.399
  (expected 6), 0.408% outside componentwise 3-sigma, max ratio 3.702.
AI consistency: mean NIS 2.880 (expected 3.0), mean NEES 1.976
  (expected 6), 0.000% outside componentwise 3-sigma, max ratio 1.948.
UKF navigation verification passed: truth coverage, statistics, and covariance checks.
```
