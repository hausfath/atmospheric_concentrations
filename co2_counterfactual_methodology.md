# Methodology — Counterfactual atmospheric CO2 if the 2014–2025 total-emissions plateau had not occurred

This document describes the inputs, assumptions, math, uncertainty quantification, and caveats of the analysis in this directory. See `README.md` for the headline result and how to reproduce it.

## 1. Question and scope

> If global **total** CO2 emissions (fossil fuel + land-use change) had continued growing at the 2000–2013 rate from 2014 onwards, instead of the near-flat trajectory observed in the Global Carbon Budget 2025, how much higher would atmospheric CO2 have been in 2025?

The analysis works in terms of **total** CO2 emissions because the total shows a clearer recent plateau than fossil fuel alone. Over 2014–2025, fossil-fuel emissions kept rising (~+9.5%, from 34.8 to 38.1 GtCO2/yr), but land-use-change (LUC) emissions fell from ~6.3 to ~4.1 GtCO2/yr, leaving the total roughly flat at ~41–42 GtCO2/yr. The counterfactual therefore extrapolates the **whole total** at its pre-plateau growth rate; the post-2014 LUC decline is part of what the counterfactual reverses, not a quantity held fixed. (This is the change from an earlier version of this analysis, which extrapolated fossil fuel only and held LUC at observed; that fossil-only specification is retained as a cross-check in the sensitivity table, §8.)

## 2. Inputs

| Source | Path | Use |
|---|---|---|
| Global Carbon Budget 2025 ([Friedlingstein et al. 2025](https://essd.copernicus.org/articles/17/965/2025/)) | `/Users/hausfath/Desktop/Climate Science/Carbon Brief/CMIP7 Emissions/Global_Carbon_Budget_2025_Media.xlsx` | Annual fossil-fuel, LUC, and total CO2 emissions in GtCO2/yr, 1959–2025. 2025 is a preliminary projection. |
| NOAA GML annual global mean CO2 | `https://gml.noaa.gov/webdata/ccgg/trends/co2/co2_annmean_gl.txt` (cached in `Data/`) | Observed atmospheric CO2 ppm, 1979–2025 |
| Joos et al. 2013 impulse response function ([ACP 2013](https://acp.copernicus.org/articles/13/2793/2013/)) | Local PDF in `GHG Mitigation Efficacy/` | Multi-model mean IRF parameters (Table 5) and 100-yr time-integrated IRF spread (Table 4) for calibration |

Conversions used: 1 ppm CO2 ≡ 2.123 GtC (Joos et al. 2013 convention); 1 GtC ≡ 3.667 GtCO2 (44/12).

## 3. Pre-plateau growth-rate fit

Primary specification: log-linear OLS regression
$$\ln(E_{\mathrm{tot}}(t)) = \alpha + \beta\,t \quad \text{for } t \in [2000, 2013]$$
on global **total** CO2 emissions (fossil + LUC) from GCB. Implementation in `build_counterfactual.py`.

**Note on fit window.** We end the window at 2013 because the plateau only began in 2014 — total emissions grew cleanly through 2013, then flattened. We start at **2000** rather than 1995 because the late 1990s were a period of slower, noisier growth (post-Soviet-collapse recovery, the 1997–98 Asian financial crisis), so a 1995 start understates the growth rate actually prevailing in the decade immediately before the plateau. The 2000–2013 window captures that prevailing rate, fits more cleanly (σ_r = 0.0187 vs 0.0258 for 1995–2013), and yields a slope posterior whose lower tail stays comfortably positive (see §7). Sensitivity to the window choice is in §8 — Δ CO2(2025) ranges 5.2–8.0 ppm across windows, with 2000–2013 at the upper end.

Result: β̂ = **0.02231 /yr (2.23 %/yr)**, SE(β̂) = 0.00124, residual SD σ_r = 0.0187 (n = 14). Posterior on β (combining parameter and residual variance, §6): SD = 0.0052; 5–95 % range **1.38–3.08 %/yr**.

**Note on functional form (log-linear on a sum).** Total emissions are the sum of a growing exponential (fossil) and a flattish, noisy series (LUC, roughly trendless at ~6 GtCO2/yr). A constant-percent-growth model on the sum is therefore an approximation, but over 2000–2013 it is a good one: a quadratic-in-time term added to ln(E_tot) is not significant (F ≈ 2.2, p ≈ 0.17), so the log-linear form is adequate over this window. (Over the longer 1995–2013 window the same test is marginal, p ≈ 0.07, because the declining LUC share curves the early part of the curve — a further reason to prefer the shorter, cleaner 2000–2013 window.) β̂ should be read as "the constant rate that best matches the realized pre-plateau total," not a structural growth rate.

## 4. Counterfactual emissions trajectory

Counterfactual total emissions for t ∈ [2014, 2025]:
$$E_{\mathrm{tot}}^{\mathrm{cf}}(t) = E_{\mathrm{tot}}^{\mathrm{obs}}(2013)\cdot \exp\!\big(\widehat{\beta}\,(t-2013)\big)$$

The anchor is the **observed** 2013 total emissions value (40.93 GtCO2/yr). The two worlds — observed and counterfactual — share reality through 2013 and diverge at 2014 by construction; anchoring at observed 2013 enforces that property exactly. (The fitted 2013 value from the steeper 2000–2013 trend is 41.77 GtCO2, 0.84 above observed, because 2013 itself sat slightly below the fitted trend; anchoring at observed rather than fitted starts the divergence exactly at reality and avoids a spurious 0.84 GtCO2 step at 2014.)

By 2025 the counterfactual total reaches **53.5 GtCO2/yr** vs. the observed 42.2 GtCO2/yr — a **+11.3 GtCO2/yr** gap, with cumulative excess emissions of **~77 GtCO2** over the 12-yr window (2014–2025).

## 5. Forward model — Joos et al. 2013 impulse response function

The Joos IRF gives the fraction of a unit pulse of CO2 remaining airborne after $\tau$ years, fitted as a sum of exponentials with the multi-model mean parameters (Joos et al. 2013 Table 5):

$$R(\tau) = a_0 + \sum_{i=1}^{3} a_i\,\exp(-\tau/\tau_i)$$

| Parameter | $a_0$ (∞) | $a_1$, $\tau_1$ | $a_2$, $\tau_2$ | $a_3$, $\tau_3$ |
|---|---|---|---|---|
| Central | 0.2173 | 0.2240, 394.4 yr | 0.2824, 36.54 yr | 0.2763, 4.304 yr |

The IRF is linear in the perturbation. The atmospheric CO2 perturbation at year $t$ relative to the observed background is

$$\Delta\mathrm{CO}_2(t) = \sum_{s=2014}^{t} \frac{\Delta e(s)}{2.123\text{ GtC/ppm}}\, R(t-s+0.5)$$

where $\Delta e(s) = (E_{\mathrm{tot}}^{\mathrm{cf}}(s)-E_{\mathrm{tot}}^{\mathrm{obs}}(s))/3.667$ is the per-year emission perturbation in GtC/yr. The half-year lag offset reflects emissions distributed across the year (Joos convention). The counterfactual atmospheric CO2 is $\mathrm{CO_2^{cf}}(t) = \mathrm{CO_2^{obs}}(t) + \Delta\mathrm{CO}_2(t)$.

## 6. Monte Carlo uncertainty quantification

10,000 ensemble members are drawn (seed `np.random.default_rng(20260520)`), sampling:

1. **Growth rate β** ~ N(β̂, σ_β) with σ_β = √(SE(β̂)² + σ_r²/n), n = 14 yrs of the fit window, combining parameter and residual variance into the slope posterior (σ_β = 0.0052).
2. **Joos IRF parameters**: $a_0$ ~ N(0.2173, 0.060), clipped to [0.08, 0.40]; $a_1,a_2,a_3$ rescaled proportionally so $\sum_i a_i = 1$ (constraint required by the IRF normalization). $\tau_1$ ~ N(394.4, 80), clipped [150, 700]. $\tau_2$ ~ N(36.54, 12), clipped [10, 80]. $\tau_3$ held at 4.304. Spreads are tuned so the simulated 100-yr time-integrated IRF spread approximately matches the published Joos et al. 2013 Table 4 multi-model 5–95% range (39.5–65.2 yr) — simulated spread is (44.5, 59.3 yr), somewhat narrower because parametric perturbation cannot fully reproduce the structural model spread. See `irf_calibration.csv` for diagnostics.
3. **GCB emissions common-mode multiplicative factor** F ~ N(1, 0.05), clipped [0.7, 1.3], applied to **both** the counterfactual and observed total. Applied identically to both worlds, F scales the perturbation as Δe = F·(E_cf,central − E_obs,central) and therefore **largely cancels**. The GCB *total* systematic uncertainty is in fact somewhat larger than 5% (LUC is poorly constrained, ~±2.6 GtCO2), but because F is common-mode the absolute LUC uncertainty — including the LUC embedded in the 40.93 GtCO2 anchor — cancels out of Δe, and the term contributes **< 0.1 ppm** to the 2025 5–95% width either way. We keep 5%. There is no *differential* LUC uncertainty between worlds because LUC enters both worlds through the same anchored total.
4. NOAA observed CO2 jitter (±0.1 ppm) is omitted as negligible.

**Why no per-year residual noise on the counterfactual trajectory:** an earlier draft added i.i.d. multiplicative noise $\exp(\varepsilon_t\sigma_r)$ to $E^{\mathrm{cf}}(t)$ each year. This is the OLS *prediction* residual (the "+1" term in $\mathrm{SE} = \sigma_r\sqrt{1 + 1/n + (t-\bar{x})^2/S_{xx}}$), representing an independent realization of year-to-year scatter the counterfactual might have had. The question is about the *expected* counterfactual trajectory, not one specific noisy realization — and the slope posterior in (1) above already incorporates the residual variance via $\sigma_r^2/n$; separately adding the prediction residual would double-count.

For each ensemble member the convolution is computed exactly; the ensemble is summarised at mean / 5 / 50 / 95 percentiles per year.

## 7. Result

| Year | Observed CO2 (ppm) | Counterfactual CO2, mean (p05–p95) | Δ CO2, mean (p05–p95) |
|---|---|---|---|
| 2014 | 397.3 | 397.4 (397.4–397.5) | +0.08 (+0.04 to +0.13) |
| 2020 | 412.4 | 415.8 (414.6–417.1) | +3.33 (+2.14 to +4.61) |
| 2025 | 425.6 | **433.7 (430.4–437.4)** | **+8.06 (+4.71 to +11.71)** |

Δ CO2 is positive across the central estimate and the entire **5–95 % band**, every year — consistent with the physical expectation that a counterfactual world with higher cumulative emissions has higher atmospheric CO2.

**Negative tail is negligible.** The 2000–2013 slope posterior (5–95 %: 1.38–3.08 %/yr) keeps its lower tail comfortably positive, so essentially every MC member has the counterfactual above observed: **0.000 % of members** have Δ CO2(2025) < 0, and only ~0.008 % of all member-years dip negative (minimum −0.013 ppm — a rounding-level effect in the first divergence year). This is a notable improvement over the longer 1995–2013 window, whose wider posterior (down to 0.90 %/yr) admitted near-zero growth draws and produced a ~0.1 % negative-Δ tail (minimum −1.14 ppm). The shorter, steeper, cleaner 2000–2013 window removes that artefact. Δ CO2 is left unclipped throughout (clipping would bias the ensemble mean upward), but with this window it makes no practical difference.

## 8. Sensitivity to specification choices (`sensitivity_start_window.py`)

All specifications below anchor at the observed 2013 value and vary the fit window, functional form, or extrapolation target. Deterministic central trajectories (no Monte Carlo), central Joos IRF.

| Specification | β or slope | Δ CO2(2025) ppm |
|---|---|---|
| **log-linear TOTAL, 2000–2013 (primary)** | **2.23 %/yr** | **8.04** |
| log-linear TOTAL, 2005–2013 | 2.04 %/yr | 7.26 |
| log-linear TOTAL, 1995–2013 | 1.89 %/yr | 6.67 |
| log-linear TOTAL, 1995–2009 | 1.75 %/yr | 6.11 |
| log-linear TOTAL, 1990–2009 | 1.60 %/yr | 5.52 |
| linear-in-levels TOTAL, 1995–2013 | +0.662 GtCO2/yr | 5.20 |
| log-linear FOSSIL only, 1995–2013, LUC held (cross-check) | 2.41 %/yr | 5.81 |

Across all reasonable total-emissions specifications Δ CO2(2025) ranges **5.2–8.0 ppm**. The primary 2000–2013 window sits at the **upper end**: it deliberately excludes the slower-growing late 1990s to represent the growth rate prevailing immediately before the plateau, so it yields the steepest log-linear rate of the windows tried (2.23 %/yr). The longer windows (1995–2013, 1995–2009, 1990–2009) progressively dilute that rate by including more slow-growth early years; the linear-in-levels alternative gives the lowest value (slow exponential approximation in the late 2010s). The fossil-only cross-check (an earlier primary) gives 5.81 ppm — lower than the total specifications, because extrapolating fossil-only growth and holding LUC at its declining observed values understates the gap relative to extrapolating the whole pre-plateau total.

## 9. Attribution: fossil vs land-use sources of the avoided growth (`decompose_fossil_luc.py`)

The headline counterfactual extrapolates *total* emissions at a single 2000–2013 log-linear rate. Because the Joos IRF is linear in emissions, the avoided concentration growth can instead be split additively into the parts attributable to fossil-fuel and land-use (LUC) emissions each deviating from its *own* 2000–2013 trend. We fit a log-linear trend to fossil (2.61 %/yr) and to LUC (+0.48 %/yr, essentially flat) over 2000–2013, extrapolate each from its observed 2013 value, difference each against observed, convolve each emission perturbation separately with the central Joos IRF, and sum.

Result (central multi-model-mean IRF, through 2025):

| Source (vs its 2000–2013 trend) | Avoided CO2 by 2025 | Share |
|---|---|---|
| Fossil fuel | 6.5 ppm | 78 % |
| Land use | 1.8 ppm | 22 % |
| **Total** | **8.3 ppm** | **100 %** |

About four-fifths of the avoided growth comes from fossil-fuel emissions falling below their 2000–2013 trajectory; the remaining fifth comes from land use, whose emissions fell ~35 % below their roughly-flat early-2000s level. The land-use share widens after ~2016 as observed LUC declined further below trend.

The additive split totals 8.3 ppm, about 0.3 ppm (~3 %) above the headline +8.1 ppm. This is expected, not an inconsistency: the headline fits one log-linear trend to *total* emissions, whereas this decomposition fits the two components separately, and a sum of two exponentials grows slightly faster than a single exponential fit to their sum. The 78/22 split is robust to this. This is a central (mean) decomposition; uncertainty for the total is characterised in §6–§7.

## 10. Caveats

- **Functional form (log-linear on a sum).** See §3. Over the primary 2000–2013 window the log-linear form is statistically adequate (no significant curvature, p ≈ 0.17). The longer 1995–2013 window shows marginal curvature (p ≈ 0.07) that biases its β̂ conservatively — one reason the shorter window is preferred.
- **Window choice / upper-end estimate.** The 2000–2013 window deliberately excludes the slower-growing late 1990s and therefore gives the steepest rate (2.23 %/yr) and the largest Δ CO2(2025) of the windows tried (§8). It represents the growth rate prevailing in the decade just before the plateau; longer windows that include the 1990s give 5.5–6.7 ppm. The headline +8.1 ppm should be read as the upper end of the 5.2–8.0 ppm specification range, not its centre.
- **Negative tail.** With the 2000–2013 window the slope posterior stays positive (5–95 %: 1.38–3.08 %/yr), so the negative-Δ tail is negligible (0.000 % of members at 2025; see §7). Δ CO2 is left unclipped, but it makes no practical difference here.
- **Linearity bias.** The Joos IRF is a linearization around a present-day CO2 background. For our perturbation magnitude (~8–11 ppm on a ~420 ppm background) the linear approximation systematically *underestimates* the response by an estimated ~1–3 % because the Revelle factor rises and terrestrial sinks weaken at higher CO2. Treat the central Δ as a slight lower bound.
- **No explicit carbon-climate feedback.** A slightly warmer counterfactual world (warming ~0.05–0.07 °C extra by 2025) would weaken sinks marginally. Estimated effect on 2025 Δ: < 0.5 ppm. Not modelled.
- **LUC is now extrapolated, not held.** The counterfactual grows the whole total at the pre-plateau rate, so the post-2014 LUC decline is among the changes the counterfactual reverses. LUC is more uncertain than fossil emissions (~±2.6 GtCO2), but it enters as a common-mode component of the anchored total and so does not add a *differential* between worlds (§6, item 3). The fossil-only specification (LUC held at observed) is retained as a cross-check in §8.
- **Joos parametric spread vs. multi-model spread.** Independent parametric perturbation of (a₀, τ₁, τ₂) cannot fully reproduce the cross-model structural spread because the published table of per-model parameters is in the Joos et al. 2013 *supplement* (not local). The calibrated parametric spread captures ~80 % of the 5–95 % range from Table 4 but is narrower; this somewhat understates IRF uncertainty. A future improvement would be to bootstrap from the 14-model per-model parameter set.
- **GCB 2025 = projection.** The 2025 row of GCB is a preliminary projection of fossil and LUC emissions released in Nov 2025, with NOAA's 2025 CO2 ppm being preliminary (year-of-record). Both will be revised slightly in subsequent GCB / NOAA releases. The analysis is reproducible against the cached files.

## 11. Reproducibility

```
python build_counterfactual.py    # data loading, total-emissions fit, central CF emissions
python run_irf_montecarlo.py      # Monte Carlo, summary + ensemble CSVs
python plot_co2_panels.py         # three figures
python plot_seasonal_overlay.py   # Keeling-curve overlay
python sensitivity_start_window.py # sensitivity table + figure
python decompose_fossil_luc.py    # fossil vs land-use attribution (Sec. 9)
```

Random seed: `20260520`. All output CSVs are deterministic for a fixed seed.

## 12. References

- Friedlingstein, P. et al. (2025). Global Carbon Budget 2025. *Earth System Science Data* (in press; Nov 2025 release).
- Joos, F. et al. (2013). Carbon dioxide and climate impulse response functions for the computation of greenhouse gas metrics: a multi-model analysis. *Atmospheric Chemistry and Physics* **13**, 2793–2825.
- NOAA Global Monitoring Laboratory, Annual Mean Global Carbon Dioxide. https://gml.noaa.gov/ccgg/trends/global.html
