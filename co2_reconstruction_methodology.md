# Methodology — Validation: can observed emissions reproduce observed CO2 (stable-sink test)?

This document describes the validation analysis in `reconstruct_observed.py`. It is a companion to the counterfactual analysis (`co2_counterfactual_methodology.md`) and reuses the same Joos et al. (2013) carbon-cycle impulse response function (IRF) and Monte Carlo machinery (`run_irf_montecarlo.py`).

## 1. Question and purpose

> If we drive our carbon-cycle model with the **observed** total CO2 emissions, does it reproduce the **observed** rise in atmospheric CO2 over 2010–2025?

If yes — if the observed Keeling curve falls within the model's uncertainty envelope — then the emissions→concentration relationship (the effective airborne fraction, i.e. the net behaviour of the ocean and land sinks) has been **stable** over this period, and there is no need to invoke a change in sink behaviour or other large unaccounted factors. This is a validation/consistency check, not a counterfactual.

It differs from the counterfactual in one essential way. The counterfactual uses the IRF in **perturbation** mode: it convolves the *difference* between two emission worlds, so the pre-existing CO2 background and the ongoing decay of the pre-existing CO2 stock cancel exactly. This validation uses the IRF in **absolute** mode — it must reconstruct the actual concentration level from the actual emission history, which cannot take that shortcut.

## 2. Inputs

| Source | Use |
|---|---|
| GCB 2025 total CO2 emissions (`gcb_loaded.csv`, fossil + LUC), 1959–2025 | Forcing for the absolute reconstruction |
| GCB 2025 atmospheric-growth term (`atm_gtco2`) | Observed airborne fraction (panel 2) |
| NOAA Mauna Loa monthly CO2 (`Data/co2_mm_mlo.txt`) | Observed concentration to compare against; anchor |

Conversions as in the counterfactual: 1 ppm ≡ 2.123 GtC; 1 GtC ≡ 3.667 GtCO2.

## 3. Method — absolute reconstruction

The airborne contribution of the observed emission history to atmospheric CO2 at year *t*:

$$A(t) = \sum_{s=1959}^{t} \frac{e(s)}{3.667 \times 2.123}\, R(t-s+0.5)\quad[\text{ppm}]$$

where *e(s)* is GCB total emissions (GtCO2/yr) and *R* is the Joos 2013 multi-model-mean IRF (Table 5 parameters; same as the counterfactual). The half-year lag offset matches the Joos convention.

A single additive offset *C* — representing the pre-industrial background plus the contribution of pre-1959 emissions, treated as approximately constant over the short recent window — is fixed by **anchoring** the model to observed CO2:

$$C = \overline{\mathrm{CO}_2^{\mathrm{obs}}}\big|_{2011\text{–}13} - \overline{A}\big|_{2011\text{–}13},\qquad \mathrm{CO}_2^{\mathrm{model}}(t) = C + A(t).$$

A **3-year (2011–2013) mean** anchor is used rather than a single year, to avoid importing one year's ENSO/weather noise into the offset and to give the Monte Carlo band a small but non-zero width at the start of the comparison (a single-year anchor pinches the band to zero there and creates spurious "just outside the band" points in the first year or two).

**Why only 2010–2025 is shown.** The offset *C* is genuinely *not* constant going backwards in time: holding the pre-1959 contribution fixed makes the model increasingly underpredict further back (≈ −2 ppm by 2010, ≈ −21 ppm by 1980). That backward drift is a documented artifact of the constant-offset approximation, **not** a carbon-cycle signal, so the pre-2010 reconstruction is not displayed. We show 2010–2013 (a few years before the anchor) as a sanity check that the model tracks observations right up to the anchor without diverging.

## 4. Uncertainty (Monte Carlo band)

N = 10,000 members (seed and sampling identical to `run_irf_montecarlo.py`): Joos IRF parameters perturbed and renormalised, plus a ±5 % common-mode emissions factor. Each member is re-anchored on the same 2011–2013 observed mean, and the 5–95 % band is taken across members.

**What the band is — and is not.** It is the spread of the IRF parameters propagated *forward from the anchor*. It is **not** an absolute-level uncertainty: anchoring fixes the level, so the band reflects "given the 2011–2013 level, how does carbon-cycle (IRF) uncertainty fan the trajectory forward." The ±5 % emissions factor is largely re-absorbed by the anchoring and contributes little; the band is almost entirely IRF-parameter spread. We therefore read the result from the *physics* (Sec. 6), not from an in-band counting statistic.

## 5. Result

| | Observed (MLO) | Model (Joos IRF, observed emissions) |
|---|---|---|
| 2013→2025 CO2 rise | +30.6 ppm | +33.5 ppm |
| 2025 level (anchored) | 427.3 ppm | 430.7 ppm (5–95 %: 424.3–436.5) |
| Effective airborne fraction, 2014–2025 | **0.484** | **0.529** |

The model runs **slightly high**: a +3.4 ppm residual by 2025. The residual grows roughly **linearly** from the anchor, which is the signature of a small *constant* airborne-fraction offset (model effective AF 0.53 vs observed 0.48 — a fixed ~0.046 difference accumulating against rising emissions), **not** an accelerating divergence. Observed CO2 lies within the model's 5–95 % band throughout the displayed period.

## 6. Interpretation — why this supports "stable sinks / no major other factors"

1. **The sign of the residual is reassuring.** A weakening sink would make the real world accumulate CO2 *faster* than a stable-cycle model expects — the model would **under**-predict (residual negative, or growing faster than linear). We observe the **opposite**: the model overpredicts. The real carbon cycle removed *slightly more* CO2 than the multi-model-mean IRF, not less.

2. **The overprediction is plausibly structural, not a sink signal.** The Joos IRF is a linearisation that, per the counterfactual methodology (Sec. 10), tends to slightly *under*-predict the airborne response of a perturbation (rising Revelle factor, weakening land sink at higher CO2). A structurally-conservative stable-cycle model that *still* predicts more airborne CO2 than observed is the strongest form of the argument: the data sit at the low-airborne-fraction (strong-sink) edge of the model's plausible range. The first-principles linearity sign over the full 1959–2025 convolution is partly ambiguous (an old-stock-decay term opposes the new-emissions term), so we state this as a tendency, not a proof — but it does **not** run in a direction that would mask a sink weakening.

3. **Constant offset, not a trend.** The residual is a steady ~0.046 AF offset, ~10 % of the IRF's retained fraction — within the Joos multi-model structural spread. There is no abrupt step and no acceleration that would indicate a change in sink behaviour over the period.

4. **Direct corroboration — the airborne fraction itself (panel 2).** The observed airborne fraction (GCB atmospheric growth ÷ total emissions) shows **no statistically significant trend** over 1980–2025, 2000–2025, or 2014–2025 (recent mean ≈ 0.45–0.48; the 2000–2025 trend is +0.03/decade, not significant). A flat airborne fraction is the standard, model-independent statement that the sinks have continued to scale with emissions — i.e. stable sink behaviour. The Joos-IRF effective AF (0.53) sits just above the observed, consistent within the interannual noise.

## 7. Caveats

- **Linearity.** The single present-day Joos IRF is applied across the 1959–2025 history; mid-20th-century emissions occurred on a lower-CO2 (higher-buffer) background. Over the short anchored window this is second-order, and its sign does not threaten the conclusion (Sec. 6.2), but it is the main reason the absolute reconstruction should be read as a consistency check, not a precision concentration model.
- **Constant-offset / backward drift.** See Sec. 3 — valid only near and after the anchor; the pre-2010 record is not shown for this reason.
- **MLO vs global.** The model is anchored to and plotted against Mauna Loa, whose *level* runs ~1–2 ppm above the global mean; the 2013→2025 *increment* (the quantity the claim rests on) is essentially identical on the MLO and global scales. The airborne-fraction panel uses global GCB quantities.
- **Interannual noise / ENSO.** Year-to-year residual wiggles (e.g. the slight 2024 dip toward the model, coincident with the 2023–24 El Niño's reduced land sink) are within the interannual carbon-cycle noise this annual-mean framework cannot resolve and are not load-bearing for the conclusion.
- **Band interpretation.** See Sec. 4 — the band is forward IRF-parameter spread conditional on the anchor, not an absolute-level uncertainty; we do not rely on an in-band counting statistic.

## 8. Reproducibility

```
python reconstruct_observed.py
```

Requires `gcb_loaded.csv` (from `build_counterfactual.py`) and the NOAA MLO monthly cache (auto-fetched). Seed `20260520`. Outputs: `reconstruction_keeling.png`, `reconstruction_airborne_fraction.png`, `observed_reconstruction.csv`.

## 9. References

- Friedlingstein, P. et al. (2025). Global Carbon Budget 2025. *Earth System Science Data*.
- Joos, F. et al. (2013). Carbon dioxide and climate impulse response functions … *ACP* **13**, 2793–2825.
- NOAA Global Monitoring Laboratory, Mauna Loa monthly mean CO2. https://gml.noaa.gov/ccgg/trends/
