# co2_emissions_concentrations

**What would atmospheric CO2 have been in 2025 if global total CO2 emissions (fossil + land use) had not plateaued over 2014–2025?**

This project uses the Global Carbon Budget 2025 (Friedlingstein et al. 2025) and the Joos et al. (2013) carbon-cycle impulse response function to build a counterfactual in which **total** CO2 emissions continue growing at the **pre-plateau rate of 2.23 %/yr (fit on 2000–2013, the decade of steady growth immediately before the 2014 plateau)** from 2014 onwards, then computes the implied atmospheric CO2 trajectory with a 10,000-member Monte Carlo over growth-rate, IRF, and emissions uncertainty.

Total emissions are used (rather than fossil fuel alone) because they show a clearer recent plateau: fossil-fuel emissions kept rising ~9.5% over 2014–2025, but land-use-change emissions fell from ~6.3 to ~4.1 GtCO2/yr, leaving the total roughly flat at ~41–42 GtCO2/yr.

## Headline result

- 2025 observed atmospheric CO2: **425.65 ppm** (NOAA GML).
- 2025 counterfactual atmospheric CO2: **433.7 ppm**, 5–95 % band 430.4–437.4 ppm.
- **Counterfactual − observed: +8.06 ppm** in 2025 (5–95 % band +4.71 to +11.71 ppm).
- Sensitivity across alternative pre-plateau fit windows and a linear-in-levels alternative: Δ CO2(2025) ranges **5.2 to 8.0 ppm**; the primary 2000–2013 window sits at the **upper end** (it excludes the slower-growing late 1990s to represent the growth rate prevailing just before the plateau). The fossil-only cross-check (an earlier primary) gives 5.8 ppm.

![Total CO2 emissions panel](emissions_panel.png)

![Atmospheric CO2 panel](atmospheric_co2_panel.png)

The same comparison overlaid on the monthly Mauna Loa Keeling curve (seasonal cycle assumed identical between worlds, per the analysis assumption). Full record back to 1958:

![Keeling-curve overlay full record](seasonal_overlay_full.png)

Zoomed in on the divergence period:

![Keeling-curve overlay 2010+](seasonal_overlay_keeling.png)

## Validation: do observed emissions explain observed CO2?

A consistency check on the carbon-cycle model used above. Driving the **same** Joos IRF with **observed** total emissions (an absolute reconstruction, anchored to observed CO2 in 2011–2013) reproduces the observed Keeling curve to within ~3 ppm over 2013–2025, with observed CO2 inside the model's uncertainty band throughout. Crucially the model runs slightly *high*, not low — and since the IRF is known to slightly *under*-predict perturbations, a structurally-conservative stable-cycle model predicting *more* airborne CO2 than observed is the opposite of a weakening sink. There is no evidence of a change in sink behaviour or other large unaccounted factor over this period.

![Observed vs model reconstruction](reconstruction_keeling.png)

The same point in the standard framing: the observed airborne fraction (atmospheric growth ÷ total emissions) shows **no significant recent trend** (2000–2025 mean ≈ 0.45, trend not significant), i.e. the sinks have continued to scale with emissions.

![Airborne fraction](reconstruction_airborne_fraction.png)

Full detail in `co2_reconstruction_methodology.md`.

## Files

```
build_counterfactual.py            load GCB, fit 2000-2013 total-emissions growth, build CF emissions
run_irf_montecarlo.py              Joos IRF + Monte Carlo (N=10000)
plot_co2_panels.py                 emissions / atm CO2 / Delta ppm figures
plot_seasonal_overlay.py           Keeling-curve overlay (monthly Mauna Loa + CF)
sensitivity_start_window.py        sensitivity to fit window, functional form & target
reconstruct_observed.py            validation: observed emissions -> observed CO2 (stable-sink test)

co2_counterfactual_methodology.md  detailed methodology (counterfactual)
co2_reconstruction_methodology.md  detailed methodology (validation / stable-sink test)
observed_reconstruction.csv        annual observed MLO vs model reconstruction + residual
counterfactual_emissions_central.csv  deterministic central trajectory (year, observed_*, cf_central_total)
counterfactual_emissions.csv       year, observed_ff, observed_total, cf_total mean/p05/p50/p95
counterfactual_co2_summary.csv     year, observed_co2_ppm, cf_co2_*, delta_ppm_*
gcb_loaded.csv                     tidy GCB 2025 time series (vendored input)
noaa_co2_annmean_gl.csv            NOAA GML CO2 in CSV form (vendored input)
growth_fit.json                    fit parameters (beta, SE, sigma_resid, total anchor)
sensitivity_summary.csv            sensitivity table
counterfactual_co2_ensemble.csv    full 10,000-member ensemble        [generated, git-ignored]
irf_calibration.csv                MC diagnostic: simulated iIRF spread [generated, git-ignored]

emissions_panel.png                Figure 1 (total CO2 emissions: observed vs counterfactual)
atmospheric_co2_panel.png          Figure 2
delta_ppm_panel.png                Figure 3
seasonal_overlay_full.png          Keeling-curve overlay, full record (1958-present)
seasonal_overlay_keeling.png       Keeling-curve overlay (2010-present)
seasonal_overlay_recent.png        Keeling-curve overlay zoom (2020-present)
sensitivity_deltappm.png           sensitivity figure
reconstruction_keeling.png         validation: observed MLO vs model from observed emissions
reconstruction_airborne_fraction.png  validation: observed airborne fraction (no recent trend)

counterfactual_co2_monthly.csv     monthly Mauna Loa + CF overlay series [generated, git-ignored]
Data/co2_annmean_gl.txt            NOAA annual cache (vendored input)
Data/co2_mm_mlo.txt                NOAA Mauna Loa monthly cache (vendored input)
```

Files marked `[generated, git-ignored]` are large or diagnostic intermediates produced by running the pipeline; they are excluded from the repo to keep it lean and are regenerated deterministically by the scripts above.

## Reproduce

Requires Python 3 with `numpy`, `pandas`, `matplotlib`, and `openpyxl`.

The tidy Global Carbon Budget series (`gcb_loaded.csv`) and the NOAA caches (`noaa_co2_annmean_gl.csv`, `Data/`) are **vendored in this repo**, so the analysis runs end-to-end from `run_irf_montecarlo.py` onward with no external files or network:

```bash
python run_irf_montecarlo.py        # Monte Carlo from vendored inputs
python plot_co2_panels.py
python plot_seasonal_overlay.py
python sensitivity_start_window.py
python reconstruct_observed.py
```

`build_counterfactual.py` (the data-loading/fit step that *produces* `gcb_loaded.csv`) additionally needs the Global Carbon Budget 2025 "Media" workbook, which is **not redistributed here** — download it from the [Global Carbon Project](https://globalcarbonbudget.org/) and set its path at the top of the script (`GCB_XLSX`). NOAA CO2 series are fetched automatically on first run if the caches are absent.

Random seed: `20260520` (deterministic — all outputs are reproducible bit-for-bit).

## Method in one paragraph

Fit a log-linear model `ln(E_total) = α + β·t` to GCB total CO2 emissions (fossil + LUC) over 2000–2013 (the decade of steady growth before the 2014 plateau). Anchor the counterfactual at the observed 2013 total emissions value — the two worlds share reality through 2013 and diverge by construction at 2014. Project counterfactual total emissions forward at rate β; compute the year-by-year perturbation Δe(t) = (CF − obs) total emissions. Convolve Δe with the Joos (2013) multi-model-mean IRF to get ΔCO2(t) in ppm, then add to NOAA observed CO2. Run a 10,000-member Monte Carlo with samples over the growth-rate posterior, IRF parameters calibrated to the Joos Table 4 100-yr integrated-IRF spread, and a GCB ±5 % common-mode emissions factor. Full math in `co2_counterfactual_methodology.md`.

## Caveats (short)

- Joos IRF is linearised around present-day CO2 — at our small perturbation (~8–11 ppm) the linearity bias is ~1–3 % low; treat the central Δ as a slight lower bound.
- No explicit carbon-climate feedback (< 0.5 ppm effect by 2025).
- Counterfactual extrapolates the whole total (fossil + LUC); the post-2014 LUC decline is among the changes it reverses. A fossil-only variant (LUC held at observed) is retained as a cross-check in the sensitivity table (gives Δ = 5.8 ppm vs. primary 8.1 ppm).
- The 2000–2013 window deliberately excludes the slower-growing late 1990s, so it gives the steepest rate of the windows tried; the headline +8.1 ppm is the upper end of the 5.2–8.0 ppm specification range (longer windows give 5.5–6.7 ppm).
- 2025 GCB and NOAA values are preliminary projections.

See `co2_counterfactual_methodology.md` for the full caveat list and references.

## References

- Friedlingstein, P. et al. (2025). Global Carbon Budget 2025. *Earth System Science Data*.
- Joos, F. et al. (2013). Carbon dioxide and climate impulse response functions for the computation of greenhouse gas metrics: a multi-model analysis. *ACP* **13**, 2793–2825.
- NOAA Global Monitoring Laboratory annual global mean CO2: https://gml.noaa.gov/ccgg/trends/global.html
