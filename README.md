# Atmospheric CO₂ and the 2014–2025 emissions plateau

Global CO₂ emissions stopped growing after 2014. This repository estimates how much lower atmospheric CO₂ is today as a result, and then checks that the same carbon-cycle model, driven by observed emissions, still reproduces the observed concentration record — a test for whether anything else (such as a change in the ocean and land sinks) has shifted over the period.

Both analyses use the Global Carbon Budget 2025 (Friedlingstein et al. 2025) for emissions and the Joos et al. (2013) carbon-cycle impulse response function (IRF) for the emissions-to-concentration step.

## The question

After 2014, total CO₂ emissions levelled off at roughly 41–42 GtCO₂/yr. The counterfactual asks: if total emissions had instead kept growing at their earlier rate, how much higher would atmospheric CO₂ be in 2025?

The analysis is framed in terms of total emissions (fossil fuel plus land use) rather than fossil fuel alone, because the total is what plateaued. Fossil emissions actually rose about 9.5% over 2014–2025, but land-use emissions fell from ~6.3 to ~4.1 GtCO₂/yr, leaving the total roughly flat. The pre-plateau growth rate is fit over 2000–2013, the decade of steady growth immediately before the plateau (2.23%/yr); emissions are extrapolated forward from 2013 and the resulting concentration change is computed with a 10,000-member Monte Carlo over growth-rate, IRF, and emissions uncertainty.

## Results

| Quantity (2025) | Value |
| --- | --- |
| Observed CO₂ | 425.7 ppm (NOAA GML) |
| Counterfactual CO₂, no plateau | 433.7 ppm (5–95%: 430.4–437.4) |
| Difference avoided by the plateau | +8.1 ppm (5–95%: +4.7 to +11.7) |

So atmospheric CO₂ is roughly 8 ppm lower in 2025 than it would have been had emissions continued on their 2000–2013 trajectory. Across alternative fit windows and functional forms the estimate ranges 5.2–8.0 ppm; the 2000–2013 window used here sits at the upper end because it excludes the slower-growing late 1990s. A fossil-only variant (holding land use at observed values) gives 5.8 ppm.

![Total CO₂ emissions: observed versus counterfactual](emissions_panel.png)

![Atmospheric CO₂: observed versus counterfactual](atmospheric_co2_panel.png)

Placed on the full Mauna Loa record (the seasonal cycle is assumed identical between the two worlds):

![Keeling curve, observed versus counterfactual](seasonal_overlay_full.png)

## What's driving it: fossil fuel versus land use

Because the carbon-cycle model is linear, the avoided growth splits cleanly into the parts contributed by fossil-fuel and land-use emissions, each measured against its own 2000–2013 trend. About 78% (6.5 ppm) comes from fossil fuel, which grew at 2.61%/yr over 2000–2013 and then slowed; the remaining 22% (1.8 ppm) comes from land use, which was roughly flat over 2000–2013 and then fell by about a third.

![Fossil versus land-use attribution of the avoided growth](decompose_fossil_luc.png)

The additive split totals 8.3 ppm, marginally above the 8.1 ppm headline because the two components are extrapolated separately rather than as a single total trend; `co2_counterfactual_methodology.md` (Sec. 9) explains why and shows the 78/22 split is robust to it.

## Validation: do observed emissions explain observed CO₂?

The counterfactual above uses the IRF in perturbation mode, differencing two emission worlds so that the background cancels. As a separate consistency check, the same model is run in absolute mode: driven by observed emissions and anchored to observed CO₂ in 2011–2013, it reproduces the observed Keeling curve to within about 3 ppm over 2013–2025, with the observations inside the model's uncertainty band throughout.

The residual sign is informative. The model runs slightly high, not low, and the Joos IRF is known to slightly under-predict the airborne response of a perturbation. A structurally conservative model that still predicts more airborne CO₂ than observed is the opposite of what a weakening sink would produce. There is no sign of a change in sink behaviour or other large unaccounted factor over the period.

![Observed CO₂ versus model driven by observed emissions](reconstruction_keeling.png)

The same point in the standard framing: the observed airborne fraction (atmospheric growth divided by total emissions) shows no statistically significant recent trend, so the sinks have continued to scale with emissions.

![Observed airborne fraction over time](reconstruction_airborne_fraction.png)

## How it works

Counterfactual: fit `ln(total emissions) = α + β·t` over 2000–2013, anchor at the observed 2013 value so both worlds share reality through 2013, and extrapolate forward at rate β. Convolve the emission difference with the Joos (2013) IRF to get the concentration difference in ppm, add it to observed CO₂, and propagate uncertainty with a 10,000-member Monte Carlo.

Validation: convolve the full observed emission history with the IRF to reconstruct the absolute concentration, fix the integration constant by anchoring to observed CO₂ in 2011–2013, and compare against the Mauna Loa record.

Full inputs, equations, uncertainty treatment, and caveats are documented here:

- [`co2_counterfactual_methodology.md`](co2_counterfactual_methodology.md) — the counterfactual analysis
- [`co2_reconstruction_methodology.md`](co2_reconstruction_methodology.md) — the validation / stable-sink test

## Repository contents

```
Scripts (run in order)
  build_counterfactual.py        load GCB, fit 2000-2013 growth, build counterfactual emissions
  run_irf_montecarlo.py          Joos IRF + 10,000-member Monte Carlo
  plot_co2_panels.py             emissions / atmospheric CO2 / delta-ppm figures
  plot_seasonal_overlay.py       Keeling-curve overlay (monthly Mauna Loa)
  sensitivity_start_window.py    sensitivity to fit window, functional form, target
  decompose_fossil_luc.py        attribution: fossil vs land-use share of avoided growth
  reconstruct_observed.py        validation: observed emissions -> observed CO2

Methodology
  co2_counterfactual_methodology.md
  co2_reconstruction_methodology.md

Vendored inputs
  gcb_loaded.csv                 tidy Global Carbon Budget 2025 series
  noaa_co2_annmean_gl.csv        NOAA global annual mean CO2
  Data/co2_annmean_gl.txt        NOAA annual cache
  Data/co2_mm_mlo.txt            NOAA Mauna Loa monthly cache

Outputs (committed)
  counterfactual_emissions_central.csv, counterfactual_emissions.csv,
  counterfactual_co2_summary.csv, sensitivity_summary.csv,
  decompose_fossil_luc.csv, observed_reconstruction.csv, growth_fit.json
  *.png figures

Generated, git-ignored (regenerated by the pipeline)
  counterfactual_co2_ensemble.csv   full 10,000-member ensemble
  irf_calibration.csv               Monte Carlo IRF diagnostic
  counterfactual_co2_monthly.csv    monthly overlay series
```

## Reproduce

Requires Python 3 with `numpy`, `pandas`, `matplotlib`, and `openpyxl`.

The tidy Global Carbon Budget series and the NOAA caches are vendored here, so the analysis runs end to end from `run_irf_montecarlo.py` onward with no external files or network:

```bash
python run_irf_montecarlo.py
python plot_co2_panels.py
python plot_seasonal_overlay.py
python sensitivity_start_window.py
python decompose_fossil_luc.py
python reconstruct_observed.py
```

The first step, `build_counterfactual.py`, regenerates `gcb_loaded.csv` from the Global Carbon Budget 2025 "Media" workbook, which is not redistributed here — download it from the [Global Carbon Project](https://globalcarbonbudget.org/) and set its path at the top of the script. All outputs are deterministic (seed `20260520`).

## Caveats

- The Joos IRF is linearised around present-day CO₂; at this perturbation size (~8–11 ppm) the bias is about 1–3% low, so the central estimate is a slight lower bound.
- Carbon-climate feedback is not modelled (under ~0.5 ppm by 2025).
- The counterfactual extrapolates the whole total, so the post-2014 land-use decline is among the changes it reverses; the fossil-only cross-check is in the sensitivity table.
- The 2000–2013 window gives the steepest of the fit windows tried, placing the +8.1 ppm estimate at the upper end of the 5.2–8.0 ppm range.
- 2025 GCB and NOAA values are preliminary projections.

The methodology documents carry the complete caveat lists.

## References

- Friedlingstein, P. et al. (2025). Global Carbon Budget 2025. *Earth System Science Data*.
- Joos, F. et al. (2013). Carbon dioxide and climate impulse response functions for the computation of greenhouse gas metrics: a multi-model analysis. *Atmospheric Chemistry and Physics* 13, 2793–2825.
- NOAA Global Monitoring Laboratory, annual global mean CO₂: https://gml.noaa.gov/ccgg/trends/global.html
