"""
Step 4-6 of the CO2 counterfactual pipeline.

Convolves the counterfactual emission perturbation Delta_e(t) =
CF_total(t) - observed_total(t) with the Joos et al. (2013) multi-exponential
CO2 impulse response function to get the implied perturbation to atmospheric
CO2 (ppm). Adds that to NOAA GML observed CO2 to get the counterfactual
trajectory. The counterfactual extrapolates TOTAL emissions (FF + LUC) at the
1995-2013 pre-plateau growth rate, anchored at the observed 2013 total.

Monte Carlo (N=10,000) over:
    - growth rate beta (parameter + residual variance from the 1995-2013 total fit)
    - Joos IRF parameters: a0 perturbed, a1..a3 renormalized to keep sum=1;
      tau_1, tau_2 perturbed. Spreads are calibrated to roughly reproduce
      the multi-model spread of 100-yr time-integrated IRF reported in
      Joos et al. 2013 Table 4 (5-95% range 39.5-65.2 yr).
    - GCB emissions common-mode multiplicative factor F ~ N(1, 0.05), applied to
      both the counterfactual and observed total (preserves the GCB systematic
      uncertainty without spurious year-to-year independence). As a common-mode
      multiplier it largely cancels in Delta_e, contributing <0.1 ppm to the
      2025 spread (see co2_counterfactual_methodology.md).

Note: no per-year stochastic residual noise is added to the counterfactual
trajectory (this would be the OLS *prediction* residual). The question is about
the expected counterfactual, not one noisy realization; the slope posterior
already carries the residual variance via sigma_resid^2 / n. See the inline
comment below and the methodology doc.

Outputs:
    counterfactual_co2_summary.csv     - year-level summary
    counterfactual_emissions.csv       - year, observed, cf mean/p05/p50/p95
    counterfactual_co2_ensemble.csv    - headerless: year + N member columns
    irf_calibration.csv                - diagnostic: simulated iIRF(100) spread
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).parent
N_MEMBERS = 10_000
SEED = 20260520

GTCO2_PER_GTC = 44.0 / 12.0
GTC_PER_PPM = 2.123  # Joos et al. 2013

# Joos et al. 2013 Table 5 multi-model mean IRF parameters
JOOS_MEAN = {
    "a0": 0.2173,
    "a1": 0.2240, "tau1": 394.4,
    "a2": 0.2824, "tau2": 36.54,
    "a3": 0.2763, "tau3": 4.304,
}

# Calibrated spreads. Targets Joos 2013 Table 4 iIRF(100) 5-95% range (39.5, 65.2 yr)
# centered on 52.4 yr (half-width ~12.85 yr). Sensitivity diiRF(100)/da0 = 100 yr;
# diiRF(100)/dtau2 ~ 0.65 at central params. SIGMA_A0=0.060 alone gives ~+/-10 yr
# at 1.645sigma; adding tau2/tau1 dispersion fills the rest of the spread.
SIGMA_A0 = 0.060
SIGMA_TAU1 = 80.0
SIGMA_TAU2 = 12.0


def joos_irf(t: np.ndarray, params: dict) -> np.ndarray:
    """R(t) = a0 + sum_i a_i * exp(-t/tau_i), valid for t >= 0."""
    return (
        params["a0"]
        + params["a1"] * np.exp(-t / params["tau1"])
        + params["a2"] * np.exp(-t / params["tau2"])
        + params["a3"] * np.exp(-t / params["tau3"])
    )


def time_integrated_irf(params: dict, horizon: float) -> float:
    """Integral of R(t) from 0 to horizon (analytic)."""
    return (
        params["a0"] * horizon
        + params["a1"] * params["tau1"] * (1 - np.exp(-horizon / params["tau1"]))
        + params["a2"] * params["tau2"] * (1 - np.exp(-horizon / params["tau2"]))
        + params["a3"] * params["tau3"] * (1 - np.exp(-horizon / params["tau3"]))
    )


def sample_irf_params(rng: np.random.Generator, n: int) -> dict:
    """Sample n IRF parameter sets. Perturb a0, renormalize a1..a3, perturb tau2."""
    a0 = JOOS_MEAN["a0"] + rng.normal(0, SIGMA_A0, n)
    a0 = np.clip(a0, 0.08, 0.40)  # keep physically sensible (always-airborne fraction)
    rest_sum_central = JOOS_MEAN["a1"] + JOOS_MEAN["a2"] + JOOS_MEAN["a3"]
    rest_sum_new = 1.0 - a0
    scale = rest_sum_new / rest_sum_central
    a1 = JOOS_MEAN["a1"] * scale
    a2 = JOOS_MEAN["a2"] * scale
    a3 = JOOS_MEAN["a3"] * scale
    tau1 = np.clip(JOOS_MEAN["tau1"] + rng.normal(0, SIGMA_TAU1, n), 150.0, 700.0)
    tau2 = np.clip(JOOS_MEAN["tau2"] + rng.normal(0, SIGMA_TAU2, n), 10.0, 80.0)
    return {
        "a0": a0,
        "a1": a1,
        "a2": a2,
        "a3": a3,
        "tau1": tau1,
        "tau2": tau2,
        "tau3": np.full(n, JOOS_MEAN["tau3"]),
    }


def convolve_irf(delta_e_gtc: np.ndarray, years: np.ndarray, params: dict) -> np.ndarray:
    """ΔCO2(t) ppm = sum_{s<=t} (delta_e(s)/2.123) * R(t - s + 0.5).

    Half-year offset reflects emissions distributed across the year (Joos convention).
    params is a per-member dict of arrays; returns (n_members, n_years).
    """
    n_years = len(years)
    n_members = len(params["a0"])
    delta_co2 = np.zeros((n_members, n_years))
    delta_ppm_per_yr = delta_e_gtc / GTC_PER_PPM  # 1D over years
    for j, t in enumerate(years):
        lags = (t - years[: j + 1]).astype(float) + 0.5
        # Per-member IRF evaluated at lags: shape (n_members, j+1)
        # R(lag) = a0 + a1*exp(-lag/tau1) + a2*exp(-lag/tau2) + a3*exp(-lag/tau3)
        a0 = params["a0"][:, None]
        a1 = params["a1"][:, None]
        a2 = params["a2"][:, None]
        a3 = params["a3"][:, None]
        tau1 = params["tau1"][:, None]
        tau2 = params["tau2"][:, None]
        tau3 = params["tau3"][:, None]
        L = lags[None, :]
        R = a0 + a1 * np.exp(-L / tau1) + a2 * np.exp(-L / tau2) + a3 * np.exp(-L / tau3)
        delta_co2[:, j] = (R * delta_ppm_per_yr[None, : j + 1]).sum(axis=1)
    return delta_co2


def main():
    rng = np.random.default_rng(SEED)

    # --- load central inputs from build_counterfactual.py ---
    gcb = pd.read_csv(HERE / "gcb_loaded.csv")
    obs_co2 = pd.read_csv(HERE / "noaa_co2_annmean_gl.csv")
    central = pd.read_csv(HERE / "counterfactual_emissions_central.csv")
    fit = json.loads((HERE / "growth_fit.json").read_text())

    cf_years = central["year"].to_numpy()
    n_yrs = len(cf_years)
    obs_total_central = central["observed_total_gtco2"].to_numpy()
    obs_ff_central = central["observed_ff_gtco2"].to_numpy()

    print(f"[mc  ] N = {N_MEMBERS}, seed = {SEED}")

    # --- sample growth-rate posterior ---
    # combine parameter SE with residual SD spread per year of fit window
    beta_sigma = float(np.sqrt(fit["se_beta"] ** 2 + (fit["sigma_resid"] ** 2) / fit["n"]))
    beta_samples = rng.normal(fit["beta"], beta_sigma, N_MEMBERS)

    # CF TOTAL trajectory per member: anchored at OBSERVED 2013 total (the divergence
    # point), growing at sampled beta. Anchoring at observed - rather than the fitted -
    # 2013 value enforces that both worlds share reality through 2013 and diverge at
    # 2014 by construction. NOTE: the total-emissions slope posterior is wider than the
    # fossil-only one (5-95% ~0.9-2.9 %/yr) and its extreme lower tail admits near-zero
    # growth draws. Because the observed total *rose* slightly into 2014-2015 before
    # plateauing, those few draws can sit just below observed in the early years, so
    # ~0.1% of members carry a small negative dCO2 tail. We do NOT clip it (that would
    # bias the mean); the central estimate and p05-p95 band are unaffected. See the
    # methodology doc.
    obs_total_2013 = float(fit["anchor_observed_total_gtco2"])
    yr_offsets = cf_years - 2013
    cf_total = obs_total_2013 * np.exp(beta_samples[:, None] * yr_offsets[None, :])  # (N, n_yrs)

    # NOTE: we deliberately do NOT add per-year stochastic residual noise to the
    # counterfactual. That term would represent an independent draw of year-to-year
    # scatter (the "+1" OLS prediction residual). The user's question is about the
    # *expected* counterfactual, not a single noisy realization, so adding such
    # noise can let CF emissions randomly fall below observed in early years and
    # produce nonsensical negative ΔCO2 in some MC members. Slope uncertainty
    # (beta_sigma above) already incorporates the residual variance via sigma_r^2/n.

    # --- common-mode multiplicative emissions factor (GCB systematic uncertainty) ---
    # Applied identically to both worlds, so it scales the perturbation Delta_e =
    # F * (cf_total_central - obs_total_central) and largely cancels. The GCB total
    # systematic is somewhat larger than 5% (LUC is poorly constrained), but because
    # F is common-mode the absolute LUC uncertainty cancels out of Delta_e and the
    # term contributes <0.1 ppm to the 2025 spread either way; we keep 5%.
    em_factor = rng.normal(1.0, 0.05, N_MEMBERS)
    em_factor = np.clip(em_factor, 0.7, 1.3)
    cf_total = cf_total * em_factor[:, None]
    obs_total = obs_total_central[None, :] * em_factor[:, None]

    # delta in GtCO2/yr -> GtC/yr
    delta_e_gtc = (cf_total - obs_total) / GTCO2_PER_GTC

    # --- IRF parameter samples ---
    irf_params = sample_irf_params(rng, N_MEMBERS)

    # Diagnostic: distribution of 100-yr time-integrated IRF
    iirf100 = np.array(
        [
            time_integrated_irf(
                {
                    "a0": irf_params["a0"][k],
                    "a1": irf_params["a1"][k],
                    "a2": irf_params["a2"][k],
                    "a3": irf_params["a3"][k],
                    "tau1": irf_params["tau1"][k],
                    "tau2": irf_params["tau2"][k],
                    "tau3": irf_params["tau3"][k],
                },
                100.0,
            )
            for k in range(N_MEMBERS)
        ]
    )
    p05, p50, p95 = np.percentile(iirf100, [5, 50, 95])
    print(
        f"[calib] simulated iIRF(100) = {iirf100.mean():.1f} yr; "
        f"5-95% = ({p05:.1f}, {p95:.1f}) yr "
        f"  [Joos 2013 Table 4: mean 52.4, 5-95% (39.5, 65.2)]"
    )
    pd.DataFrame({"iIRF_100yr": iirf100}).to_csv(
        HERE / "irf_calibration.csv", index=False, float_format="%.3f"
    )

    # --- convolution loop, per member (vectorised inside convolve_irf) ---
    # Convolution does the per-member work in numpy; we feed it the *per-member*
    # delta_e and a single IRF parameter dict at a time would be N=10k loop iterations.
    # Better: vectorise across members via the function signature already supports.
    # But convolve_irf only handles a single delta_e vector. Generalise to batched delta_e:
    delta_ppm_per_yr = delta_e_gtc / GTC_PER_PPM  # (N, n_yrs)
    delta_co2 = np.zeros((N_MEMBERS, n_yrs))
    for j in range(n_yrs):
        lags = (cf_years[j] - cf_years[: j + 1]).astype(float) + 0.5  # (j+1,)
        L = lags[None, :]
        a0 = irf_params["a0"][:, None]
        a1 = irf_params["a1"][:, None]
        a2 = irf_params["a2"][:, None]
        a3 = irf_params["a3"][:, None]
        tau1 = irf_params["tau1"][:, None]
        tau2 = irf_params["tau2"][:, None]
        tau3 = irf_params["tau3"][:, None]
        R = a0 + a1 * np.exp(-L / tau1) + a2 * np.exp(-L / tau2) + a3 * np.exp(-L / tau3)
        delta_co2[:, j] = (R * delta_ppm_per_yr[:, : j + 1]).sum(axis=1)

    # --- observed CO2 lookup (NOAA GML) ---
    obs_lookup = obs_co2.set_index("year")["co2_ppm"]
    obs_co2_yrs = np.array([float(obs_lookup.get(int(y), np.nan)) for y in cf_years])
    if np.isnan(obs_co2_yrs).any():
        missing = cf_years[np.isnan(obs_co2_yrs)]
        raise RuntimeError(f"Missing NOAA CO2 for years: {missing}")

    cf_co2 = obs_co2_yrs[None, :] + delta_co2  # (N, n_yrs)

    # --- summarise ---
    def pct(arr, q):
        return np.percentile(arr, q, axis=0)

    summary = pd.DataFrame(
        {
            "year": cf_years,
            "observed_co2_ppm": obs_co2_yrs,
            "cf_co2_mean": cf_co2.mean(axis=0),
            "cf_co2_p05": pct(cf_co2, 5),
            "cf_co2_p50": pct(cf_co2, 50),
            "cf_co2_p95": pct(cf_co2, 95),
            "cf_co2_sd": cf_co2.std(axis=0, ddof=1),
            "delta_ppm_mean": delta_co2.mean(axis=0),
            "delta_ppm_p05": pct(delta_co2, 5),
            "delta_ppm_p50": pct(delta_co2, 50),
            "delta_ppm_p95": pct(delta_co2, 95),
        }
    )
    summary.to_csv(HERE / "counterfactual_co2_summary.csv", index=False, float_format="%.3f")
    print(f"[save] counterfactual_co2_summary.csv -> {len(summary)} rows")
    print(summary.to_string(index=False, float_format="%.3f"))

    # Emissions summary (counterfactual is on TOTAL emissions; observed FF retained
    # as context so the figure can show FF still rising while total plateaued)
    em_summary = pd.DataFrame(
        {
            "year": cf_years,
            "observed_ff_gtco2": obs_ff_central,
            "observed_total_gtco2": obs_total_central,
            "cf_total_mean": cf_total.mean(axis=0),
            "cf_total_p05": pct(cf_total, 5),
            "cf_total_p50": pct(cf_total, 50),
            "cf_total_p95": pct(cf_total, 95),
        }
    )
    em_summary.to_csv(HERE / "counterfactual_emissions.csv", index=False, float_format="%.3f")
    print(f"[save] counterfactual_emissions.csv -> {len(em_summary)} rows")

    # Ensemble (headerless: year + N member columns)
    ens = np.column_stack([cf_years, cf_co2.T])
    np.savetxt(HERE / "counterfactual_co2_ensemble.csv", ens, fmt="%.4f", delimiter=",")
    print(
        f"[save] counterfactual_co2_ensemble.csv -> "
        f"{ens.shape[0]} rows x {ens.shape[1]} cols"
    )

    print()
    print(
        f"[head] 2025 counterfactual CO2: "
        f"{summary.loc[summary.year == 2025, 'cf_co2_mean'].iloc[0]:.2f} ppm "
        f"(p05-p95: "
        f"{summary.loc[summary.year == 2025, 'cf_co2_p05'].iloc[0]:.2f} - "
        f"{summary.loc[summary.year == 2025, 'cf_co2_p95'].iloc[0]:.2f})"
    )
    print(
        f"[head] 2025 observed CO2:        "
        f"{summary.loc[summary.year == 2025, 'observed_co2_ppm'].iloc[0]:.2f} ppm"
    )
    print(
        f"[head] 2025 Delta:               "
        f"{summary.loc[summary.year == 2025, 'delta_ppm_mean'].iloc[0]:.2f} ppm "
        f"(p05-p95: "
        f"{summary.loc[summary.year == 2025, 'delta_ppm_p05'].iloc[0]:.2f} - "
        f"{summary.loc[summary.year == 2025, 'delta_ppm_p95'].iloc[0]:.2f})"
    )


if __name__ == "__main__":
    main()
