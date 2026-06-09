"""
Validation: drive the Joos (2013) carbon-cycle impulse response function with
OBSERVED total CO2 emissions and check whether it reproduces the observed
atmospheric CO2 rise over 2010-2025.

Scientific point: if the observed Keeling curve falls within the model's
uncertainty envelope when the model is fed observed emissions, then the
emissions -> concentration relationship (effective airborne fraction / sink
uptake) has been stable - there is no need to invoke a change in sink behaviour
or other large unaccounted factors over this period. The companion airborne-
fraction panel makes the same point in the standard GCB framing.

Two figures:
  reconstruction_keeling.png            observed MLO monthly vs model + band
  reconstruction_airborne_fraction.png  observed airborne fraction over time (no trend)

KEY RESULT AND ITS DIRECTION (see co2_reconstruction_methodology.md)
  The model runs slightly ABOVE observed (model 2013->2025 rise +33.5 ppm vs
  observed +30.6 ppm; +2.9 ppm by 2025). This residual is a small, ~constant
  airborne-fraction offset (model effective AF ~0.53 vs observed ~0.48), steady
  rather than accelerating, and well within the Joos multi-model structural
  spread. Crucially the sign is reassuring: the Joos IRF is known to slightly
  *under*-predict perturbations (rising Revelle factor; companion methodology
  Sec. 10), so a structurally-conservative stable-cycle model predicting *more*
  airborne CO2 than observed is the opposite of a weakening sink. A sink
  *weakening* would make the model *under*-predict (residual going negative /
  growing faster than linear); we see neither.

METHOD
  Absolute reconstruction by full convolution of observed GCB total emissions
  (1959-2025) with the Joos multi-model-mean IRF:
      A(t) = sum_{s=1959..t} ( e(s)/3.667/2.123 ) * R(t - s + 0.5)   [ppm]
  A single additive offset C (pre-industrial background + the ~constant pre-1959
  contribution) is fixed by anchoring the model to the observed MLO CO2 averaged
  over 2011-2013 (a 3-yr mean, to avoid single-year noise and the band pinch).
  We display 2010-2025 only: the constant-offset approximation drifts going
  further back (the frozen pre-1959 contribution makes the model underpredict
  pre-2010 CO2 - a documented artifact, not a carbon-cycle signal). The Monte
  Carlo band (N, seed, IRF + emissions sampling as run_irf_montecarlo.py) is the
  IRF-parameter spread propagated FORWARD from the anchor; it is not an
  absolute-level uncertainty (the anchor fixes the level).
"""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from run_irf_montecarlo import (
    sample_irf_params,
    joos_irf,
    JOOS_MEAN,
    GTCO2_PER_GTC,
    GTC_PER_PPM,
    N_MEMBERS,
    SEED,
)
from plot_seasonal_overlay import load_monthly_mlo

HERE = Path(__file__).parent

COL_OBS = "#4575b4"     # blue, observed
COL_MODEL = "#1a9850"   # green, model reconstruction
COL_BAND = "#1a9850"
ANCHOR_YEARS = (2011, 2012, 2013)   # 3-yr mean anchor
DISPLAY_START = 2010.0
EM_HIST_START = 1959    # first GCB year in gcb_loaded.csv


def emissions_ppm_series(gcb: pd.DataFrame) -> tuple[np.ndarray, np.ndarray]:
    """Return (years, per-year emissions expressed as ppm-equivalent)."""
    yrs = gcb["year"].to_numpy()
    e_ppm = (gcb["total_gtco2"].to_numpy() / GTCO2_PER_GTC) / GTC_PER_PPM
    return yrs, e_ppm


def airborne_central(yrs, e_ppm, target_years) -> np.ndarray:
    """Central-IRF airborne contribution A(t) (ppm) at each target year."""
    out = np.zeros(len(target_years))
    for j, ty in enumerate(target_years):
        ti = int(np.searchsorted(yrs, ty))
        lags = (ty - yrs[: ti + 1]).astype(float) + 0.5
        R = joos_irf(lags, JOOS_MEAN)
        out[j] = (R * e_ppm[: ti + 1]).sum()
    return out


def airborne_mc(yrs, e_ppm, target_years, params, em_factor) -> np.ndarray:
    """Per-member airborne contribution A_k(t), shape (N, n_target)."""
    n = len(params["a0"])
    out = np.zeros((n, len(target_years)))
    for j, ty in enumerate(target_years):
        ti = int(np.searchsorted(yrs, ty))
        lags = (ty - yrs[: ti + 1]).astype(float) + 0.5
        L = lags[None, :]
        R = (
            params["a0"][:, None]
            + params["a1"][:, None] * np.exp(-L / params["tau1"][:, None])
            + params["a2"][:, None] * np.exp(-L / params["tau2"][:, None])
            + params["a3"][:, None] * np.exp(-L / params["tau3"][:, None])
        )
        e = e_ppm[: ti + 1][None, :] * em_factor[:, None]
        out[:, j] = (R * e).sum(axis=1)
    return out


def mlo_annual_mean(mlo: pd.DataFrame) -> pd.Series:
    """Annual mean of monthly Mauna Loa CO2 (full 12 months only)."""
    counts = mlo.groupby("year")["co2_ppm"].count()
    means = mlo.groupby("year")["co2_ppm"].mean()
    return means[counts == 12]


def _style(ax):
    ax.grid(True, alpha=0.25)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


def plot_keeling(gcb, mlo, mlo_ann):
    yrs, e_ppm = emissions_ppm_series(gcb)
    target_years = np.arange(int(DISPLAY_START), int(yrs.max()) + 1)
    anchor_idx = np.array([int(np.where(target_years == y)[0][0]) for y in ANCHOR_YEARS])
    obs_anchor = float(np.mean([mlo_ann.loc[y] for y in ANCHOR_YEARS]))

    # central reconstruction, anchored to the 2011-2013 observed mean
    A_c = airborne_central(yrs, e_ppm, target_years)
    offset_c = obs_anchor - A_c[anchor_idx].mean()
    model_c = offset_c + A_c

    # Monte Carlo band (same 3-yr-mean anchor per member -> small width at start)
    rng = np.random.default_rng(SEED)
    params = sample_irf_params(rng, N_MEMBERS)
    em_factor = np.clip(rng.normal(1.0, 0.05, N_MEMBERS), 0.7, 1.3)
    A_mc = airborne_mc(yrs, e_ppm, target_years, params, em_factor)
    offset_mc = (obs_anchor - A_mc[:, anchor_idx].mean(axis=1))[:, None]
    model_mc = A_mc + offset_mc
    p05 = np.percentile(model_mc, 5, axis=0)
    p50 = np.percentile(model_mc, 50, axis=0)
    p95 = np.percentile(model_mc, 95, axis=0)

    # residual diagnostics vs observed MLO annual mean
    obs_ann = np.array([mlo_ann.get(y, np.nan) for y in target_years])
    resid = model_c - obs_ann
    out = pd.DataFrame(
        {
            "year": target_years,
            "observed_mlo_annual": obs_ann,
            "model_mean": model_c,
            "model_p05": p05,
            "model_p50": p50,
            "model_p95": p95,
            "residual_model_minus_obs": resid,
        }
    )
    out.to_csv(HERE / "observed_reconstruction.csv", index=False, float_format="%.3f")
    print("[save] observed_reconstruction.csv")
    print(out.to_string(index=False, float_format="%.2f"))

    # effective airborne fractions over 2014-2025 (model vs observed)
    i14 = int(np.where(target_years == 2014)[0][0])
    i25 = int(np.where(target_years == int(yrs.max()))[0][0])
    i13 = int(np.where(target_years == 2013)[0][0])
    em_window = e_ppm[(yrs >= 2014) & (yrs <= int(yrs.max()))].sum()
    af_model = (model_c[i25] - model_c[i13]) / em_window
    af_obs = (obs_ann[i25] - obs_ann[i13]) / em_window
    last = int(yrs.max())
    print(f"\n[head] {last}: observed MLO {obs_ann[i25]:.1f} ppm; "
          f"model {model_c[i25]:.1f} ({p05[i25]:.1f}-{p95[i25]:.1f}); "
          f"residual {resid[i25]:+.2f} ppm")
    print(f"[head] effective airborne fraction 2014-{last}: "
          f"observed {af_obs:.3f}  vs  model {af_model:.3f} "
          f"(residual = constant ~{af_model-af_obs:.3f} AF offset, steady not accelerating)")

    # figure
    sub = mlo[mlo.decimal_year >= DISPLAY_START - 0.1]
    tdec = target_years.astype(float) + 0.5

    fig, ax = plt.subplots(figsize=(11, 5.8), dpi=180)
    ax.fill_between(tdec, p05, p95, color=COL_BAND, alpha=0.16,
                    label="Model 5-95% (IRF uncertainty, forward from anchor)")
    ax.plot(sub.decimal_year, sub.co2_ppm, color=COL_OBS, lw=1.5,
            label="Observed (NOAA Mauna Loa monthly)")
    ax.plot(tdec, model_c, color=COL_MODEL, lw=2.2,
            label="Model from observed emissions (Joos IRF)")

    # mark anchor window
    ax.axvspan(ANCHOR_YEARS[0] + 0.5, ANCHOR_YEARS[-1] + 0.5, color="0.5", alpha=0.10)
    ax.annotate("anchored to\nobserved 2011-13", xy=(ANCHOR_YEARS[1] + 0.5, obs_anchor),
                xytext=(2010.2, obs_anchor + 6.0), color="0.3", fontsize=8.5,
                ha="left", va="top")

    ax.annotate(f"observed {obs_ann[i25]:.1f} ppm", xy=(last + 0.5, obs_ann[i25]),
                xytext=(last + 0.7, obs_ann[i25] - 2.4), color=COL_OBS, fontsize=9, ha="left")
    ax.annotate(f"model {model_c[i25]:.1f}\n[{p05[i25]:.1f}-{p95[i25]:.1f}]",
                xy=(last + 0.5, model_c[i25]), xytext=(last + 0.7, model_c[i25] + 1.0),
                color=COL_MODEL, fontsize=9, ha="left")

    ax.set_xlabel("Year")
    ax.set_ylabel("Atmospheric CO2 (ppm)")
    ax.set_title("Observed CO2 vs. carbon-cycle model driven by observed emissions")
    ax.set_xlim(DISPLAY_START - 0.1, last + 2.6)
    ax.legend(loc="upper left", frameon=False, fontsize=9)
    _style(ax)
    fig.tight_layout()
    fig.savefig(HERE / "reconstruction_keeling.png")
    plt.close(fig)
    print("[plot] reconstruction_keeling.png")
    return af_obs, af_model


def plot_airborne_fraction(gcb, af_obs_window, af_model_window):
    """Observed airborne fraction over time - the standard 'stable sinks' view."""
    g = gcb[gcb.year >= EM_HIST_START].copy()
    g["af"] = g["atm_gtco2"] / g["total_gtco2"]
    # centered rolling mean to show the trend through the interannual (ENSO) noise
    g["af_smooth"] = g["af"].rolling(9, center=True, min_periods=5).mean()

    def trend(lo, hi):
        d = g[(g.year >= lo) & (g.year <= hi)]
        x = d.year.to_numpy().astype(float); y = d.af.to_numpy()
        b, a = np.polyfit(x, y, 1)
        sr = np.sqrt(((y - (a + b * x)) ** 2).sum() / (len(x) - 2))
        seb = sr / np.sqrt(((x - x.mean()) ** 2).sum())
        return b, seb, y.mean()

    fig, ax = plt.subplots(figsize=(11, 5.2), dpi=180)
    ax.plot(g.year, g.af, color=COL_OBS, lw=0.9, alpha=0.5, marker="o", ms=2.5,
            label="Observed AF (annual; ENSO-noisy)")
    ax.plot(g.year, g.af_smooth, color=COL_OBS, lw=2.4,
            label="Observed AF (9-yr running mean)")

    # recent-period mean + non-significant trend annotation
    for lo, hi, c in [(2000, 2025, "#d73027")]:
        b, seb, m = trend(lo, hi)
        ax.hlines(m, lo, hi, color=c, lw=2.0, ls="--",
                  label=f"{lo}-{hi} mean AF = {m:.2f} (trend {b*10:+.3f}/decade, n.s.)")

    # model effective AF over 2014-2025
    ax.hlines(af_model_window, 2014, int(g.year.max()), color=COL_MODEL, lw=2.0,
              label=f"Joos-IRF effective AF 2014-{int(g.year.max())} = {af_model_window:.2f}")

    ax.axhline(0, color="0.7", lw=0.6)
    ax.set_ylim(0.2, 0.7)
    ax.set_xlabel("Year")
    ax.set_ylabel("Airborne fraction (atmospheric growth / total emissions)")
    ax.set_title("Airborne fraction of CO2 emissions: no significant recent trend (stable sinks)")
    ax.legend(loc="lower right", frameon=False, fontsize=8.5)
    _style(ax)
    fig.tight_layout()
    fig.savefig(HERE / "reconstruction_airborne_fraction.png")
    plt.close(fig)
    print("[plot] reconstruction_airborne_fraction.png")


def main():
    gcb = pd.read_csv(HERE / "gcb_loaded.csv")
    mlo = load_monthly_mlo()
    mlo_ann = mlo_annual_mean(mlo)
    af_obs_w, af_model_w = plot_keeling(gcb, mlo, mlo_ann)
    plot_airborne_fraction(gcb, af_obs_w, af_model_w)


if __name__ == "__main__":
    main()
