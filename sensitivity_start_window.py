"""
Step 8: sensitivity of the 2025 counterfactual atmospheric-CO2 perturbation to
several user-relevant choices:

    - pre-plateau fit window: 1990-2009, 1995-2009, 1995-2013 (primary), 2000-2013, 2005-2013
    - functional form: log-linear (exponential) vs linear-in-levels
    - extrapolation target: total emissions (FF+LUC, primary) vs fossil-fuel only

Uses deterministic central trajectories (no Monte Carlo) and the central Joos
multi-model-mean IRF parameters. Produces:

    sensitivity_summary.csv
    sensitivity_deltappm.png
"""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from build_counterfactual import load_gcb, load_observed_co2, fit_loglinear_growth
from run_irf_montecarlo import joos_irf, GTCO2_PER_GTC, GTC_PER_PPM, JOOS_MEAN

HERE = Path(__file__).parent
ANCHOR_YEAR = 2013
CF_YEARS = np.arange(2014, 2026)


def fit_linear_levels(years, values):
    """OLS linear in levels: y = a + b*year."""
    x = years.astype(float)
    y = values.astype(float)
    b, a = np.polyfit(x, y, 1)
    return {"a": float(a), "b": float(b),
            "fit_start_year": int(years.min()), "fit_end_year": int(years.max())}


def cf_loglinear(fit, anchor_year, anchor_obs, cf_years):
    """Anchor at observed value of anchor_year, grow at fitted beta."""
    return anchor_obs * np.exp(fit["beta"] * (cf_years - anchor_year))


def cf_linear(fit_lin, anchor_year, anchor_obs, cf_years):
    """Linear-in-levels: anchor at observed value, grow at fitted absolute slope."""
    return anchor_obs + fit_lin["b"] * (cf_years - anchor_year)


def convolve(delta_total_gtco2, cf_years):
    """Central Joos IRF convolution; emissions in GtCO2/yr -> Delta CO2 ppm trajectory."""
    delta_e_gtc = delta_total_gtco2 / GTCO2_PER_GTC
    delta_ppm_per_yr = delta_e_gtc / GTC_PER_PPM
    out = np.zeros_like(delta_total_gtco2, dtype=float)
    for j in range(len(cf_years)):
        lags = (cf_years[j] - cf_years[: j + 1]).astype(float) + 0.5
        R = joos_irf(lags, JOOS_MEAN)
        out[j] = (R * delta_ppm_per_yr[: j + 1]).sum()
    return out


def run_one(label, cf_total, gcb):
    obs_total = gcb.set_index("year").loc[CF_YEARS, "total_gtco2"].to_numpy()
    delta_em = cf_total - obs_total
    delta_co2 = convolve(delta_em, CF_YEARS)
    return {
        "label": label,
        "cf_total_2025": float(cf_total[-1]),
        "obs_total_2025": float(obs_total[-1]),
        "delta_em_2025": float(delta_em[-1]),
        "delta_ppm_2025": float(delta_co2[-1]),
        "delta_co2_traj": delta_co2,
    }


def main():
    gcb = load_gcb()
    obs_co2 = load_observed_co2()
    luc_obs = gcb.set_index("year").loc[CF_YEARS, "luc_gtco2"].to_numpy()
    obs_ff_2013 = float(gcb.loc[gcb.year == 2013, "ff_gtco2"].iloc[0])
    obs_total_2013 = float(gcb.loc[gcb.year == 2013, "total_gtco2"].iloc[0])

    cases = []

    # 1. log-linear TOTAL, varying fit window (primary = 1995-2013, the full pre-plateau era)
    for fit_start, fit_end in [(1995, 2013), (1995, 2009), (1990, 2009), (2000, 2013), (2005, 2013)]:
        mask = (gcb.year >= fit_start) & (gcb.year <= fit_end)
        fit = fit_loglinear_growth(
            gcb.year[mask].to_numpy(), gcb.total_gtco2[mask].to_numpy()
        )
        cf_total = cf_loglinear(fit, ANCHOR_YEAR, obs_total_2013, CF_YEARS)
        cases.append(
            {
                "result": run_one(
                    f"log-linear TOTAL {fit_start}-{fit_end} (beta={fit['beta']*100:.2f}%/yr)",
                    cf_total,
                    gcb,
                ),
                "is_primary": (fit_start == 2000 and fit_end == 2013),
                "fit": fit,
            }
        )

    # 2. linear-in-levels TOTAL, 1995-2013
    mask = (gcb.year >= 1995) & (gcb.year <= 2013)
    fit_lin = fit_linear_levels(
        gcb.year[mask].to_numpy(), gcb.total_gtco2[mask].to_numpy()
    )
    cf_total_lin = cf_linear(fit_lin, ANCHOR_YEAR, obs_total_2013, CF_YEARS)
    cases.append(
        {
            "result": run_one(
                f"linear-in-levels TOTAL 1995-2013 ({fit_lin['b']:.3f} GtCO2/yr)",
                cf_total_lin,
                gcb,
            ),
            "is_primary": False,
            "fit": fit_lin,
        }
    )

    # 3. log-linear FOSSIL-FUEL only, 1995-2013 (cross-check against the old primary;
    #    LUC held at observed, so CF total = CF fossil + observed LUC)
    mask = (gcb.year >= 1995) & (gcb.year <= 2013)
    fit_ff = fit_loglinear_growth(
        gcb.year[mask].to_numpy(), gcb.ff_gtco2[mask].to_numpy()
    )
    cf_ff = cf_loglinear(fit_ff, ANCHOR_YEAR, obs_ff_2013, CF_YEARS)
    cf_total_ff = cf_ff + luc_obs
    cases.append(
        {
            "result": run_one(
                f"log-linear FF 1995-2013, LUC held (beta={fit_ff['beta']*100:.2f}%/yr)",
                cf_total_ff,
                gcb,
            ),
            "is_primary": False,
            "fit": fit_ff,
        }
    )

    # --- summary table ---
    rows = []
    for c in cases:
        r = c["result"]
        rows.append(
            {
                "specification": r["label"],
                "is_primary": c["is_primary"],
                "cf_total_2025_gtco2": r["cf_total_2025"],
                "observed_total_2025_gtco2": r["obs_total_2025"],
                "delta_emissions_2025_gtco2": r["delta_em_2025"],
                "delta_co2_2025_ppm": r["delta_ppm_2025"],
            }
        )
    df = pd.DataFrame(rows)
    df.to_csv(HERE / "sensitivity_summary.csv", index=False, float_format="%.3f")
    print("[save] sensitivity_summary.csv")
    print(df.to_string(index=False, float_format="%.3f"))

    # --- plot deltaCO2(t) for each specification ---
    fig, ax = plt.subplots(figsize=(10, 5.5), dpi=180)
    palette = ["#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#66a61e", "#e6ab02"]
    for i, c in enumerate(cases):
        r = c["result"]
        ls = "-" if c["is_primary"] else "--"
        lw = 2.4 if c["is_primary"] else 1.4
        ax.plot(
            CF_YEARS, r["delta_co2_traj"],
            color=palette[i % len(palette)], ls=ls, lw=lw,
            label=r["label"] + (" [primary]" if c["is_primary"] else ""),
        )
    ax.axhline(0, color="0.4", lw=0.7)
    ax.set_xlabel("Year")
    ax.set_ylabel("Delta CO2: counterfactual - observed (ppm)")
    ax.set_title("Sensitivity of counterfactual CO2 perturbation to fit window / functional form")
    ax.grid(True, alpha=0.25)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(loc="upper left", frameon=False, fontsize=8.5)
    fig.tight_layout()
    fig.savefig(HERE / "sensitivity_deltappm.png")
    plt.close(fig)
    print("[plot] sensitivity_deltappm.png")


if __name__ == "__main__":
    main()
