"""
Attribution: how much of the avoided atmospheric-CO2 growth (counterfactual minus
observed, through the latest year) comes from fossil-fuel vs land-use (LUC)
emissions deviating from their respective 2000-2013 trends.

Because the Joos (2013) IRF is linear in emissions, the avoided concentration
growth decomposes additively: extrapolate fossil and LUC each at its own
2000-2013 log-linear trend, take each component's emission deviation from
observed, convolve each separately with the central Joos IRF, and sum. This is a
central (multi-model-mean) decomposition, no Monte Carlo. See
co2_counterfactual_methodology.md Sec. 9.

Outputs:
  decompose_fossil_luc.csv   annual avoided emissions + avoided ppm, by component
  decompose_fossil_luc.png   stacked-area figure
"""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from build_counterfactual import fit_loglinear_growth
from run_irf_montecarlo import joos_irf, JOOS_MEAN, GTCO2_PER_GTC, GTC_PER_PPM

HERE = Path(__file__).resolve().parent
FIT_START, FIT_END, ANCHOR = 2000, 2013, 2013
COL_FF = "#5b5b5b"     # charcoal - fossil
COL_LUC = "#1a9850"    # green - land use
COL_TOT = "#222222"


def main():
    gcb = pd.read_csv(HERE / "gcb_loaded.csv")
    cf_years = np.arange(2014, int(gcb.year.max()) + 1)
    gi = gcb.set_index("year")

    def fit_comp(col):
        m = (gcb.year >= FIT_START) & (gcb.year <= FIT_END)
        return fit_loglinear_growth(gcb.year[m].to_numpy(), gcb[col][m].to_numpy())

    fit_ff = fit_comp("ff_gtco2")
    fit_luc = fit_comp("luc_gtco2")
    print(f"[fit] fossil 2000-2013 = {fit_ff['beta']*100:+.2f} %/yr ; "
          f"LUC 2000-2013 = {fit_luc['beta']*100:+.2f} %/yr")

    obs_ff = gi.loc[cf_years, "ff_gtco2"].to_numpy()
    obs_luc = gi.loc[cf_years, "luc_gtco2"].to_numpy()
    cf_ff = float(gi.loc[2013, "ff_gtco2"]) * np.exp(fit_ff["beta"] * (cf_years - ANCHOR))
    cf_luc = float(gi.loc[2013, "luc_gtco2"]) * np.exp(fit_luc["beta"] * (cf_years - ANCHOR))
    de_ff = cf_ff - obs_ff      # avoided fossil emissions (GtCO2/yr)
    de_luc = cf_luc - obs_luc   # avoided LUC emissions (GtCO2/yr)

    def convolve(de_gtco2):
        de_ppm = (de_gtco2 / GTCO2_PER_GTC) / GTC_PER_PPM
        out = np.zeros(len(cf_years))
        for j in range(len(cf_years)):
            lags = (cf_years[j] - cf_years[: j + 1]).astype(float) + 0.5
            out[j] = (joos_irf(lags, JOOS_MEAN) * de_ppm[: j + 1]).sum()
        return out

    dco2_ff = convolve(de_ff)
    dco2_luc = convolve(de_luc)
    dco2_tot = dco2_ff + dco2_luc

    df = pd.DataFrame({
        "year": cf_years,
        "avoided_emis_fossil_gtco2": de_ff,
        "avoided_emis_luc_gtco2": de_luc,
        "avoided_co2_fossil_ppm": dco2_ff,
        "avoided_co2_luc_ppm": dco2_luc,
        "avoided_co2_total_ppm": dco2_tot,
    })
    df.to_csv(HERE / "decompose_fossil_luc.csv", index=False, float_format="%.3f")
    print("[save] decompose_fossil_luc.csv")
    f25, l25, t25 = dco2_ff[-1], dco2_luc[-1], dco2_tot[-1]
    print(f"[head] {cf_years[-1]} avoided CO2: fossil {f25:.2f} ppm ({100*f25/t25:.0f}%), "
          f"LUC {l25:.2f} ppm ({100*l25/t25:.0f}%), total {t25:.2f} ppm")

    # ---- stacked-area figure ----
    fig, ax = plt.subplots(figsize=(10, 5.8), dpi=180)
    ax.fill_between(cf_years, 0, dco2_ff, color=COL_FF, alpha=0.85,
                    label="Fossil fuel below 2000-2013 trend")
    ax.fill_between(cf_years, dco2_ff, dco2_tot, color=COL_LUC, alpha=0.85,
                    label="Land use below 2000-2013 trend")
    ax.plot(cf_years, dco2_tot, color=COL_TOT, lw=1.6)

    ax.annotate(
        f"{cf_years[-1]} total: {t25:.1f} ppm avoided\n"
        f"  fossil {f25:.1f} ppm ({100*f25/t25:.0f}%)\n"
        f"  land use {l25:.1f} ppm ({100*l25/t25:.0f}%)",
        xy=(cf_years[-1], t25), xytext=(2016.2, t25 * 0.92),
        fontsize=10, va="top",
        bbox=dict(boxstyle="round,pad=0.4", fc="white", ec="0.7", alpha=0.9),
    )

    ax.set_xlabel("Year")
    ax.set_ylabel("Avoided atmospheric CO2 (ppm): counterfactual - observed")
    ax.set_title("Sources of avoided CO2 growth: fossil vs land-use deviations from 2000-2013 trends")
    ax.set_xlim(2014, cf_years[-1])
    ax.set_ylim(0, t25 * 1.12)
    ax.legend(loc="upper left", frameon=False, fontsize=9.5)
    ax.grid(True, alpha=0.25)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    fig.tight_layout()
    fig.savefig(HERE / "decompose_fossil_luc.png")
    plt.close(fig)
    print("[plot] decompose_fossil_luc.png")


if __name__ == "__main__":
    main()
