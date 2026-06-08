"""
Step 7 of the pipeline: produce the three headline figures.

  emissions_panel.png        Total CO2 emissions (FF+LUC), observed vs CF + band
  atmospheric_co2_panel.png  NOAA observed vs CF atmospheric CO2 + band
  delta_ppm_panel.png        Delta(CF - observed) ppm with fan band
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).parent

COL_OBS = "#4575b4"     # blue
COL_CF = "#d73027"      # red
COL_FIT = "#000000"     # dotted reference trend
COL_BAND = "#d73027"    # red, low alpha for fan band
FIGSIZE = (10, 5.5)
DPI = 180


def _style(ax):
    ax.grid(True, alpha=0.25)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


def plot_emissions():
    gcb = pd.read_csv(HERE / "gcb_loaded.csv")
    em = pd.read_csv(HERE / "counterfactual_emissions.csv")
    fit = json.loads((HERE / "growth_fit.json").read_text())
    fs, fe = int(fit["fit_start_year"]), int(fit["fit_end_year"])

    fig, ax = plt.subplots(figsize=FIGSIZE, dpi=DPI)
    h = gcb[(gcb.year >= 1990) & (gcb.year <= 2025)]
    ax.plot(h.year, h.total_gtco2, color=COL_OBS, lw=2.0,
            label="Observed total (fossil + land use), GCB 2025")

    # CF total line + band (covers 2014-2025)
    ax.plot(em.year, em.cf_total_mean, color=COL_CF, lw=2.0,
            label=f"Counterfactual total ({fs}-{fe} growth)")
    ax.fill_between(em.year, em.cf_total_p05, em.cf_total_p95, color=COL_BAND, alpha=0.18,
                    label="Counterfactual 5-95% band")

    # Fitted total trend over its window, extrapolated through 2025 as reference
    yrs_trend = np.arange(fs, 2026)
    trend = np.exp(fit["alpha"] + fit["beta"] * yrs_trend)
    ax.plot(yrs_trend, trend, color=COL_FIT, lw=1.0, ls=":", alpha=0.55,
            label=f"{fs}-{fe} log-linear fit ({fit['beta']*100:.2f}% / yr)")

    ax.axvline(2014, color="0.25", lw=0.9, ls="--", alpha=0.7)
    ax.text(2014.15, ax.get_ylim()[0] + 0.15 * (ax.get_ylim()[1] - ax.get_ylim()[0]),
            "counterfactual\ndiverges (2014)", color="0.25", fontsize=8.5, va="bottom")
    ax.set_xlabel("Year")
    ax.set_ylabel("Global CO2 emissions (GtCO2 / yr)")
    ax.set_title(f"Counterfactual total CO2 emissions: what if the {fs}-{fe} growth had continued?")
    ax.set_xlim(1990, 2026)
    ax.legend(loc="upper left", frameon=False, fontsize=9)
    _style(ax)
    fig.tight_layout()
    out = HERE / "emissions_panel.png"
    fig.savefig(out)
    plt.close(fig)
    print(f"[plot] {out.name}")


def plot_atmospheric_co2():
    s = pd.read_csv(HERE / "counterfactual_co2_summary.csv")
    fig, ax = plt.subplots(figsize=FIGSIZE, dpi=DPI)
    ax.plot(s.year, s.observed_co2_ppm, color=COL_OBS, lw=2.0, marker="o", ms=4,
            label="Observed (NOAA GML)")
    ax.plot(s.year, s.cf_co2_mean, color=COL_CF, lw=2.0, marker="o", ms=4,
            label="Counterfactual (mean)")
    ax.fill_between(s.year, s.cf_co2_p05, s.cf_co2_p95, color=COL_BAND, alpha=0.18,
                    label="Counterfactual 5-95% band")

    obs2025 = float(s.loc[s.year == 2025, "observed_co2_ppm"].iloc[0])
    cf2025_mean = float(s.loc[s.year == 2025, "cf_co2_mean"].iloc[0])
    cf2025_p05 = float(s.loc[s.year == 2025, "cf_co2_p05"].iloc[0])
    cf2025_p95 = float(s.loc[s.year == 2025, "cf_co2_p95"].iloc[0])
    ax.annotate(f"{obs2025:.1f} ppm", xy=(2025, obs2025), xytext=(2025.1, obs2025 - 1.5),
                color=COL_OBS, fontsize=9, ha="left")
    ax.annotate(f"{cf2025_mean:.1f} ppm\n[{cf2025_p05:.1f}-{cf2025_p95:.1f}]",
                xy=(2025, cf2025_mean), xytext=(2025.1, cf2025_mean + 0.5),
                color=COL_CF, fontsize=9, ha="left")

    ax.set_xlabel("Year")
    ax.set_ylabel("Atmospheric CO2 (ppm)")
    ax.set_title("Atmospheric CO2: observed vs. counterfactual (no 2014-2025 total-emissions plateau)")
    ax.set_xlim(2013.5, 2027)
    ax.legend(loc="upper left", frameon=False, fontsize=9)
    _style(ax)
    fig.tight_layout()
    out = HERE / "atmospheric_co2_panel.png"
    fig.savefig(out)
    plt.close(fig)
    print(f"[plot] {out.name}")


def plot_delta():
    s = pd.read_csv(HERE / "counterfactual_co2_summary.csv")
    fig, ax = plt.subplots(figsize=FIGSIZE, dpi=DPI)
    ax.fill_between(s.year, s.delta_ppm_p05, s.delta_ppm_p95, color=COL_BAND,
                    alpha=0.18, label="5-95% band")
    ax.plot(s.year, s.delta_ppm_mean, color=COL_CF, lw=2.0, marker="o", ms=4,
            label="Mean Delta (CF - observed)")
    ax.axhline(0.0, color="0.4", lw=0.8)

    d2025 = float(s.loc[s.year == 2025, "delta_ppm_mean"].iloc[0])
    d05 = float(s.loc[s.year == 2025, "delta_ppm_p05"].iloc[0])
    d95 = float(s.loc[s.year == 2025, "delta_ppm_p95"].iloc[0])
    ax.annotate(
        f"2025: +{d2025:.1f} ppm\n[{d05:+.1f}, {d95:+.1f}]",
        xy=(2025, d2025), xytext=(2025.05, d2025),
        color=COL_CF, fontsize=10, ha="left", va="center",
    )

    ax.set_xlabel("Year")
    ax.set_ylabel("CO2 difference: counterfactual - observed (ppm)")
    ax.set_title("Atmospheric CO2 perturbation from a no-plateau (total-emissions) counterfactual")
    ax.set_xlim(2013.5, 2027)
    ax.legend(loc="upper left", frameon=False, fontsize=9)
    _style(ax)
    fig.tight_layout()
    out = HERE / "delta_ppm_panel.png"
    fig.savefig(out)
    plt.close(fig)
    print(f"[plot] {out.name}")


def main():
    plot_emissions()
    plot_atmospheric_co2()
    plot_delta()


if __name__ == "__main__":
    main()
