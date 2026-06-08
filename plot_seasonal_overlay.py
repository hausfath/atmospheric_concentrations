"""
Step 7b: Keeling-curve-style plot overlaying the counterfactual scenario on the
NOAA Mauna Loa monthly CO2 series.

The counterfactual is constructed by adding our annual ΔCO2 perturbation
(linearly interpolated to monthly resolution, anchored at mid-year) to the
observed monthly Mauna Loa series. Per user direction, the seasonal cycle is
assumed identical to the observed cycle - the counterfactual differs only in
the underlying smoothly-growing CO2 level, not in the amplitude or phase of the
seasonal sawtooth.

Inputs:
    Data/co2_mm_mlo.txt              NOAA Mauna Loa monthly (fetched on first run)
    counterfactual_co2_summary.csv   year-level Δppm mean, p05, p95

Output:
    seasonal_overlay_keeling.png     headline figure (full window 2014+)
    seasonal_overlay_recent.png      zoom to 2020-2026 for the final years
"""

from __future__ import annotations

import urllib.request
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).parent
DATA = HERE / "Data"
MLO_URL = "https://gml.noaa.gov/webdata/ccgg/trends/co2/co2_mm_mlo.txt"
MLO_CACHE = DATA / "co2_mm_mlo.txt"

COL_OBS = "#4575b4"
COL_CF = "#d73027"
COL_BAND = "#d73027"


def load_monthly_mlo() -> pd.DataFrame:
    if not MLO_CACHE.exists():
        print(f"[noaa] fetching {MLO_URL}")
        urllib.request.urlretrieve(MLO_URL, MLO_CACHE)
    rows = []
    for line in MLO_CACHE.read_text().splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        parts = s.split()
        # year month decimal_year monthly_average deseasonalized n_days unc1 unc2
        try:
            year = int(parts[0])
            month = int(parts[1])
            dec_year = float(parts[2])
            monthly = float(parts[3])
        except (ValueError, IndexError):
            continue
        if monthly < 0:  # NOAA missing flag
            continue
        rows.append((year, month, dec_year, monthly))
    return pd.DataFrame(rows, columns=["year", "month", "decimal_year", "co2_ppm"])


def interpolate_to_months(
    annual_years: np.ndarray, annual_values: np.ndarray, target_dec_years: np.ndarray
) -> np.ndarray:
    """Interpolate annual values (associated with mid-year, year + 0.5) to target
    decimal years. Pre-divergence years (no perturbation) are zero by construction
    so np.interp's flat extrapolation outside the data range gives 0 correctly
    for the segment before the first non-zero annual value.
    """
    annual_dec = annual_years.astype(float) + 0.5
    return np.interp(target_dec_years, annual_dec, annual_values, left=0.0)


def build_counterfactual_monthly(
    mlo: pd.DataFrame, summary: pd.DataFrame
) -> pd.DataFrame:
    """Return mlo augmented with cf_co2_mean, cf_co2_p05, cf_co2_p95 columns."""
    annual_years = summary.year.to_numpy()
    delta_mean = summary.delta_ppm_mean.to_numpy()
    delta_p05 = summary.delta_ppm_p05.to_numpy()
    delta_p95 = summary.delta_ppm_p95.to_numpy()

    # Add a year before the divergence with delta=0 so the interpolation ramps
    # smoothly from 0 at mid-2013 to the 2014 value at mid-2014.
    anchor_year = int(annual_years.min()) - 1  # 2013
    annual_years = np.concatenate([[anchor_year], annual_years])
    delta_mean = np.concatenate([[0.0], delta_mean])
    delta_p05 = np.concatenate([[0.0], delta_p05])
    delta_p95 = np.concatenate([[0.0], delta_p95])

    target = mlo.decimal_year.to_numpy()
    d_mean = interpolate_to_months(annual_years, delta_mean, target)
    d_p05 = interpolate_to_months(annual_years, delta_p05, target)
    d_p95 = interpolate_to_months(annual_years, delta_p95, target)

    out = mlo.copy()
    out["delta_ppm_mean"] = d_mean
    out["delta_ppm_p05"] = d_p05
    out["delta_ppm_p95"] = d_p95
    out["cf_co2_mean"] = out.co2_ppm + d_mean
    out["cf_co2_p05"] = out.co2_ppm + d_p05
    out["cf_co2_p95"] = out.co2_ppm + d_p95
    return out


def _style(ax):
    ax.grid(True, alpha=0.25)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


def plot_overlay(df: pd.DataFrame, x_start: float, x_end: float, out_path: Path,
                 title: str, annotate_endpoint: bool = True):
    sub = df[(df.decimal_year >= x_start) & (df.decimal_year <= x_end)].copy()
    fig, ax = plt.subplots(figsize=(11, 5.8), dpi=180)

    ax.fill_between(sub.decimal_year, sub.cf_co2_p05, sub.cf_co2_p95,
                    color=COL_BAND, alpha=0.16, label="Counterfactual 5-95% band")
    ax.plot(sub.decimal_year, sub.cf_co2_mean, color=COL_CF, lw=1.6,
            label="Counterfactual (no 2014-25 total-emissions plateau)")
    ax.plot(sub.decimal_year, sub.co2_ppm, color=COL_OBS, lw=1.6,
            label="Observed (NOAA Mauna Loa monthly)")

    if annotate_endpoint:
        last = sub.iloc[-1]
        ax.annotate(
            f"{last.co2_ppm:.1f} ppm",
            xy=(last.decimal_year, last.co2_ppm),
            xytext=(last.decimal_year + 0.1, last.co2_ppm - 1.2),
            color=COL_OBS, fontsize=9, ha="left",
        )
        ax.annotate(
            f"{last.cf_co2_mean:.1f} ppm\n[{last.cf_co2_p05:.1f}-{last.cf_co2_p95:.1f}]",
            xy=(last.decimal_year, last.cf_co2_mean),
            xytext=(last.decimal_year + 0.1, last.cf_co2_mean + 0.4),
            color=COL_CF, fontsize=9, ha="left",
        )

    # Mark divergence year, only if it's inside the visible x range
    if x_start <= 2014.0 <= x_end:
        ax.axvline(2014.0, color="0.35", lw=0.8, ls="--", alpha=0.7)
        ymin = sub[["co2_ppm", "cf_co2_p05"]].min().min()
        ax.text(2014.05, ymin + 0.04 * (sub.cf_co2_p95.max() - ymin),
                "divergence (2014)", color="0.35", fontsize=8.5, va="bottom")

    ax.set_xlabel("Year")
    ax.set_ylabel("Atmospheric CO2 (ppm) - Mauna Loa monthly")
    ax.set_title(title)
    ax.legend(loc="upper left", frameon=False, fontsize=9)
    _style(ax)
    fig.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)
    print(f"[plot] {out_path.name}")


def main():
    DATA.mkdir(parents=True, exist_ok=True)
    mlo = load_monthly_mlo()
    print(f"[load] Mauna Loa monthly: {mlo.decimal_year.min():.2f} - "
          f"{mlo.decimal_year.max():.2f}, n={len(mlo)}")

    summary = pd.read_csv(HERE / "counterfactual_co2_summary.csv")
    df = build_counterfactual_monthly(mlo, summary)

    # Save monthly counterfactual series for reference
    df.to_csv(HERE / "counterfactual_co2_monthly.csv", index=False, float_format="%.3f")
    print(f"[save] counterfactual_co2_monthly.csv ({len(df)} rows)")

    # Full record: 1958 - end of MLO data
    plot_overlay(
        df, x_start=float(df.decimal_year.min()), x_end=df.decimal_year.max(),
        out_path=HERE / "seasonal_overlay_full.png",
        title="Mauna Loa CO2 (full record): observed vs. counterfactual",
    )

    # Mid-range: 2010 - end of MLO record
    plot_overlay(
        df, x_start=2010.0, x_end=df.decimal_year.max(),
        out_path=HERE / "seasonal_overlay_keeling.png",
        title="Keeling curve: observed vs. counterfactual (no 2014-2025 total-emissions plateau)",
    )

    # Zoom on 2020 - latest
    plot_overlay(
        df, x_start=2020.0, x_end=df.decimal_year.max(),
        out_path=HERE / "seasonal_overlay_recent.png",
        title="Recent Keeling curve: observed vs. counterfactual (zoom 2020-)",
    )


if __name__ == "__main__":
    main()
