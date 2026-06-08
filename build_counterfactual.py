"""
Step 1-3 of the CO2 counterfactual pipeline.

Loads Global Carbon Budget 2025 (Friedlingstein et al. 2025) emissions and sinks,
fits a log-linear growth model to 1995-2013 TOTAL CO2 emissions (fossil fuel +
land-use change), and builds a deterministic counterfactual emissions trajectory
for 2014-2025 by extrapolating that pre-plateau growth rate forward from the
observed 2013 anchor.

Total CO2 emissions (FF + LUC) show a clearer post-2014 plateau than fossil fuel
alone: fossil emissions kept rising ~10% over 2014-2025, but LUC fell from
~6.3 to ~4.1 GtCO2/yr, leaving the total roughly flat at ~41-42 GtCO2/yr. The
counterfactual extrapolates the whole total at its pre-plateau growth rate; the
post-2014 LUC decline is therefore part of what the counterfactual reverses, not
held fixed. This is documented in co2_counterfactual_methodology.md.

Outputs:
    counterfactual_emissions_central.csv - year, observed_*, cf_central_total (GtCO2/yr)
    gcb_loaded.csv                       - tidy GCB time series (for downstream scripts)
    growth_fit.json                      - fit parameters for Monte Carlo step
"""

from __future__ import annotations

import json
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).parent
DATA = HERE / "Data"
GCB_XLSX = Path(
    "/Users/hausfath/Desktop/Climate Science/Carbon Brief/CMIP7 Emissions/"
    "Global_Carbon_Budget_2025_Media.xlsx"
)
NOAA_CO2_URL = "https://gml.noaa.gov/webdata/ccgg/trends/co2/co2_annmean_gl.txt"
NOAA_CO2_CACHE = DATA / "co2_annmean_gl.txt"

GTCO2_PER_GTC = 44.0 / 12.0  # 3.6667
GTC_PER_PPM = 2.123  # Joos et al. 2013 convention


def load_gcb(xlsx_path: Path = GCB_XLSX) -> pd.DataFrame:
    """Load GCB 2025 'Media' workbook into a tidy DataFrame.

    Asserts the column positions still match expectations - GCB sometimes
    reorders columns between releases. Aborts loudly if they have drifted.
    """
    raw = pd.read_excel(xlsx_path, sheet_name=0, header=None)

    # Find the header row (cell A == "Year")
    year_rows = raw.index[raw.iloc[:, 0].astype(str).str.strip() == "Year"]
    assert len(year_rows) == 1, f"Expected one header row, found {len(year_rows)}"
    header_row = int(year_rows[0])
    group_row = header_row - 1

    # Validate structure: expected header tokens at known positions
    def _cell(row, col):
        v = raw.iat[row, col]
        return "" if pd.isna(v) else str(v)

    assert _cell(header_row, 0) == "Year"
    assert _cell(header_row, 2) == "Global"
    assert "Fossil" in _cell(group_row, 2), f"col 2 group: {_cell(group_row, 2)!r}"
    assert "Land-use" in _cell(group_row, 17), f"col 17 group: {_cell(group_row, 17)!r}"
    assert "Total" in _cell(group_row, 19), f"col 19 group: {_cell(group_row, 19)!r}"
    assert "Atmospheric" in _cell(header_row, 21), (
        f"col 21 header: {_cell(header_row, 21)!r}"
    )
    assert "Ocean" in _cell(header_row, 22), f"col 22 header: {_cell(header_row, 22)!r}"
    assert "Land" in _cell(header_row, 23), f"col 23 header: {_cell(header_row, 23)!r}"

    cols = {
        "year": 0,
        "ff_gtco2": 2,
        "luc_gtco2": 17,
        "total_gtco2": 19,
        "atm_gtco2": 21,
        "ocean_gtco2": 22,
        "land_gtco2": 23,
        "cement_carb_gtco2": 24,
    }
    df = pd.DataFrame({name: raw.iloc[header_row + 1 :, idx] for name, idx in cols.items()})
    df = df.apply(pd.to_numeric, errors="coerce")
    df = df.dropna(subset=["year"]).reset_index(drop=True)
    df["year"] = df["year"].astype(int)
    last_year = int(df["year"].max())
    df["is_projection"] = df["year"] == last_year
    return df


def load_observed_co2(target_dir: Path = DATA) -> pd.DataFrame:
    """Fetch (and cache) NOAA GML annual global mean CO2 ppm."""
    target_dir.mkdir(parents=True, exist_ok=True)
    if not NOAA_CO2_CACHE.exists():
        print(f"[noaa] fetching {NOAA_CO2_URL}")
        urllib.request.urlretrieve(NOAA_CO2_URL, NOAA_CO2_CACHE)
    rows = []
    for line in NOAA_CO2_CACHE.read_text().splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        parts = s.split()
        if len(parts) < 2:
            continue
        try:
            rows.append((int(parts[0]), float(parts[1])))
        except ValueError:
            continue
    obs = pd.DataFrame(rows, columns=["year", "co2_ppm"])
    return obs


def fit_loglinear_growth(
    years: np.ndarray, values: np.ndarray
) -> dict:
    """OLS fit of ln(value) = alpha + beta * year. Return parameters & uncertainty."""
    assert len(years) == len(values)
    ln_y = np.log(values)
    n = len(years)
    x = years.astype(float)
    x_mean = x.mean()
    y_mean = ln_y.mean()
    Sxx = ((x - x_mean) ** 2).sum()
    Sxy = ((x - x_mean) * (ln_y - y_mean)).sum()
    beta = Sxy / Sxx
    alpha = y_mean - beta * x_mean
    residuals = ln_y - (alpha + beta * x)
    dof = n - 2
    sigma_resid = float(np.sqrt((residuals**2).sum() / dof))
    se_beta = float(sigma_resid / np.sqrt(Sxx))
    se_alpha = float(sigma_resid * np.sqrt(1.0 / n + x_mean**2 / Sxx))
    return {
        "alpha": float(alpha),
        "beta": float(beta),
        "se_alpha": se_alpha,
        "se_beta": se_beta,
        "sigma_resid": sigma_resid,
        "x_mean": float(x_mean),
        "Sxx": float(Sxx),
        "n": int(n),
        "fit_start_year": int(years.min()),
        "fit_end_year": int(years.max()),
    }


def build_counterfactual(
    fit: dict,
    obs_anchor: float,
    cf_years: np.ndarray,
    anchor_year: int = 2013,
) -> np.ndarray:
    """Return CF emissions at cf_years anchored at the observed value of anchor_year."""
    beta = fit["beta"]
    return obs_anchor * np.exp(beta * (cf_years - anchor_year))


def main():
    DATA.mkdir(parents=True, exist_ok=True)

    print("[load] reading GCB 2025 xlsx ...")
    gcb = load_gcb()
    print(f"       years {gcb.year.min()} - {gcb.year.max()}, n={len(gcb)}")
    print(f"       2025 projection flag = {gcb.is_projection.sum()} row(s)")

    print("[load] reading NOAA GML observed CO2 ...")
    obs_co2 = load_observed_co2()
    print(f"       years {obs_co2.year.min()} - {obs_co2.year.max()}")

    # Persist tidy GCB for downstream scripts (avoid re-parsing xlsx)
    gcb.to_csv(HERE / "gcb_loaded.csv", index=False)
    obs_co2.to_csv(HERE / "noaa_co2_annmean_gl.csv", index=False)

    # --- Step 2: log-linear fit on 2000-2013 TOTAL emissions (FF + LUC) ---
    # We fit total emissions because they show a clearer post-2014 plateau than
    # fossil fuel alone, and end the window at 2013 because the plateau began in
    # 2014. The window starts at 2000 rather than 1995: the late 1990s were a
    # period of slower, noisier growth (post-Soviet-collapse recovery, Asian
    # financial crisis), so a 1995 start understates the growth rate that was
    # actually prevailing in the decade immediately before the plateau. The
    # 2000-2013 window captures that prevailing rate; it also fits more cleanly
    # (sigma_resid ~0.019 vs ~0.026 for 1995-2013) and yields a slope posterior
    # whose lower tail stays comfortably positive, so the counterfactual exceeds
    # observed at all plausible draws. Sensitivity to the window is in
    # sensitivity_start_window.py (Delta CO2(2025) ranges ~5.2-8.0 ppm).
    fit_start, fit_end = 2000, 2013
    mask = (gcb.year >= fit_start) & (gcb.year <= fit_end)
    fit = fit_loglinear_growth(gcb.year[mask].to_numpy(), gcb.total_gtco2[mask].to_numpy())
    print(
        f"[fit ] {fit_start}-{fit_end} TOTAL log-linear: beta = {fit['beta']:.5f} /yr "
        f"({fit['beta']*100:.2f} %/yr), "
        f"SE(beta) = {fit['se_beta']:.5f}, sigma_resid = {fit['sigma_resid']:.4f}"
    )

    # --- Step 3: counterfactual emissions for 2014 - last GCB year ---
    cf_start = 2014
    cf_end = int(gcb.year.max())
    cf_years = np.arange(cf_start, cf_end + 1)
    obs_total_2013 = float(gcb.loc[gcb.year == 2013, "total_gtco2"].iloc[0])
    cf_total = build_counterfactual(fit, obs_total_2013, cf_years, anchor_year=2013)

    # Observed components, retained for context in the emissions figure
    obs_ff = gcb.set_index("year").loc[cf_years, "ff_gtco2"].to_numpy()
    luc_obs = gcb.set_index("year").loc[cf_years, "luc_gtco2"].to_numpy()
    obs_total = gcb.set_index("year").loc[cf_years, "total_gtco2"].to_numpy()

    out = pd.DataFrame(
        {
            "year": cf_years,
            "observed_ff_gtco2": obs_ff,
            "observed_luc_gtco2": luc_obs,
            "observed_total_gtco2": obs_total,
            "cf_central_total_gtco2": cf_total,
        }
    )
    out.to_csv(HERE / "counterfactual_emissions_central.csv", index=False, float_format="%.4f")
    print(f"[save] counterfactual_emissions_central.csv -> {len(out)} rows")
    print(out.to_string(index=False, float_format="%.3f"))

    # Persist fit params
    fit_meta = {
        **fit,
        "target": "total_gtco2",
        "anchor_year": 2013,
        "anchor_fitted_total_gtco2": float(np.exp(fit["alpha"] + fit["beta"] * 2013)),
        "anchor_observed_total_gtco2": obs_total_2013,
        "cf_start_year": cf_start,
        "cf_end_year": cf_end,
    }
    (HERE / "growth_fit.json").write_text(json.dumps(fit_meta, indent=2))
    print(f"[save] growth_fit.json (anchor fitted={fit_meta['anchor_fitted_total_gtco2']:.3f} "
          f"GtCO2 vs observed 2013={obs_total_2013:.3f} GtCO2)")


if __name__ == "__main__":
    main()
