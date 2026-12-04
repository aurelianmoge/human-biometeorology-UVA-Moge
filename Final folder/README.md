# Who is vulnerable to cold and heat in Virginia? — analysis code

Code of the research paper *Who is vulnerable to cold and heat in Virginia? Comparing age, sex and race groups with minimum mortality temperatures,
thresholds and risk levels* (A. Moge, EVSC 4340 Human Biometeorology, University of Virginia, December 2026).

Data: 984,991 resident deaths in Virginia, 2005–2020 (Virginia Department of Health), in 12 climate regions each
represented by one weather station (Davis et al. 2023, 2025). Three views on the same data: two-stage distributed lag
non-linear models and their minimum mortality temperatures (MMT); a threshold (hockey-stick) model, its risk levels
T_k and a test without any threshold; and a decomposition of attributable death rates into place, baseline mortality
and response. We also added an acclimatization analysis (does risk follow absolute temperature or the local climate?).

## Layout

| Folder | Content | In git |
|---|---|---|
| `1. Data/raw/` | 12 regional workbooks (VDH deaths + station weather), Census county estimates, GHCN-Daily and PRISM weather; `public/`: FluView, nClimDiv, CDC WONDER, county shapes | no (restricted / large) |
| `1. Data/reference/`, `1. Data/derived/` | station and county metadata; everything rebuilt by stage 01 | no |
| `2. Scripts/` | the pipeline, one folder per stage (below) | **yes** |
| `3. Outputs/` | `tables/<stage>/*.csv`, `figures/08_paper/`, `models/*.rds`, `logs/` | no (rebuilt) |

## Running

From this folder (`Final folder`), with R ≥ 4.3 (`data.table`, `dlnm`, `mixmeta`, `fixest`, `splines`, `MASS`) and
Python 3 (`numpy`, `pandas`, `scipy`, `matplotlib`, `statsmodels`, `shapely`, `epiweeks`):

```sh
Rscript "2. Scripts/run_all.R"               # everything, about 4 h 30 min on 2 cores (mostly 04_bootstrap.py)
Rscript "2. Scripts/run_all.R" --from 05     # restart at a stage
python3 "2. Scripts/05_onset/01_onset_test.py"   # any single step
```

`NB` (bootstrap samples, default 200), `NREP` (random splits, default 40) and `NREP_POWER` (power simulation,
default 30) can be set in the environment for a quick run. `08_paper` copies the figures and the appendix tables to
the paper's folder (`PAPER_DIR`, default `../../Writings/Paper_Dec4/final_paper`) when it exists.
The mortality data are not public (VDH data-use agreement). The public data go to `1. Data/raw/public/`:

| Folder | Source | Used by |
|---|---|---|
| `FluView/` | CDC FluView Interactive, ILINet: `ILINet_HHS_regions.csv` (HHS regions, 2005–2020) and `ILINet_states.csv` (Virginia, from 2010) — https://gis.cdc.gov/grasp/fluview/fluportaldashboard.html | `05_onset/04_influenza.py` |
| `nClimDiv/` | NOAA nClimDiv county Tmin, `climdiv-tmincy-v1.0.0-20261105`, Virginia, 2005–2020 means by calendar month (°F) — https://www.ncei.noaa.gov/monitoring-content/data/us/climdiv/monthly/current/ | `02_descriptives/04_county_exposure.py` |
| `CDC_WONDER/` | CDC WONDER Underlying Cause of Death, Virginia residents, by month × race × sex × ten-year age, 2005–2012 and 2013–2020 (`wonder_*.txt`) — https://wonder.cdc.gov/ | `06_group_differences/06_wonder.py` |
| `geo/` | `va_counties.json`: Virginia counties from plotly/datasets `geojson-counties-fips.json` (Census 2010 shapes) | `08_paper/01_figures.py` |

## Pipeline, in the order of the paper

| Stage | Script | What it does | Paper |
|---|---|---|---|
| 00 setup | `config.R`, `config.py` | paths, constants, style; a Python script writes to `3. Outputs/tables/<its folder>/` | |
| | `dlnm_tools.R` | two-stage DLNM toolkit | |
| | `threshold_tools.R`, `threshold_tools.py`, `lag_basis_ns21.csv` | hockey-stick conditional Poisson model, risk levels, attributable deaths (the Python solver reproduces the R models) | |
| | `contrast_tools.py` | two groups fitted jointly (stacked conditional Poisson, shared clusters), contrasts, Holm | |
| 01 data | `01_extract_workbooks.py` … `07_analysis_panel.R` | workbooks, date repairs, Census populations, weather download and filling, county → region crosswalk, region-day panel | 2, App. A |
| 02 descriptives | `01_descriptives.R` | deaths, rates, regions, seasonality (Table 2) | 2, 4.1 |
| | `02_exposure_choice.R` | quasi-AIC of Tmin vs Tmax, Tmean, afternoon temperature | 2.2 |
| | `03_exposure_by_group.R` | warm nights, frost days, heat index by group (regions weighted by population) | 4.1 |
| | `04_county_exposure.py` | NOAA nClimDiv county Tmin: between- and within-region exposure by group | 4.1 |
| 03 curves | `01_two_stage_dlnm.R` | DLNM by region and group, meta-analysis (models/pooled_Tmin.rds) | 3.1, 4.2 |
| | `02_mmt_and_significance.R` | MMT and significance threshold by group, 1,000 draws | 4.2, 4.3, Fig. 3 |
| | `03_attributable_burden.R` | cold- and heat-attributable fractions and rates | 4.2 |
| | `04_export_curves.R` | pooled curves (MMT- and median-centred), regional MMTs | Fig. 2, 7, 10 |
| | `05_sensitivity_grid.R` | one-factor-at-a-time sensitivity: seasonal df 4/7/10, lags, Tmean/Tmax/afternoon, bases, no fill, no 2020, no ROA/SHD (outputs from the run of 2 Dec 2026, earlier layout) | 3.1, 5 |
| 04 thresholds | `01_threshold_model.R` | hockey-stick thresholds by profile likelihood; Cao et al. person-days at risk; random splits (MMT) | 3.2, 4.3 |
| | `02_risk_level.R` | T5, T10, days at risk by group | 4.5 |
| | `03_threshold_fits.py` | the same models in Python (checked against R), binned curve, breakpoint sensitivity, onset by age | 4.2, Fig. 2, 4 |
| | `04_bootstrap.py` | 200 year-block samples, repeating the whole threshold selection | 3.6 |
| | `05_known_truth.py` | known-truth breakpoints; random splits of all deaths (thresholds, slopes, T_k) | 4.3 |
| | `06_group_contrasts.py` | pair tests, T_k for k = 2.5–30% and its onset / slope split | 4.4, Fig. 5 |
| | `07_power.py` | power to see a true onset shift: own thresholds (Cao) vs the test without a threshold | 4.3 |
| | `08_threshold_sensitivity.py` | fit, slope and T_k when the threshold moves; days and deaths by risk level | 4.2, 4.5, Fig. 2, 6 |
| | `09_days_by_group.py` | days and cold deaths by risk level for each group; days flagged for one group only; group rules vs single rule at equal cost | 4.5, Fig. 6b |
| 05 onset | `01_onset_test.py` | test without a threshold (deciles of the 3-week mean Tmin), 8 specifications | 3.3, 4.4 |
| | `02_placebo.py` | its calibration on random halves | 3.3 |
| | `03_regions.py` | region by region, REML pooling | 4.4 |
| | `04_influenza.py` | adjustment for weekly influenza-like illness (CDC FluView) | 4.4 |
| 06 group differences | `01_published_design.R` | DeGuzman et al. (2026) design, replicated | 4.6, Fig. 7 |
| | `02_lag_by_race.py` | lag structure by race | 4.6 |
| | `03_burden_decomposition.R` | Shapley decomposition: place, baseline, response | 3.4, 4.6, Fig. 8, Table 3 |
| | `04_classic_intervals.py` | model-based intervals: attributable fractions and shares, slope gaps | 4.2, 4.4 |
| | `05_age_mixture.py` | is a group's response more than its age composition? | 4.4 |
| | `06_wonder.py` | CDC WONDER monthly deaths crossing race, sex and age | 4.4 |
| | `07_bounds.py` | what each null result rules out; detectable differences | 4.6 |
| | `08_multiplicity.py` | Holm adjustment within each family of comparisons | 3.6 |
| 07 acclimatization | `01_acclimatization.py` | acclimatization coefficient λ; absolute vs relative exposure; within season; over time; region by region | 3.5, 4.7, App. B |
| 08 paper | `01_figures.py`, `02_appendix_tables.py` | Figures 1–10 and the appendix tables | |
