"""04_county_exposure.py - do groups live in warmer or colder counties than their region's station says?
NOAA nClimDiv county Tmin (climdiv-tmincy-v1.0.0-20261105, monthly, Virginia, mean of 2005-2020 per calendar month;
extracted to 1. Data/raw/public/nClimDiv/climdiv_tmincy_VA_monthly_normals_2005_2020.csv), Census county populations by age x sex x race
(mean 2005-2020) and the Davis 2025 county -> region crosswalk.
For each group: population-weighted winter (Dec-Feb) and summer (Jun-Aug) county Tmin normals, split into
  between regions (what the 12-station design captures: each county gets its region's population-weighted mean) and
  within regions (county minus its region's mean: what the station design misses).
Output: tables/02_descriptives/county_exposure.csv (by group), county_exposure_regions.csv (Black - White within each region)."""
import sys; sys.path.insert(0, "2. Scripts/00_setup")
import numpy as np, pandas as pd
from config import *
F = "1. Data/derived/"
c = pd.read_csv(PUBLIC / "nClimDiv" / "climdiv_tmincy_VA_monthly_normals_2005_2020.csv", dtype={"county": str})
c["FIPS"] = 51000 + c.county.astype(int)
f2c = lambda x: (x - 32) * 5 / 9
c["winter"] = f2c(c[["dec", "jan", "feb"]].mean(axis=1)); c["summer"] = f2c(c[["jun", "jul", "aug"]].mean(axis=1))
cw = pd.read_csv(F + "county_region_crosswalk.csv")[["FIPS", "Region"]]
P = pd.read_csv(F + "county_joint_populations.csv")
P["FIPS"] = P.FIPS.replace({51515: 51019, 51678: 51163})               # Bedford city -> Bedford Co.; Lexington city -> Rockbridge Co. (merged in nClimDiv)
pop = P.groupby(["FIPS", "Age", "Race", "Sex"]).Population.mean().reset_index()
pop = pop.merge(cw, on="FIPS").merge(c[["FIPS", "winter", "summer"]], on="FIPS", how="left")
miss = pop[pop.winter.isna()].FIPS.unique()
pop = pop.dropna(subset=["winter"])
tot = pop.groupby(["FIPS", "Region", "winter", "summer"]).Population.sum().reset_index()
regmean = {s: tot.groupby("Region").apply(lambda g: np.average(g[s], weights=g.Population)) for s in ("winter", "summer")}
for s in ("winter", "summer"):
    pop[s + "_region"] = pop.Region.map(regmean[s]); pop[s + "_within"] = pop[s] - pop[s + "_region"]
GROUPS = {"All": pop.Population > -1, "Female": pop.Sex == "Female", "Male": pop.Sex == "Male", "Black": pop.Race == "Black", "White": pop.Race == "White",
          "Under50": pop.Age == "Under50", "Age50_74": pop.Age == "Age50_74", "Age75plus": pop.Age == "Age75plus"}
rows = []
for g, k in GROUPS.items():
    x = pop[k]; w = x.Population
    r = dict(group=g)
    for s in ("winter", "summer"):
        r[f"{s}_C"] = np.average(x[s], weights=w); r[f"{s}_between_C"] = np.average(x[s + "_region"], weights=w); r[f"{s}_within_C"] = np.average(x[s + "_within"], weights=w)
    rows.append(r)
R = write_tab(pd.DataFrame(rows), "county_exposure")
reg = []
for rg, x in pop.groupby("Region"):
    b = x[x.Race == "Black"]; w_ = x[x.Race == "White"]
    reg.append(dict(region=rg, black_share=b.Population.sum() / x.Population.sum(),
                    winter_black_minus_white=np.average(b.winter, weights=b.Population) - np.average(w_.winter, weights=w_.Population),
                    summer_black_minus_white=np.average(b.summer, weights=b.Population) - np.average(w_.summer, weights=w_.Population),
                    county_range_winter=x.winter.max() - x.winter.min()))
G = write_tab(pd.DataFrame(reg), "county_exposure_regions")
print("counties without NOAA data:", list(miss))
print(R.round(2).to_string()); print(G.round(2).to_string())
d = R.set_index("group")
for a, b in [("Black", "White"), ("Female", "Male"), ("Age75plus", "Age50_74")]:
    print(a, "-", b, {k: round(d.loc[a, k] - d.loc[b, k], 2) for k in d.columns})
