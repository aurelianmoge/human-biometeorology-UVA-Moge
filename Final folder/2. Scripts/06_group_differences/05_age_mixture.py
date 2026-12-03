"""05_age_mixture.py - is a group's temperature response more than its age mix?
Expected deaths of group G (women, men, Black, White) on each region-day if each age band (<50, 50-74, 75+) died at
the band's observed daily rate:  E_G,t = sum_a Y_a,t * pop_{G,a} / pop_a  (Census county populations by age x sex x
race, summed to regions with the Davis 2025 crosswalk; year-specific). The threshold model is refitted on Y_G with
offset log E_G: the cold and heat coefficients then measure the group's response BEYOND what its age mix implies
(0 = 'the group's excess is its age'). Main all-deaths thresholds; clustered SE.
Limit: assumes equal age-specific mortality within each band across sexes/races (e.g. women 75+ are older than men 75+)."""
import sys, os; sys.path.insert(0, "2. Scripts/00_setup")
from contrast_tools import *
d = load_panel(); m = Model(d)
F = read_tab(THRESH, "threshold_fits").set_index("group"); QC0, QH0 = F.loc["All", "cold_q"], F.loc["All", "heat_q"]
cw = pd.read_csv(DERIVED / "county_region_crosswalk.csv")[["FIPS", "Region"]]
P = pd.read_csv(DERIVED / "county_joint_populations.csv").merge(cw, on="FIPS")
AG = ["Under50", "Age50_74", "Age75plus"]
pa = P.groupby(["Region", "Year", "Age"]).Population.sum()
rows = []
for g, col in [("Female", "Sex"), ("Male", "Sex"), ("Black", "Race"), ("White", "Race")]:
    pg = P[P[col] == g].groupby(["Region", "Year", "Age"]).Population.sum()
    share = (pg / pa).rename("s").reset_index()
    E = np.zeros(len(d))
    for a in AG:
        s = d[["Region", "year"]].merge(share[share.Age == a].rename(columns={"Year": "year"}), how="left", on=["Region", "year"]).s.to_numpy()
        E += np.nan_to_num(d[a].to_numpy(float)) * s
    y = d[g].to_numpy(float); use = m.ok & ~np.isnan(y) & (E > 0)
    idx = np.where(use)[0]
    f = CPo(y, idx, m.st[idx], m.clu[idx], np.log(np.where(E > 0, E, 1))).fit(m.X(QC0, QH0), se=True)
    s_ = m.slopes(f)
    obs = m.slopes(m.cp(y).fit(m.X(QC0, QH0), se=True))
    for side, b, se, b0 in [("cold", s_["bc"], s_["sc"], obs["bc"]), ("heat", s_["bh"], s_["sh"], obs["bh"])]:
        rows.append(dict(group=g, side=side, observed_slope=pct(b0), beyond_age_pct_per_C=pct(b), lo=pct(b - 1.96 * se), hi=pct(b + 1.96 * se),
                         p=2 * norm.sf(abs(b / se)), obs_over_expected_deaths=np.nansum(y[use]) / E[use].sum()))
R = pd.DataFrame(rows); R["holm"] = np.nan
for side in ("cold", "heat"):
    k = R.side == side; R.loc[k, "holm"] = holm(R.loc[k, "p"])
write_tab(R, "age_mixture")
print(R.round(3).to_string())
