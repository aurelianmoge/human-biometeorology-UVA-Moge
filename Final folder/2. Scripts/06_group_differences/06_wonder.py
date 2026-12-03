"""06_wonder.py - the crossed table the daily data lack: CDC WONDER monthly deaths, Virginia residents,
2005-2020, by race (Black, White) x sex x ten-year age (45-54 ... 85+): 20 cells x 192 months, no suppressed cell.
Two quasi-Poisson models (statsmodels GLM, scale = Pearson chi2 / df):
  (A) winter excess: log mu = cell x year + winter (Dec-Mar) x age + winter x sex + winter x race
      -> does a sex or race gap in winter excess remain at the SAME age (and race / sex)?
  (B) colder-than-usual months: Nov-Mar only, log mu = cell x year + cell x calendar month + Tanom x age + Tanom x sex
      + Tanom x race, Tanom = statewide population-weighted monthly mean Tmin minus its 2005-2020 mean for that month
      -> the temperature response itself, at the same age.
Also per-age-band versions (sex and race gaps within each band) and the crude (age-ignoring) gaps for comparison.
Data: 1. Data/raw/public/CDC_WONDER/wonder_2005_2012.txt, wonder_2013_2020.txt (exports by A. Moge, 29 Nov 2026).
Output: tables/06_group_differences/wonder_crossed.csv"""
import sys, os; sys.path.insert(0, "2. Scripts/00_setup")
import numpy as np, pandas as pd, statsmodels.api as sm, statsmodels.formula.api as smf
from scipy.stats import norm
from config import *
from threshold_tools import load_panel, load_populations, populations, Model
w = pd.concat([pd.read_csv(PUBLIC / "CDC_WONDER" / f, sep="\t", dtype=str) for f in ("wonder_2005_2012.txt", "wonder_2013_2020.txt")])
w = w[w["Month Code"].notna() & w.Race.isin(["Black or African American", "White"]) & w["Ten-Year Age Groups Code"].isin(["45-54", "55-64", "65-74", "75-84", "85+"])]
w = pd.DataFrame({"race": np.where(w.Race == "White", "White", "Black"), "sex": w.Sex.to_numpy(), "age": w["Ten-Year Age Groups Code"].to_numpy(),
                  "year": w["Month Code"].str[:4].astype(int).to_numpy(), "month": w["Month Code"].str[5:].astype(int).to_numpy(), "deaths": w.Deaths.astype(float).to_numpy()})
w["cell"] = w.race + "_" + w.sex + "_" + w.age; w["cy"] = w.cell + "_" + w.year.astype(str); w["cm"] = w.cell + "_" + w.month.astype(str)
w["winter"] = w.month.isin([12, 1, 2, 3]).astype(float); w["female"] = (w.sex == "Female").astype(float); w["black"] = (w.race == "Black").astype(float)
d = load_panel(); rp = load_populations(); m = Model(d, bases=False); POP, W = populations(d, rp)
wt = pd.Series(W["All"], index=m.regs)
st = d.assign(w=d.Region.map(wt) * d.Tmin_f).groupby("Date").w.sum() / d.assign(w=d.Region.map(wt) * d.Tmin_f.notna()).groupby("Date").w.sum()
mt = pd.DataFrame({"year": st.index.year, "month": st.index.month, "T": st.to_numpy()}).groupby(["year", "month"], as_index=False)["T"].mean()
mt["Tanom"] = mt["T"] - mt.groupby("month")["T"].transform("mean")
w = w.merge(mt, on=["year", "month"])
def fit(formula, data):
    return smf.glm(formula, data, family=sm.families.Poisson()).fit(scale="X2")
def row(f, term, label, model, scale=100):
    b, se = f.params[term], f.bse[term]
    return dict(model=model, contrast=label, estimate=scale * b, lo=scale * (b - 1.96 * se), hi=scale * (b + 1.96 * se), p=2 * norm.sf(abs(b / se)))
R = []
# (A) winter excess, adjusted and crude
fa = fit("deaths ~ C(cy) + winter:C(age) + winter:female + winter:black", w)
R += [row(fa, "winter:female", "women - men, same age and race (log-ratio x100)", "A winter excess"),
      row(fa, "winter:black", "Black - White, same age and sex (log-ratio x100)", "A winter excess")]
fc = fit("deaths ~ C(cy) + winter + winter:female + winter:black", w)
R += [row(fc, "winter:female", "women - men, crude (ignoring age)", "A winter excess"), row(fc, "winter:black", "Black - White, crude (ignoring age)", "A winter excess")]
# (B) colder-than-usual months
c = w[w.month.isin([11, 12, 1, 2, 3])].copy(); c["cold"] = -c.Tanom      # +1 = 1 C colder than usual
fb = fit("deaths ~ C(cy) + C(cm) + cold:C(age) + cold:female + cold:black", c)
R += [row(fb, "cold:female", "women - men, same age and race (% per 1 C colder)", "B colder month"),
      row(fb, "cold:black", "Black - White, same age and sex (% per 1 C colder)", "B colder month")]
fb0 = fit("deaths ~ C(cy) + C(cm) + cold + cold:female + cold:black", c)
R += [row(fb0, "cold:female", "women - men, crude", "B colder month"), row(fb0, "cold:black", "Black - White, crude", "B colder month")]
for a in ["45-54", "55-64", "65-74", "75-84", "85+"]:
    R.append(row(fb, f"cold:C(age)[{a}]", f"response, age {a} (White men; % per 1 C)", "B colder month"))
# within each age band (sex and race gaps), winter excess and colder months
for a in ["65-74", "75-84", "85+"]:
    x = w[w.age == a]; f = fit("deaths ~ C(cy) + winter + winter:female + winter:black", x)
    R += [row(f, "winter:female", f"women - men, age {a}", "A winter excess, by age"), row(f, "winter:black", f"Black - White, age {a}", "A winter excess, by age")]
    y = c[c.age == a]; g = fit("deaths ~ C(cy) + C(cm) + cold + cold:female + cold:black", y)
    R += [row(g, "cold:female", f"women - men, age {a}", "B colder month, by age"), row(g, "cold:black", f"Black - White, age {a}", "B colder month, by age")]
R = write_tab(pd.DataFrame(R), "wonder_crossed")
print(f"cells {w.cell.nunique()}, months {w.groupby(['year','month']).ngroups}, deaths {w.deaths.sum():.0f}; dispersion A {fa.scale:.2f}, B {fb.scale:.2f}")
print(R.round(3).to_string())
