"""
04_classic_intervals.py -- model-based ("classic") intervals and tests, for every result whose
quantity does not depend on a threshold chosen from the data. The bootstrap of 04_bootstrap.py is kept
only for threshold-dependent quantities (breakpoints, T_k, alert days, capture, threshold-model shares).

  (a) Attributable fraction, all deaths (two-stage DLNM, own MMT): eCI from the Monte Carlo interval of the
      attributable rate (03_curves/burden_rates.csv), divided by the baseline rate.
  (b) Share of the cold / heat burden by group (DLNM, own MMT), with a Monte Carlo interval: each group's
      attributable deaths drawn from a normal matching its eCI, groups independent (separate deaths).
      p: two-sided Monte Carlo test of "share of attributable deaths = share of deaths".
  (c) Slope differences at the all-deaths thresholds (P81 cold, P93 heat): Wald test from the clustered
      standard errors of 01_threshold_fits.py (bc_common, sc_common, bh_common, sh_common), groups independent.
      Holm within families: sex alone, age alone (3 pairs), sex + age, all three categories.
Output: tables/06_group_differences/classic_af_shares.csv, classic_slope_tests.csv
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "00_setup"))
from config import *
from threshold_tools import holm
import numpy as np, pandas as pd
from scipy.stats import norm

rng = np.random.default_rng(SEED)
br = read_tab(CURVES, "burden_rates").query("centre == 'own'").set_index("group")

# ---- (a) + (b) attributable fraction and shares (DLNM) -----------------------------------------------------------------
rows, ND = [], 20000
for side in ["cold", "heat"]:
    r = br.loc["All"]
    rows.append(dict(partition="All", group="All", side=side, AF_pct=100 * r[f"AF_{side}"],
                     AF_lo=100 * r[f"{side}_lo"] / r.baseline_rate, AF_hi=100 * r[f"{side}_hi"] / r.baseline_rate))
for part, groups in PARTITIONS.items():
    if not all(g in br.index for g in groups):
        continue
    b = br.loc[groups]
    D = b.deaths / b.deaths.sum()
    for side in ["cold", "heat"]:
        an = b[f"{side}_rate"] * b.person_years / 1e5
        sd = (b[f"{side}_hi"] - b[f"{side}_lo"]) * b.person_years / 1e5 / (2 * 1.96)
        draws = rng.normal(an.to_numpy(), sd.to_numpy(), size=(ND, len(groups)))
        share = draws / draws.sum(1, keepdims=True)
        for j, g in enumerate(groups):
            s = share[:, j]
            p = min(1.0, 2 * min((s <= D[g]).mean(), (s >= D[g]).mean()))
            rows.append(dict(partition=part, group=g, side=side, share_deaths=100 * D[g], share_burden=100 * an[g] / an.sum(),
                             lo=100 * np.quantile(s, .025), hi=100 * np.quantile(s, .975), p_vs_deaths=p))
A = write_tab(pd.DataFrame(rows), "classic_af_shares")
print(A.round(3).to_string())

# ---- (c) slope differences at common thresholds (Wald) ------------------------------------------------------------------
tf = read_tab(THRESH, "threshold_fits").set_index("group")
T = []
for a, b in PAIRS:
    for side, bcol, scol in [("cold", "bc_common", "sc_common"), ("heat", "bh_common", "sh_common")]:
        d = tf.loc[a, bcol] - tf.loc[b, bcol]
        se = np.hypot(tf.loc[a, scol], tf.loc[b, scol])
        pa, pb = 100 * (np.exp(tf.loc[a, bcol]) - 1), 100 * (np.exp(tf.loc[b, bcol]) - 1)
        T.append(dict(pair=f"{a}/{b}", side=side, slope_A=pa, slope_B=pb, diff=pa - pb,
                      lo=pa - pb - 1.96 * 100 * se, hi=pa - pb + 1.96 * 100 * se, z=d / se, p=2 * norm.sf(abs(d / se))))
T = pd.DataFrame(T)
fam = {"Sex alone": ["Female/Male"],
       "Age alone": ["Age75plus/Under50", "Age75plus/Age50_74", "Age50_74/Under50"],
       "Sex + age": ["Female/Male", "Age75plus/Under50", "Age75plus/Age50_74", "Age50_74/Under50"],
       "All three categories": ["Female/Male", "Black/White", "Age75plus/Under50", "Age75plus/Age50_74", "Age50_74/Under50"]}
for f, prs in fam.items():
    m = T.pair.isin(prs)
    T.loc[m, f"holm_{f}"] = holm(T.loc[m, "p"].to_numpy())
T = write_tab(T, "classic_slope_tests")
print(T.round(3).to_string())
