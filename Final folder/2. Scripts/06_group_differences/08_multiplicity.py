"""
08_multiplicity.py - every group contrast, before and after correction for multiple testing, under every
choice of comparison set ("family"). A family is the set of contrasts that supports one conclusion; the Holm
adjustment is applied within the family, separately for each metric (each metric answers its own question).
Families: one category alone (sex, race, age in 3 groups, age as 75+ vs under 50), two categories together,
all three (age in 3 or in 2 groups). Margins only: there are no sex x age or race x age groups in the data.
Metrics, for each pair and for cold and heat (heat only where both groups have a significant heat slope):
  breakpoint        difference in cold / heat breakpoints (percentile points)            04_thresholds/04_bootstrap.py
  slope_common      difference in slopes at the all-deaths thresholds (%/C)              04_thresholds/04_bootstrap.py
  risk_level        difference in T10 (cold) / T5 (heat), deg C                          04_thresholds/04_bootstrap.py
  attributable_fr   difference in attributable fractions (threshold models, %), which is
                    the share-of-burden question for a pair                              04_thresholds/04_bootstrap.py
  dlnm_decomp_*     gap and its residence / baseline / response parts (per 100,000);    03_burden_decomposition.R
                    p from the 95% interval (normal approximation, curve draws only: too narrow)
Output: tables/06_group_differences/multiplicity_tests.csv (every test in every family) and
        multiplicity_summary.csv (per metric x family: tests, significant before and after Holm).
Reads bootstrap_replicates.csv (or _region_year with BOOT_UNIT=region_year).
"""
import sys; sys.path.insert(0, "2. Scripts/00_setup")
import numpy as np, pandas as pd
from scipy.stats import norm
from config import *
from threshold_tools import *

SUF = "" if BOOT_UNIT == "year" else "_" + BOOT_UNIT
d = load_panel(); rp = load_populations(); m = Model(d, bases=False); POP, W = populations(d, rp)
F = read_tab(THRESH, "threshold_fits").set_index("group"); HR = F.heat_rule.to_dict()
B = read_tab(THRESH, "bootstrap_replicates" + SUF); B = B[B.spec != "heat_Tmax"]
deaths = {g: float(np.nansum(d[g])) for g in GROUPS}
FM = {(g, s): m.fwd_mean(d[g].to_numpy(float), s) for g in GROUPS for s in ["cold", "heat"]}
ok = np.isfinite(m.t); K = {"cold": K_COLD, "heat": K_HEAT}
W0 = W["All"]

# ---- per-replicate group quantities -------------------------------------------------------------------------------
rows = []
for r, x in B[B.spec == "breakpoint"].groupby("rep"):
    x = x.set_index("group"); c = B[(B.rep == r) & (B.spec == "common")].set_index("group")
    for g in GROUPS:
        for side, qk, bk in [("cold", "qc", "bc"), ("heat", "qh", "bh")]:
            q, b = round(x.loc[g, qk], 2), x.loc[g, bk]
            thr = None if side == "heat" and not HR[g] else m.risk_temp(q, b, K[side], side)   # no heat rule without a significant slope
            rows.append(dict(rep=r, group=g, side=side, breakpoint=100 * q, slope_common=pct(c.loc[g, bk]),
                             risk_level=m.temp_C(thr, W0) if thr is not None else np.nan,
                             attributable_fr=100 * m.an_fwd(FM[(g, side)], q, b, side).sum() / deaths[g],
                             flag=m.flag(thr, side)))
G = pd.DataFrame(rows)

# ---- tests per pair -----------------------------------------------------------------------------------------------------
T = []
for a, b in PAIRS:
    pair = f"{a}/{b}"
    for side in ["cold", "heat"]:
        both_heat = HR[a] and HR[b]
        A = G[(G.group == a) & (G.side == side)].set_index("rep"); Bq = G[(G.group == b) & (G.side == side)].set_index("rep")
        for met in ["breakpoint", "slope_common", "risk_level", "attributable_fr"]:
            if side == "heat" and met != "slope_common" and not both_heat:
                continue
            dl = (A[met] - Bq[met]).replace([np.inf, -np.inf], np.nan)
            lo, hi = interval(dl[dl.index >= 0])
            T.append(dict(metric=met, pair=pair, side=side, estimate=dl.loc[-1], lo=lo, hi=hi, p=p_two_sided(dl[dl.index >= 0])))
dc = read_tab(GROUPS_ST, "decomposition")
dc = dc[(dc.crosswalk == "rebuilt") & dc.component.isin(["gap", "geography", "frailty", "sensitivity"])]
names = {"gap": "dlnm_decomp_total", "geography": "dlnm_decomp_residence", "frailty": "dlnm_decomp_baseline", "sensitivity": "dlnm_decomp_response"}
for _, z in dc.iterrows():
    se = (z.hi - z.lo) / (2 * 1.959964)
    T.append(dict(metric=names[z.component], pair=z.pair, side=z.side, estimate=z.estimate, lo=z.lo, hi=z.hi,
                  p=float(2 * norm.sf(abs(z.estimate / se))) if se > 0 else np.nan))
T = pd.DataFrame(T)

# ---- families --------------------------------------------------------------------------------------------------------------
SEX, RACE = ["Female/Male"], ["Black/White"]
AGE3, AGE2, AGE75 = ["Age75plus/Under50", "Age75plus/Age50_74", "Age50_74/Under50"], ["Age75plus/Under50"], ["Age75plus/Under75"]
FAM = {"Sex": SEX, "Race": RACE, "Age (3 groups)": AGE3, "Age (75+ vs under 50)": AGE2,
       "Sex + race": SEX + RACE, "Sex + age (3)": SEX + AGE3, "Race + age (3)": RACE + AGE3,
       "All (age in 3)": SEX + RACE + AGE3, "All (age in 2)": SEX + RACE + AGE2,
       "Age (75+ vs under 75)": AGE75, "Sex + age (75+ vs under 75)": SEX + AGE75, "All (age 75+ vs under 75)": SEX + RACE + AGE75}
out = []
for fam, pairs in FAM.items():
    for met, x in T[T.pair.isin(pairs)].groupby("metric"):
        x = x.copy(); x["family"] = fam; x["n_tests"] = len(x); x["p_holm"] = holm(x.p.fillna(1).to_numpy())
        out.append(x)
L = pd.concat(out)[["family", "metric", "pair", "side", "estimate", "lo", "hi", "p", "p_holm", "n_tests"]]
write_tab(L, "multiplicity_tests" + SUF)
S = L.groupby(["metric", "family"], sort=False).apply(lambda x: pd.Series(dict(
    n_tests=len(x), sig_raw=int((x.p < .05).sum()), sig_holm=int((x.p_holm < .05).sum()),
    significant_raw="; ".join(f"{r.pair} {r.side} (p {r.p:.3f} -> {r.p_holm:.3f})" for r in x[x.p < .05].itertuples()))), include_groups=False).reset_index()
write_tab(S, "multiplicity_summary" + SUF)
print(S.to_string())
