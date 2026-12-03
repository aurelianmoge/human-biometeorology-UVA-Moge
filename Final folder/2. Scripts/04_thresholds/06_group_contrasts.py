"""
06_group_contrasts.py - which group differences survive (RQ2, RQ3), from the bootstrap of 04_bootstrap.py.
  (a) Pair tests: difference in breakpoints, in slopes at each group's own breakpoints, and in slopes at
      the all-deaths thresholds ("common" slopes: same threshold, so only the response differs).
      Point = full data; 95% interval and two-sided p from the paired bootstrap; Holm adjustment within
      each family (5 pairs x cold/heat).
  (b) Risk-level temperatures T_k (the temperature at which deaths are raised by k%) for k = 2.5-30%, by
      group, and their gaps between groups split into an onset part (breakpoint) and a slope part:
        cold: T_k = onset - ln(1+k)/b,   gap(A-B) = [onset_A - onset_B] + [ln(1+k)/b_B - ln(1+k)/b_A]
      Temperatures use the all-population regional weights for every group, so a gap is not a
      difference in where the groups live. Heat only for groups with a heat rule (01).
  (b2) Each group against the all-deaths model (Cao et al.'s comparison): breakpoint and T_k, paired bootstrap,
      Holm across groups within each measure.
  (c) Sex contrast under model variants: heat on Tmax, May-September only, November-March only.
  (d) Age composition of the sex contrast. Deaths by sex x age are not published, only margins: a
      sex x age death table is rebuilt by IPF (census person-years by sex x age as seed, raked to the
      observed death margins). Each sex's age-expected slope = its deaths-weighted mean of the three
      age-group common slopes. Observed gap - age-expected gap = the part age structure cannot explain.
Output: tables/04_thresholds/pair_tests.csv, risk_levels.csv, risk_level_gaps.csv, group_vs_all.csv,
        sex_variants.csv, sex_age_composition.csv
"""
import sys; sys.path.insert(0, "2. Scripts/00_setup")
import numpy as np, pandas as pd
from config import *
from threshold_tools import *

d = load_panel(); rp = load_populations(); regs = sorted(d.Region.unique())
F = read_tab(THRESH, "threshold_fits").set_index("group")
B = read_tab(THRESH, "bootstrap_replicates")
w = rp[rp.Group == "All"].groupby("Region").Population.sum().reindex(regs); w = (w / w.sum()).to_numpy()
QS = np.unique(np.round(np.concatenate([B.qc, B.qh]), 2))
TAUW = {q: float(w @ d.groupby("Region").Tmin_f.quantile(q).reindex(regs).to_numpy()) for q in QS}
HEAT_RULE = F.heat_rule.to_dict()
full, boot = B[B.rep < 0], B[B.rep >= 0]
wide = lambda x, spec, col: x[x.spec == spec].pivot(index="rep", columns="group", values=col)

# ---- (a) pair tests ------------------------------------------------------------------------------------------
MEAS = [("thresholds", "cold breakpoint (pct points)", "breakpoint", "qc", lambda v: 100 * v),
        ("thresholds", "heat breakpoint (pct points)", "breakpoint", "qh", lambda v: 100 * v),
        ("own-breakpoint slopes", "cold slope (%/C)", "breakpoint", "bc", pct),
        ("own-breakpoint slopes", "heat slope (%/C)", "breakpoint", "bh", pct),
        ("common-threshold slopes", "cold slope (%/C)", "common", "bc", pct),
        ("common-threshold slopes", "heat slope (%/C)", "common", "bh", pct)]
rows = []
for fam, meas, spec, col, tr in MEAS:
    f0, bt = tr(wide(full, spec, col)).iloc[0], tr(wide(boot, spec, col))
    for a, b in PAIRS:
        dl = bt[a] - bt[b]; lo, hi = interval(dl)
        rows.append(dict(family=fam, measure=meas, pair=f"{a}/{b}", A=f0[a], B=f0[b], diff=f0[a] - f0[b], lo=lo, hi=hi, p_boot=p_two_sided(dl),
                         note="" if "heat" not in meas or spec == "common" or (HEAT_RULE[a] and HEAT_RULE[b]) else "a heat slope is not significant: heat threshold undefined"))
PT = pd.DataFrame(rows)
PT["p_holm"] = PT.groupby("family").p_boot.transform(lambda p: holm(p.fillna(1).to_numpy()))
write_tab(PT, "pair_tests"); print(PT.round(3).to_string())

# ---- (b) risk-level temperatures ---------------------------------------------------------------------------------
KS = [.025, .05, .10, .15, .20, .30]
def tk(x, side, k):
    """onset, slope part and T_k (deg C, all-population weights) for rows of B (spec breakpoint)."""
    q = x.qc if side == "cold" else x.qh; b = x.bc if side == "cold" else x.bh
    onset = q.round(2).map(TAUW); part = np.where(b > 0, np.log1p(k) / b, np.inf) * (-1 if side == "cold" else 1)
    return onset, pd.Series(part, index=x.index), onset + part
bp = B[B.spec == "breakpoint"].set_index(["rep", "group"])
RL, GAP = [], []
for side in ["cold", "heat"]:
    for k in KS:
        on, part, T = tk(bp, side, k)
        T = T.unstack("group"); on = on.unstack("group"); part = part.unstack("group")
        for g in GROUPS:
            if side == "heat" and not HEAT_RULE[g]:
                continue
            v = T.loc[T.index >= 0, g]; lo, hi = interval(v)
            RL.append(dict(group=g, side=side, k_pct=100 * k, onset_C=on.loc[-1, g], T_k=T.loc[-1, g], lo=lo, hi=hi,
                           share_reached=float(np.isfinite(v).mean())))
        for a, b in PAIRS:
            if side == "heat" and not (HEAT_RULE[a] and HEAT_RULE[b]):
                continue
            tot = (T[a] - T[b]).replace([np.inf, -np.inf], np.nan); don = on[a] - on[b]; dsl = (part[a] - part[b]).replace([np.inf, -np.inf], np.nan)
            r = tot.index >= 0
            GAP.append(dict(side=side, k_pct=100 * k, pair=f"{a}/{b}", gap=tot.loc[-1], gap_lo=interval(tot[r])[0], gap_hi=interval(tot[r])[1], p_boot=p_two_sided(tot[r]),
                            onset_part=don.loc[-1], onset_lo=interval(don[r])[0], onset_hi=interval(don[r])[1],
                            slope_part=dsl.loc[-1], slope_lo=interval(dsl[r])[0], slope_hi=interval(dsl[r])[1], n_valid=int(tot[r].notna().sum())))
write_tab(pd.DataFrame(RL), "risk_levels")

# ---- (b2) each group against the all-deaths model (Cao et al.'s comparison): breakpoint and T_k -------------------
VS = []
for side, k in [("cold", .10), ("heat", .05)]:
    on, part, T = tk(bp, side, k); T = T.unstack("group")
    q = (bp.qc if side == "cold" else bp.qh).unstack("group")
    for g in [g for g in GROUPS if g not in ("All", "Under75")]:
        if side == "heat" and not HEAT_RULE[g]:
            continue
        for meas, M, sc in [("breakpoint (pct points)", q, 100), (f"T{int(100 * k)} (C)", T, 1)]:
            dv = (sc * (M[g] - M["All"])).replace([np.inf, -np.inf], np.nan); r = dv.index >= 0
            lo, hi = interval(dv[r])
            VS.append(dict(side=side, measure=meas, group=g, diff=dv.loc[-1], lo=lo, hi=hi, p_boot=p_two_sided(dv[r])))
VS = pd.DataFrame(VS)
VS["p_holm"] = VS.groupby("measure").p_boot.transform(lambda p: holm(p.fillna(1).to_numpy()))
write_tab(VS, "group_vs_all"); print(VS.round(3).to_string())
G = write_tab(pd.DataFrame(GAP), "risk_level_gaps"); print(G[G.k_pct.isin([5, 10])].round(2).to_string())

# ---- (c) sex variants -----------------------------------------------------------------------------------------------
V = []
for spec in ["common", "heat_Tmax", "summer_only", "winter_only"]:
    for side, col in [("cold", "bc"), ("heat", "bh")]:
        x = pct(wide(B, spec, col))
        if x[["Female", "Male"]].isna().all().all():
            continue
        dl = x.Female - x.Male; r = dl.index >= 0; lo, hi = interval(dl[r])
        V.append(dict(spec=spec, side=side, female=x.loc[-1, "Female"], male=x.loc[-1, "Male"], diff=dl.loc[-1], lo=lo, hi=hi, p_boot=p_two_sided(dl[r])))
write_tab(pd.DataFrame(V), "sex_variants"); print(pd.DataFrame(V).round(3).to_string())

# ---- (d) age composition of the sex contrast ----------------------------------------------------------------------------
J = pd.read_csv(DERIVED / "county_joint_populations.csv"); J = J[J.Year.isin(YEARS)]
seed = J.groupby(["Sex", "Age"]).Population.sum().unstack().loc[["Female", "Male"], AGES]
T = ipf(seed, [d.Female.sum(), d.Male.sum()], [d[a].sum() for a in AGES])
share = pd.DataFrame(T / T.sum(1, keepdims=True), index=["Female", "Male"], columns=AGES)
C = []
for side, col in [("cold", "bc"), ("heat", "bh")]:
    x = pct(wide(B, "common", col))
    obs = x.Female - x.Male
    exp_ = (x[AGES] * share.loc["Female"]).sum(axis=1) - (x[AGES] * share.loc["Male"]).sum(axis=1)
    res = obs - exp_; r = obs.index >= 0
    C.append(dict(side=side, observed_gap=obs.loc[-1], observed_lo=interval(obs[r])[0], observed_hi=interval(obs[r])[1],
                  age_expected_gap=exp_.loc[-1], age_expected_lo=interval(exp_[r])[0], age_expected_hi=interval(exp_[r])[1],
                  residual_gap=res.loc[-1], residual_lo=interval(res[r])[0], residual_hi=interval(res[r])[1], p_residual=p_two_sided(res[r]),
                  share_explained_by_age=exp_.loc[-1] / obs.loc[-1]))
C = pd.DataFrame(C)
for g in ["Female", "Male"]:
    for a in AGES:
        C[f"death_share_{g}_{a}"] = share.loc[g, a]
write_tab(C, "sex_age_composition"); print(C.round(3).T.to_string())
