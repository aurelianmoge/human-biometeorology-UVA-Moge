"""09_days_by_group.py - which days are at risk for which group, and what a single statewide rule misses.
  risk_level_split_groups.csv  region-days and cold-attributable deaths (backward, lags 0-21) by the excess risk of
                               the day under each group's own threshold model (none, 0-5%, 5-10%, 10-20%, >= 20%):
                               the group version of risk_level_split.csv (08).
  exclusive_days.csv           for a pair of groups, alert days a year (weighted by the pair's person-years) flagged
                               by the rule at T10 (cold) or T5 (heat) of A only, of B only, or of both; 95% intervals and
                               p-value (only A vs only B) from the 200 year-block bootstrap samples of 04.
  targeting_gain.csv           group rules (each group alerted at its own T_k) against the single all-deaths rule shifted
                               until it costs the same alert person-days: attributable deaths covered a year, and gain.
Ported from the earlier 09_robustness_and_policy/06_policy_metrics.py (same inputs, same results).
Output: tables/04_thresholds/risk_level_split_groups.csv, exclusive_days.csv, targeting_gain.csv"""
import sys; sys.path.insert(0, "2. Scripts/00_setup")
import numpy as np, pandas as pd
from config import *
from threshold_tools import *

d = load_panel(); rp = load_populations(); m = Model(d); POP, W = populations(d, rp)
F = read_tab(THRESH, "threshold_fits").set_index("group"); HEAT_RULE = F.heat_rule.to_dict()
B = read_tab(THRESH, "bootstrap_replicates"); B = B[B.spec == "breakpoint"]
ok = np.isfinite(m.t); NY = len(YEARS); K = {"cold": K_COLD, "heat": K_HEAT}
LABELS = ["no excess", "0–5%", "5–10%", "10–20%", "≥ 20%"]

# (a) days and cold-attributable deaths by the excess risk of the day, each group under its own model
rows = []
for g in GROUPS:
    y = d[g].to_numpy(float); qc, qh = F.loc[g, "cold_q"], F.loc[g, "heat_q"]
    fit = m.cp(y).fit(m.X(qc, qh)); eta = m.C[qc] @ fit["b"][:m.kc]
    use = m.ok & np.isfinite(y)
    an = np.where(use, y * (1 - np.exp(-eta)), 0)
    cls = pd.cut(np.expm1(eta), [-1e-9, 1e-12, .05, .10, .20, 10], labels=LABELS, include_lowest=True)
    L = pd.DataFrame({"risk": cls[use], "an": an[use], "one": 1.0}).groupby("risk", observed=False).agg(days=("one", "sum"), an=("an", "sum")).reset_index()
    L["days_per_year_per_region"] = L.days / NY / d.Region.nunique()
    L["share_days"] = L.days / L.days.sum(); L["share_an"] = L.an / L.an.sum()
    rows.append(L.assign(group=g))
S = pd.concat(rows)[["group", "risk", "days", "an", "days_per_year_per_region", "share_days", "share_an"]]
write_tab(S, "risk_level_split_groups"); print(S.round(3).to_string())

# (b) exclusive days and (c) gain at equal cost, in the full data (rep -1) and each bootstrap sample
m0 = Model(d, bases=False)
FM = {(g, s): m0.fwd_mean(d[g].to_numpy(float), s) for g in GROUPS for s in ["cold", "heat"]}
PAIRS_WHEN = [("Female", "Male"), ("Black", "White"), ("Age75plus", "Age50_74"), ("Age75plus", "Under50"), ("Age75plus", "Under75")]


def params(x):
    x = x.set_index("group")
    return {g: {"cold": (round(x.loc[g, "qc"], 2), x.loc[g, "bc"]), "heat": (round(x.loc[g, "qh"], 2), x.loc[g, "bh"])} for g in GROUPS}


def rule(p, g, side):
    if side == "heat" and not HEAT_RULE[g]:
        return None
    return m0.risk_temp(*p[g][side], K[side], side)


def evaluate(p):
    AN = {(g, s): m0.an_fwd(FM[(g, s)], *p[g][s], s) for g in GROUPS for s in ["cold", "heat"]}
    single = {s: rule(p, "All", s) for s in ["cold", "heat"]}
    fs = {s: m0.flag(single[s], s) for s in single}
    gain, excl = [], []
    for s in ["cold", "heat"]:
        sgn = 1 if s == "cold" else -1
        for part, gs in PARTITIONS.items():
            own = {g: m0.flag(rule(p, g, s), s) for g in gs}
            cost_own = sum((POP[g] * own[g]).sum() for g in gs); cov_own = sum(AN[(g, s)][own[g]].sum() for g in gs)
            cost = lambda sh: sum((POP[g] * m0.flag(single[s], s, sh)).sum() for g in gs)
            lo, hi = -15.0, 15.0
            for _ in range(40):
                mid = (lo + hi) / 2
                lo, hi = (mid, hi) if cost(sgn * mid) < cost_own else (lo, mid)
            fm_ = m0.flag(single[s], s, sgn * (lo + hi) / 2)
            cov_match = sum(AN[(g, s)][fm_].sum() for g in gs); pd_all = sum(POP[g][ok].sum() for g in gs)
            gain.append(dict(side=s, partition=part, alert_days_own=365.25 * cost_own / pd_all, alert_days_single=365.25 * cost(0) / pd_all,
                             covered_own=cov_own / NY, covered_single=sum(AN[(g, s)][fs[s]].sum() for g in gs) / NY,
                             covered_single_same_cost=cov_match / NY, gain=(cov_own - cov_match) / NY, total_AN=sum(AN[(g, s)].sum() for g in gs) / NY))
    for a, b in PAIRS_WHEN:
        w = POP[a] + POP[b]; Wt = w[ok].sum()
        for s in ["cold", "heat"]:
            fa, fb = m0.flag(rule(p, a, s), s), m0.flag(rule(p, b, s), s)
            f = lambda z: float(365.25 * (w * z).sum() / Wt)
            excl.append(dict(pair=f"{a}/{b}", side=s, only_A=f(fa & ~fb), only_B=f(fb & ~fa), both=f(fa & fb)))
    return pd.DataFrame(gain), pd.DataFrame(excl)


res = {r: evaluate(params(x)) for r, x in B.groupby("rep")}
def stack(i):
    return pd.concat([v[i].assign(rep=r) for r, v in res.items()])
def summarise(df, keys, vals):
    full = df[df.rep < 0].drop(columns="rep").set_index(keys)
    bt = df[df.rep >= 0].groupby(keys)[vals]
    for v in vals:
        full[f"{v}_lo"] = bt.quantile(.025)[v]; full[f"{v}_hi"] = bt.quantile(.975)[v]
    return full.reset_index()

GN = stack(0)
GS = summarise(GN, ["side", "partition"], ["gain", "alert_days_own"])
GS = GS.merge(GN[GN.rep >= 0].groupby(["side", "partition"]).gain.apply(lambda v: float((v > 0).mean())).rename("share_samples_gain_positive").reset_index())
write_tab(GS, "targeting_gain"); print(GS.round(1).to_string())

EX = stack(1)
ES = summarise(EX, ["pair", "side"], ["only_A", "only_B", "both"])
ES = ES.merge(EX[EX.rep >= 0].assign(dd=lambda z: z.only_A - z.only_B).groupby(["pair", "side"]).dd.apply(p_two_sided).rename("p_only_A_vs_only_B").reset_index())
write_tab(ES, "exclusive_days"); print(ES.round(1).to_string())
