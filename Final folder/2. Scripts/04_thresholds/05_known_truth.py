"""
05_known_truth.py - what the methods report when the truth is known (RQ1, RQ2).
  (a) Breakpoint recovery. Simulated deaths on the real panel: expected deaths = observed stratum totals x
      a known curve, Poisson noise; the breakpoint is re-estimated by the profile likelihood of the main
      model. Three true cold curves (lag 0-21 mean Tmin), all scaled to the observed RR of the coldest
      5% bin (binned_curve.csv): log-linear below P90; convex with no plateau (sum of hockey sticks
      P30-P90); flat above P40 and linear below. Question: does a moderate breakpoint (P81) mean the
      curve has no flat bottom?
  (b) Random-split null. All deaths are split at random (binomial, 50/50 and 20/80) into two pseudo-groups
      with the SAME true curve. Each gets its own threshold model; every group metric of the paper is
      computed for them exactly as for real groups. Whatever differences appear are estimation noise:
        thresholds and T10 / T5 gaps; slopes at the all-deaths thresholds; the capture rate of the single
        all-deaths rule (share of a group's attributable deaths on its alert days); the "missed" share
        (attributable deaths on days the group's own rule flags and the single rule does not); the change
        in person-days at risk when each group gets its own rule (partition total).
Output: tables/04_thresholds/known_truth_breakpoints.csv, random_split_replicates.csv, random_split_summary.csv
(named random_split_* so as not to overwrite null_split_* of 01_threshold_model.R)
Runtime: about 20 min (NREP = 40).
"""
import sys; sys.path.insert(0, "2. Scripts/00_setup")
import numpy as np, pandas as pd
from config import *
from threshold_tools import *

rng = np.random.default_rng(SEED + 3)
d = load_panel(); rp = load_populations(); m = Model(d); POP, W = populations(d, rp)
F = read_tab(THRESH, "threshold_fits").set_index("group"); Bn = read_tab(THRESH, "binned_curve")
y = d.All.to_numpy(float); reg = d.Region.to_numpy()

# ---- (a) breakpoint recovery ------------------------------------------------------------------------------
ma = lambda x: pd.Series(x).groupby(reg).transform(lambda z: z.rolling(MAX_LAG + 1, min_periods=MAX_LAG + 1).mean()).to_numpy()
hs = {q: ma(np.maximum(m.TAU[q][m.ridx] - m.t, 0)) for q in m.QC}
use = m.ok & ~np.isnan(y)
cold5 = (pd.Series(ma(m.t)).groupby(reg).rank(pct=True) < .05).to_numpy()
target = np.log(Bn.loc[Bn.pct_lo == 0, "RR"].item())
TRUTH = {"log-linear below P90": hs[.90], "convex, no plateau": sum(hs[q] for q in m.QC if q <= .90), "flat above P40": hs[.40]}


def expected(f):
    """mu_i = Y_s exp(f_i) / sum_s exp(f): keeps every stratum's observed total."""
    st = m.st; w = np.where(use, np.exp(np.nan_to_num(f)), 0)
    Ys = np.bincount(st, weights=np.where(use, y, 0)); Ws = np.bincount(st, weights=w)
    return np.where(use, Ys[st] * w / np.where(Ws[st] > 0, Ws[st], 1), np.nan)


rec = []
for name, f in TRUTH.items():
    mu = expected(f * target / np.nanmean(f[cold5]))
    for r in range(NREP // 2):
        ys = np.where(np.isnan(mu), np.nan, rng.poisson(np.nan_to_num(mu)))
        p = m.profile(ys)
        rec.append(dict(truth=name, rep=r, cold_q=p["qc"], cold_C=m.temp_C(m.TAU[p["qc"]], W["All"])))
    print(name, pd.DataFrame(rec).query("truth == @name").cold_q.describe()[["mean", "min", "max"]].round(2).to_dict(), flush=True)
write_tab(pd.DataFrame(rec), "known_truth_breakpoints")

# ---- (b) random-split null ------------------------------------------------------------------------------------
pa = F.loc["All"]
common = {"cold": m.risk_temp(pa.cold_q, pa.bc, K_COLD, "cold"), "heat": m.risk_temp(pa.heat_q, pa.bh, K_HEAT, "heat")}
fc = {s: m.flag(common[s], s) for s in common}
res = []
for prob in [.5, .2]:
    for r in range(NREP):
        a = np.where(np.isnan(y), np.nan, rng.binomial(np.nan_to_num(y).astype(int), prob)); b = y - a
        row = dict(prob=prob, rep=r); tot = {"cold": [0, 0], "heat": [0, 0]}
        for g, yy, share in [("A", a, prob), ("B", b, 1 - prob)]:
            p = m.profile(yy); c = m.fit(yy, pa.cold_q, pa.heat_q); pop = share * POP["All"]
            row.update({f"{g}_qc": p["qc"], f"{g}_qh": p["qh"], f"{g}_bc": p["bc"], f"{g}_bh": p["bh"], f"{g}_bc_common": c["bc"], f"{g}_bh_common": c["bh"]})
            for side, k, q, bb in [("cold", K_COLD, p["qc"], p["bc"]), ("heat", K_HEAT, p["qh"], p["bh"])]:
                own = m.risk_temp(q, bb, k, side); fo = m.flag(own, side)
                an = m.an_fwd(m.fwd_mean(yy, side), q, bb, side); s_an = an.sum()
                row[f"{g}_T_{side}"] = m.temp_C(own, W["All"])
                row[f"{g}_capture_{side}"] = 100 * an[fc[side]].sum() / s_an if s_an > 0 else np.nan
                row[f"{g}_missed_{side}"] = 100 * an[fo & ~fc[side]].sum() / s_an if s_an > 0 else np.nan
                tot[side][0] += pop[fo].sum(); tot[side][1] += pop[fc[side]].sum()
        for side in tot:
            row[f"partition_days_change_{side}"] = 100 * (tot[side][0] / tot[side][1] - 1)
        res.append(row)
    print("split", prob, "done", flush=True)
N = write_tab(pd.DataFrame(res), "random_split_replicates")

# summary: spread of A - B differences (95th percentile of |A - B|) and of single-group values
rows = []
for prob, x in N.groupby("prob"):
    diffs = {"cold threshold (pct points)": 100 * (x.A_qc - x.B_qc), "heat threshold (pct points)": 100 * (x.A_qh - x.B_qh),
             "cold slope at common threshold (%/C)": pct(x.A_bc_common) - pct(x.B_bc_common),
             "heat slope at common threshold (%/C)": pct(x.A_bh_common) - pct(x.B_bh_common),
             "T10 cold (C)": x.A_T_cold - x.B_T_cold, "T5 heat (C)": x.A_T_heat - x.B_T_heat,
             "capture rate, cold (pp)": x.A_capture_cold - x.B_capture_cold, "capture rate, heat (pp)": x.A_capture_heat - x.B_capture_heat,
             "missed share, cold (pp)": x.A_missed_cold - x.B_missed_cold, "missed share, heat (pp)": x.A_missed_heat - x.B_missed_heat}
    for k, v in diffs.items():
        v = v.replace([np.inf, -np.inf], np.nan)
        rows.append(dict(prob=prob, metric=k, abs_diff_q95=np.nanpercentile(np.abs(v), 95), share_undefined=float(v.isna().mean())))
    for side in ["cold", "heat"]:
        for g, sh in [("A", prob), ("B", 1 - prob)]:
            for met in ["capture", "missed"]:
                v = x[f"{g}_{met}_{side}"]
                rows.append(dict(prob=prob, metric=f"{met} share, {side}, pseudo-group {g} ({round(100 * sh)}%)", lo=np.nanpercentile(v, 2.5), median=np.nanmedian(v), hi=np.nanpercentile(v, 97.5)))
        v = x[f"partition_days_change_{side}"]
        rows.append(dict(prob=prob, metric=f"partition person-days change, {side} (%)", lo=np.nanpercentile(v, 2.5), median=np.nanmedian(v), hi=np.nanpercentile(v, 97.5)))
S = write_tab(pd.DataFrame(rows), "random_split_summary"); print(S.round(2).to_string())
