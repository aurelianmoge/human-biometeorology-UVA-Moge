"""
03_threshold_fits.py - full-data threshold models and checks of their shape (RQ1, RQ2).
  (a) Hockey-stick model for the 8 death series (00_setup/threshold_tools.py). Reproduces
      01_threshold_model.R (replication_check.csv: largest absolute differences), and adds
      the slopes at the all-deaths thresholds ("common" slopes) and a heat-rule flag: a group gets a heat
      rule only if its heat slope is significant (p < 0.05), else its heat threshold is not defined.
  (b) Flat-bottom check (Davis): conditional Poisson on 5-percentile bins of mean Tmin over lags 0-21,
      reference P85-90, heat term as in (a). A flat-bottomed curve would give RR = 1 over the middle bins.
  (c) Sensitivity of the all-deaths cold breakpoint: strata length, lag window, season.
  (d) Onset by age (RQ3, "when"): the same binned model in deciles of mean Tmin, reference P80-90,
      for the 75+ and the 50-74 (all months: November-March has no day above P60, so no reference there).
Output: tables/04_thresholds/threshold_fits.csv, replication_check.csv, binned_curve.csv,
        breakpoint_sensitivity.csv, binned_curve_age.csv
"""
import sys; sys.path.insert(0, "2. Scripts/00_setup")
import numpy as np, pandas as pd
from scipy.stats import norm
from config import *
from threshold_tools import *

d = load_panel(); rp = load_populations(); m = Model(d); POP, W = populations(d, rp)

# ---- (a) fits ---------------------------------------------------------------------------------------------------
P = {g: m.profile(d[g].to_numpy(float)) for g in GROUPS}
QC0, QH0 = P["All"]["qc"], P["All"]["qh"]
rows = []
for g in GROUPS:
    p = P[g]; y = d[g].to_numpy(float); c = m.fit(y, QC0, QH0)
    cl, ch = prof_ci(p["pc"], m.QC, p["phi"]); hl, hh = prof_ci(p["ph"], m.QH, p["phi"])
    p_heat = 2 * norm.sf(abs(p["bh"] / p["sh"]))
    rows.append(dict(group=g, deaths=np.nansum(y), phi=p["phi"],
                     cold_q=p["qc"], cold_q_lo=cl, cold_q_hi=ch, cold_C=m.temp_C(m.TAU[p["qc"]], W[g]), cold_C_all_weights=m.temp_C(m.TAU[p["qc"]], W["All"]),
                     bc=p["bc"], sc=p["sc"], cold_slope=pct(p["bc"]), p_cold=2 * norm.sf(abs(p["bc"] / p["sc"])),
                     heat_q=p["qh"], heat_q_lo=hl, heat_q_hi=hh, heat_C=m.temp_C(m.TAU[p["qh"]], W[g]), heat_C_all_weights=m.temp_C(m.TAU[p["qh"]], W["All"]),
                     bh=p["bh"], sh=p["sh"], heat_slope=pct(p["bh"]), p_heat=p_heat, heat_rule=bool(p_heat < .05),
                     bc_common=c["bc"], sc_common=c["sc"], bh_common=c["bh"], sh_common=c["sh"]))
F = write_tab(pd.DataFrame(rows), "threshold_fits")
print(F[["group", "cold_q", "cold_q_lo", "cold_q_hi", "cold_C", "cold_slope", "heat_q", "heat_C", "heat_slope", "p_heat", "heat_rule"]].round(3).to_string())

R = read_tab(THRESH, "tm_thresholds").set_index("group")
Fi = F.set_index("group").loc[R.index]                                   # groups the R pipeline fits (no Under75)
chk = pd.DataFrame({"quantity": ["cold threshold (pct)", "cold threshold (C)", "cold slope (%/C)", "heat threshold (pct)", "heat slope (%/C)", "dispersion"],
                    "max_abs_diff_vs_R": [np.max(np.abs(100 * Fi.cold_q - R.cold_thr_pct)), np.max(np.abs(Fi.cold_C - R.cold_thr_C)),
                                          np.max(np.abs(Fi.cold_slope - R.cold_slope)), np.max(np.abs(100 * Fi.heat_q - R.heat_thr_pct)),
                                          np.max(np.abs(Fi.heat_slope - R.heat_slope)), np.max(np.abs(Fi.phi - R.phi))]})
write_tab(chk, "replication_check"); print(chk.round(6).to_string())

# ---- (b) binned curve ----------------------------------------------------------------------------------------------
reg = d.Region.to_numpy(); y = d.All.to_numpy(float)
ma21 = d.groupby("Region").Tmin_f.transform(lambda z: z.rolling(MAX_LAG + 1, min_periods=MAX_LAG + 1).mean())
binpos = np.clip(np.floor(ma21.groupby(reg).rank(pct=True).to_numpy() * 20), 0, 19)     # bin j = [5j, 5j+5)
REF = 17
bins = [j for j in range(20) if j != REF]
Xb = np.column_stack([(binpos == j).astype(float) for j in bins] + [m.H[QH0]])
fb = m.cp(y, rows=ma21.notna().to_numpy()).fit(Xb, se=True); se = np.sqrt(np.diag(fb["V"]))[:19]; b = fb["b"][:19]
mid = ma21.groupby(binpos).mean()
B = pd.DataFrame({"bin": bins, "pct_lo": [5 * j for j in bins], "ma21_C": mid.reindex(bins).to_numpy(),
                  "RR": np.exp(b), "lo": np.exp(b - 1.96 * se), "hi": np.exp(b + 1.96 * se), "p": 2 * norm.sf(np.abs(b / se))})
B = pd.concat([B, pd.DataFrame([dict(bin=REF, pct_lo=85, ma21_C=mid[REF], RR=1, lo=1, hi=1, p=np.nan)])]).sort_values("bin")
write_tab(B, "binned_curve"); print(B.round(3).to_string())

# ---- (c) breakpoint sensitivity (all deaths) --------------------------------------------------------------------------
def profile_design(cp, Cd, Hd, extra=None, kc=None):
    X = lambda qc, qh: np.column_stack([Cd[qc]] + ([] if Hd is None else [Hd[qh]]) + ([] if extra is None else [extra]))
    pc0 = [cp.fit(X(q, .90))["dev"] for q in m.QC]; qc = m.QC[int(np.argmin(pc0))]
    qh = .90 if Hd is None else m.QH[int(np.argmin([cp.fit(X(qc, q))["dev"] for q in m.QH]))]
    pc = np.array([cp.fit(X(q, qh))["dev"] for q in m.QC]); qc = m.QC[pc.argmin()]
    f = cp.fit(X(qc, qh), se=True); w = m.WC if Cd is m.C else np.ones(1)
    return qc, prof_ci(pc, m.QC, f["phi"]), pct(w @ f["b"][:len(w)])

lagma = lambda L: {q: pd.Series(np.maximum(m.TAU[q][m.ridx] - m.t, 0)).groupby(reg).transform(lambda z: z.rolling(L + 1, min_periods=L + 1).mean()).to_numpy()[:, None] for q in m.QC}
dow = pd.get_dummies(d.dow, drop_first=True).to_numpy(float)
doy = d.Date.dt.dayofyear.to_numpy() - 1
alt_st = lambda days: pd.factorize(d.Region + "_" + d.year.astype(str) + "_" + pd.Series(doy // days).astype(str))[0]
winter = d.month.isin([11, 12, 1, 2, 3]).to_numpy()
SPECS = [("Main: lags 0-21 (spline), strata region-year-month-dow", dict()),
         ("Cold lags 0-21, moving average", dict(Cd=lagma(21))),
         ("Cold lags 0-7, moving average", dict(Cd=lagma(7))),
         ("Cold lags 0-2, moving average", dict(Cd=lagma(2))),
         ("Strata region-year-10 days (+ day of week)", dict(st=alt_st(10), extra=dow)),
         ("Strata region-year-week (+ day of week)", dict(st=alt_st(7), extra=dow)),
         ("November-March days only (no heat term)", dict(rows=winter, Hd=None)),
         ("April-October days only", dict(rows=~winter))]
S = []
for label, kw in SPECS:
    cp = m.cp(y, rows=kw.get("rows"), st=kw.get("st"))
    qc, (lo, hi), sl = profile_design(cp, kw.get("Cd", m.C), kw.get("Hd", m.H), kw.get("extra"))
    S.append(dict(specification=label, cold_q=qc, lo=lo, hi=hi, cold_C=m.temp_C(m.TAU[qc], W["All"]), cold_slope=sl)); print(S[-1])
write_tab(pd.DataFrame(S), "breakpoint_sensitivity")

# ---- (d) onset by age: decile bins, reference P80-90 ------------------------------------------------------------------
dec = np.clip(np.floor(ma21.groupby(reg).rank(pct=True).to_numpy() * 10), 0, 9); REF10 = 8
mid10 = ma21.groupby(dec).mean()
A = []
keep = [j for j in range(10) if j != REF10]
for g in ["Age75plus", "Age50_74"]:
    Xd = np.column_stack([(dec == j).astype(float) for j in keep] + [m.H[QH0]])
    f = m.cp(d[g].to_numpy(float), rows=ma21.notna().to_numpy()).fit(Xd, se=True)
    b, se = f["b"][:9], np.sqrt(np.diag(f["V"]))[:9]
    for j, bj, sj in zip(keep, b, se):
        A.append(dict(group=g, decile=j, pct_lo=10 * j, ma21_C=mid10[j], excess_pct=100 * (np.exp(bj) - 1),
                      lo=100 * (np.exp(bj - 1.96 * sj) - 1), hi=100 * (np.exp(bj + 1.96 * sj) - 1)))
A = write_tab(pd.DataFrame(A), "binned_curve_age")
print(A.pivot_table(index=["pct_lo", "ma21_C"], columns="group", values="excess_pct").round(1).to_string())
