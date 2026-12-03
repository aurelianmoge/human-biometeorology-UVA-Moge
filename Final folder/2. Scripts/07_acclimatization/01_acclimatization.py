"""01_acclimatization.py - is the risk of cold and heat set by absolute temperature or by the local climate?
Run from the 'Final folder' root (about 25 minutes).

A. Acclimatization coefficient lambda. Regional thresholds tau_r = tau0 + lambda * (c_r - mean c), with c_r the regional
   mean Tmin of the season (DJF for cold, JJA for heat). lambda from -1 to 3; lambda = 0: one absolute threshold in deg C for the whole state;
   lambda = 1: the threshold moves one for one with the local climate (full acclimatization). Profile likelihood over
   (tau0, lambda), same hockey-stick conditional Poisson as the main model (the other side fixed at the all-deaths
   percentile thresholds P81 cold / P93 heat). The main model (a common regional percentile) is the comparator.
B. Absolute vs relative exposure by group: nights >= 22 C vs >= regional P95; frost vs <= regional P5; and the heat and
   cold excess each group would have under the absolute (lambda = 0) and fitted (lambda-hat) models.
C. Within-season acclimatization: early- vs late-season slopes (heat May-Jun vs Jul-Sep; cold Oct-Dec vs Jan-Mar),
   and the first exceedance days of the summer vs later ones; group contrasts (stacked fits, shared clusters).
D. Over time: 2005-12 vs 2013-20, thresholds and slopes by group.
E. Region by region: one hockey-stick model per region (all deaths) and the DLNM regional MMTs, against climate.
Output: tables/07_acclimatization/regional_climate.csv, acclim_lambda.csv, acclim_lambda_profiles.csv,
        acclim_exposure_by_group.csv, acclim_exposure_by_region.csv, acclim_season.csv, acclim_periods.csv,
        acclim_period_change.csv, acclim_regions.csv, acclim_regional_regressions.csv
"""
import sys, time
sys.path.insert(0, "2. Scripts/00_setup")
import numpy as np, pandas as pd
from scipy.stats import norm, chi2, t as tdist
from config import *
from threshold_tools import *
from contrast_tools import stacked, contrast, holm

t0 = time.time()
d = load_panel(); m = Model(d); rp = load_populations(); pop, wts = populations(d, rp)
reg = d.Region.to_numpy(); ridx = m.ridx; T = m.t; regs = m.regs
mon = d.month.to_numpy(); yr = d.year.to_numpy()
Bc = pd.read_csv(SETUP / "lag_basis_ns21.csv").to_numpy()
Tl = np.column_stack([pd.Series(T).groupby(reg).shift(l).to_numpy() for l in range(MAX_LAG + 1)])
G8 = ["All", "Female", "Male", "Black", "White", "Under50", "Age50_74", "Age75plus"]

# regional climate
clim = pd.DataFrame({"Region": regs})
for name, months in [("ann", range(1, 13)), ("djf", [12, 1, 2]), ("jja", [6, 7, 8])]:
    clim[name] = [T[(reg == r) & np.isin(mon, list(months))].mean() for r in regs]
clim["sd"] = [T[reg == r].std() for r in regs]
def mft(x):       # most frequent temperature: mode of a Gaussian kernel density (Yin et al. 2019)
    g = np.linspace(np.nanmin(x), np.nanmax(x), 600); h = 1.06 * np.nanstd(x) * len(x) ** -.2
    return g[np.argmax(np.exp(-.5 * ((g[:, None] - x[None, :]) / h) ** 2).sum(1))]
clim["mft"] = [mft(T[reg == r]) for r in regs]
clim["P05"] = [m.TAU[.05][i] for i in range(12)]; clim["P95"] = [m.TAU[.95][i] for i in range(12)]
write_tab(clim, "regional_climate")
print(clim.round(2).to_string())

def cold_X(tau): return np.maximum(tau[ridx][:, None] - Tl, 0) @ Bc
Tl3 = Tl[:, :3]
def heat_X(tau): return np.maximum(Tl3 - tau[ridx][:, None], 0)

F = read_tab(THRESH, "threshold_fits").set_index("group"); QC0, QH0 = F.loc["All", "cold_q"], F.loc["All", "heat_q"]   # all-deaths thresholds
CP_ = {g: m.cp(d[g].to_numpy(float)) for g in G8}
phi = {g: CP_[g].fit(m.X(QC0, QH0), se=True)["phi"] for g in G8}

# ---------------- A. acclimatization coefficient ------------------------------------------------------------------
LAM = np.round(np.arange(-1, 3.001, .1), 2)
GRID = {"cold": np.arange(5, 24.01, .5), "heat": np.arange(16, 28.01, .25)}
CREF = {"cold": clim.djf.to_numpy(), "heat": clim.jja.to_numpy()}
rowsA, profA = [], []
for side, ref, groups in [("cold", "season", G8), ("heat", "season", G8), ("cold", "annual", ["All"]), ("heat", "annual", ["All"])]:
    cr = CREF[side] if ref == "season" else clim.ann.to_numpy(); c = cr - cr.mean()
    other = m.H[QH0] if side == "cold" else m.C[QC0]
    def design_s(tau):
        return np.column_stack([cold_X(tau), other]) if side == "cold" else np.column_stack([other, heat_X(tau)])
    dev = {g: np.full((len(GRID[side]), len(LAM)), np.nan) for g in groups}
    for i, t0_ in enumerate(GRID[side]):
        for j, lam in enumerate(LAM):
            X = design_s(t0_ + lam * c)
            for g in groups:
                dev[g][i, j] = CP_[g].fit(X)["dev"]
    for g in groups:
        D = dev[g]; prof = D.min(0); jb = prof.argmin(); ib = D[:, jb].argmin()
        z = (prof - prof.min()) / phi[g]; ok = LAM[z <= CHI2_95]
        s_ = m.slopes(CP_[g].fit(design_s(GRID[side][ib] + LAM[jb] * c), se=True))
        b, se = (s_["bc"], s_["sc"]) if side == "cold" else (s_["bh"], s_["sh"])
        rowsA.append(dict(side=side, climate_ref=ref, group=g, lam=LAM[jb], lam_lo=ok.min(), lam_hi=ok.max(), tau0=GRID[side][ib],
                          slope_pct=pct(b), slope_lo=pct(b - 1.96 * se), slope_hi=pct(b + 1.96 * se),
                          dD_abs=z[LAM == 0][0], p_abs=float(chi2.sf(z[LAM == 0][0], 1)),
                          dD_full=z[np.isclose(LAM, 1)][0], p_full=float(chi2.sf(z[np.isclose(LAM, 1)][0], 1)),
                          lam_at_edge=bool(jb in (0, len(LAM) - 1)), ci_at_edge=bool(ok.min() == LAM[0] or ok.max() == LAM[-1]),
                          tau0_at_edge=bool(ib in (0, len(GRID[side]) - 1))))
        profA += [dict(side=side, climate_ref=ref, group=g, lam=l, dD=v) for l, v in zip(LAM, z)]
    print(side, ref, "done", round(time.time() - t0), "s", flush=True)
A = write_tab(pd.DataFrame(rowsA), "acclim_lambda"); write_tab(pd.DataFrame(profA), "acclim_lambda_profiles")
print(A.round(2).to_string())
A = A[A.climate_ref == "season"]

# slopes and group contrasts at the all-deaths lambda-hat model (and at lambda = 0)
def design(lc, lh, tc, th):
    return np.column_stack([cold_X(tc + lc * (CREF["cold"] - CREF["cold"].mean())), heat_X(th + lh * (CREF["heat"] - CREF["heat"].mean()))])
aA = A[A.group == "All"].set_index("side")
X_hat = design(aA.loc["cold", "lam"], aA.loc["heat", "lam"], aA.loc["cold", "tau0"], aA.loc["heat", "tau0"])
# absolute model: best tau0 at lambda = 0 for all deaths
def best_tau0(side, lam, g="All"):
    c = CREF[side] - CREF[side].mean(); best = (np.inf, None)
    for t0_ in GRID[side]:
        tau = t0_ + lam * c
        X = np.column_stack([cold_X(tau), m.H[QH0]]) if side == "cold" else np.column_stack([m.C[QC0], heat_X(tau)])
        dv = CP_[g].fit(X)["dev"]; best = min(best, (dv, t0_), key=lambda z: z[0])
    return best[1]
tc0, th0 = best_tau0("cold", 0.), best_tau0("heat", 0.)
X_abs = design(0., 0., tc0, th0)

# ---------------- B. absolute vs relative exposure and expected excess by group ------------------------------------
fitA = {nm: m.slopes(CP_["All"].fit(X, se=True)) for nm, X in [("abs", X_abs), ("hat", X_hat), ("pct", m.X(QC0, QH0))]}
def excess(nm, side):
    """mean excess risk (exp(b x) - 1) per region-day under model nm, all-deaths slope; per region."""
    if nm == "pct":
        tau = m.TAU[QC0] if side == "cold" else m.TAU[QH0]
    else:
        lam = 0. if nm == "abs" else aA.loc[side, "lam"]; t0_ = (tc0 if side == "cold" else th0) if nm == "abs" else aA.loc[side, "tau0"]
        tau = t0_ + lam * (CREF[side] - CREF[side].mean())
    if side == "cold":
        ma = pd.Series(T).groupby(reg).transform(lambda z: z.rolling(MAX_LAG + 1).mean()).to_numpy()
        x = np.maximum(tau[ridx] - ma, 0); b = fitA[nm]["bc"]
    else:
        ma = pd.Series(T).groupby(reg).transform(lambda z: z.rolling(3).mean()).to_numpy()
        x = np.maximum(ma - tau[ridx], 0); b = fitA[nm]["bh"]
    e = np.expm1(b * x)
    return pd.Series(e).groupby(reg).mean().reindex(regs).to_numpy()
rowsB = []
ind = {"warm_nights_22C": T >= 22, "nights_ge_regional_P95": T >= m.TAU[.95][ridx],
       "frost_days_0C": T < 0, "days_le_regional_P05": T <= m.TAU[.05][ridx],
       "nights_ge_20C": T >= 20, "nights_ge_regional_P90": T >= m.TAU[.90][ridx]}
perreg = {k: pd.Series(v.astype(float)).groupby(reg).mean().reindex(regs).to_numpy() * 365.25 for k, v in ind.items()}
for nm in ["abs", "hat", "pct"]:
    for side in ["cold", "heat"]:
        perreg[f"excess_{side}_{nm}"] = 100 * excess(nm, side)
for g in G8:
    r = {"group": g}
    for k, v in perreg.items():
        r[k] = float(wts[g] @ v)
    rowsB.append(r)
B = pd.DataFrame(rowsB); write_tab(B, "acclim_exposure_by_group")
write_tab(pd.DataFrame({"Region": regs, **perreg}), "acclim_exposure_by_region")
print(B.set_index("group").T.round(2).to_string())
print({k: {kk: round(float(vv), 5) for kk, vv in v.items()} for k, v in fitA.items()}, "tau0 abs", tc0, th0)

# ---------------- C. within-season acclimatization -----------------------------------------------------------------
Xc, Xh = m.C[QC0], m.H[QH0]; kc = Xc.shape[1]
early_h = np.isin(mon, [5, 6]); late_h = np.isin(mon, [7, 8, 9])
early_c = np.isin(mon, [10, 11, 12]); late_c = np.isin(mon, [1, 2, 3])
# rank of the heat-exceedance night within its region-year (first summer exceedances vs later)
exc = (T > m.TAU[QH0][ridx]).astype(int)
rank = pd.Series(exc).groupby([reg, yr]).cumsum().to_numpy()
first5 = (rank <= 5)                           # day on or before the 5th exceedance of the year
Xseas = np.column_stack([Xc * early_c[:, None], Xc * late_c[:, None], Xh * early_h[:, None], Xh * late_h[:, None],
                         Xc * ~(early_c | late_c)[:, None], Xh * ~(early_h | late_h)[:, None]])
Xfirst = np.column_stack([Xc, Xh * first5[:, None], Xh * ~first5[:, None]])
WC = m.WC; z0 = lambda k: np.zeros(k)
cvec = {"cold_early": np.r_[WC, z0(kc), z0(6), z0(kc), z0(3)], "cold_late": np.r_[z0(kc), WC, z0(6), z0(kc), z0(3)],
        "heat_early": np.r_[z0(2 * kc), np.ones(3), z0(3), z0(kc), z0(3)], "heat_late": np.r_[z0(2 * kc), z0(3), np.ones(3), z0(kc), z0(3)]}
cfirst = {"heat_first5": np.r_[z0(kc), np.ones(3), z0(3)], "heat_after5": np.r_[z0(kc), z0(3), np.ones(3)]}
rowsC = []
use = m.ok
for g in G8:
    f = CP_[g].fit(Xseas, se=True); f2 = CP_[g].fit(Xfirst, se=True)
    for nm, (fv, cv) in {**{k: (f, v) for k, v in cvec.items()}, **{k: (f2, v) for k, v in cfirst.items()}}.items():
        e, se, lo, hi, p = contrast(fv["b"], fv["V"], cv)
        rowsC.append(dict(group=g, term=nm, slope_pct=pct(e), lo=pct(lo), hi=pct(hi), p=p))
    for nm, cv in [("cold_early_minus_late", cvec["cold_early"] - cvec["cold_late"]), ("heat_early_minus_late", cvec["heat_early"] - cvec["heat_late"])]:
        e, se, lo, hi, p = contrast(f["b"], f["V"], cv); rowsC.append(dict(group=g, term=nm, slope_pct=100 * e, lo=100 * lo, hi=100 * hi, p=p))
    e, se, lo, hi, p = contrast(f2["b"], f2["V"], cfirst["heat_first5"] - cfirst["heat_after5"])
    rowsC.append(dict(group=g, term="heat_first5_minus_after", slope_pct=100 * e, lo=100 * lo, hi=100 * hi, p=p))
# group contrasts of the early-late difference (difference in differences), stacked fits
for A_, B_ in [("Age75plus", "Age50_74"), ("Black", "White"), ("Female", "Male")]:
    ya, yb = d[A_].to_numpy(float), d[B_].to_numpy(float)
    for nmX, X, cv in [("seasonal", Xseas, {"cold": cvec["cold_early"] - cvec["cold_late"], "heat": cvec["heat_early"] - cvec["heat_late"]}),
                       ("first5", Xfirst, {"heat": cfirst["heat_first5"] - cfirst["heat_after5"]})]:
        f = stacked(m, ya, yb, X, X, use); k = X.shape[1]
        for side, v in cv.items():
            e, se, lo, hi, p = contrast(f["b"], f["V"], np.r_[v, -v])
            rowsC.append(dict(group=f"{A_}-{B_}", term=f"{side}_{nmX}_DiD", slope_pct=100 * e, lo=100 * lo, hi=100 * hi, p=p))
C = pd.DataFrame(rowsC); write_tab(C, "acclim_season")
print(C.round(3).to_string())

# ---------------- D. over time ------------------------------------------------------------------------------------
rowsD = []
for per, rows in [("2005-12", yr <= 2012), ("2013-20", yr >= 2013)]:
    for g in G8:
        pr = m.profile(d[g].to_numpy(float), rows=rows)
        ci_c = prof_ci(pr["pc"], m.QC, pr["phi"]); ci_h = prof_ci(pr["ph"], m.QH, pr["phi"])
        cpr = m.cp(d[g].to_numpy(float), rows=rows); fc = m.slopes(cpr.fit(m.X(QC0, QH0), se=True))
        rowsD.append(dict(period=per, group=g, cold_q=pr["qc"], cold_q_lo=ci_c[0], cold_q_hi=ci_c[1],
                          cold_C=float(wts[g] @ m.TAU[pr["qc"]]), heat_q=pr["qh"], heat_q_lo=ci_h[0], heat_q_hi=ci_h[1],
                          heat_C=float(wts[g] @ m.TAU[pr["qh"]]),
                          cold_slope_own=pct(pr["bc"]), heat_slope_own=pct(pr["bh"]),
                          cold_slope_common=pct(fc["bc"]), cold_lo=pct(fc["bc"] - 1.96 * fc["sc"]), cold_hi=pct(fc["bc"] + 1.96 * fc["sc"]),
                          heat_slope_common=pct(fc["bh"]), heat_lo=pct(fc["bh"] - 1.96 * fc["sh"]), heat_hi=pct(fc["bh"] + 1.96 * fc["sh"])))
Dd = pd.DataFrame(rowsD)
# change in common-threshold slopes between periods (interaction), per group
late = (yr >= 2013)
Xper = np.column_stack([m.C[QC0], m.H[QH0], m.C[QC0] * late[:, None], m.H[QH0] * late[:, None]])
rows2 = []
for g in G8:
    f = CP_[g].fit(Xper, se=True)
    for side, v in [("cold", np.r_[z0(kc + 3), WC, z0(3)]), ("heat", np.r_[z0(kc + 3), z0(kc), np.ones(3)])]:
        e, se, lo, hi, p = contrast(f["b"], f["V"], v); rows2.append(dict(group=g, side=side, change_pct_per_C=100 * e, lo=100 * lo, hi=100 * hi, p=p))
write_tab(Dd, "acclim_periods"); write_tab(pd.DataFrame(rows2), "acclim_period_change")
print(Dd.round(2).to_string()); print(pd.DataFrame(rows2).round(3).to_string())

# ---------------- E. region by region ----------------------------------------------------------------------------
rowsE = []
yall = d.All.to_numpy(float)
for i, r in enumerate(regs):
    rows = reg == r
    pr = m.profile(yall, rows=rows)
    ci_c = prof_ci(pr["pc"], m.QC, pr["phi"]); ci_h = prof_ci(pr["ph"], m.QH, pr["phi"])
    cpr = m.cp(yall, rows=rows); fc = m.slopes(cpr.fit(m.X(QC0, QH0), se=True))
    rowsE.append(dict(Region=r, cold_q=pr["qc"], cold_q_lo=ci_c[0], cold_q_hi=ci_c[1], cold_C=m.TAU[pr["qc"]][i],
                      cold_C_lo=m.TAU[ci_c[0]][i], cold_C_hi=m.TAU[ci_c[1]][i],
                      heat_q=pr["qh"], heat_q_lo=ci_h[0], heat_q_hi=ci_h[1], heat_C=m.TAU[pr["qh"]][i],
                      heat_C_lo=m.TAU[ci_h[0]][i], heat_C_hi=m.TAU[ci_h[1]][i],
                      bc=fc["bc"], sc=fc["sc"], bh=fc["bh"], sh=fc["sh"],
                      P81_C=m.TAU[QC0][i], P93_C=m.TAU[QH0][i]))
E = pd.DataFrame(rowsE).merge(clim, on="Region"); write_tab(E, "acclim_regions")
print(E.round(2).to_string())

def wls(y, x, w):
    X = np.column_stack([np.ones_like(x), x]); W = np.diag(w)
    b = np.linalg.solve(X.T @ W @ X, X.T @ W @ y); r = y - X @ b
    s2 = (r ** 2 * w).sum() / (len(y) - 2); V = s2 * np.linalg.inv(X.T @ W @ X)
    se = np.sqrt(V[1, 1]); tdf = len(y) - 2
    return b[1], se, b[1] - tdist.ppf(.975, tdf) * se, b[1] + tdist.ppf(.975, tdf) * se, 2 * tdist.sf(abs(b[1] / se), tdf)
rowsW = []
# heat and cold slopes (deg C scale, at the common percentile thresholds) vs climate
for yv, sev, lab, xv in [("bh", "sh", "heat slope (log/C) vs JJA mean Tmin", "jja"), ("bc", "sc", "cold slope (log/C) vs DJF mean Tmin", "djf"),
                         ("heat_C", None, "heat threshold (C) vs JJA mean Tmin", "jja"), ("cold_C", None, "cold threshold (C) vs DJF mean Tmin", "djf"),
                         ("P93_C", None, "P93 (C) vs JJA mean Tmin [reference: 1 = percentile scale]", "jja")]:
    w = 1 / E[sev].to_numpy() ** 2 if sev else (1 / ((E[yv + "_hi"] - E[yv + "_lo"]).clip(lower=.5) / 3.92) ** 2).to_numpy() if yv + "_hi" in E else np.ones(12)
    rowsW.append(dict(relation=lab, **dict(zip(["slope", "se", "lo", "hi", "p"], wls(E[yv].to_numpy(), E[xv].to_numpy(), w)))))
R = read_tab(CURVES, "regional_mmt").merge(clim, left_on="region", right_on="Region")
for est in ["stage1", "blup"]:
    for g in ["All", "Black", "White", "Age75plus"]:
        s = R[(R.estimate == est) & (R.group == g)]
        w = 1 / ((s.mmt_hi - s.mmt_lo).clip(lower=.5) / 3.92) ** 2
        rowsW.append(dict(relation=f"MMT {est} {g} (C) vs annual mean Tmin", **dict(zip(["slope", "se", "lo", "hi", "p"], wls(s.mmt_C.to_numpy(), s.ann.to_numpy(), w.to_numpy())))))
        rowsW.append(dict(relation=f"MMT {est} {g} (C) vs MFT", **dict(zip(["slope", "se", "lo", "hi", "p"], wls(s.mmt_C.to_numpy(), s.mft.to_numpy(), w.to_numpy())))))
# regional attributable fractions (age-standardised) vs climate, from 04_burden_decomposition
dr = read_tab(GROUPS_ST, "decomposition_regions").merge(clim, on="Region")
for yv, sev, xv in [("heat_std", "se_heat_std", "jja"), ("cold_af_std", "se_cold_af_std", "djf"), ("cold_std", "se_cold_std", "djf")]:
    rowsW.append(dict(relation=f"{yv} vs {xv} mean Tmin", **dict(zip(["slope", "se", "lo", "hi", "p"], wls(dr[yv].to_numpy(), dr[xv].to_numpy(), 1 / dr[sev].to_numpy() ** 2)))))
W = pd.DataFrame(rowsW); write_tab(W, "acclim_regional_regressions")
print(W.round(3).to_string())
print("total", round(time.time() - t0), "s")
