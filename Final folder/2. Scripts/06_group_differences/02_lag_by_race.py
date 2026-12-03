"""
02_lag_by_race.py -- does the cold effect last longer for Black than for White Virginians?
Replication of DeGuzman et al. (2026, GeoHealth), then the same question with a formal test.

  (a) Their design: one statewide daily series per race; minimum temperature averaged over the 12 regions
      with weights = each region's deaths that day; quasi-Poisson, natural spline of time (3 df per year),
      day of week; cross-basis = quadratic B-spline of Tmin (2 equally spaced knots) x natural spline of lag
      0-21 (2 knots equally spaced on the log scale, intercept), as in dlnm; reference 5 deg C.
  (b) Our design: the 12 regions, each with its own Tmin; conditional Poisson (strata region x year x month x
      day of week), the same cross-basis, standard errors clustered by region x year-month; reference 5 deg C.
For each design and race: cumulative RR (lags 0-21) at -10 and 0 deg C, lag-specific RR at -10 deg C, the last
lag with a significant excess at -10 deg C ("duration"), and the share of the excess after lag 5.
Tests, Black vs White (separate deaths, so estimates independent): Wald test of the cumulative log RR at -10 C
(1 df), of the whole lag curve at -10 C (4 df), of the delayed share (delta method), of the whole surface (16 df).
Output: tables/06_group_differences/lag_by_race_curves.csv, lag_by_race_tests.csv
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "00_setup"))
from config import *
from threshold_tools import load_panel, CP
import numpy as np, pandas as pd
import statsmodels.api as sm
from patsy import dmatrix
from scipy.stats import chi2, norm

L, REF, XS = MAX_LAG, 5.0, [-10.0, 0.0]
lags = np.arange(L + 1)


def ns_basis(x, knots, lo, hi):
    """natural cubic spline basis with intercept (same span as splines::ns(..., intercept=TRUE))."""
    k = np.r_[lo, knots, hi]; K = len(k)
    d = lambda j: (np.maximum(x - k[j], 0) ** 3 - np.maximum(x - k[K - 1], 0) ** 3) / (k[K - 1] - k[j])
    return np.column_stack([np.ones_like(x), x] + [d(j) - d(K - 2) for j in range(K - 2)])


lk = np.exp(((1 + np.log(L)) / 3) * np.arange(1, 3) - 1)            # dlnm::logknots(21, nk = 2)
CL = ns_basis(lags.astype(float), lk, 0.0, float(L))                  # 22 x 4


def temp_basis(rng_):
    lo, hi = rng_
    kn = np.linspace(lo, hi, 4)[1:3]                                 # 2 equally spaced knots
    f = lambda x: np.asarray(dmatrix(f"bs(x, knots=({kn[0]}, {kn[1]}), degree=2, lower_bound={lo}, upper_bound={hi}) - 1",
                                     {"x": np.clip(x, lo, hi)}))
    return f


def crossbasis(x, groups, B):
    """x: temperature per row; groups: series id (lags within series); B: temperature basis -> rows x 16."""
    s = pd.Series(x)
    lagged = np.column_stack([s.groupby(groups).shift(l).to_numpy() for l in lags])     # rows x 22
    ok = np.isfinite(lagged).all(1)
    out = np.full((len(x), 4 * CL.shape[1]), np.nan)
    Bx = B(np.nan_to_num(lagged[ok].ravel())).reshape(ok.sum(), L + 1, -1)              # rows x 22 x 4
    out[ok] = np.einsum("rlj,lk->rjk", Bx, CL).reshape(ok.sum(), -1)
    return out


def summarise(eta, V, B, design, race):
    """lag-specific and cumulative RR at XS vs REF, and the parameters used by the tests."""
    nb = 4; E = eta.reshape(nb, -1); rows, par = [], {}
    dB = lambda x0: (B(np.array([x0])) - B(np.array([REF])))[0]                  # 4
    for x0 in XS:
        G = np.kron(dB(x0), np.eye(CL.shape[1]))                                   # gamma = G eta (lag coefficients)
        g, Vg = G @ eta, G @ V @ G.T
        lagc, lagv = CL @ g, np.einsum("lk,kj,lj->l", CL, Vg, CL)
        cum = np.ones(L + 1) @ CL; cv = cum @ Vg @ cum
        late = (lags > 5).astype(float) @ CL
        for l in lags:
            rows.append(dict(design=design, race=race, temp=x0, lag=l, RR=np.exp(lagc[l]),
                             lo=np.exp(lagc[l] - 1.96 * np.sqrt(lagv[l])), hi=np.exp(lagc[l] + 1.96 * np.sqrt(lagv[l]))))
        sig = lagc - 1.96 * np.sqrt(lagv) > 0
        first = int(np.argmax(sig)) if sig.any() else -1
        last = first
        while 0 <= last < L and sig[last + 1]:
            last += 1
        par[x0] = dict(g=g, Vg=Vg, cum=cum @ g, cum_se=np.sqrt(cv), late=late @ g, late_grad=late, cumv=cum,
                       duration=last, sig_lags=",".join(map(str, np.where(sig)[0])))
    return rows, par


P = load_panel()
P = P[P.year.between(YEARS[0], YEARS[-1])].sort_values(["Region", "Date"]).reset_index(drop=True)
races = ["Black", "White"]
curves, fits = [], {}

# ---- (a) statewide series, mortality-weighted Tmin (DeGuzman et al.) -------------------------------------------------------
w = P.All.clip(lower=0)
S = (P.assign(wt=w * P.Tmin_f).groupby("Date").agg(wt=("wt", "sum"), w=("All", "sum"), Black=("Black", "sum"),
     White=("White", "sum"), dow=("dow", "first")).reset_index())
S["tmin"] = S.wt / S.w
Ba = temp_basis((S.tmin.min(), S.tmin.max()))
cbA = crossbasis(S.tmin.to_numpy(), np.zeros(len(S)), Ba)
t = np.arange(len(S), dtype=float)
nyear = len(YEARS)
base = np.asarray(dmatrix(f"cr(t, df={3 * nyear}, constraints='center') + C(dow)", {"t": t, "dow": S.dow}))
okA = np.isfinite(cbA).all(1)
for r in races:
    X = np.column_stack([base, cbA])[okA]
    m = sm.GLM(S[r].to_numpy()[okA], X, family=sm.families.Poisson()).fit(scale="X2")
    k = cbA.shape[1]; eta, V = m.params[-k:], m.cov_params()[-k:, -k:]
    rows, par = summarise(eta, V, Ba, "statewide (DeGuzman et al.)", r)
    curves += rows; fits[("statewide (DeGuzman et al.)", r)] = (eta, V, par)

# ---- (b) 12 regions, conditional Poisson (this study) ----------------------------------------------------------------------
Bb = temp_basis((P.Tmin_f.min(), P.Tmin_f.max()))
cbB = crossbasis(P.Tmin_f.to_numpy(), P.Region.to_numpy(), Bb)
okB = np.isfinite(cbB).all(1)
st = (P.Region + "_" + P.year.astype(str) + "_" + P.month.astype(str) + "_" + P.dow.astype(str)).to_numpy()
clu = (P.Region + "_" + P.year.astype(str) + "_" + P.month.astype(str)).to_numpy()
idx = np.where(okB)[0]
for r in races:
    y = P[r].to_numpy(float)
    f = CP(y, idx[~np.isnan(y[idx])], st[idx[~np.isnan(y[idx])]], clu[idx[~np.isnan(y[idx])]]).fit(np.nan_to_num(cbB), se=True)
    V = f["V"]
    rows, par = summarise(f["b"], V, Bb, "12 regions (this study)", r)
    curves += rows; fits[("12 regions (this study)", r)] = (f["b"], V, par)

curves = write_tab(pd.DataFrame(curves), "lag_by_race_curves")

# ---- tests Black vs White ---------------------------------------------------------------------------------------------------
T = []
for design in ["statewide (DeGuzman et al.)", "12 regions (this study)"]:
    (eB, VB, pB), (eW, VW, pW) = fits[(design, "Black")], fits[(design, "White")]
    d = eB - eW; Vd = VB + VW
    surf = float(d @ np.linalg.solve(Vd, d))
    for x0 in XS:
        a, b = pB[x0], pW[x0]
        cumd = a["cum"] - b["cum"]; cumse = np.hypot(a["cum_se"], b["cum_se"])
        gd = a["g"] - b["g"]; Vgd = a["Vg"] + b["Vg"]
        lag_chi = float(gd @ np.linalg.solve(Vgd, gd))
        # delayed share = late / cum, delta method on gamma
        def share(p):
            s = p["late"] / p["cum"]
            grad = (p["late_grad"] * p["cum"] - p["late"] * p["cumv"]) / p["cum"] ** 2
            return s, float(np.sqrt(grad @ p["Vg"] @ grad))
        sB, seB = share(a); sW, seW = share(b)
        T.append(dict(design=design, temp=x0,
                      RR_cum_Black=np.exp(a["cum"]), RR_cum_Black_lo=np.exp(a["cum"] - 1.96 * a["cum_se"]), RR_cum_Black_hi=np.exp(a["cum"] + 1.96 * a["cum_se"]),
                      RR_cum_White=np.exp(b["cum"]), RR_cum_White_lo=np.exp(b["cum"] - 1.96 * b["cum_se"]), RR_cum_White_hi=np.exp(b["cum"] + 1.96 * b["cum_se"]),
                      ratio=np.exp(cumd), ratio_lo=np.exp(cumd - 1.96 * cumse), ratio_hi=np.exp(cumd + 1.96 * cumse),
                      p_cumulative=2 * norm.sf(abs(cumd / cumse)),
                      duration_Black=a["duration"], duration_White=b["duration"],
                      sig_lags_Black=a["sig_lags"], sig_lags_White=b["sig_lags"],
                      delayed_share_Black=sB, delayed_share_White=sW,
                      p_delayed_share=2 * norm.sf(abs((sB - sW) / np.hypot(seB, seW))),
                      p_lag_curve=chi2.sf(lag_chi, len(gd)), p_surface=chi2.sf(surf, len(d))))
T = write_tab(pd.DataFrame(T), "lag_by_race_tests")
pd.set_option("display.width", 250)
print(T.round(3).T.to_string())
print(curves.query("temp == -10 and lag in [0, 2, 5, 8, 10, 15, 21]").round(3).to_string())
