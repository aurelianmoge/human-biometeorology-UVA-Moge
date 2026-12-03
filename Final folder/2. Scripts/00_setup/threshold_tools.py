"""
threshold_tools.py - the hockey-stick threshold model of 04_thresholds/01_threshold_model.R, in Python
(numpy), plus the quantities built on it in stage 09. Same model, same data, same grids:

  log E[deaths_t] = stratum + b_c * sum_l w_l (tau_c - Tmin_{t-l})_+   (lags 0-21, natural-spline lag basis)
                            + b_h * sum_l     (Tmin_{t-l} - tau_h)_+   (lags 0-2, one coefficient per lag)
  strata region x year x month x day of week; tau = the same regional Tmin percentile in the 12 regions.

Conditional Poisson (Armstrong et al. 2014): the stratum intercepts are eliminated analytically. The
deviance equals that of the fixed-effect Poisson fit (fixest::fepois), so the profile likelihood, the
thresholds, the cumulative slopes b = sum(w * coef) and their region x year-month clustered SEs are those
of the R pipeline. The lag basis is lag_basis_ns21.csv, i.e. in R
  splines::ns(0:21, knots = dlnm::logknots(21, 3), intercept = TRUE)       (dlnm's default for crossbasis)

Derived quantities (equations in 4. Reports / Data_and_Methods):
  risk-level temperature   T_k = tau_c - ln(1+k)/b_c  (cold),  tau_h + ln(1+k)/b_h  (heat);  b <= 0: never reached
  forward attributable deaths  AN_t = (1 - exp(-b x_t)) * mean(Y_t, ..., Y_{t+L-1}),  x_t = degrees beyond tau,
                                L = 22 (cold) or 3 (heat), as an_fwd() in 04_thresholds/02_risk_level.R
"""
import numpy as np
import pandas as pd
from config import DERIVED, SETUP, GROUPS, MAX_LAG, YEARS

QC_GRID = np.round(np.arange(.30, .995, .01), 2)
QH_GRID = np.round(np.arange(.50, .995, .01), 2)
CHI2_95 = 3.841459


def load_panel():
    """region-day panel (export of analysis_panel.rds written by 01_data/07_analysis_panel.R)."""
    d = pd.read_csv(DERIVED / "analysis_panel.csv", parse_dates=["Date"]).sort_values(["Region", "Date"]).reset_index(drop=True)
    d["dow"] = d["dow"].astype(str)
    d["Under75"] = d["Under50"] + d["Age50_74"]
    return d


def load_populations():
    rp = pd.read_csv(DERIVED / "regional_populations.csv")
    u75 = rp[rp.Group.isin(["Under50", "Age50_74"])].groupby(["Region", "Year"], as_index=False).Population.sum().assign(Group="Under75")
    rp = pd.concat([rp, u75], ignore_index=True)
    return rp[rp.Year.isin(YEARS)]


class CP:
    """conditional Poisson for one outcome on a fixed set of rows (idx, repeats allowed) and strata."""

    def __init__(self, y, idx, st, clu=None):
        y = np.asarray(y, float)[idx]
        st = pd.factorize(st)[0]
        Ys = np.bincount(st, weights=y)
        keep = Ys[st] > 0                                    # strata without deaths carry no information
        self.idx, self.y = idx[keep], y[keep]
        self.st = pd.factorize(st[keep])[0]
        self.ns = self.st.max() + 1
        self.Ys = np.bincount(self.st, weights=self.y, minlength=self.ns)
        self.nst = np.bincount(self.st, minlength=self.ns)
        self.clu = None if clu is None else pd.factorize(np.asarray(clu)[keep])[0]

    def fit(self, Xfull, se=False, maxit=30, tol=1e-8):
        X = Xfull[self.idx]; y, st, ns, Ys = self.y, self.st, self.ns, self.Ys
        k = X.shape[1]; b = np.zeros(k)
        for _ in range(maxit):
            eta = X @ b
            eta -= (np.bincount(st, weights=eta, minlength=ns) / self.nst)[st]
            w = np.exp(eta); p = w / np.bincount(st, weights=w, minlength=ns)[st]; mu = Ys[st] * p
            M = np.column_stack([np.bincount(st, weights=p * X[:, j], minlength=ns) for j in range(k)])
            H = (X * mu[:, None]).T @ X - (M * Ys[:, None]).T @ M
            step = np.linalg.solve(H, X.T @ (y - mu))
            b += step
            if np.max(np.abs(step)) < tol:
                break
        eta = X @ b; eta -= (np.bincount(st, weights=eta, minlength=ns) / self.nst)[st]
        w = np.exp(eta); p = w / np.bincount(st, weights=w, minlength=ns)[st]; mu = Ys[st] * p
        dev = 2 * np.sum(np.where(y > 0, y * np.log(np.where(y > 0, y, 1) / mu), 0) - (y - mu))
        out = {"b": b, "dev": dev}
        if se:
            out["phi"] = np.sum((y - mu) ** 2 / mu) / (len(y) - ns - k)
            M = np.column_stack([np.bincount(st, weights=p * X[:, j], minlength=ns) for j in range(k)])
            H = (X * mu[:, None]).T @ X - (M * Ys[:, None]).T @ M
            Hi = np.linalg.inv(H)
            U = (X - M[st]) * (y - mu)[:, None]                  # score contributions
            Uc = np.column_stack([np.bincount(self.clu, weights=U[:, j]) for j in range(k)])
            G = Uc.shape[0]
            out["V"] = Hi @ (Uc.T @ Uc) @ Hi * G / (G - 1)       # clustered sandwich, small-sample factor as fixest
        return out


class Model:
    """bases on the threshold grids for one panel; profile and fit any outcome."""

    def __init__(self, d, QC=QC_GRID, QH=QH_GRID, bases=True):
        """bases=False: thresholds, rules and attributable deaths only (no model fitting)."""
        self.d, self.QC, self.QH = d, QC, QH
        self.regs = sorted(d.Region.unique())
        self.ridx = d.Region.map({r: i for i, r in enumerate(self.regs)}).to_numpy()
        self.t = d.Tmin_f.to_numpy()
        reg = d.Region.to_numpy()
        allq = np.unique(np.round(np.concatenate([QC, QH, np.arange(.01, 1, .01)]), 2))
        self.TAU = {q: d.groupby("Region").Tmin_f.quantile(q).reindex(self.regs).to_numpy() for q in allq}
        if not bases:
            return
        lagged = lambda x, L: np.column_stack([pd.Series(x).groupby(reg).shift(l).to_numpy() for l in range(L + 1)])
        Bc = pd.read_csv(SETUP / "lag_basis_ns21.csv").to_numpy()
        self.WC, self.WH = Bc.sum(0), np.ones(3)
        self.C = {q: lagged(np.maximum(self.TAU[q][self.ridx] - self.t, 0), MAX_LAG) @ Bc for q in QC}
        self.H = {q: lagged(np.maximum(self.t - self.TAU[q][self.ridx], 0), 2) for q in QH}
        self.kc = Bc.shape[1]
        self.ok = np.isfinite(self.C[QC[0]]).all(1) & np.isfinite(self.H[QH[0]]).all(1)
        self.st = pd.factorize(d.Region + "_" + d.year.astype(str) + "_" + d.month.astype(str) + "_" + d.dow)[0]
        self.clu = pd.factorize(d.Region + "_" + d.year.astype(str) + "_" + d.month.astype(str))[0]
        self.block = (d.Region + "_" + d.year.astype(str)).to_numpy()
        self.blocks = np.unique(self.block)
        self.rows_of = {b: np.where(self.block == b)[0] for b in self.blocks}
        self.years = np.unique(d.year)
        self.rows_of_year = {y: np.where(d.year.to_numpy() == y)[0] for y in self.years}

    # ---- design and fits ---------------------------------------------------------------------------------
    def X(self, qc, qh=None):
        return self.C[qc] if qh is None else np.column_stack([self.C[qc], self.H[qh]])

    def cp(self, y, rows=None, boot=None, st=None):
        """CP object on the usable rows; rows = optional boolean subset (season); boot = (idx, copy id) from boot_sample."""
        y = np.asarray(y, float)
        use = self.ok & ~np.isnan(y) & (True if rows is None else rows)
        if boot is None:
            idx = np.where(use)[0]; clu = self.clu[idx]; st = (self.st if st is None else st)[idx]
        else:
            bi, copy = boot; m = use[bi]; idx = bi[m]; c = copy[m].astype(np.int64)       # each drawn copy = its own strata
            st = self.st[idx].astype(np.int64) * 1000 + c; clu = self.clu[idx].astype(np.int64) * 1000 + c
        return CP(y, idx, st, clu)

    def slopes(self, f, heat=True):
        k = self.kc; b, V = f["b"], f["V"]
        out = {"phi": f["phi"], "bc": float(self.WC @ b[:k]), "sc": float(np.sqrt(self.WC @ V[:k, :k] @ self.WC))}
        if heat:
            out.update(bh=float(self.WH @ b[k:k + 3]), sh=float(np.sqrt(self.WH @ V[k:k + 3, k:k + 3] @ self.WH)))
        return out

    def fit(self, y, qc, qh, rows=None, boot=None, cp=None):
        cp = cp or self.cp(y, rows, boot)
        return self.slopes(cp.fit(self.X(qc, qh), se=True))

    def profile(self, y, rows=None, boot=None, QC=None, QH=None):
        """profile likelihood as tm_profile(): cold | heat P90, heat | best cold, cold | best heat."""
        QC = self.QC if QC is None else QC; QH = self.QH if QH is None else QH
        cp = self.cp(y, rows, boot)
        dev = lambda qc, qh: cp.fit(self.X(qc, qh))["dev"]
        pc0 = np.array([dev(q, .90) for q in QC]); qc = QC[pc0.argmin()]
        ph = np.array([dev(qc, q) for q in QH]); qh = QH[ph.argmin()]
        pc = np.array([dev(q, qh) for q in QC]); qc = QC[pc.argmin()]
        s = self.slopes(cp.fit(self.X(qc, qh), se=True))
        return dict(qc=float(qc), qh=float(qh), pc=pc, ph=ph, **s)

    # ---- bootstrap and null splits ---------------------------------------------------------------------------
    def boot_sample(self, rng, unit="year"):
        """block bootstrap; each drawn copy keeps its own strata.
        unit "year": the 16 years, all regions together (keeps the correlation between regions in a winter);
        unit "region_year": the 192 region-years independently (ignores it: intervals too narrow)."""
        rows = self.rows_of_year if unit == "year" else self.rows_of
        keys = self.years if unit == "year" else self.blocks
        pick = rng.choice(keys, len(keys), replace=True)
        idx = np.concatenate([rows[p] for p in pick])
        copy = np.concatenate([np.full(len(rows[p]), i) for i, p in enumerate(pick)])
        return idx, copy

    # ---- thresholds, rules and attributable deaths ---------------------------------------------------------------
    def risk_temp(self, q, b, k, side):
        """regional temperatures (deg C) at which excess risk k is reached; None if b <= 0 (never)."""
        if not np.isfinite(b) or b <= 0:
            return None
        dd = np.log1p(k) / b
        return self.TAU[q] - dd if side == "cold" else self.TAU[q] + dd

    def flag(self, thr, side, shift=0.0):
        """region-days beyond regional temperatures thr (+ shift, deg C); thr None = no day."""
        if thr is None:
            return np.zeros(len(self.t), bool)
        tt = thr[self.ridx] + shift
        return np.isfinite(self.t) & ((self.t < tt) if side == "cold" else (self.t > tt))

    def fwd_mean(self, y, side):
        """mean of Y_t..Y_{t+L-1} within region (frollmean(align = "left", na.rm = TRUE): NA where the window passes the series end)."""
        L = MAX_LAG + 1 if side == "cold" else 3
        y = np.asarray(y, float)
        fm = pd.Series(y[::-1]).groupby(self.ridx[::-1]).transform(lambda z: z.rolling(L, min_periods=1).mean()).to_numpy()[::-1]
        n_left = pd.Series(np.ones(len(y))[::-1]).groupby(self.ridx[::-1]).cumsum().to_numpy()[::-1]
        return np.where(n_left >= L, fm, np.nan)

    def an_fwd(self, fm, q, b, side):
        """forward attributable deaths per region-day (an_fwd of 04_risk_level.R); fm = fwd_mean(y, side)."""
        if not np.isfinite(b) or b <= 0:
            return np.zeros(len(self.t))
        tau = self.TAU[q][self.ridx]
        x = np.maximum(tau - self.t, 0) if side == "cold" else np.maximum(self.t - tau, 0)
        return np.where(np.isnan(x) | np.isnan(fm), 0, (1 - np.exp(-b * x)) * fm)

    def temp_C(self, thr, w):
        """regional temperatures -> population-weighted deg C (w = regional weights, see weights())."""
        return float(w @ thr) if thr is not None else -np.inf


def populations(d, rp):
    """person-days by group for every region-day (zero where Tmin is missing), and regional weights by group."""
    pop, w = {}, {}
    regs = sorted(d.Region.unique())
    for g in GROUPS:
        x = rp[rp.Group == g]
        pop[g] = d[["Region", "year"]].merge(x.rename(columns={"Year": "year"}), how="left", on=["Region", "year"])["Population"].fillna(0).to_numpy().copy()
        pop[g][np.isnan(d.Tmin_f.to_numpy())] = 0
        s = x.groupby("Region").Population.sum().reindex(regs)
        w[g] = (s / s.sum()).to_numpy()
    return pop, w


def prof_ci(prof, Q, phi):
    z = (prof - prof.min()) / phi
    return float(Q[z <= CHI2_95].min()), float(Q[z <= CHI2_95].max())


def interval(v, lo=.025, hi=.975):
    v = pd.Series(v).replace([np.inf, -np.inf], np.nan).dropna()
    return (v.quantile(lo), v.quantile(hi)) if len(v) else (np.nan, np.nan)


def p_two_sided(v):
    """bootstrap two-sided p for 'difference = 0': 2 x the smaller tail share."""
    v = pd.Series(v).replace([np.inf, -np.inf], np.nan).dropna()
    return float(min(1, 2 * min((v <= 0).mean(), (v >= 0).mean()))) if len(v) else np.nan


def pct(b):
    """log slope -> % change in deaths per 1 C."""
    return 100 * (np.exp(b) - 1)


def ipf(seed, row_margin, col_margin, iters=500):
    """iterative proportional fitting (Deming-Stephan): rake a seed table to row and column margins."""
    T = np.asarray(seed, float).copy(); r = np.asarray(row_margin, float); c = np.asarray(col_margin, float)
    r = r / r.sum() * c.sum()
    for _ in range(iters):
        T *= (r / T.sum(1))[:, None]; T *= (c / T.sum(0))[None, :]
    return T


def holm(p):
    """Holm-adjusted p-values."""
    p = np.asarray(p, float); o = np.argsort(p); n = len(p); adj = np.empty(n)
    adj[o] = np.minimum(1, np.maximum.accumulate((n - np.arange(n)) * p[o]))
    return adj
