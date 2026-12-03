"""contrast_tools.py - helpers to compare two groups (run every script from the 'Final folder' root).
Stacked conditional Poisson: two death series fitted jointly, each with its own strata and coefficients,
clusters (region x year-month) shared, so the covariance between the two groups' estimates is kept."""
import sys; sys.path.insert(0, "2. Scripts/00_setup")
import numpy as np, pandas as pd
from scipy.stats import norm
from config import *
from threshold_tools import *

class CPo(CP):
    """conditional Poisson with an offset (log expected deaths)."""
    def __init__(self, y, idx, st, clu, off):
        super().__init__(y, idx, st, clu)
        self.off = np.asarray(off, float)[self.idx]

    def fit(self, Xfull, se=False, maxit=40, tol=1e-8):
        X = Xfull[self.idx]; y, st, ns, Ys, off = self.y, self.st, self.ns, self.Ys, self.off
        k = X.shape[1]; b = np.zeros(k)
        def parts(b):
            eta = X @ b + off
            eta = eta - (np.bincount(st, weights=eta, minlength=ns) / self.nst)[st]
            w = np.exp(eta); p = w / np.bincount(st, weights=w, minlength=ns)[st]
            return p, Ys[st] * p
        for _ in range(maxit):
            p, mu = parts(b)
            M = np.column_stack([np.bincount(st, weights=p * X[:, j], minlength=ns) for j in range(k)])
            H = (X * mu[:, None]).T @ X - (M * Ys[:, None]).T @ M
            step = np.linalg.solve(H, X.T @ (y - mu)); b += step
            if np.max(np.abs(step)) < tol: break
        p, mu = parts(b)
        out = {"b": b}
        if se:
            M = np.column_stack([np.bincount(st, weights=p * X[:, j], minlength=ns) for j in range(k)])
            H = (X * mu[:, None]).T @ X - (M * Ys[:, None]).T @ M; Hi = np.linalg.inv(H)
            U = (X - M[st]) * (y - mu)[:, None]
            Uc = np.column_stack([np.bincount(self.clu, weights=U[:, j]) for j in range(k)]); G = Uc.shape[0]
            out["V"] = Hi @ (Uc.T @ Uc) @ Hi * G / (G - 1)
            out["phi"] = np.sum((y - mu) ** 2 / mu) / (len(y) - ns - k)
        return out


def stacked(m, ya, yb, XA, XB, use, st=None, off=None):
    """joint fit of two series; XA, XB: designs (n x k) for each; returns b, V for [A coefs, B coefs]."""
    n = len(ya); st = m.st if st is None else st
    yy = np.concatenate([ya, yb]); X = np.vstack([np.hstack([XA, np.zeros_like(XB)]), np.hstack([np.zeros_like(XA), XB])])
    ok = np.concatenate([use & ~np.isnan(ya), use & ~np.isnan(yb)])
    idx = np.where(ok)[0]
    S = np.concatenate([st, st + st.max() + 1]); C = np.concatenate([m.clu, m.clu])
    if off is None:
        return CP(yy, idx, S[idx], C[idx]).fit(X, se=True)
    return CPo(yy, idx, S[idx], C[idx], off).fit(X, se=True)


def contrast(b, V, c):
    c = np.asarray(c, float); est = c @ b; se = float(np.sqrt(c @ V @ c))
    return est, se, est - 1.96 * se, est + 1.96 * se, 2 * norm.sf(abs(est / se))


def holm(p):
    p = np.asarray(p, float); o = np.argsort(p); k = len(p); adj = np.empty(k); run = 0
    for i, j in enumerate(o):
        run = max(run, min(1, (k - i) * p[j])); adj[j] = run
    return adj


def deciles(d):
    reg = d.Region.to_numpy()
    ma21 = d.groupby("Region").Tmin_f.transform(lambda z: z.rolling(MAX_LAG + 1, min_periods=MAX_LAG + 1).mean())
    dec = np.clip(np.floor(ma21.groupby(reg).rank(pct=True).to_numpy() * 10), 0, 9)
    return ma21, dec
