"""08_threshold_sensitivity.py - what the choice of a threshold changes, and where the cold deaths fall (all deaths).
  threshold_sensitivity.csv  cold slope, deviance and T5, T10, T20 when the cold threshold is set at P50 ... P95
                             (heat at the all-deaths threshold): how the fit changes as the threshold changes;
  risk_level_split.csv       region-days and cold-attributable deaths (backward, lags 0-21) by the excess risk of the
                             day under the all-deaths threshold model: none, 0-5%, 5-10%, 10-20%, >= 20%.
Output: tables/04_thresholds/threshold_sensitivity.csv, risk_level_split.csv"""
import sys; sys.path.insert(0, "2. Scripts/00_setup")
import numpy as np, pandas as pd
from config import *
from threshold_tools import *

d = load_panel(); m = Model(d); rp = load_populations(); pop, wts = populations(d, rp)
y = d.All.to_numpy(float); cp = m.cp(y)
F = read_tab(THRESH, "threshold_fits").set_index("group"); QC0, QH0, phi = F.loc["All", "cold_q"], F.loc["All", "heat_q"], F.loc["All", "phi"]

rows = []
for q in [.50, .60, .70, .75, QC0, .85, .90, .95]:
    f = m.slopes(cp.fit(m.X(q, QH0), se=True)); tau = float(wts["All"] @ m.TAU[q])
    rows.append(dict(q=q, tau_C=tau, b=f["bc"], slope_pct=pct(f["bc"]), lo=pct(f["bc"] - 1.96 * f["sc"]), hi=pct(f["bc"] + 1.96 * f["sc"]),
                     dev=cp.fit(m.X(q, QH0))["dev"], **{f"T{k}": tau - np.log1p(k / 100) / f["bc"] for k in (5, 10, 20)}))
S = pd.DataFrame(rows); S["dD"] = (S.dev - S.dev.min()) / phi
write_tab(S, "threshold_sensitivity"); print(S.round(3).to_string())

fit = cp.fit(m.X(QC0, QH0)); eta = m.C[QC0] @ fit["b"][:m.kc]         # cold part of the linear predictor
ok = m.ok & np.isfinite(y)
an = np.where(ok, y * (1 - np.exp(-eta)), 0)                          # backward attributable deaths
cls = pd.cut(np.expm1(eta), [-1e-9, 1e-12, .05, .10, .20, 10], labels=["no excess", "0–5%", "5–10%", "10–20%", "≥ 20%"], include_lowest=True)
L = pd.DataFrame({"risk": cls[ok], "an": an[ok], "one": 1.0}).groupby("risk", observed=False).agg(days=("one", "sum"), an=("an", "sum")).reset_index()
L["days_per_year_per_region"] = L.days / len(YEARS) / d.Region.nunique()
L["share_days"] = L.days / L.days.sum(); L["share_an"] = L.an / L.an.sum()
write_tab(L, "risk_level_split"); print(L.round(3).to_string())
