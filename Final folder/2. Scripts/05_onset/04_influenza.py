"""04_influenza.py - is the cold effect (and the age onset gap) influenza in disguise?
Weekly influenza-like illness (CDC FluView ILINet): HHS Region 3 % weighted ILI (2005-2020; Virginia is in Region 3)
and, as a check, Virginia % unweighted ILI (from the 2010-11 season). Each day gets its MMWR week's value; ILI of
the current and previous week enter the models as linear terms (varies within the month strata, so it adjusts for
epidemics that the region x year x month strata do not absorb).
Compared with and without ILI: cold and heat slopes at the main thresholds (all, 75+, 50-74, women, men, Black, White),
slope gaps for the pairs, and the threshold-free mild-cold onset gap (75+ vs 50-74, 75+ vs all)."""
import sys, os; sys.path.insert(0, "2. Scripts/00_setup")
from contrast_tools import *
from epiweeks import Week
d = load_panel(); m = Model(d)
F = read_tab(THRESH, "threshold_fits").set_index("group"); QC0, QH0 = F.loc["All", "cold_q"], F.loc["All", "heat_q"]
def ili(path, region, col):
    x = pd.read_csv(path, skiprows=1); x = x[x.REGION == region]
    x[col] = pd.to_numeric(x[col], errors="coerce")
    return {(int(a), int(b)): v for a, b, v in zip(x.YEAR, x.WEEK, x[col])}
R3 = ili(PUBLIC / "FluView" / "ILINet_HHS_regions.csv", "Region 3", "% WEIGHTED ILI")
VA = ili(PUBLIC / "FluView" / "ILINet_states.csv", "Virginia", "%UNWEIGHTED ILI")
dates = pd.Series(d.Date.unique())
wk = {t: Week.fromdate(t.date()) for t in dates}
def series(tab):
    cur = {t: tab.get((wk[t].year, wk[t].week), np.nan) for t in dates}
    prv = {t: tab.get(((wk[t] - 1).year, (wk[t] - 1).week), np.nan) for t in dates}
    return d.Date.map(cur).to_numpy(float), d.Date.map(prv).to_numpy(float)
I3 = np.column_stack(series(R3)); IV = np.column_stack(series(VA))
ma21, dec = deciles(d); keep = [j for j in range(10) if j != 8]
Xd = np.column_stack([(dec == j).astype(float) for j in keep] + [m.H[QH0]])
mild = [keep.index(j) for j in (4, 5, 6, 7)]
G = ["All", "Age75plus", "Age50_74", "Female", "Male", "Black", "White"]
rows, gaps = [], []
for spec, extra, sub in [("no ILI (2005-20)", None, np.ones(len(d), bool)), ("Region 3 ILI (2005-20)", I3, ~np.isnan(I3).any(1)),
                         ("no ILI (2010-20)", None, ~np.isnan(IV).any(1)), ("Virginia ILI (2010-20)", IV, ~np.isnan(IV).any(1))]:
    X = m.X(QC0, QH0) if extra is None else np.column_stack([m.X(QC0, QH0), np.nan_to_num(extra)])
    for g in G:
        f = m.cp(d[g].to_numpy(float), rows=sub).fit(X, se=True); s_ = m.slopes(f)
        rows.append(dict(spec=spec, group=g, cold_slope=pct(s_["bc"]), cold_se=100 * s_["sc"], heat_slope=pct(s_["bh"]), heat_se=100 * s_["sh"],
                         ili_coef_per_pct=(100 * (np.exp(f["b"][-2:].sum()) - 1)) if extra is not None else np.nan))
    Xo = Xd if extra is None else np.column_stack([Xd, np.nan_to_num(extra)]); k = Xo.shape[1]
    for a, b in [("Age75plus", "Age50_74"), ("Age75plus", "All"), ("Female", "Male"), ("Black", "White")]:
        fo = stacked(m, d[a].to_numpy(float), d[b].to_numpy(float), Xo, Xo, sub & ma21.notna().to_numpy() & m.ok)
        c = np.zeros(2 * k); c[mild] = .25; c[[k + i for i in mild]] = -.25
        est, se, lo, hi, p = contrast(fo["b"], fo["V"], c)
        gaps.append(dict(spec=spec, A=a, B=b, measure="mild-cold onset gap (pts)", est=100 * est, lo=100 * lo, hi=100 * hi, p=p))
        X2 = X; k2 = X2.shape[1]
        fs = stacked(m, d[a].to_numpy(float), d[b].to_numpy(float), X2, X2, sub & m.ok)
        for side, w, off in [("cold", m.WC, 0), ("heat", m.WH, m.kc)]:
            c = np.zeros(2 * k2); c[off:off + len(w)] = w; c[k2 + off:k2 + off + len(w)] = -w
            est, se, lo, hi, p = contrast(fs["b"], fs["V"], c)
            gaps.append(dict(spec=spec, A=a, B=b, measure=f"{side} slope gap (%/C)", est=100 * est, lo=100 * lo, hi=100 * hi, p=p))
R = pd.DataFrame(rows); Gp = pd.DataFrame(gaps)
write_tab(R, "influenza_slopes"); write_tab(Gp, "influenza_gaps")
print(R.pivot_table(index="group", columns="spec", values="cold_slope").round(2).to_string())
print(R[R.group == "All"][["spec", "ili_coef_per_pct"]].round(2).to_string())
print(Gp.pivot_table(index=["A", "B", "measure"], columns="spec", values="est").round(2).to_string())
print(Gp.pivot_table(index=["A", "B", "measure"], columns="spec", values="p").round(3).to_string())
