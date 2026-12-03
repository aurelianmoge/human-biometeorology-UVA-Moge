"""01_onset_test.py - a classic (no-bootstrap) test of 'group A starts reacting at milder cold than group B'.
Binned model: deciles of the 3-week mean Tmin (regional percentiles), reference P80-90, heat term at the
all-deaths heat threshold, strata region x year x month x dow. Both groups fitted jointly (stacked), clusters
region x year-month shared, so the covariance of the two curves is kept.
Pre-declared contrasts (A - B, mean log RR over the bins):
  mild  = P40-P80 (bins 4-7): onset - the Cao question without estimating any threshold;
  cold  = P0-P40  (bins 0-3);  widening = cold - mild (does the gap grow in deeper cold = slope).
Holm over the 5 group pairs for 'mild'. Specifications (column spec): main; no2020; early (2005-12); late (2013-20);
tenday, halfmonth, week (finer strata); winter_edges (Oct-Nov and Mar-Apr only).
Output: tables/05_onset/onset_test.csv, onset_bins.csv
"""
import sys, os; sys.path.insert(0, "2. Scripts/00_setup")
from contrast_tools import *
d = load_panel(); m = Model(d)
QH0 = read_tab(THRESH, "threshold_fits").set_index("group").loc["All", "heat_q"]
ma21, dec = deciles(d); REF = 8; keep = [j for j in range(10) if j != REF]
yr = d.year.to_numpy()
Xd = np.column_stack([(dec == j).astype(float) for j in keep] + [m.H[QH0]])
k = Xd.shape[1]; mild = [keep.index(j) for j in (4, 5, 6, 7)]; cold = [keep.index(j) for j in (0, 1, 2, 3)]
PAIRS5 = [("Age75plus", "Age50_74"), ("Age75plus", "Under50"), ("Age50_74", "Under50"), ("Female", "Male"), ("Black", "White")]
EXTRA = [("Age75plus", "All")]
rows, bins = [], []
for tag in ["main", "no2020", "early", "late", "tenday", "halfmonth", "week", "winter_edges"]:
    use = ma21.notna().to_numpy() & m.ok
    st = None
    if tag == "no2020": use &= yr != 2020
    if tag == "early": use &= yr <= 2012
    if tag == "late": use &= yr >= 2013
    if tag == "week":                                   # region x year x ISO week strata (absorbs week-to-week flu waves)
        st = pd.factorize(d.Region + "_" + d.Date.dt.isocalendar().year.astype(str) + "_" + d.Date.dt.isocalendar().week.astype(str))[0]
    if tag in ("halfmonth", "tenday"):                 # finer strata than the month, coarser than the week
        L = 15 if tag == "halfmonth" else 10
        part = np.minimum((d.Date.dt.day.to_numpy() - 1) // L, 30 // L - 1)
        st = pd.factorize(d.Region + "_" + d.year.astype(str) + "_" + d.month.astype(str) + "_" + pd.Series(part).astype(str) + "_" + d.dow)[0]
    if tag == "winter_edges": use &= d.month.isin([10, 11, 3, 4]).to_numpy()    # low-flu cold months (Oct-Nov, Mar-Apr)
    for a, b in PAIRS5 + EXTRA:
        f = stacked(m, d[a].to_numpy(float), d[b].to_numpy(float), Xd, Xd, use, st=st)
        B, V = f["b"], f["V"]
        def c_of(idx, sign=1):
            c = np.zeros(2 * k); c[idx] = 1 / len(idx); c[[k + i for i in idx]] = -1 / len(idx); return c
        cm, cc = c_of(mild), c_of(cold)
        for name, c in [("mild (P40-80)", cm), ("cold (P0-40)", cc), ("widening (cold - mild)", cc - cm)]:
            est, se, lo, hi, p = contrast(B, V, c)
            rows.append(dict(spec=tag, A=a, B=b, contrast=name, diff_pct_pts=100 * est, se=100 * se, lo=100 * lo, hi=100 * hi, p=p))
        for i, j in enumerate(keep):
            c = np.zeros(2 * k); c[i] = 1; c[k + i] = -1; est, se, lo, hi, p = contrast(B, V, c)
            bins.append(dict(spec=tag, A=a, B=b, decile=j, excess_A=100 * (np.exp(B[i]) - 1), excess_B=100 * (np.exp(B[k + i]) - 1),
                             diff_log=est, lo=lo, hi=hi, p=p))
R = pd.DataFrame(rows)
for tag, x in R.groupby("spec"):
    mm = (R.spec == tag) & (R.contrast == "mild (P40-80)") & R.B.ne("All")
    R.loc[mm, "holm_5pairs"] = holm(R.loc[mm, "p"])
write_tab(R, "onset_test"); write_tab(pd.DataFrame(bins), "onset_bins")
print(R[R.contrast == "mild (P40-80)"].round(3).to_string())
