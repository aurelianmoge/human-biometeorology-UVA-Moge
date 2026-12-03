"""07_power.py - how large must a true difference in onset be for each method to see it?
Known-truth simulation on the real panel: all deaths are split (binomial thinning) into a pseudo-group A (share s) and
its complement B; A's true cold curve starts at a higher percentile qA = q0 + delta (earlier onset, same slope as all
deaths: log-RR_A = C[qA] beta - C[q0] beta added to the all-deaths curve). Two methods on each simulated pair:
  Cao-style: own cold thresholds by profile likelihood (heat fixed at the all-deaths threshold), gap qA - qB;
             'detected' if |gap| exceeds the 95th percentile of |gap| when delta = 0 (null calibration);
  onset test: threshold-free mild-cold contrast (01_onset_test.py), Wald p < 0.05.
Shares 0.55 (women) and 0.21 (Black) x shifts of 0, 8 and 15 percentile points (about 0, 1.6 and 3.2 C), NREP_POWER
replicates each (default 30). Output: tables/04_thresholds/power_replicates.csv, power_summary.csv"""
import sys, os; sys.path.insert(0, "2. Scripts/00_setup")
from contrast_tools import *
R = int(os.environ.get("NREP_POWER", 30))
d = load_panel(); m = Model(d)
F = read_tab(THRESH, "threshold_fits").set_index("group"); q0, QH0 = F.loc["All", "cold_q"], F.loc["All", "heat_q"]
y = np.nan_to_num(d.All.to_numpy(float)).astype(int)
beta = m.cp(d.All.to_numpy(float)).fit(m.X(q0, QH0))["b"][:m.kc]
ma21, dec = deciles(d); keep = [j for j in range(10) if j != 8]
use = ma21.notna().to_numpy() & m.ok
Xd = np.column_stack([(dec == j).astype(float) for j in keep] + [m.H[QH0]]); k = Xd.shape[1]
mild = [keep.index(j) for j in (4, 5, 6, 7)]; c = np.zeros(2 * k); c[mild] = .25; c[[k + i for i in mild]] = -.25
QC = m.QC
def cold_q(yy):
    cp = m.cp(yy); return QC[int(np.argmin([cp.fit(m.X(q, QH0))["dev"] for q in QC]))]
out = []
for share in (0.55, 0.21):
    for delta in (0.0, 0.08, 0.15):
        qa = round(q0 + delta, 2)
        lr = np.nan_to_num(m.C[qa] @ beta - m.C[q0] @ beta)
        pi = share * np.exp(lr) / (share * np.exp(lr) + 1 - share)
        rng = np.random.default_rng(SEED + int(1000 * share) + int(100 * delta))
        for r in range(R):
            a = rng.binomial(y, pi).astype(float); b = y - a
            est, se, lo, hi, p = contrast(*[stacked(m, a, b, Xd, Xd, use)[z] for z in ("b", "V")], c)
            out.append(dict(share=share, delta=delta, rep=r, qa=cold_q(a), qb=cold_q(b), onset_diff=100 * est, onset_p=p))
d = write_tab(pd.DataFrame(out), "power_replicates"); d["gap"] = 100 * (d.qa - d.qb)
null = d[d.delta == 0].groupby("share").gap.apply(lambda g: g.abs().quantile(.95))      # null calibration of the Cao-style gap
d["cao_detect"] = d.apply(lambda r: abs(r.gap) > null[r.share], axis=1)
S = d.groupby(["share", "delta"]).agg(n=("rep", "size"), gap_mean=("gap", "mean"), gap_sd=("gap", "std"), cao_power=("cao_detect", "mean"),
                                      onset_mean=("onset_diff", "mean"), onset_power=("onset_p", lambda p: (p < .05).mean())).reset_index()
write_tab(S, "power_summary"); print(S.round(3).to_string())
