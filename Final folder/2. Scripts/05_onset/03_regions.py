"""03_regions.py - two-stage hierarchical model: does each group gap hold region by region, and does it vary?
Stage 1: in each of the 12 regions, the pair (A, B) is fitted jointly (stacked conditional Poisson, clusters
region x year-month) -> cold slope gap and heat slope gap at the all-deaths thresholds, and the threshold-free
mild-cold onset gap (regional deciles, reference P80-90). Stage 2: random-effects meta-analysis (REML), as the DLNM's
mixmeta pooling: pooled gap, between-region SD (tau), I2, Cochran Q, and shrunken (empirical Bayes) regional gaps."""
import sys, os; sys.path.insert(0, "2. Scripts/00_setup")
from contrast_tools import *
from scipy.optimize import minimize_scalar
from scipy.stats import chi2
d = load_panel(); m = Model(d)
F = read_tab(THRESH, "threshold_fits").set_index("group"); QC0, QH0 = F.loc["All", "cold_q"], F.loc["All", "heat_q"]
ma21, dec = deciles(d); keep = [j for j in range(10) if j != 8]
Xd = np.column_stack([(dec == j).astype(float) for j in keep] + [m.H[QH0]]); kd = Xd.shape[1]
mild = [keep.index(j) for j in (4, 5, 6, 7)]; cm = np.zeros(2 * kd); cm[mild] = .25; cm[[kd + i for i in mild]] = -.25
X = m.X(QC0, QH0); k = X.shape[1]
cc = np.zeros(2 * k); cc[:m.kc] = m.WC; cc[k:k + m.kc] = -m.WC
ch = np.zeros(2 * k); ch[m.kc:m.kc + 3] = 1; ch[k + m.kc:k + m.kc + 3] = -1
reg = d.Region.to_numpy()
PAIRS = [("Age75plus", "Age50_74"), ("Female", "Male"), ("Black", "White")]
S1 = []
for a, b in PAIRS:
    for r in m.regs:
        inr = reg == r
        f = stacked(m, d[a].to_numpy(float), d[b].to_numpy(float), X, X, m.ok & inr)
        g = stacked(m, d[a].to_numpy(float), d[b].to_numpy(float), Xd, Xd, m.ok & inr & ma21.notna().to_numpy())
        for meas, (B, V, c, sc) in {"cold slope gap (%/C)": (f["b"], f["V"], cc, 100), "heat slope gap (%/C)": (f["b"], f["V"], ch, 100),
                                    "mild-cold onset gap (pct pts)": (g["b"], g["V"], cm, 100)}.items():
            est, se, *_ = contrast(B, V, c); S1.append(dict(A=a, B=b, measure=meas, region=r, est=sc * est, se=sc * se))
S1 = pd.DataFrame(S1)

def reml(y, s):
    v = s ** 2
    def nll(t2):
        w = 1 / (v + t2); mu = np.sum(w * y) / np.sum(w)
        return 0.5 * (np.sum(np.log(v + t2)) + np.log(np.sum(w)) + np.sum(w * (y - mu) ** 2))
    t2 = minimize_scalar(nll, bounds=(0, 100 * np.var(y) + 1e-9), method="bounded").x
    w = 1 / (v + t2); mu = np.sum(w * y) / np.sum(w); se = np.sqrt(1 / np.sum(w))
    w0 = 1 / v; mu0 = np.sum(w0 * y) / np.sum(w0); Q = np.sum(w0 * (y - mu0) ** 2); df = len(y) - 1
    I2 = max(0, (Q - df) / Q) if Q > 0 else 0
    blup = mu + t2 / (t2 + v) * (y - mu)
    return mu, se, np.sqrt(t2), I2, Q, chi2.sf(Q, df), blup
S2 = []
for (a, b, meas), grp in S1.groupby(["A", "B", "measure"], sort=False):
    mu, se, tau, I2, Q, pQ, blup = reml(grp.est.to_numpy(), grp.se.to_numpy())
    S1.loc[grp.index, "shrunken"] = blup
    S2.append(dict(A=a, B=b, measure=meas, pooled=mu, lo=mu - 1.96 * se, hi=mu + 1.96 * se, p=2 * norm.sf(abs(mu / se)), tau=tau, I2=I2, Q=Q, p_heterogeneity=pQ,
                   regions_same_sign=int((np.sign(grp.est) == np.sign(mu)).sum())))
write_tab(S1, "regions_gaps"); S2 = write_tab(pd.DataFrame(S2), "regions_pooled")
print(S2.round(3).to_string())
print(S1[S1.measure.str.startswith("mild")].pivot_table(index="region", columns=["A"], values="est").round(1).to_string())
