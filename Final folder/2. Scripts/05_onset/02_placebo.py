"""02_placebo.py - calibration of the onset test: all deaths split at random (binomial) into two pseudo-groups
with the same true curve; the 'mild' contrast should reject in about 5% of splits. 40 splits each for 50/50 and 55/45."""
import sys, os; sys.path.insert(0, "2. Scripts/00_setup")
from contrast_tools import *
rng = np.random.default_rng(SEED + 29)
d = load_panel(); m = Model(d)
QH0 = read_tab(THRESH, "threshold_fits").set_index("group").loc["All", "heat_q"]
ma21, dec = deciles(d); keep = [j for j in range(10) if j != 8]
use = ma21.notna().to_numpy() & m.ok
Xd = np.column_stack([(dec == j).astype(float) for j in keep] + [m.H[QH0]]); k = Xd.shape[1]
mild = [keep.index(j) for j in (4, 5, 6, 7)]
c = np.zeros(2 * k); c[mild] = .25; c[[k + i for i in mild]] = -.25
y = np.nan_to_num(d.All.to_numpy(float)).astype(int); R = []
for share in (.5, .55):
    for r in range(40):
        a = rng.binomial(y, share).astype(float); b = y - a
        f = stacked(m, a, b, Xd, Xd, use)
        est, se, lo, hi, p = contrast(f["b"], f["V"], c); R.append(dict(share=share, rep=r, diff=100 * est, se=100 * se, p=p))
R = pd.DataFrame(R); write_tab(R, "onset_placebo")
print(R.groupby("share").agg(reject=("p", lambda p: (p < .05).mean()), sd_diff=("diff", "std"), mean_se=("se", "mean")))
