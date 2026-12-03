"""
04_bootstrap.py - block bootstrap of the whole threshold selection (RQ2: are group thresholds and slopes
distinguishable?). In each of NB samples the 16 years are drawn with replacement, all 12 regions together, so
that regions sharing a winter stay together (BOOT_UNIT = "region_year" draws the 192 region-years independently
instead: a sensitivity run, too narrow). Each drawn copy keeps its own strata; lag terms come from the original
contiguous series. For every death series:
  - the cold and heat breakpoints are re-selected by profile likelihood on the full 1-point grids,
    with their slopes (b, log scale per 1 C);
  - the slopes at the all-deaths full-data thresholds ("common" slopes: same threshold for every group);
  - for women and men, three variants of the common-threshold model: heat on Tmax (above the regional
    Tmax percentile of the all-deaths heat threshold), May-September days only, November-March days only
    (cold term only).
Replicates are paired: all groups and variants of a replicate use the same sample. rep = -1 is the full data.
Output: tables/04_thresholds/bootstrap_replicates.csv (year blocks; long: rep, group, spec, qc, qh, bc, bh),
        or bootstrap_replicates_region_year.csv. The run resumes: samples already in the file are not redone.
Runtime: about 40 s per sample and core (NB = 200 on 2 cores: about 2 h). NB and BOOT_UNIT can be set in the environment.
"""
import sys; sys.path.insert(0, "2. Scripts/00_setup")
import numpy as np, pandas as pd
from multiprocessing import Pool
from config import *
from threshold_tools import *

d = load_panel(); m = Model(d)
F = read_tab(THRESH, "threshold_fits").set_index("group")
QC0, QH0 = F.loc["All", "cold_q"], F.loc["All", "heat_q"]
reg = d.Region.to_numpy(); tx = d.Tmax_f.to_numpy()
txq = d.groupby("Region").Tmax_f.quantile(QH0).reindex(m.regs).to_numpy()[m.ridx]
HMAX = np.column_stack([pd.Series(np.maximum(tx - txq, 0)).groupby(reg).shift(l).to_numpy() for l in range(3)])
month = d.month.to_numpy(); SUMMER = np.isin(month, [5, 6, 7, 8, 9]); WINTER = np.isin(month, [11, 12, 1, 2, 3])
VARIANTS = {"heat_Tmax": (np.column_stack([m.C[QC0], HMAX]), None, True),
            "summer_only": (m.X(QC0, QH0), SUMMER, True),
            "winter_only": (m.C[QC0], WINTER, False)}
Y = {g: d[g].to_numpy(float) for g in GROUPS}


def one(r):
    boot = None if r < 0 else m.boot_sample(np.random.default_rng(SEED + r), BOOT_UNIT)
    out = []
    for g in GROUPS:
        p = m.profile(Y[g], boot=boot)
        out.append(dict(rep=r, group=g, spec="breakpoint", qc=p["qc"], qh=p["qh"], bc=p["bc"], bh=p["bh"]))
        c = m.fit(Y[g], QC0, QH0, boot=boot)
        out.append(dict(rep=r, group=g, spec="common", qc=QC0, qh=QH0, bc=c["bc"], bh=c["bh"]))
        if g in ("Female", "Male"):
            for s, (X, rows, heat) in VARIANTS.items():
                f = m.slopes(m.cp(Y[g], rows=rows, boot=boot).fit(X, se=True), heat=heat)
                out.append(dict(rep=r, group=g, spec=s, qc=QC0, qh=QH0, bc=f["bc"], bh=f.get("bh", np.nan)))
    return out


NAME = "bootstrap_replicates" + ("" if BOOT_UNIT == "year" else "_" + BOOT_UNIT)

if __name__ == "__main__":
    f = out_path("tables", NAME + ".csv")
    old = pd.read_csv(f) if f.exists() else pd.DataFrame(columns=["rep"])
    done = set(old.rep)
    todo = [r for r in range(-1, NB) if r not in done]
    res = old.to_dict("records")
    print(f"{BOOT_UNIT} blocks: {len(done)} samples already done, {len(todo)} to run", flush=True)
    with Pool(2) as pool:
        for i, o in enumerate(pool.imap_unordered(one, todo)):
            res += o
            if i % 5 == 0:
                print(f"{len(done) + i + 1} of {NB + 1} samples", flush=True)
                write_tab(pd.DataFrame(res).sort_values(["rep", "group", "spec"]), NAME)
    R = write_tab(pd.DataFrame(res).sort_values(["rep", "group", "spec"]), NAME)
    print(R[R.spec == "breakpoint"].groupby("group")[["qc", "qh"]].describe().round(2).to_string())
