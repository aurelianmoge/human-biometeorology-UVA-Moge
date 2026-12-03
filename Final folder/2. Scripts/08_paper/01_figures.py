"""01_figures.py - the figures of the paper, from the tables of stages 02-07 (no model is refitted here).
Every temperature axis increases from left to right; colour-blind-safe palette of config.py.
Output: figures/08_paper/F1_regions_map ... F10_regions_vs_climate (.pdf and .png); copied to the paper's figures/
folder when PAPER_DIR (default ../../Writings/Paper_Dec4/final_paper) exists."""
import sys, os, json, shutil
sys.path.insert(0, "2. Scripts/00_setup")
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import Polygon as MPoly
from config import *
from threshold_tools import pct, CHI2_95

FD = OUT / "figures" / STAGE; FD.mkdir(parents=True, exist_ok=True)
PAPER_DIR = Path(os.environ.get("PAPER_DIR", "../../Writings/Paper_Dec4/final_paper"))
INK, INK2, GRID = "#2e3436", "#52514e", "#e6e5e1"
CA, CB, CC = COL["orange"], COL["blue"], COL["aqua"]         # first group of a pair, second group, third
plt.rcParams.update({"axes.axisbelow": True, "font.family": "DejaVu Sans", "font.size": 8.5, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.grid": True, "grid.color": GRID, "grid.linewidth": .6, "legend.frameon": False,
                     "axes.titlesize": 9, "axes.titleweight": "bold", "axes.titlelocation": "left"})
LBL = {"All": "All deaths", "Female": "Women", "Male": "Men", "Black": "Black", "White": "White", "Under50": "Under 50",
       "Age50_74": "50–74", "Age75plus": "75+", "Under75": "Under 75"}
def save(fig, name):
    for ext in ("pdf", "png"):
        fig.savefig(FD / f"{name}.{ext}", dpi=300, bbox_inches="tight", pad_inches=.03)
    plt.close(fig); print("saved", name)

tf = read_tab(THRESH, "threshold_fits").set_index("group")
tauC, tauH = tf.loc["All", "cold_C"], tf.loc["All", "heat_C"]; bC, bH = tf.loc["All", "bc"], tf.loc["All", "bh"]

# ============ F1. map ==============================================================================================
from shapely.geometry import shape
from shapely.ops import unary_union
cw = pd.read_csv(DERIVED / "county_region_crosswalk.csv"); st = pd.read_csv("1. Data/reference/metadata/stations.csv")
g = json.load(open(PUBLIC / "geo" / "va_counties.json"))
geo = {int(f["id"]): shape(f["geometry"]) for f in g["features"]}
geo[51019] = unary_union([geo[51019]] + ([geo.pop(51515)] if 51515 in geo else []))
regshape = {r: unary_union([geo[f] for f in cw.FIPS[cw.Region == r] if f in geo]) for r in cw.Region.unique()}
tw = read_tab(ACCLIM, "regional_climate").set_index("Region").djf
t4 = read_tab(DESC, "T4_regions").set_index("Region")
fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.3))
for ax, val, cmapc, lab, fmt in [(axs[0], tw, ["#00669e", "#a1dbe7", "#f4f4f2"], "Mean winter (DJF) Tmin, °C", "{:.1f}"),
                                 (axs[1], 100 * t4.share_Black, ["#f4f4f2", "#f3b48f", "#b8461b"], "Black residents, % of person-years", "{:.0f}")]:
    cmap = matplotlib.colors.LinearSegmentedColormap.from_list("c", cmapc); nrm = matplotlib.colors.Normalize(val.min(), val.max())
    for r, gm in regshape.items():
        for p in getattr(gm, "geoms", [gm]):
            ax.add_patch(MPoly(np.asarray(p.exterior.coords), closed=True, facecolor=cmap(nrm(val[r])), edgecolor="white", lw=1.1))
    for f_, gm in geo.items():
        for p in getattr(gm, "geoms", [gm]):
            ax.add_patch(MPoly(np.asarray(p.exterior.coords), closed=True, facecolor="none", edgecolor="white", lw=.2, alpha=.6))
    for _, s in st.iterrows():
        ax.plot(s.Longitude, s.Latitude, "o", ms=3, color="#1d2b3a", zorder=5)
        ax.annotate(s.Region, (s.Longitude, s.Latitude), xytext=(2.5, 2.5), textcoords="offset points", fontsize=6.8, color=INK, zorder=6)
    ax.set_xlim(-83.8, -75.1); ax.set_ylim(36.45, 39.55); ax.set_aspect(1 / np.cos(np.radians(37.8))); ax.axis("off")
    cb = fig.colorbar(plt.cm.ScalarMappable(cmap=cmap, norm=nrm), ax=ax, orientation="horizontal", shrink=.6, pad=.02, aspect=25)
    cb.set_label(lab, fontsize=7.5); cb.ax.tick_params(labelsize=7); cb.outline.set_visible(False)
axs[0].set_title("a  Regions, stations and winter climate"); axs[1].set_title("b  Share of Black residents")
save(fig, "F1_regions_map")

# ============ F2. one curve, three reference points ===============================================================
pc = read_tab(CURVES, "pooled_curves_fine"); bn = read_tab(THRESH, "binned_curve")
ct = read_tab(CURVES, "curve_thresholds").set_index(["side", "group", "threshold"])
rl = read_tab(THRESH, "risk_levels")
T10 = rl[(rl.group == "All") & (rl.side == "cold") & (rl.k_pct == 10)].T_k.iloc[0]
cur = pc[(pc.group == "All") & (pc.window == "cum")]
mmt = ct.loc[("cold", "All", "mmt")]; sig = ct.loc[("cold", "All", "sig")]
alt = read_tab(THRESH, "threshold_sensitivity")
prof = read_tab(THRESH, "tm_profiles"); prof = prof[(prof.group == "All") & (prof.side == "cold")]
fig = plt.figure(figsize=(7.2, 5.9)); gs = fig.add_gridspec(2, 2, height_ratios=[1.25, 1], hspace=.38, wspace=.28)
ax = fig.add_subplot(gs[0, :])
x = cur.temp.to_numpy(); rr = np.exp(cur.logrr); lo = np.exp(cur.logrr - 1.96 * cur.se); hi = np.exp(cur.logrr + 1.96 * cur.se)
ax.axvspan(mmt.degC_lo, mmt.degC_hi, color=GRID, alpha=.7, lw=0, zorder=0)
ax.fill_between(x, lo, hi, color=INK, alpha=.12, lw=0); ax.plot(x, rr, color=INK, lw=1.8, label="Distributed lag non-linear model (21 days), 95% CI")
hs = np.exp(bC * np.maximum(tauC - x, 0) + bH * np.maximum(x - tauH, 0))
ax.plot(x, hs, color=CA, lw=1.6, ls="--", label=f"Threshold model: flat, then +{pct(bC):.2f}% per °C below {tauC:.1f} °C")
ax.errorbar(bn.ma21_C, bn.RR, yerr=[bn.RR - bn.lo, bn.hi - bn.RR], fmt="o", ms=3, color=CB, elinewidth=.8, capsize=0,
            label="Data: 21-day mean Tmin in 5-percentile bins (reference P85–90)")
ax.axhline(1, color=INK2, lw=.7); ax.axhline(1.10, color=CA, lw=.7, ls=":")
ymax = 1.26
for xv, lab, c, yy in [(mmt.degC, f"MMT\n{mmt.degC:.1f} °C (P{100*mmt.pct:.0f})", INK, 1.215), (sig.degC, f"Cold risk significant\nbelow {sig.degC:.1f} °C (P{100*sig.pct:.0f})", INK2, 1.215),
                        (tauC, f"Threshold τ\n{tauC:.1f} °C (P81)", CA, 1.155), (T10, f"T₁₀: +10% deaths\n{T10:.1f} °C", CA, 1.155)]:
    ax.axvline(xv, color=c, lw=.8, ls="-" if lab.startswith("MMT") else "--", zorder=1)
    ax.text(xv - .25, yy, lab, ha="right", va="bottom", fontsize=7, color=c)
ax.set_xlim(-11, 25); ax.set_ylim(.95, ymax); ax.set_xlabel("Minimum temperature, Tmin (°C)"); ax.set_ylabel("Relative risk of death")
ax.legend(loc="lower left", fontsize=7); ax.set_title("a  All deaths: the minimum (MMT), the start of risk (τ) and a risk level (T₁₀)")
ax2 = fig.add_subplot(gs[1, 0])
xs = np.linspace(-11, 25, 300)
ax2.errorbar(bn.ma21_C, bn.RR, yerr=[bn.RR - bn.lo, bn.hi - bn.RR], fmt="o", ms=2.5, color=CB, elinewidth=.7, alpha=.8)
shades = {.60: "#f6c7ad", .70: "#f19c73", .81: CA, .90: "#a8441a", .95: "#6e2a0f"}
for _, r in alt[alt.q.isin(list(shades))].iterrows():
    ax2.plot(xs, np.exp(r.b * np.maximum(r.tau_C - xs, 0)), color=shades[round(r.q, 2)], lw=1.4 if r.q == .81 else 1,
             label=f"τ = P{100*r.q:.0f} ({r.tau_C:.1f} °C): {r.slope_pct:.2f}%/°C, ΔD = {r.dD:.0f}")
ax2.axhline(1.10, color=CA, lw=.7, ls=":"); ax2.axhline(1, color=INK2, lw=.7)
ax2.set_xlim(-11, 25); ax2.set_ylim(.97, 1.24); ax2.set_xlabel("Tmin (°C)"); ax2.set_ylabel("Relative risk")
ax2.legend(fontsize=6.3, loc="upper center", bbox_to_anchor=(.5, -.22), ncol=1); ax2.set_title("b  How the fit changes with the threshold")
ax3 = fig.add_subplot(gs[1, 1])
ax3.axvspan(100 * tf.loc["All", "cold_q_lo"], 100 * tf.loc["All", "cold_q_hi"], color=CA, alpha=.12, lw=0)
ax3.text(100 * tf.loc["All", "cold_q_lo"] + 1, 23.5, f"95% CI of τ\n(profile)", fontsize=6.8, color=CA, va="top")
for col, mk, c, lab in [("tau_C", "o", CA, "threshold τ"), ("T5", "v", INK2, "T₅ (+5%)"), ("T10", "s", INK, "T₁₀ (+10%)"), ("T20", "^", CB, "T₂₀ (+20%)")]:
    ax3.plot(100 * alt.q, alt[col], mk + "-", color=c, ms=3, lw=1.1, label=lab)
ax3.set_ylim(-14, 24); ax3.set_xlabel("Candidate threshold (regional percentile of Tmin)"); ax3.set_ylabel("Temperature (°C)")
ax3.legend(fontsize=6.6, loc="upper center", bbox_to_anchor=(.5, -.22), ncol=2); ax3.set_title("c  What each candidate threshold implies")
save(fig, "F2_curve_reference_points")

# ============ F3. what a group MMT can tell =========================================================================
grp = ["Female", "Male", "Black", "White", "Under50", "Age50_74", "Age75plus"]
fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.9), sharey=True, gridspec_kw=dict(wspace=.08))
yy = np.arange(len(grp))[::-1]
for ax, side, title in [(axs[0], "cold", "a  Cold"), (axs[1], "heat", "b  Heat")]:
    for i, gname in enumerate(grp):
        r = ct.loc[(side, gname, "mmt")]; s = ct.loc[(side, gname, "sig")]
        ax.plot([100 * r.lo, 100 * r.hi], [yy[i] + .12] * 2, color=INK, lw=1.6); ax.plot(100 * r.pct, yy[i] + .12, "o", color=INK, ms=4)
        if np.isfinite(s.pct):
            ax.plot([100 * s.lo, 100 * s.hi], [yy[i] - .12] * 2, color=CB, lw=1.2); ax.plot(100 * s.pct, yy[i] - .12, "D", color=CB, ms=3.5)
    a = ct.loc[(side, "All", "mmt")]; ax.axvspan(100 * a.lo, 100 * a.hi, color=GRID, alpha=.8, lw=0, zorder=0)
    ax.axvline(100 * a.pct, color=INK2, lw=.8, ls="--"); ax.set_xlim(0, 100); ax.set_xlabel("Percentile of regional Tmin"); ax.set_title(title)
axs[0].set_yticks(yy); axs[0].set_yticklabels([LBL[g_] for g_ in grp])
axs[0].plot([], [], "o-", color=INK, label="MMT (95% CI, 1,000 draws)"); axs[0].plot([], [], "D-", color=CB, label="significance threshold")
axs[0].fill_between([], [], color=GRID, label="all-deaths MMT and its 95% CI"); fig.legend(*axs[0].get_legend_handles_labels(), fontsize=7, loc="lower center", ncol=3, bbox_to_anchor=(.5, -.08))
save(fig, "F3_group_MMT")

# ============ F4. onset without a threshold: 75+ vs 50-74 ==========================================================
ba = read_tab(THRESH, "binned_curve_age")
fig, ax = plt.subplots(figsize=(4.6, 2.9))
for gname, c, off in [("Age75plus", CA, .25), ("Age50_74", CB, -.25)]:
    s = ba[ba.group == gname]
    ax.errorbar(s.ma21_C + off, s.excess_pct, yerr=[s.excess_pct - s.lo, s.hi - s.excess_pct], fmt="o-", ms=3.5, color=c, lw=1, elinewidth=.8, label=LBL[gname])
ax.axhline(0, color=INK2, lw=.7); ax.axvspan(ba.ma21_C[ba.decile == 4].iloc[0], ba.ma21_C[ba.decile == 7].iloc[0], color=GRID, alpha=.6, lw=0, zorder=0)
ax.text(ba.ma21_C[ba.decile == 5].iloc[0], 25, "mild cold\n(P40–P80)", ha="center", fontsize=7, color=INK2)
ax.set_xlabel("21-day mean Tmin, decile mid-point (°C)"); ax.set_ylabel("Excess deaths vs P80–90 (%)"); ax.legend(fontsize=7.5, loc="upper right")
ax.set_title("Excess mortality by decile of 3-week mean Tmin")
save(fig, "F4_onset_by_age")

# ============ F5. T_k gaps as the risk level rises =================================================================
gp = read_tab(THRESH, "risk_level_gaps"); gp = gp[gp.side == "cold"]
fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.5), sharey=True, gridspec_kw=dict(wspace=.08))
for ax, (pair, title) in zip(axs, [("Age75plus/Age50_74", "a  75+ minus 50–74"), ("Female/Male", "b  Women minus men"), ("Black/White", "c  Black minus White")]):
    s = gp[gp.pair == pair].sort_values("k_pct")
    ax.fill_between(s.k_pct, s.gap_lo, s.gap_hi, color=CA, alpha=.15, lw=0); ax.plot(s.k_pct, s.gap, "o-", color=CA, ms=3, lw=1.3, label="T_k gap (°C)")
    ax.plot(s.k_pct, s.onset_part, "--", color=CB, lw=1, label="from the threshold (onset)"); ax.plot(s.k_pct, s.slope_part, ":", color=INK, lw=1.2, label="from the slope")
    ax.axhline(0, color=INK2, lw=.7); ax.axvline(10, color=INK2, lw=.6, ls=":"); ax.set_xlabel("Risk level k (% excess deaths)"); ax.set_title(title)
    ax.set_ylim(-12, 30)
axs[0].set_ylabel("Difference in T_k (°C)\n> 0: risk level reached at milder cold"); axs[0].legend(fontsize=6.6, loc="upper left")
save(fig, "F5_Tk_gaps")

# ============ F6. days and deaths by risk level: all deaths (a), each group under its own model (b) ===================
split = read_tab(THRESH, "risk_level_split").set_index("risk")
sg = read_tab(THRESH, "risk_level_split_groups")
fig, axs = plt.subplots(1, 2, figsize=(7.4, 2.6), gridspec_kw=dict(width_ratios=[1, 1.15]))
ax = axs[0]; labs = list(split.index); xx = np.arange(len(labs)); w = .38
ax.bar(xx - w / 2, 100 * split.share_days, w, color=GRID, edgecolor=INK2, lw=.5, label="share of days")
ax.bar(xx + w / 2, 100 * split.share_an, w, color=CA, label="share of cold-attributable deaths")
for i in range(len(labs)):
    top = 100 * max(split.share_days.iloc[i], split.share_an.iloc[i])
    ax.text(xx[i], top + 7, f"{split.days_per_year_per_region.iloc[i]:.0f} d/yr", ha="center", fontsize=6.3, color=INK2)
    ax.text(xx[i], top + 1.5, f"{100*split.share_an.iloc[i]:.0f}%", ha="center", fontsize=6.3, color=CA, fontweight="bold")
ax.set_ylim(0, 85); ax.set_xticks(xx); ax.set_xticklabels(labs, fontsize=7); ax.set_xlabel("Excess risk of the day (all-deaths model)"); ax.set_ylabel("%")
ax.legend(fontsize=6.5, ncol=2, loc="upper center", bbox_to_anchor=(.5, -.28)); ax.set_title("(a) All deaths")
ax = axs[1]; order = ["All", "Age75plus", "Age50_74", "Under50", "Female", "Male", "Black", "White"]
cls = ["0–5%", "5–10%", "10–20%", "≥ 20%"]; shades = ["#fde3cf", "#f6b183", "#e07a3a", "#a3410f"]
for i, gname in enumerate(order):
    z = sg[sg.group == gname].set_index("risk"); left = 0
    for c, col in zip(cls, shades):
        v = 100 * z.loc[c, "share_an"]; ax.barh(i, v, left=left, color=col, edgecolor="white", lw=1, label=c if i == 0 else None); left += v
    d10 = z.loc[["10–20%", "≥ 20%"], "days_per_year_per_region"].sum()
    ax.text(101, i, f"{d10:.0f} d/yr ≥10%", va="center", fontsize=6.5, color=INK2)
ax.set_yticks(range(len(order))); ax.set_yticklabels([LBL[g] for g in order]); ax.invert_yaxis(); ax.set_xlim(0, 100); ax.grid(axis="y", visible=False)
ax.set_xlabel("Share of the group's cold-attributable deaths (%)"); ax.set_title("(b) Each group, own model")
ax.legend(fontsize=6.5, ncol=4, loc="upper center", bbox_to_anchor=(.5, -.24), title="excess risk of the day", title_fontsize=6.5)
fig.tight_layout(w_pad=4)
save(fig, "F6_risk_level_split")

# ============ F7. DeGuzman et al. in context =======================================================================
mc = read_tab(CURVES, "pooled_curves_median"); dg = read_tab(GROUPS_ST, "deguzman_exact_RR")
fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.7), gridspec_kw=dict(width_ratios=[1.5, 1], wspace=.3))
ax = axs[0]
for gname, c in [("Black", CA), ("White", CB)]:
    s = mc[mc.group == gname]; xx_ = s.temp
    ax.fill_between(xx_, np.exp(s.logrr - 1.96 * s.se), np.exp(s.logrr + 1.96 * s.se), color=c, alpha=.13, lw=0)
    ax.plot(xx_, np.exp(s.logrr), color=c, lw=1.6, label=f"{gname} (this study, two-stage)")
    e = dg[(dg.group == gname) & dg.published_RR.notna()]
    ax.plot(e.temp, e.published_RR, "*", color=c, ms=8, mec="white", mew=.5, label=f"{gname}, DeGuzman et al. (2026)")
ax.axhline(1, color=INK2, lw=.7); ax.axvline(mc.median_temp.iloc[0], color=INK2, lw=.7, ls="--")
ax.text(mc.median_temp.iloc[0] + .3, .905, "reference: median Tmin", fontsize=6.8, color=INK2)
ax.set_xlim(-11, 25); ax.set_ylim(.9, 1.26); ax.set_xlabel("Tmin (°C)"); ax.set_ylabel("Relative risk vs median Tmin"); ax.legend(fontsize=6.4, loc="upper right", bbox_to_anchor=(1, 1.02))
ax.set_title("a  Cumulative risk, centred at the median")
ax = axs[1]
bars = [("DeGuzman et al.\nexcess ratio", (1.10 - 1) / (1.03 - 1), None), ("Their RR ratio\n(1.10 / 1.03)", 1.10 / 1.03, None)]
con = read_tab(GROUPS_ST, "deguzman_exact_contrasts"); c10 = con[(con.pair == "Black/White") & (con.temp == -10)].iloc[0]
ax.bar([0, 1, 2], [bars[0][1], bars[1][1], c10.RRR], color=[GRID, GRID, CA], edgecolor=INK2, lw=.5)
ax.errorbar([2], [c10.RRR], yerr=[[c10.RRR - c10.RRR_lo], [c10.RRR_hi - c10.RRR]], color=INK, capsize=2, lw=1)
for i, v in enumerate([bars[0][1], bars[1][1], c10.RRR]):
    ax.text(i, v + .08, f"{v:.2f}", ha="center", fontsize=7.5)
ax.axhline(1, color=INK2, lw=.7)
ax.set_xticks([0, 1, 2]); ax.set_xticklabels(["their\nexcess ratio\n(10% / 3%)", "their\nRR ratio\n(1.10 / 1.03)", "our RR ratio\nat −10 °C\n(95% CI)"], fontsize=6.8)
ax.set_ylabel("Black / White"); ax.set_title("b  Black / White at −10 °C"); ax.set_ylim(0, 3.8)
save(fig, "F7_deguzman_context")

# ============ F8. decomposition worked example ======================================================================
dc = read_tab(GROUPS_ST, "decomposition"); dc = dc[dc.crosswalk == "rebuilt"]
fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.4), gridspec_kw=dict(wspace=.45))
for ax, (side, pair, title, unit) in zip(axs, [("heat", "Black/White", "a  Heat: Black − White", "per 100,000 / yr"),
                                              ("cold", "Black/White", "b  Cold: Black − White", "per 100,000 / yr"),
                                              ("cold", "Age75plus/Age50_74", "c  Cold: 75+ − 50–74", "per 100,000 / yr")]):
    s = dc[(dc.side == side) & (dc.pair == pair)].set_index("component")
    comps = [("gap", "Total gap", INK), ("geography", "Place", CC), ("frailty", "Baseline", CB), ("sensitivity", "Response", CA)]
    for i, (k_, lab, c) in enumerate(comps):
        r = s.loc[k_]; ax.barh(-i, r.estimate, color=c, height=.6); ax.plot([r.lo, r.hi], [-i, -i], color=INK, lw=.9)
    ax.set_yticks(-np.arange(4)); ax.set_yticklabels([c[1] for c in comps] if ax is axs[0] else [""] * 4)
    ax.axvline(0, color=INK2, lw=.7); ax.set_xlabel(f"Attributable deaths {unit}", fontsize=7); ax.set_title(title, fontsize=8.5)
save(fig, "F8_decomposition")

L = read_tab(ACCLIM, "acclim_lambda"); P = read_tab(ACCLIM, "acclim_lambda_profiles"); B = read_tab(ACCLIM, "acclim_exposure_by_group").set_index("group")
fig, axs = plt.subplots(1, 3, figsize=(7.4, 2.7), gridspec_kw=dict(width_ratios=[1.1, 1.1, 1.2], wspace=.42))
ax = axs[0]
for side, c in [("heat", CA), ("cold", CB)]:
    s = P[(P.side == side) & (P.group == "All") & (P.climate_ref == "season")]
    ax.plot(s.lam, s.dD, color=c, lw=1.5, label=side)
ax.axhline(3.84, color=INK2, lw=.7, ls=":"); ax.axvline(0, color=INK2, lw=.7); ax.axvline(1, color=INK2, lw=.7, ls="--")
ax.text(-.05, 10.5, "absolute\nscale", fontsize=6.8, color=INK2, ha="right"); ax.text(1.05, 10.5, "moves with\nlocal climate", fontsize=6.8, color=INK2)
ax.set_ylim(0, 16); ax.set_xlabel("Acclimatization coefficient λ"); ax.set_ylabel("Δ deviance / φ (profile)"); ax.legend(fontsize=7, loc="upper right")
ax.set_title("a  All deaths")
ax = axs[1]
grp = ["All", "Female", "Male", "Black", "White", "Under50", "Age50_74", "Age75plus"]; yy = np.arange(len(grp))[::-1]
for side, c, off in [("heat", CA, .14), ("cold", CB, -.14)]:
    s = L[(L.side == side) & (L.climate_ref == "season")].set_index("group")
    for i, g in enumerate(grp):
        r = s.loc[g]; edge = bool(r.lam_at_edge or r.tau0_at_edge); ax.plot([r.lam_lo, r.lam_hi], [yy[i] + off] * 2, color=c, lw=1.3, alpha=.45 if edge else 1); ax.plot(r.lam, yy[i] + off, "o", color=c, ms=3.5, mfc="white" if edge else c)
ax.axvline(0, color=INK2, lw=.7); ax.axvline(1, color=INK2, lw=.7, ls="--")
ax.set_yticks(yy); ax.set_yticklabels([LBL[g] for g in grp]); ax.set_xlabel("λ (95% profile interval)"); ax.set_title("b  By group")
ax.set_xlim(-1.15, 3.15)
ax = axs[2]
cats = [("warm_nights_22C", "nights\n≥22 °C"), ("nights_ge_regional_P95", "nights\n≥ P95"), ("excess_heat_abs", "heat risk\nλ = 0"), ("excess_heat_hat", "heat risk\nfitted λ")]
ratios = [100 * (B.loc["Black", k] / B.loc["White", k] - 1) for k, _ in cats]
ax.bar(range(4), ratios, color=[GRID, GRID, CA, CA], edgecolor=INK2, lw=.5)
for i, v in enumerate(ratios):
    ax.text(i, v + (2 if v >= 0 else -6), f"{v:+.0f}%", ha="center", fontsize=7)
ax.axhline(0, color=INK2, lw=.7); ax.set_xticks(range(4)); ax.set_xticklabels([c[1] for c in cats], fontsize=6.6)
ax.set_ylabel("Black vs White (%)"); ax.set_title("c  Exposure and expected heat risk"); ax.set_ylim(-45, 60)
save(fig, "F9_acclimatization")

E = read_tab(ACCLIM, "acclim_regions"); R = read_tab(CURVES, "regional_mmt"); clim = read_tab(ACCLIM, "regional_climate")
fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.8), gridspec_kw=dict(wspace=.3))
ax = axs[0]
ax.errorbar(E.jja, E.heat_C, yerr=[E.heat_C - E.heat_C_lo, E.heat_C_hi - E.heat_C], fmt="o", color=CA, ms=4, elinewidth=.8, capsize=0)
for _, r in E.iterrows():
    ax.annotate(r.Region, (r.jja, r.heat_C), xytext=(3, 2), textcoords="offset points", fontsize=6.3, color=INK2)
xs = np.linspace(E.jja.min() - .3, E.jja.max() + .3, 10)
ax.plot(xs, np.full_like(xs, np.median(E.heat_C)), color=INK2, lw=.8, ls=":", label="absolute (slope 0)")
ax.plot(xs, np.median(E.heat_C) + (xs - E.jja.median()), color=INK2, lw=.8, ls="--", label="relative (slope 1)")
ax.set_xlabel("Mean summer (JJA) Tmin of the region (°C)"); ax.set_ylabel("Regional heat threshold τ (°C)"); ax.legend(fontsize=6.8, loc="lower right")
ax.set_title("a  Heat threshold, one model per region")
ax = axs[1]
s = R[(R.group == "All")].merge(clim, left_on="region", right_on="Region")
for est, c, mk, off in [("stage1", INK2, "s", -.06), ("blup", CA, "o", .06)]:
    q = s[s.estimate == est]
    ax.errorbar(q.ann + off, q.mmt_C, yerr=[q.mmt_C - q.mmt_lo, q.mmt_hi - q.mmt_C], fmt=mk, color=c, ms=3.5, elinewidth=.7, capsize=0,
                label="region's own data" if est == "stage1" else "pooled (BLUP)")
ax.set_ylim(-15, 28); ax.set_xlabel("Annual mean Tmin of the region (°C)"); ax.set_ylabel("Regional MMT (°C)"); ax.legend(fontsize=6.8, loc="lower right")
ax.set_title("b  Regional MMT (DLNM)")
save(fig, "F10_regions_vs_climate")

# ---- copy to the paper -------------------------------------------------------------------------------------------
if PAPER_DIR.is_dir():
    (PAPER_DIR / "figures").mkdir(exist_ok=True)
    for f in FD.glob("F*"):
        shutil.copy2(f, PAPER_DIR / "figures" / f.name)
    print("copied to", PAPER_DIR / "figures")
