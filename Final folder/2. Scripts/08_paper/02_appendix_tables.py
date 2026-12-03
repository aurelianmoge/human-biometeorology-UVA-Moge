"""02_appendix_tables.py - LaTeX tables of every acclimatization estimate (appendix of the paper).
Output: tables/08_paper/appendix_acclim_tables.tex; copied to the paper's tables/ folder when PAPER_DIR exists."""
import sys, os, shutil; sys.path.insert(0, "2. Scripts/00_setup")
import pandas as pd
from config import *
PAPER_DIR = Path(os.environ.get("PAPER_DIR", "../../Writings/Paper_Dec4/final_paper"))
LBL = {"All": "All deaths", "Female": "Women", "Male": "Men", "Black": "Black", "White": "White", "Under50": "Under 50",
       "Age50_74": "50--74", "Age75plus": "75+", "Age75plus-Age50_74": "75+ -- 50--74", "Black-White": "Black -- White", "Female-Male": "Women -- men"}
f1 = lambda v: f"{v:.1f}".replace("-", "$-$"); f2 = lambda v: f"{v:.2f}".replace("-", "$-$")
fp = lambda p: "<0.001" if p < .001 else f"{p:.3f}"
def table(cap, lab, cols, rows, long=False):
    spec = "l" * 2 + "r" * (len(cols) - 2); head = " & ".join(cols) + " \\\\\n"
    body = "\n".join(" & ".join(r) + " \\\\" for r in rows)
    if long:
        return ("{\\footnotesize\\singlespacing\n\\begin{longtable}{" + spec + "}\n\\caption{" + cap + "}\\label{" + lab + "}\\\\\n\\toprule\n" + head
                + "\\midrule\n\\endfirsthead\n\\toprule\n" + head + "\\midrule\n\\endhead\n" + body + "\n\\bottomrule\n\\end{longtable}}\n")
    return ("\\begin{table}[h]\n\\caption{" + cap + "}\n\\label{" + lab + "}\n\\centering\\footnotesize\\singlespacing\n\\resizebox{\\textwidth}{!}{\\begin{tabular}{" + spec + "}\n\\toprule\n"
            + head + "\\midrule\n" + body + "\n\\bottomrule\n\\end{tabular}}\n\\end{table}\n")
out = []
L = read_tab(ACCLIM, "acclim_lambda")
rows = [[r.side, LBL[r.group] + (" (annual climate)" if r.climate_ref == "annual" else ""), f1(r.lam), ("$\\le -1$" if r.lam_lo <= -1 else f1(r.lam_lo)) + " to " + ("$\\ge 3$" if r.lam_hi >= 3 else f1(r.lam_hi)), f1(r.tau0),
         f"{f2(r.slope_pct)} ({f2(r.slope_lo)}, {f2(r.slope_hi)})", f"{r.dD_abs:.1f}", fp(r.p_abs), f"{r.dD_full:.1f}", fp(r.p_full)] for r in L.itertuples()]
out.append(table("Acclimatization coefficient $\\lambda$ (Eq.~\\ref{eq:lambda}): best value, 95\\% profile interval, $\\tau_0$ (\\textdegree C), slope at the best fit (\\% per \\textdegree C), and likelihood-ratio statistics ($\\Delta D/\\phi$) of an absolute threshold ($\\lambda=0$) and of full acclimatization ($\\lambda=1$). Climate reference: seasonal mean $T_{\\min}$ (DJF for cold, JJA for heat) unless stated.",
                 "tab:lambda", ["Side", "Group", "$\\lambda$", "95\\% interval", "$\\tau_0$", "Slope", "$\\Delta D$ ($\\lambda$=0)", "$p$", "$\\Delta D$ ($\\lambda$=1)", "$p$"], rows))
C = read_tab(ACCLIM, "acclim_season")
nm = {"cold_early": "cold, Oct--Dec", "cold_late": "cold, Jan--Mar", "heat_early": "heat, May--Jun", "heat_late": "heat, Jul--Sep",
      "heat_first5": "heat, first 5 exceedances", "heat_after5": "heat, later exceedances", "cold_early_minus_late": "cold, early $-$ late",
      "heat_early_minus_late": "heat, early $-$ late", "heat_first5_minus_after": "heat, first 5 $-$ later",
      "cold_seasonal_DiD": "cold, early $-$ late, group difference", "heat_seasonal_DiD": "heat, early $-$ late, group difference",
      "heat_first5_DiD": "heat, first 5 $-$ later, group difference"}
rows = [[LBL[r.group], nm[r.term], f2(r.slope_pct), f"{f2(r.lo)} to {f2(r.hi)}", fp(r.p)] for r in C.itertuples()]
out.append(table("Within-season acclimatization: slopes (\\% per \\textdegree C beyond the all-deaths thresholds P81 and P93) by part of the season, and their differences (percentage points; group rows: difference in differences, stacked fits).",
                 "tab:season", ["Group", "Term", "Estimate", "95\\% interval", "$p$"], rows, long=True))
D = read_tab(ACCLIM, "acclim_periods"); Dc = read_tab(ACCLIM, "acclim_period_change").set_index(["group", "side"])
rows = [[r.period, LBL[r.group], f"P{100*r.cold_q:.0f} ({f1(r.cold_C)})", f"P{100*r.heat_q:.0f} ({f1(r.heat_C)})",
         f"{f2(r.cold_slope_common)} ({f2(r.cold_lo)}, {f2(r.cold_hi)})", f"{f2(r.heat_slope_common)} ({f2(r.heat_lo)}, {f2(r.heat_hi)})"] for r in D.itertuples()]
rows += [["change", LBL[g], "", "", f"{f2(Dc.loc[(g,'cold')].change_pct_per_C)} ($p$ {fp(Dc.loc[(g,'cold')].p)})", f"{f2(Dc.loc[(g,'heat')].change_pct_per_C)} ($p$ {fp(Dc.loc[(g,'heat')].p)})"]
         for g in D.group.unique()]
out.append(table("Over time: thresholds chosen by profile likelihood in each period (percentile and \\textdegree C) and slopes at the common all-deaths thresholds (\\% per \\textdegree C, 95\\% interval); last rows: change from 2005--2012 to 2013--2020.",
                 "tab:periods", ["Period", "Group", "Cold threshold", "Heat threshold", "Cold slope", "Heat slope"], rows, long=True))
E = read_tab(ACCLIM, "acclim_regions")
rows = [[r.Region, f1(r.djf) + " / " + f1(r.jja), f"P{100*r.cold_q:.0f} ({f1(r.cold_C)})", f"P{100*r.heat_q:.0f} ({f1(r.heat_C)})",
         f"{f2(100*r.bc)} ({f2(100*r.sc)})", f"{f2(100*r.bh)} ({f2(100*r.sh)})"] for r in E.itertuples()]
out.append(table("Region by region (all deaths): seasonal mean $T_{\\min}$ (DJF / JJA, \\textdegree C), thresholds chosen in each region alone, and slopes at the common percentiles P81 / P93 (log scale $\\times$100, standard error).",
                 "tab:regions", ["Region", "Climate", "Cold threshold", "Heat threshold", "Cold slope", "Heat slope"], rows))
W = read_tab(ACCLIM, "acclim_regional_regressions")
rows = [[r.relation.replace("_", " ").replace(">=", "$\\ge$"), "", f2(r.slope), f"{f2(r.lo)} to {f2(r.hi)}", fp(r.p)] for r in W.itertuples()]
out.append(table("Regional quantities against climate (weighted least squares over the 12 regions; weights from the inverse variance of each estimate).",
                 "tab:wls", ["Relation", "", "Slope", "95\\% interval", "$p$"], rows))
B = read_tab(ACCLIM, "acclim_exposure_by_group").set_index("group")
lab = {"warm_nights_22C": "nights $\\ge$ 22\\textdegree C", "nights_ge_20C": "nights $\\ge$ 20\\textdegree C", "nights_ge_regional_P95": "nights $\\ge$ regional P95",
       "nights_ge_regional_P90": "nights $\\ge$ regional P90", "frost_days_0C": "frost days ($<$0\\textdegree C)", "days_le_regional_P05": "days $\\le$ regional P5",
       "excess_cold_abs": "cold excess, absolute model (\\%)", "excess_cold_hat": "cold excess, fitted $\\lambda$ (\\%)", "excess_cold_pct": "cold excess, percentile model (\\%)",
       "excess_heat_abs": "heat excess, absolute model (\\%)", "excess_heat_hat": "heat excess, fitted $\\lambda$ (\\%)", "excess_heat_pct": "heat excess, percentile model (\\%)"}
fmt = lambda k, v: f"{v:.1f}" if not k.startswith("excess") else (f"{v:.3f}" if "heat" in k else f"{v:.2f}")
rows = [[lab[k], ""] + [fmt(k, B.loc[g, k]) for g in ["Black", "White"]] + [f"{100*(B.loc['Black',k]/B.loc['White',k]-1):+.0f}\\%"] for k in lab]
out.append(table("Exposure in absolute and relative terms (days a year), and mean daily excess risk under three cold and heat models fitted to all deaths, Black and White residents (regions weighted by person-years).",
                 "tab:exposure", ["Measure", "", "Black", "White", "Black vs White"], rows))
f = out_path("tables", "appendix_acclim_tables.tex"); f.write_text("\n".join(out))
if PAPER_DIR.is_dir():
    (PAPER_DIR / "tables").mkdir(exist_ok=True); shutil.copy2(f, PAPER_DIR / "tables" / f.name)
print("written", len(out), "tables")
