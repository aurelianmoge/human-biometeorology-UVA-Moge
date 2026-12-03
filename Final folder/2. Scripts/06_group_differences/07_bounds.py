"""07_bounds.py - what each not-significant result rules out. For every null, the 95% interval gives the largest
gap still compatible with the data ('rules out more than'); MDE80 = 2.8 x SE is the smallest gap the study had 80%
power to detect (two-sided 5%). Reads tables of 04_thresholds, 05_onset and this stage. Output: tables/06_group_differences/bounds.csv"""
import sys, os; sys.path.insert(0, "2. Scripts/00_setup")
from contrast_tools import *
S = read_tab(GROUPS_ST, "classic_slope_tests").set_index(["pair", "side"]); A = read_tab(GROUPS_ST, "classic_af_shares")
L = read_tab(GROUPS_ST, "lag_by_race_tests"); P = read_tab(THRESH, "pair_tests")
O = read_tab(ONSET, "onset_test").query("spec == 'main'")
rows = []
def add(result, est, lo, hi, unit, ref, log=False):
    se = (np.log(hi) - np.log(lo)) / 3.92 if log else (hi - lo) / 3.92
    mde = np.exp(2.8 * se) if log else 2.8 * se
    rows.append(dict(result=result, estimate=est, lo=lo, hi=hi, unit=unit, rules_out_above=hi, rules_out_below=lo, MDE80=mde, reference=ref))
l = L[(L.design.str.startswith("statewide")) & (L.temp == -10)].iloc[0]
add("Race: cold RR ratio Black/White at -10 C (DeGuzman design)", l.ratio, l.ratio_lo, l.ratio_hi, "ratio", "DeGuzman et al.: 1.13/1.02 = 1.11", log=True)
for pair, side, lab, ref in [("Black/White", "cold", "Race: cold slope gap", "White slope 0.68"), ("Female/Male", "cold", "Sex: cold slope gap (women - men)", "men slope 0.57"),
                             ("Black/White", "heat", "Race: heat slope gap", "White slope 1.25"), ("Age75plus/Age50_74", "heat", "Age: heat slope gap 75+ vs 50-74", "50-74 slope 1.51")]:
    r = S.loc[(pair, side)]; add(lab, r["diff"], r.lo, r.hi, "%/C", ref)
for a, b, lab in [("Black", "White", "Race: mild-cold excess gap (onset test)"), ("Female", "Male", "Sex: mild-cold excess gap (onset test)")]:
    r = O[(O.A == a) & (O.B == b) & O.contrast.str.startswith("mild")].iloc[0]; add(lab, r.diff_pct_pts, r.lo, r.hi, "pct points", "75+ vs 50-74: 5.1")
for g, lab, sh in [("Black", "Race: Black share of cold deaths", "21% of deaths"), ("Female", "Sex: women's share of cold deaths", "50% of deaths")]:
    r = A[(A.group == g) & (A.side == "cold")].iloc[0]; add(lab, r.share_burden, r.lo, r.hi, "%", sh)
for meas, pair, lab in [("cold breakpoint (pct points)", "Black/White", "Race: cold threshold gap (bootstrap)"), ("cold breakpoint (pct points)", "Female/Male", "Sex: cold threshold gap (bootstrap)")]:
    r = P[(P.measure == meas) & (P.pair == pair)].iloc[0]; add(lab, r["diff"], r.lo, r.hi, "pct points", "random halves: up to 24")
R = pd.DataFrame(rows); write_tab(R, "bounds")
print(R.round(3).to_string())
