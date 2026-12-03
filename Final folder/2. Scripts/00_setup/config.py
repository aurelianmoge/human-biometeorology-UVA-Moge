"""
config.py - paths and constants of the Python scripts. Mirrors config.R.
Run every script from the "Final folder" root, e.g.  python3 "2. Scripts/04_thresholds/03_threshold_fits.py"
A script writes its tables to 3. Outputs/tables/<its own folder>/ (STAGE, taken from the script's path).
"""
import os, sys
from pathlib import Path

if not Path("2. Scripts").is_dir():
    raise SystemExit("Run from the 'Final folder' root.")

DERIVED = Path("1. Data/derived")
OUT = Path("3. Outputs")
PUBLIC = Path("1. Data/raw/public")       # public data: FluView, nClimDiv, CDC WONDER, county shapes
SETUP = Path("2. Scripts/00_setup")
STAGE = Path(sys.argv[0]).resolve().parent.name if sys.argv and sys.argv[0].endswith(".py") else "scratch"
# stages (folders of 2. Scripts, and of 3. Outputs/tables), in the order of the paper
DESC, CURVES, THRESH, ONSET, GROUPS_ST, ACCLIM, PAPER = ("02_descriptives", "03_curves", "04_thresholds", "05_onset",
                                                         "06_group_differences", "07_acclimatization", "08_paper")

YEARS = range(2005, 2021)
GROUPS = ["All", "Female", "Male", "Black", "White", "Under50", "Age50_74", "Under75", "Age75plus"]   # Under75 = Under50 + Age50_74
LABEL = {"All": "All deaths", "Female": "Female", "Male": "Male", "Black": "Black", "White": "White",
         "Under50": "Under 50", "Age50_74": "50-74", "Under75": "Under 75", "Age75plus": "75+"}
PAIRS = [("Female", "Male"), ("Black", "White"), ("Age75plus", "Under50"), ("Age75plus", "Age50_74"), ("Age50_74", "Under50"), ("Age75plus", "Under75")]
PARTITIONS = {"Sex": ["Female", "Male"], "Race": ["Black", "White"], "Age": ["Under50", "Age50_74", "Age75plus"], "Age (2)": ["Under75", "Age75plus"]}
AGES = PARTITIONS["Age"]                 # the three published age bands
MAX_LAG = 21            # cold lag window (days); heat uses lags 0-2
K_COLD, K_HEAT = 0.10, 0.05   # risk levels of the alert rules (excess mortality of 10% cold, 5% heat)
SEED = 20261110
NB = int(os.environ.get("NB", 200))       # block-bootstrap replicates
BOOT_UNIT = os.environ.get("BOOT_UNIT", "year")   # resampled block: "year" (main) or "region_year" (sensitivity)
NREP = int(os.environ.get("NREP", 40))    # replicates of each simulation / random-split design
COL = dict(blue="#2a78d6", orange="#eb6834", aqua="#1baf7a", grey="#8a8984", lgrey="#e6e5e1", ink2="#52514e")


def out_path(kind, name):
    """3. Outputs/<kind>/<STAGE>/<name>; kind = tables, figures or models."""
    p = OUT / kind / STAGE
    p.mkdir(parents=True, exist_ok=True)
    return p / name


def write_tab(df, name, index=False):
    df.to_csv(out_path("tables", name + ".csv"), index=index)
    return df


def read_tab(stage, name):
    import pandas as pd
    return pd.read_csv(OUT / "tables" / stage / (name + ".csv"))
