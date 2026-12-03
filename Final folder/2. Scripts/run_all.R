# =============================================================================
# run_all.R - runs the whole pipeline in order, from the "Final folder" root.
#   Rscript "2. Scripts/run_all.R"              # everything (about 4 h 30 min on 2 cores, mostly 04_bootstrap.py)
#   Rscript "2. Scripts/run_all.R" --from 05    # restart at a stage (01 ... 08)
# Stages follow the paper: 01 data, 02 descriptives (Data, Results 4.1), 03 curves and MMTs (4.2), 04 threshold
# model, risk levels, random splits and power (4.2-4.5), 05 the test without a threshold (4.4), 06 group
# differences: DeGuzman et al., decomposition, age, WONDER, multiplicity (4.4, 4.6), 07 acclimatization (4.7),
# 08 the paper's figures and appendix tables.
# Each step's console output goes to 3. Outputs/logs/<step>.log; the run stops at the first error.
# =============================================================================
if (!dir.exists("1. Data/raw")) stop("Run from the 'Final folder' root.")
args <- commandArgs(TRUE)
from <- if ("--from" %in% args) args[which(args == "--from") + 1] else "01"
steps <- c(
  "01_data/01_extract_workbooks.py", "01_data/02_census_populations.py", "01_data/03_fetch_weather.py",
  "01_data/04_assemble_panel.R", "01_data/05_fill_weather.R", "01_data/06_county_crosswalk.R", "01_data/07_analysis_panel.R",
  "02_descriptives/01_descriptives.R", "02_descriptives/02_exposure_choice.R", "02_descriptives/03_exposure_by_group.R",
  "02_descriptives/04_county_exposure.py",
  "03_curves/01_two_stage_dlnm.R", "03_curves/02_mmt_and_significance.R", "03_curves/03_attributable_burden.R",
  "03_curves/04_export_curves.R", "03_curves/05_sensitivity_grid.R",
  "04_thresholds/01_threshold_model.R", "04_thresholds/02_risk_level.R", "04_thresholds/03_threshold_fits.py",
  "04_thresholds/04_bootstrap.py", "04_thresholds/05_known_truth.py", "04_thresholds/06_group_contrasts.py",
  "04_thresholds/07_power.py", "04_thresholds/08_threshold_sensitivity.py", "04_thresholds/09_days_by_group.py",
  "05_onset/01_onset_test.py", "05_onset/02_placebo.py", "05_onset/03_regions.py", "05_onset/04_influenza.py",
  "06_group_differences/01_published_design.R", "06_group_differences/02_lag_by_race.py",
  "06_group_differences/03_burden_decomposition.R", "06_group_differences/04_classic_intervals.py",
  "06_group_differences/05_age_mixture.py", "06_group_differences/06_wonder.py", "06_group_differences/07_bounds.py",
  "06_group_differences/08_multiplicity.py",
  "07_acclimatization/01_acclimatization.py",
  "08_paper/01_figures.py", "08_paper/02_appendix_tables.py")
steps <- steps[substr(steps, 1, 2) >= from]
dir.create("3. Outputs/logs", recursive = TRUE, showWarnings = FALSE)
for (s in steps) {
  log <- file.path("3. Outputs/logs", sub("\\.(R|py)$", ".log", gsub("/", "_", s))); t0 <- Sys.time()
  cmd <- if (grepl("\\.py$", s)) "python3" else "Rscript"
  status <- system2(cmd, c(if (cmd == "python3") "-I", shQuote(file.path("2. Scripts", s))), stdout = log, stderr = log)
  cat(sprintf("%-50s %s  (%.1f min)\n", s, if (status == 0) "ok" else "FAILED", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  if (status != 0) stop("Step failed: ", s, " - see ", log)
}
writeLines(capture.output(sessionInfo()), "3. Outputs/logs/sessionInfo.txt")
