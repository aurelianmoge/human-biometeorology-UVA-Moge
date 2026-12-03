# =============================================================================
# 04_assemble_panel.R - regional daily calendars from the extracted workbook cells.
#   * complete 12 x 5,844 region-day calendar, 2005-2020;
#   * duplicated dates (72 region-dates): each of the two rows holds a full day of deaths and its own
#     weather, and in 71 cases the next date is absent, i.e. one row belongs to d + 1 (its Excel serial is
#     usually a fraction of a second before midnight).  The rows are assigned to d and d + 1:
#       (a) by weather: the assignment whose Tmin/Tmax best match an independent record for d and d + 1
#           (the station's own GHCN-Daily record where the workbook series IS that record in that year,
#           at the matching day shift; else PRISM aligned to the station), when the other assignment
#           costs at least 2 C more (sum of absolute Tmin + Tmax differences) and the serial clue does
#           not contradict it;
#       (b) else by the serial clue alone (the row stored just before midnight is d + 1), whose weather
#           is then set to missing on both days because it cannot be placed;
#       (c) otherwise (next date present, no clue, or weather and clue in conflict) the whole region-date
#           is missing; deaths are never summed;
#   * physically impossible / inverted Tmin-Tmax and unsupported humidity set to missing;
#   * check: identical to the frozen reference panel (1. Data/reference/regional_panel.csv) on every
#     region-day not touched by (a)-(b).
# Input : 1. Data/derived/workbook_cells.csv (script 01); 1. Data/raw/ghcn, raw/prism (script 03)
# Output: 1. Data/derived/regional_panel.csv, aggregate_daily.csv, dtr_daily.csv;
#         3. Outputs/tables/01_data/ (duplicate_resolution, missingness, quality flags, margin reconciliation)
# =============================================================================
source("2. Scripts/00_setup/config.R")
suppressPackageStartupMessages({ library(dplyr); library(tidyr) })
STAGE <- "01_data"
DATES <- seq(as.Date("2005-01-01"), as.Date("2020-12-31"), by = "day")
CELL_GROUPS <- c("All", "Black", "White", "Female", "Male", "Under50", "Age50_74", "Age75plus", "Respiratory", "Circulatory")
EXPOSURES <- c("Tmin", "Tmax", "Tmean_midrange", "DTR")
write_table <- function(data, name, theme) write_tab(as.data.table(data), STAGE, name)
read_derived <- function(name) { d <- read.csv(file.path(DATA, "derived", paste0(name, ".csv")), check.names = FALSE)
  if ("Date" %in% names(d)) d$Date <- as.Date(d$Date); d }
theme <- STAGE
raw <- read_derived("workbook_cells")
weather <- c("Tmin", "Tmax", "T07", "Td07", "RH07", "Tafternoon", "Wind", "Pressure", "PM", "Ozone")

########################################################
### Duplicated dates: assign the two rows to d and d + 1 ###
########################################################

MARGIN <- 2
cells <- as.data.table(raw)[, Date := as.IDate(Date)][, n := .N, by = .(Region, Date)]
obs <- cells[n == 1, .(Region, Date, Tmin, Tmax)]
gs <- fread(file.path(DATA, "raw", "ghcn", "ghcn_stations.csv"))[Role == "candidate"]
G <- rbindlist(lapply(gs$Station, function(s) fread(file.path(DATA, "raw", "ghcn", paste0(s, ".csv")))[
  , .(Station = STATION, Date = as.IDate(DATE), Tmin = as.numeric(TMIN), Tmax = as.numeric(TMAX))]))
P <- fread(file.path(DATA, "raw", "prism", "prism_daily.csv"))[, Date := as.IDate(Date)]
# the workbook series IS the GHCN record in a given year when they agree within 0.1 C at some shift
gid <- rbindlist(lapply(gs$Region, function(r) { g <- G[Station == gs[Region == r, Station]]
  rbindlist(lapply(-1:1, function(k) copy(obs[Region == r])[, gT := g$Tmin[match(Date + k, g$Date)]][
    , .(k = k, mae = mean(abs(Tmin - gT), na.rm = TRUE)), by = .(Region, yr = year(Date))])) }))[
  is.finite(mae), .SD[which.min(mae)], by = .(Region, yr)][mae < .1]
pshift <- rbindlist(lapply(unique(obs$Region), function(r) { p <- P[Region == r]; o <- obs[Region == r]
  rbindlist(lapply(c("Tmin", "Tmax"), function(v) { cc <- sapply(-1:1, function(k) { x <- p[[tolower(v)]][match(o$Date + k, p$Date)]
    ok <- is.finite(x) & is.finite(o[[v]]); cor(x[ok], o[[v]][ok]) }); data.table(Region = r, var = v, k = (-1:1)[which.max(cc)]) })) }))
ref <- function(r, d, v) { gi <- gid[Region == r & yr == year(d)]
  if (nrow(gi)) { g <- G[Station == gs[Region == r, Station]]; x <- g[[v]][match(d + gi$k, g$Date)]
    if (is.finite(x)) return(list(x = x, src = "GHCN-Daily, same station")) }
  p <- P[Region == r]; list(x = p[[tolower(v)]][match(d + pshift[Region == r & var == v, k], p$Date)], src = "PRISM") }
present <- unique(cells[, paste(Region, Date)])
dups <- cells[n == 2][order(Region, Date, Excel_row)][, next_absent := !paste(Region, Date + 1L) %in% present]
resolution <- dups[, {
  R <- lapply(c("Tmin", "Tmax"), function(v) list(d0 = ref(Region, Date[1], v), d1 = ref(Region, Date[1] + 1L, v)))
  cost <- function(a, b) sum(abs(c(Tmin[a] - R[[1]]$d0$x, Tmax[a] - R[[2]]$d0$x, Tmin[b] - R[[1]]$d1$x, Tmax[b] - R[[2]]$d1$x)))
  c12 <- cost(1, 2); c21 <- cost(2, 1); late <- which(Serial %% 1 > .99)
  by_weather <- if (is.finite(c12 - c21) && abs(c12 - c21) >= MARGIN) if (c12 < c21) 2L else 1L else NA_integer_
  by_serial <- if (length(late) == 1) late else NA_integer_
  rule <- if (!next_absent[1]) "missing: next date present"
    else if (!is.na(by_weather) && (is.na(by_serial) || by_serial == by_weather)) "weather"
    else if (!is.na(by_weather)) "missing: weather and serial disagree"
    else if (!is.na(by_serial)) "serial"
    else "missing: no evidence"
  .(Excel_row_d = Excel_row[1], Excel_row_d1 = Excel_row[2], next_absent = next_absent[1], reference = R[[1]]$d0$src,
    cost_row1_first = c12, cost_row2_first = c21, row_by_weather = by_weather, row_by_serial = by_serial, rule = rule,
    next_day_row = switch(rule, weather = by_weather, serial = by_serial, NA_integer_), deaths_1 = All[1], deaths_2 = All[2]) },
  by = .(Region, Date)]
resolution[!is.na(next_day_row), `:=`(Excel_row_d1 = fifelse(next_day_row == 2L, Excel_row_d1, Excel_row_d),
                                      Excel_row_d = fifelse(next_day_row == 2L, Excel_row_d, Excel_row_d1))]
write_table(resolution, "duplicate_resolution", theme)
moved <- resolution[!is.na(next_day_row), .(Region, Excel_row = Excel_row_d1, New_date = Date + 1L)]
blank <- resolution[rule == "serial", .(Region, Excel_row = c(Excel_row_d, Excel_row_d1))]
raw <- as.data.table(raw)
raw[moved, on = .(Region, Excel_row), Date := as.Date(i.New_date)]
raw[blank, on = .(Region, Excel_row), (weather) := NA_real_]
raw <- as.data.frame(raw)
touched <- resolution[!is.na(next_day_row), .(Region = rep(Region, 2), Date = as.Date(c(Date, Date + 1L)))]
cat("Duplicated dates:", nrow(resolution), "| resolved by weather:", sum(resolution$rule == "weather"),
    "| by serial clue:", sum(resolution$rule == "serial"), "| left missing:", sum(grepl("missing", resolution$rule)), "\n")

###################################
### Resolve the regional calendar ###
###################################

# Remaining duplicated outcomes are ambiguous: their entire region-date is missing (never summed).
# Their weather duplicates are averaged.
regional <- raw |>
  group_by(Region, Date) |>
  summarise(
    Source_rows = n(),
    across(all_of(CELL_GROUPS), function(x) if (n() > 1) NA_real_ else x[1]),
    across(all_of(weather), function(x) if (all(!is.finite(x))) NA_real_ else mean(x[is.finite(x)])),
    .groups = "drop"
  ) |>
  group_by(Region) |>
  complete(Date = DATES) |>
  arrange(Date, .by_group = TRUE) |>
  ungroup()

######################################
### Weather quality and definitions ###
######################################

inverted <- with(regional, is.finite(Tmin) & is.finite(Tmax) & Tmax < Tmin)
impossible <- with(regional, (is.finite(Tmin) & (Tmin < -50 | Tmin > 45)) |
                           (is.finite(Tmax) & (Tmax < -40 | Tmax > 55)))
humidity_invalid <- with(regional, is.finite(RH07) & (RH07 < 0 | RH07 > 100))
dewpoint_conflict <- with(regional, is.finite(T07) & is.finite(Td07) & Td07 > T07 + 0.5)
calculated_rh <- with(regional, 100 * exp(17.625 * Td07 / (243.04 + Td07) - 17.625 * T07 / (243.04 + T07)))
humidity_unsupported <- humidity_invalid | dewpoint_conflict |
  !is.finite(calculated_rh) | (is.finite(regional$RH07) & abs(regional$RH07 - calculated_rh) > 15)
flags <- regional |> select(Region, Date) |>
  mutate(Inverted = inverted, Impossible = impossible, Humidity_unsupported = humidity_unsupported)
regional$Tmin[inverted | impossible] <- NA_real_
regional$Tmax[inverted | impossible] <- NA_real_
regional$RH07[humidity_unsupported] <- NA_real_
regional <- regional |>
  group_by(Region) |>
  mutate(DTR = Tmax - Tmin, Tmean_midrange = (Tmax + Tmin) / 2,
         DeltaTmean = Tmean_midrange - lag(Tmean_midrange)) |>
  ungroup()

# Complete station sets are fixed across dates; missing stations never change weights.
aggregate_panel <- function(data) {
  data |> group_by(Date) |>
    summarise(across(all_of(CELL_GROUPS), function(x) sum(x, na.rm = FALSE)),
              across(all_of(c(EXPOSURES, "RH07", "PM", "Ozone", "DeltaTmean")),
                     function(x) if (all(is.finite(x))) mean(x) else NA_real_), .groups = "drop") |>
    arrange(Date)
}
humidity_support <- regional |> group_by(Region) |>
  summarise(Observed = sum(is.finite(RH07)), .groups = "drop")
dtr_regions <- humidity_support$Region[humidity_support$Observed > 1000]
aggregate <- aggregate_panel(regional)
dtr <- aggregate_panel(filter(regional, Region %in% dtr_regions))
for (entry in list(c("regional_panel", "regional"), c("aggregate_daily", "aggregate"), c("dtr_daily", "dtr"))) {
  write.csv(get(entry[2]), file.path(DATA, "derived", paste0(entry[1], ".csv")), row.names = FALSE, na = "")
}
write_table(flags, "weather_quality_flags", theme)
write_table(data.frame(Region = dtr_regions, Rule = "more than 1000 physically supported RH07 days"), "dtr_fixed_footprint", theme)
write_table(raw |> count(Region, Date) |> filter(n > 1), "ambiguous_outcome_dates", theme)   # after resolution
write_table(raw |> mutate(Age_residual = All - Under50 - Age50_74 - Age75plus,
                         Sex_residual = All - Female - Male,
                         Race_residual = All - Black - White) |>
              group_by(Region) |> summarise(Age_failures = sum(Age_residual != 0, na.rm = TRUE),
              Sex_unallocated = sum(Sex_residual, na.rm = TRUE),
              Other_or_unknown_race = sum(Race_residual, na.rm = TRUE), .groups = "drop"), "margin_reconciliation", theme)

long <- regional |> select(Region, Date, all_of(c(EXPOSURES, "RH07", CELL_GROUPS))) |>
  pivot_longer(-c(Region, Date), names_to = "Variable", values_to = "Value")
coverage <- long |> group_by(Region, Variable) |>
  summarise(Calendar_days = n(), Observed = sum(is.finite(Value)), Missing = sum(!is.finite(Value)),
            Missing_percent = 100 * mean(!is.finite(Value)), .groups = "drop")
write_table(coverage, "missingness", theme)
write_table(long |> mutate(Year = as.integer(format(Date, "%Y"))) |> group_by(Region, Variable, Year) |>
              summarise(Observed = sum(is.finite(Value)), Missing = sum(!is.finite(Value)), .groups = "drop"), "annual_missingness", theme)

# Compare independent assembly with the previous corrected panel, rather than
# accepting an old intermediate as a new raw observation.
frozen <- file.path(DATA, "reference", "regional_panel.csv")
if (file.exists(frozen)) {
  reference <- read.csv(frozen)
  reference$Date <- as.Date(reference$Date)
  compared <- inner_join(anti_join(regional, touched, by = c("Region", "Date")), reference, by = c("Region", "Date"), suffix = c("_new", "_old"))
  checks <- lapply(c(EXPOSURES, CELL_GROUPS, "RH07"), function(variable) {
    new <- compared[[paste0(variable, "_new")]]
    old <- compared[[paste0(variable, "_old")]]
    both <- is.finite(new) & is.finite(old)
    data.frame(Variable = variable, Rows = nrow(compared), Missingness_disagreements = sum(is.finite(new) != is.finite(old)),
               Maximum_absolute_difference = if (any(both)) max(abs(new[both] - old[both])) else NA_real_)
  }) |> bind_rows()
  write_table(checks, "independent_panel_reproduction", theme)
  stopifnot(all(checks$Missingness_disagreements == 0), all(checks$Maximum_absolute_difference < 1e-7, na.rm = TRUE))
}

