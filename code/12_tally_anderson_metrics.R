# Figure 2: tropical cyclone exposure worldwide under four of the exposure
# metrics of Anderson et al. (2020, EHP 128:107009), generalised from US
# counties to worldwide ADM2 and from her spans to the G-TROPIC record.
#
# Not a panel-for-panel replication of her Figure 5, which shows rain, wind,
# flood and TORNADO. Tornado is dropped (see below) and distance takes its
# place. Distance is in her Table 1, but she treats it as a proxy that the
# hazard metrics are benchmarked against, not as a storm hazard - so it must
# not be described as one of her single-hazard metrics.
#
# Her Table 1 criteria, mapped onto gtropic's published linkage:
#
#   DISTANCE  pop-weighted centroid within 100 km of the track
#   RAIN      >=75 mm cumulative over [-2, +1] d of local closest approach,
#             track within 500 km of the centroid
#   WIND      modelled peak sustained wind >=34 kt at the centroid
#   FLOOD     flood event with start date within 2 d of local closest approach,
#             track within 500 km of the centroid
#
# TORNADO is omitted: it came from NOAA Storm Events, which is US-only, and
# G-TROPIC carries no global equivalent.
#
# Note the one deliberate departure from the package defaults: Anderson's flood
# window is symmetric ("within 2 d"), so flood_days_after is set to 2 rather
# than the gtropic default of 1. The rain window (-2/+1) and both 500 km radii
# already match the defaults exactly.
#
# WIND uses VMAX_SUST_MS, the stormwindmodel best-track field - the same model
# Anderson used. Do NOT substitute WIND_RADII_VMAX_SUST_MS: it is banded from
# reported IBTrACS wind radii, carries the Knaff 85% adjustment, and is empty
# before ~2004, so it is neither comparable to her nor usable over this record.
#
# This script tallies the full 1980-2025 record for every metric. Choosing the
# span each metric is normalised over is the figure's job, not this one's, and
# flood in particular must not be normalised over its whole nonzero range -
# see the SPAN comment in code/13_make_figure2.py.
#
# Usage: Rscript code/12_tally_anderson_metrics.R
suppressMessages({library(gtropic); library(dplyr); library(tidyr); library(arrow)})

KT34  <- round(34 * 0.5144, 4)          # 17.4896 m/s
DIST  <- 100                            # km, distance metric
RAIN  <- 75                             # mm, rain metric
YEARS <- 1980:2025
OUT   <- 'output/anderson'
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

gtropic_cache_enable()
tally <- list(); covered <- list()

for (y in YEARS) {
  t0 <- Sys.time()
  g <- gtropic_data(date_range = c(y, y), tables = c('wind', 'precip', 'flood'),
                    precip_days_before = 2, precip_days_after = 1, precip_radius_km = 500,
                    flood_days_before  = 2, flood_days_after  = 2, flood_radius_km  = 500,
                    flood_match = 'start', confirm = FALSE, quiet = TRUE)

  lk <- as.data.frame(g$links); w <- as.data.frame(g$wind)
  p  <- as.data.frame(g$precip); fl <- as.data.frame(g$flood)
  if (!nrow(lk)) { cat(sprintf('%d  no storms\n', y)); next }

  # --- DISTANCE
  d_pairs <- lk |> filter(STORM_DIST_KM <= DIST) |> distinct(ADM2_ID, STORM_ID)

  # --- WIND
  w_pairs <- w |> filter(VMAX_SUST_MS >= KT34) |> distinct(ADM2_ID, STORM_ID)

  # --- RAIN: expand each in-field pair to its window days, equi-join, sum
  r_pairs <- lk |> filter(PRECIP_IN_FIELD) |>
    select(ADM2_ID, STORM_ID, s = PRECIP_WINDOW_START, e = PRECIP_WINDOW_END) |>
    mutate(s = as.Date(s), e = as.Date(e))
  if (nrow(r_pairs) && nrow(p)) {
    r_pairs <- r_pairs |>
      mutate(LOCAL_DATE = Map(seq, s, e, by = 'day')) |>
      select(-s, -e) |> unnest(LOCAL_DATE) |>
      inner_join(mutate(p, LOCAL_DATE = as.Date(LOCAL_DATE)),
                 by = c('ADM2_ID', 'LOCAL_DATE')) |>
      group_by(ADM2_ID, STORM_ID) |>
      summarise(P = sum(PRECIP_MM, na.rm = TRUE), .groups = 'drop') |>
      filter(P >= RAIN) |> select(ADM2_ID, STORM_ID)
  } else r_pairs <- tibble(ADM2_ID = character(), STORM_ID = character())

  # --- FLOOD: flood start date falling inside the pair's window
  f_pairs <- lk |> filter(FLOOD_IN_FIELD) |>
    select(ADM2_ID, STORM_ID, s = FLOOD_WINDOW_START, e = FLOOD_WINDOW_END) |>
    mutate(s = as.Date(s), e = as.Date(e))
  if (nrow(f_pairs) && nrow(fl)) {
    f_pairs <- f_pairs |>
      mutate(FLOOD_START_DATE = Map(seq, s, e, by = 'day')) |>
      select(-s, -e) |> unnest(FLOOD_START_DATE) |>
      inner_join(mutate(fl, FLOOD_START_DATE = as.Date(FLOOD_START_DATE)) |>
                   distinct(ADM2_ID, FLOOD_START_DATE),
                 by = c('ADM2_ID', 'FLOOD_START_DATE')) |>
      distinct(ADM2_ID, STORM_ID)
  } else f_pairs <- tibble(ADM2_ID = character(), STORM_ID = character())

  cnt <- bind_rows(
    mutate(d_pairs, METRIC = 'distance'), mutate(w_pairs, METRIC = 'wind'),
    mutate(r_pairs, METRIC = 'rain'),     mutate(f_pairs, METRIC = 'flood')) |>
    count(ADM2_ID, METRIC, name = 'N') |> mutate(SEASON = y)

  tally[[as.character(y)]] <- cnt
  covered[[as.character(y)]] <- tibble(
    SEASON = y, N_STORMS = n_distinct(lk$STORM_ID),
    HAS_PRECIP = nrow(p) > 0, HAS_FLOOD = nrow(fl) > 0)

  cat(sprintf('%d  storms=%3d  dist=%7d wind=%7d rain=%7d flood=%6d  %4.0fs\n',
      y, n_distinct(lk$STORM_ID), nrow(d_pairs), nrow(w_pairs), nrow(r_pairs),
      nrow(f_pairs), as.numeric(difftime(Sys.time(), t0, units = 'secs'))))
  flush.console()
  rm(g, lk, w, p, fl); gc(FALSE)
}

write_parquet(bind_rows(tally),   file.path(OUT, 'adm2_metric_counts_by_year.parquet'))
write_parquet(bind_rows(covered), file.path(OUT, 'year_coverage.parquet'))
cat('\ndone\n')
