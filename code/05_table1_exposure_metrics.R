
# Table 1 (exposure metrics) and a supplementary table by storm basin.

library(dplyr)
library(tidyr)

# ---- settings (edit here) ----

max_dist_km <- 100        # distance: km from track
wind_kt <- 34             # wind: peak sustained knots
min_rain_mm <- 75         # rain: total mm in the storm window
flood_rule <- 'prop_pop'  # flood rule: 'prop_pop', 'centroid' or 'any'
min_flood_prop <- 0.10    # prop_pop cutoff
link_km <- 500            # rain and flood: storm track within this distance
days_before <- 2          # rain and flood window: days before closest approach
days_after <- 1           # rain and flood window: days after closest approach
flood_start <- 2000       # first year with flood data
prep <- 'output/prep'     # data folder
prep_years <- '1980_2025' # year range in the prep file names
out <- 'output'           # table folder

# ---- setup ----

wind_ms <- round(wind_kt * 0.5144, 4)
pairs <- readRDS(paste0(prep, '/pairs_', prep_years, '.rds'))
storms <- readRDS(paste0(prep, '/storms_', prep_years, '.rds'))
window <- paste0(days_before, ' d before to ', days_after,
                 ' d after the storm\'s closest approach, and the storm ',
                 'track came within ', link_km, ' km of the ADM2\'s ',
                 'population-weighted centroid')

# ---- what each metric is: source, years and criterion ----

spec <- tibble(
  metric = c('distance', 'wind', 'rain', 'flood'),
  label = c('Distance', 'Wind', 'Rain', 'Flood'),
  source = c('IBTrACS track', 'IBTrACS track and modelled wind',
             'ERA5-Land daily precipitation', 'Groundsource flood polygons'),
  first = c(min(pairs$season), min(pairs$season), min(pairs$season),
            flood_start),
  last = max(pairs$season),
  criterion = c(
    paste0('ADM2 population-weighted centroid within ', max_dist_km,
           ' km of storm track'),
    paste0('Modelled peak sustained surface wind of ', wind_kt,
           ' knots or more at the ADM2 population-weighted centroid'),
    paste0('ADM2 cumulative rainfall of ', min_rain_mm, ' mm or more from ',
           window),
    paste0('Flood event with a start date ', days_before, ' d before to ',
           days_after, ' d after the storm\'s closest approach, ',
           case_when(flood_rule == 'prop_pop' ~
                       paste0('flooding ', 100 * min_flood_prop,
                              '% or more of the ADM2 population, '),
                     flood_rule == 'centroid' ~
                       'flooding the population-weighted centroid, ',
                     TRUE ~ ''),
           'and the storm track came within ', link_km,
           ' km of the ADM2\'s population-weighted centroid')))

# ---- exposed ADM2-storm pairs under each metric ----

exposed <- bind_rows(
  # distance: centroid close to the track
  pairs %>% filter(dist_km <= max_dist_km) %>%
    transmute(ADM2_ID, STORM_ID, season, metric = 'distance'),
  # wind: modelled peak wind at or above the threshold
  pairs %>% filter(max_wind_ms >= wind_ms) %>%
    transmute(ADM2_ID, STORM_ID, season, metric = 'wind'),
  # rain: window total at or above the threshold
  pairs %>% filter(rain_mm >= min_rain_mm) %>%
    transmute(ADM2_ID, STORM_ID, season, metric = 'rain'),
  # flood: events starting in the window that pass the rule
  pairs %>% filter((flood_rule == 'prop_pop' &
                      flood_prop_pop >= min_flood_prop) |
                     (flood_rule == 'centroid' & flood_centroid) |
                     (flood_rule == 'any' & flood_events >= 1)) %>%
    transmute(ADM2_ID, STORM_ID, season, metric = 'flood')) %>%
  # keep only the years each metric has data for
  inner_join(select(spec, metric, first, last), by = 'metric') %>%
  filter(between(season, first, last))

# ---- count every pair again under "All" so one summary gives both tables ----

basins <- tibble(basin = c('All', 'AL', 'EP', 'WP', 'IO', 'SH', 'SL'),
                 name = c('All basins', 'North Atlantic',
                          'Eastern and Central North Pacific',
                          'Western North Pacific', 'North Indian Ocean',
                          'Southern Hemisphere', 'South Atlantic'))
exposed <- exposed %>% left_join(select(storms, STORM_ID, basin),
                                 by = 'STORM_ID')
exposed <- bind_rows(exposed, mutate(exposed, basin = 'All'))
all_storms <- bind_rows(storms, mutate(storms, basin = 'All'))

# ---- summary numbers for each metric and basin ----

# storms in the data in the years the metric has data for
n_all <- spec %>% cross_join(select(all_storms, STORM_ID, basin, season)) %>%
  filter(between(season, first, last)) %>% count(metric, basin,
                                                 name = 'n_all')

# exposures per year, counting years with none, as mean and quartiles
per_year <- spec %>% crossing(basin = basins$basin,
                              year = min(pairs$season):max(pairs$season)) %>%
  filter(between(year, first, last)) %>%
  left_join(count(exposed, metric, basin, year = season),
            by = c('metric', 'basin', 'year')) %>%
  mutate(n = coalesce(n, 0L)) %>% group_by(metric, basin) %>%
  summarise(mean_year = mean(n), q1 = quantile(n, 0.25),
            q3 = quantile(n, 0.75), .groups = 'drop')

# storm that exposed the most ADM2 under each metric
largest <- exposed %>% count(metric, basin, STORM_ID) %>%
  group_by(metric, basin) %>% slice_max(n, n = 1, with_ties = FALSE) %>%
  ungroup() %>% left_join(select(storms, STORM_ID, STORM_NAME),
                          by = 'STORM_ID')

# one row per metric and basin
summary <- spec %>% crossing(basins) %>%
  left_join(n_all, by = c('metric', 'basin')) %>%
  left_join(exposed %>% distinct(metric, basin, STORM_ID) %>%
              count(metric, basin, name = 'n_storms'),
            by = c('metric', 'basin')) %>%
  left_join(exposed %>% distinct(metric, basin, ADM2_ID) %>%
              count(metric, basin, name = 'n_adm2'),
            by = c('metric', 'basin')) %>%
  left_join(per_year, by = c('metric', 'basin')) %>%
  left_join(select(largest, metric, basin, STORM_NAME, n_largest = n),
            by = c('metric', 'basin')) %>%
  mutate(across(c(n_all, n_storms, n_adm2), ~ coalesce(.x, 0L)),
         mean_iqr = sprintf('%s (%s, %s)', scales::comma(round(mean_year)),
                            scales::comma(round(q1)),
                            scales::comma(round(q3))),
         largest = if_else(is.na(STORM_NAME), '–',
                           paste0(STORM_NAME, ' (',
                                  scales::comma(n_largest), ')')),
         metric = factor(metric, levels = spec$metric),
         basin = factor(basin, levels = basins$basin)) %>%
  arrange(metric, basin)

# ---- table 1: one row per metric, all basins ----

table1 <- summary %>% filter(basin == 'All') %>%
  transmute(Metric = label, `Data source` = source,
            Available = paste(first, last, sep = '–'),
            `Criteria for exposure` = criterion,
            `ADM2 exposed at least once` = scales::comma(n_adm2),
            `Mean exposures per year (IQR)` = mean_iqr,
            `Storm exposing the most ADM2 (n)` = largest)

# ---- supplementary table: the same, one row per metric and basin ----

table_s <- summary %>% filter(basin != 'All') %>%
  transmute(Metric = label, Basin = name,
            `Storms in G-TROPIC` = scales::comma(n_all),
            `Storms exposing an ADM2` = scales::comma(n_storms),
            `ADM2 exposed at least once` = scales::comma(n_adm2),
            `Mean exposures per year (IQR)` = mean_iqr,
            `Storm exposing the most ADM2 (n)` = largest)

# ---- save ----

dir.create(out, showWarnings = FALSE, recursive = TRUE)
saveRDS(table1, paste0(prep, '/table1_exposure_metrics.rds'))
saveRDS(table_s, paste0(prep, '/table_s_exposure_by_basin.rds'))
write.csv(table1, paste0(out, '/table1_exposure_metrics.csv'),
          row.names = FALSE)
write.csv(table_s, paste0(out, '/table_s_exposure_by_basin.csv'),
          row.names = FALSE)
print(as.data.frame(select(table1, -`Data source`, -`Criteria for exposure`)))
print(as.data.frame(table_s), right = FALSE)
