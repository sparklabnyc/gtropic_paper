
# One row per ADM2 and storm (wind, rain, flood, distance), plus storms/tracks.

library(gtropic)
library(dplyr)
library(sf)

# ---- settings (edit here) ----

years <- 1980:2025        # storm genesis years
flood_start <- 2000       # first year with flood data
out <- 'output/prep'      # data folder

# ---- setup ----

pairs <- list()    # one row per ADM2 and storm, one table per year
storms <- list()   # storm names and basins, one table per year
tracks <- list()   # track points, one table per year
gtropic_cache_enable()
dir.create(out, showWarnings = FALSE, recursive = TRUE)

# ---- one year at a time ----
for (y in years) {
  # get one year with the package defaults (-2/+1 days, 500 km)
  g <- gtropic_data(date_range = c(y, y),
                    tables = c('wind', 'precip', 'flood', 'storm_metadata',
                               'tracks'),
                    confirm = FALSE, quiet = TRUE)
  links <- as.data.frame(g$links)

  # wind: peak modelled sustained wind of each pair
  wind <- as.data.frame(g$wind) %>%
    select(ADM2_ID, STORM_ID, max_wind_ms = VMAX_SUST_MS)

  # rain: sum the daily rain inside each pair's window
  rain <- as.data.frame(g$precip) %>%
    mutate(LOCAL_DATE = as.Date(LOCAL_DATE)) %>%
    inner_join(filter(links, PRECIP_IN_FIELD),
               by = join_by(ADM2_ID, between(LOCAL_DATE, PRECIP_WINDOW_START,
                                             PRECIP_WINDOW_END))) %>%
    group_by(ADM2_ID, STORM_ID) %>%
    summarise(rain_mm = sum(PRECIP_MM, na.rm = TRUE), .groups = 'drop')

  # flood: floods starting in each pair's window, none before the data start
  flood <- tibble(ADM2_ID = character(), STORM_ID = character(),
                  flood_events = integer(), flood_prop_pop = numeric(),
                  flood_centroid = logical())
  if (y >= flood_start) {
    flood <- as.data.frame(g$flood) %>%
      mutate(FLOOD_START_DATE = as.Date(FLOOD_START_DATE)) %>%
      inner_join(filter(links, FLOOD_IN_FIELD),
                 by = join_by(ADM2_ID, between(FLOOD_START_DATE,
                                               FLOOD_WINDOW_START,
                                               FLOOD_WINDOW_END))) %>%
      group_by(ADM2_ID, STORM_ID) %>%
      summarise(flood_events = n_distinct(FLOOD_START_DATE),
                flood_prop_pop = max(coalesce(PROP_FLOODED_POP, 0)),
                flood_centroid = any(as.logical(FLOODED_POP_CENTROID),
                                     na.rm = TRUE), .groups = 'drop')
  }

  # put the four hazards together, a missing rain or flood means none
  pairs[[as.character(y)]] <- links %>%
    transmute(ADM2_ID, STORM_ID, season = y, dist_km = STORM_DIST_KM) %>%
    left_join(wind, by = c('ADM2_ID', 'STORM_ID')) %>%
    left_join(rain, by = c('ADM2_ID', 'STORM_ID')) %>%
    left_join(flood, by = c('ADM2_ID', 'STORM_ID')) %>%
    mutate(rain_mm = coalesce(rain_mm, 0),
           # before the flood data start, flood is unknown rather than none
           flood_events = if (y >= flood_start) coalesce(flood_events, 0L)
                          else NA_integer_,
           flood_prop_pop = if (y >= flood_start) coalesce(flood_prop_pop, 0)
                            else NA_real_,
           flood_centroid = if (y >= flood_start)
                              coalesce(flood_centroid, FALSE) else NA)

  # keep this year's storms and track points
  storms[[as.character(y)]] <- as.data.frame(g$storm_metadata) %>%
    transmute(STORM_ID, STORM_NAME, season = y,
              basin = recode(substr(USA_ATCF_ID, 1, 2), CP = 'EP'))
  tracks[[as.character(y)]] <- as.data.frame(g$tracks) %>%
    select(STORM_ID, ISO_TIME, LAT, LON)
  cat(y, 'storms', nrow(storms[[as.character(y)]]), 'pairs',
      nrow(pairs[[as.character(y)]]), '\n')
}

# ---- save ----

suffix <- paste(min(years), max(years), sep = '_')  # year range in file names
saveRDS(bind_rows(pairs), paste0(out, '/pairs_', suffix, '.rds'))
saveRDS(bind_rows(storms), paste0(out, '/storms_', suffix, '.rds'))
saveRDS(bind_rows(tracks), paste0(out, '/tracks_', suffix, '.rds'))

# ---- geometry of every ADM2 near a storm, repaired and split at 180 ----

geometry <- gtropic_data(date_range = c(min(years), max(years)),
                         tables = 'geometry', confirm = FALSE,
                         quiet = TRUE)$geometry %>% st_make_valid() %>%
  st_wrap_dateline(options = 'WRAPDATELINE=YES')
saveRDS(geometry, paste0(out, '/geometry_', suffix, '.rds'))
