# G-TROPIC storm rain against ground station rain, in the ADM2 of each basin
# with the most stations, one per country.

library(gtropic)
library(dplyr)
library(readr)
library(sf)
library(ggplot2)

# ---- settings (edit here) ----

basin_order <- c('AL', 'EP', 'WP', 'IO', 'SH')   # order of the panels
# ADM2 picked per basin, one per country: two, and a third in the two
# basins with the most storms
per_basin <- c(AL = 2, EP = 2, WP = 3, IO = 2, SH = 3)
min_storms <- 30          # picks: storms with complete station rain
min_wet <- 10             # picks: of those storms, the ones at the rain cut
buffer_km <- 25           # stations count if this close to the ADM2 boundary
refresh <- FALSE          # TRUE to rebuild the saved stations and windows
station_first <- 2005     # stations must start by this year ...
station_last <- 2015      # ... and run to at least this year
rain_cut_mm <- 75         # exposure threshold, for the lines and agreement
prep <- 'output/prep'     # data folder
prep_years <- '1980_2025' # year range in the prep file names
ghcn <- 'data/ghcnd'      # downloaded GHCN-Daily data
out <- 'output'           # figure folder

# ---- setup ----

sf_use_s2(FALSE)   # planar distances
gtropic_cache_enable()
pairs <- readRDS(paste0(prep, '/pairs_', prep_years, '.rds'))
storms <- readRDS(paste0(prep, '/storms_', prep_years, '.rds'))
geometry <- readRDS(paste0(prep, '/geometry_', prep_years, '.rds'))
dir.create(paste0(ghcn, '/by_station'), showWarnings = FALSE,
           recursive = TRUE)

# ---- stations with daily rain records, as points ----

noaa <- 'https://www.ncei.noaa.gov/pub/data/ghcn/daily'
if (!file.exists(paste0(ghcn, '/ghcnd-inventory.txt'))) {
  download.file(paste0(noaa, '/ghcnd-inventory.txt'),
                paste0(ghcn, '/ghcnd-inventory.txt'))
}
stations <- read_fwf(paste0(ghcn, '/ghcnd-inventory.txt'),
                     fwf_cols(id = c(1, 11), lat = c(13, 20), lon = c(22, 30),
                              element = c(32, 35), first = c(37, 40),
                              last = c(42, 45)), col_types = 'cddcii') %>%
  filter(element == 'PRCP', first <= station_first, last >= station_last) %>%
  st_as_sf(coords = c('lon', 'lat'), crs = 4326)
cat('\nstations with daily rain records:', nrow(stations), '\n')

# ---- stations near each ADM2: inside it or within the buffer ----

file_near <- paste0(prep, '/rain_stations_near.rds')
if (refresh || !file.exists(file_near)) {
  shapes <- geometry %>% select(ADM2_ID) %>% st_transform('+proj=eqearth')
  points <- st_transform(stations, '+proj=eqearth')
  hits <- st_is_within_distance(shapes, points, dist = buffer_km * 1000)
  saveRDS(tibble(ADM2_ID = rep(shapes$ADM2_ID, lengths(hits)),
                 station = points$id[unlist(hits)]) %>% distinct(), file_near)
}
near <- readRDS(file_near)

# ---- names and countries of the ADM2 ----

file_adm2 <- paste0(prep, '/adm2_names.rds')
if (refresh || !file.exists(file_adm2)) {
  saveRDS(as.data.frame(gtropic_data(date_range = range(pairs$season),
                                     tables = 'adm2', confirm = FALSE,
                                     quiet = TRUE)$adm2) %>%
            select(ADM2_ID, ADM2_NAME, ADM2_GROUP, WHO_ENTITY), file_adm2)
}
adm2 <- readRDS(file_adm2)

# ---- shortlist: ADM2 with a station and enough storms, by stations ----

shortlist <- pairs %>%
  left_join(select(storms, STORM_ID, basin), by = 'STORM_ID') %>%
  group_by(ADM2_ID, basin) %>%
  summarise(n = n(), wet = sum(rain_mm >= rain_cut_mm), .groups = 'drop') %>%
  group_by(ADM2_ID) %>%
  summarise(basin = basin[which.max(n)], linked = sum(n), wet = sum(wet)) %>%
  filter(linked >= min_storms, wet >= min_wet) %>%
  inner_join(count(near, ADM2_ID, name = 'near'), by = 'ADM2_ID') %>%
  inner_join(adm2, by = 'ADM2_ID') %>%
  arrange(desc(near), desc(linked))
cat('\nADM2 on the shortlist, by main basin\n')
print(count(shortlist, basin))

# ---- rain window of each storm in the shortlist, one year at a time ----

file_windows <- paste0(prep, '/rain_windows.rds')
if (refresh || !file.exists(file_windows) ||
    !all(shortlist$ADM2_ID %in% readRDS(file_windows)$ADM2_ID)) {
  windows <- list()
  for (y in sort(unique(pairs$season))) {
    g <- gtropic_data(date_range = c(y, y), tables = 'storm_metadata',
                      confirm = FALSE, quiet = TRUE)
    windows[[as.character(y)]] <- as.data.frame(g$links) %>%
      filter(ADM2_ID %in% shortlist$ADM2_ID, PRECIP_IN_FIELD) %>%
      transmute(ADM2_ID, STORM_ID, start = as.Date(PRECIP_WINDOW_START),
                end = as.Date(PRECIP_WINDOW_END))
  }
  saveRDS(bind_rows(windows), file_windows)
}
windows <- readRDS(file_windows) %>%
  inner_join(select(pairs, ADM2_ID, STORM_ID, rain_mm),
             by = c('ADM2_ID', 'STORM_ID')) %>%
  left_join(select(storms, STORM_ID, STORM_NAME), by = 'STORM_ID')

# ---- pick: down each basin's list, the first ADM2 with enough storms ----

picked <- list()   # station rain per storm, one table per ADM2 picked
tried <- list()    # one row per ADM2 tried, to print
for (b in basin_order) {
  queue <- filter(shortlist, basin == b)
  taken <- character()   # countries already picked in this basin
  i <- 0
  while (length(taken) < per_basin[[b]] && i < nrow(queue)) {
    i <- i + 1
    if (queue$ADM2_GROUP[i] %in% taken) next
    id <- queue$ADM2_ID[i]
    # station files of this ADM2, downloaded once
    files <- near %>% filter(ADM2_ID == id) %>%
      mutate(file = paste0(ghcn, '/by_station/', station, '.csv.gz'))
    for (k in seq_len(nrow(files))) {
      if (!file.exists(files$file[k])) {
        try(suppressWarnings(download.file(
          paste0(noaa, '/by_station/', files$station[k], '.csv.gz'),
          files$file[k], quiet = TRUE, mode = 'wb')), silent = TRUE)
      }
    }
    files <- filter(files, file.exists(file))
    if (nrow(files) == 0) next
    # daily rain in mm, without the values the provider flagged
    obs <- lapply(files$file, read_csv, show_col_types = FALSE,
                  col_names = FALSE,
                  col_types = cols_only(X1 = 'c', X2 = 'c', X3 = 'c',
                                        X4 = 'd', X6 = 'c')) %>%
      bind_rows() %>% filter(X3 == 'PRCP', is.na(X6), !is.na(X4)) %>%
      transmute(station = X1, date = as.Date(X2, format = '%Y%m%d'),
                prcp = X4 / 10)
    # station rain over each storm window, for stations with every day
    rain <- windows %>% filter(ADM2_ID == id) %>%
      inner_join(obs, by = join_by(between(y$date, x$start, x$end))) %>%
      group_by(ADM2_ID, STORM_ID, STORM_NAME, rain_mm, station, start,
               end) %>%
      summarise(days = n(), station_mm = sum(prcp), .groups = 'drop') %>%
      filter(days == as.integer(end - start) + 1)
    matched <- distinct(rain, STORM_ID, rain_mm)
    keep <- nrow(matched) >= min_storms &&
      sum(matched$rain_mm >= rain_cut_mm) >= min_wet
    tried[[id]] <- tibble(ADM2_ID = id, near = queue$near[i],
                          storms = nrow(matched),
                          wet = sum(matched$rain_mm >= rain_cut_mm),
                          picked = keep)
    if (keep) {
      taken <- c(taken, queue$ADM2_GROUP[i])
      picked[[id]] <- rain
    }
  }
}
cat('\nADM2 tried, in order, with the storms that have station rain\n')
print(bind_rows(tried) %>% inner_join(shortlist, by = c('ADM2_ID', 'near'),
                                      suffix = c('', '_linked')) %>%
        select(basin, ADM2_NAME, ADM2_GROUP, near, storms, wet, picked) %>%
        as.data.frame())
station_storm <- bind_rows(picked)
pool <- shortlist %>% filter(ADM2_ID %in% names(picked)) %>%
  select(ADM2_ID, basin, ADM2_NAME, ADM2_GROUP, WHO_ENTITY)

# ---- mean station rain for each storm ----

storm_rain <- station_storm %>%
  group_by(ADM2_ID, STORM_ID, STORM_NAME, rain_mm) %>%
  summarise(station_mm = mean(station_mm), n_stations = n(),
            .groups = 'drop')

# ---- stations that reported for at least one storm, for each ADM2 ----

stations_n <- station_storm %>% distinct(ADM2_ID, station) %>%
  count(ADM2_ID, name = 'stations')
pool <- pool %>% left_join(stations_n, by = 'ADM2_ID') %>%
  mutate(stations = coalesce(stations, 0L))
cat('\nADM2 shown, with the stations used\n')
print(as.data.frame(select(pool, ADM2_NAME, ADM2_GROUP, basin, stations)))

# ---- summary for each ADM2 ----

storm_rain <- storm_rain %>% inner_join(select(pool, ADM2_ID, ADM2_NAME,
                                               ADM2_GROUP, WHO_ENTITY, basin,
                                               stations),
                                        by = 'ADM2_ID')
saveRDS(storm_rain, paste0(prep, '/rain_vs_stations.rds'))
summary <- storm_rain %>%
  group_by(ADM2_ID, ADM2_NAME, ADM2_GROUP, WHO_ENTITY, basin, stations) %>%
  summarise(storms = n(),
            rho = cor(rain_mm, station_mm, method = 'spearman'),
            same_class = mean((rain_mm >= rain_cut_mm) ==
                                (station_mm >= rain_cut_mm)),
            .groups = 'drop') %>%
  mutate(basin = factor(basin, levels = basin_order)) %>%
  arrange(basin, desc(storms))
saveRDS(summary, paste0(prep, '/rain_station_summary.rds'))
cat('\nagreement of G-TROPIC rain with stations\n')
print(as.data.frame(summary), digits = 2)

# ---- supplementary table: agreement within and between stations ----

per_station <- station_storm %>% semi_join(summary, by = 'ADM2_ID') %>%
  group_by(ADM2_ID, station) %>%
  summarise(rho = cor(rain_mm, station_mm, method = 'spearman'),
            .groups = 'drop') %>%
  filter(!is.na(rho)) %>% group_by(ADM2_ID) %>%
  summarise(rho_med = median(rho), rho_min = min(rho), rho_max = max(rho))

st_storm <- station_storm %>% semi_join(summary, by = 'ADM2_ID') %>%
  select(ADM2_ID, STORM_ID, station, station_mm)
between <- inner_join(st_storm, st_storm, by = c('ADM2_ID', 'STORM_ID'),
                      suffix = c('_a', '_b'),
                      relationship = 'many-to-many') %>%
  filter(station_a < station_b) %>% group_by(ADM2_ID, station_a, station_b) %>%
  summarise(rho = cor(station_mm_a, station_mm_b, method = 'spearman'),
            .groups = 'drop') %>%
  filter(!is.na(rho)) %>% group_by(ADM2_ID) %>%
  summarise(pairs = n(), rho_between = median(rho))

table_s2 <- summary %>% left_join(per_station, by = 'ADM2_ID') %>%
  left_join(between, by = 'ADM2_ID') %>%
  transmute(ADM2 = ADM2_NAME, Country = sub(' \\(country\\)', '', WHO_ENTITY),
            Basin = basin, Storms = storms, Stations = stations,
            `Rho, G-TROPIC and station mean` = sprintf('%.2f', rho),
            `Rho, G-TROPIC and one station: median (range)` =
              if_else(is.na(rho_med), '–',
                      sprintf('%.2f (%.2f, %.2f)', rho_med, rho_min, rho_max)),
            `Rho, between stations: median (pairs)` =
              if_else(is.na(rho_between), '–',
                      sprintf('%.2f (%d)', rho_between, pairs)),
            `Same 75 mm class (%)` = sprintf('%.0f', 100 * same_class))
saveRDS(table_s2, paste0(prep, '/tableS2_rain_station_agreement.rds'))
write.csv(table_s2, paste0(out, '/tableS2_rain_station_agreement.csv'),
          row.names = FALSE)
cat('\nsupplementary table: agreement within and between stations\n')
print(as.data.frame(table_s2), right = FALSE)

# ---- plot: one small scatter per ADM2, one point per storm ----

labels <- summary %>%
  mutate(name = if_else(nchar(ADM2_NAME) > 22,
                        paste0(substr(ADM2_NAME, 1, 21), '…'), ADM2_NAME),
         label = paste0(letters[row_number()], '  ', name, ', ',
                        sub(' \\(country\\)', '', WHO_ENTITY), '\n',
                        'storms: ', storms, '; stations: ', stations),
         label = factor(label, levels = label),
         rho_text = sprintf('rho = %.2f', rho))
plot_data <- storm_rain %>%
  left_join(select(labels, ADM2_ID, label, rho_text), by = 'ADM2_ID')

limits <- plot_data %>% group_by(label) %>%
  summarise(top = max(rain_mm, station_mm)) %>%
  cross_join(tibble(side = c(0, 1))) %>% mutate(v = side * top)

p <- ggplot(plot_data, aes(rain_mm, station_mm)) +
  geom_vline(xintercept = rain_cut_mm, linetype = 2, colour = 'grey50',
             linewidth = 0.4) +
  geom_hline(yintercept = rain_cut_mm, linetype = 2, colour = 'grey50',
             linewidth = 0.4) +
  geom_point(shape = 16, size = 2, colour = '#4ba277', alpha = 0.3) +
  geom_text(data = labels, aes(label = rho_text), x = Inf, y = -Inf,
            hjust = 1.1, vjust = -0.6, size = 11 / .pt, family = 'Avenir',
            inherit.aes = FALSE) +
  geom_abline(slope = 1, intercept = 0, colour = 'grey85',
              linewidth = 0.4) +
  geom_blank(data = limits, aes(x = v, y = v), inherit.aes = FALSE) +
  facet_wrap(~ label, scales = 'free', ncol = 3) +
  scale_x_continuous(expand = expansion(mult = 0.03),
                     breaks = scales::breaks_extended(n = 4)) +
  scale_y_continuous(expand = expansion(mult = 0.03),
                     breaks = scales::breaks_extended(n = 4)) +
  labs(x = 'Rain (mm) from G-TROPIC (ERA5-Land)',
       y = 'Rain (mm) from ground stations') +
  theme_classic(base_size = 11, base_family = 'Avenir') +
  theme(text = element_text(family = 'Avenir', size = 11, face = 'plain',
                            colour = 'black'),
        axis.text = element_text(family = 'Avenir', size = 11,
                                 colour = 'black'),
        axis.line = element_line(linewidth = 0.25 / .pt, colour = 'black'),
        axis.ticks = element_line(linewidth = 0.25 / .pt, colour = 'black'),
        strip.text = element_text(family = 'Avenir', size = 11, hjust = 0,
                                  margin = margin(4, 4, 4, 4)),
        strip.background = element_blank(), strip.clip = 'off',
        panel.grid = element_blank(),
        plot.margin = margin(10, 16, 10, 10), aspect.ratio = 1,
        panel.spacing = unit(1.2, 'lines'))
ggsave(paste0(out, '/fig4_rain_vs_stations.png'), p, width = 9,
       height = 2.9 * ceiling(nrow(labels) / 3) + 0.4,
       dpi = 300, bg = 'white')
