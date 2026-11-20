
# G-TROPIC storm rain against ground station rain in ADM2 spread across basins.

library(gtropic)
library(dplyr)
library(readr)
library(sf)
library(ggplot2)

# ---- settings (edit here) ----

per_basin <- c(AL = 2, EP = 1, WP = 2, IO = 2, SH = 2)  # ADM2 picked per basin
buffer_km <- 25           # stations count if this close to the ADM2 boundary
min_stations <- 1         # shortlist: stations near the ADM2
min_storms <- 30          # shortlist: storms linked to the ADM2
min_wet <- 10             # shortlist and picks: storms with rain at the cut
max_stations <- 5         # stations beyond this earn no extra credit
pool_size <- 20           # shortlist: best ADM2 per basin to test with data
per_country <- 3          # shortlist: at most this many of them per country
min_matched <- 25         # picks: storms with complete station rain
min_station_storms <- 10  # picks: storms a station needs to be counted
spread_pool <- 6          # picks: best ADM2 per basin to spread across
country_cap <- c(USA = 2)  # picks: most panels for these countries ...
default_cap <- 1          # ... and for every other country
# ADM2 to show, by ADM2_ID; leave empty (character()) to pick by the rule below
candidates <- c('52423323B83657020181819',  # Monroe, Florida, United States
                '52423323B15178674781049',  # Franklin, Florida, United States
                '27666195B56820248384798',  # La Ceiba, Honduras
                '50627088B42356664126835',  # San Agustin Loxicha, Mexico
                '2640588B36426397400836',   # Rizal, Philippines
                '22064153B44963787773880',  # Miyazaki, Japan
                '17275852B87782309196497',  # Qionghaishi, China
                '76128533B29873478326363',  # Puducherry, India
                '16705992B59490572634285',  # Comilla, Bangladesh
                '25037944B37494903355321',  # Belyuen, Australia
                '14151628B98370545668292',  # Ba, Fiji
                '10022922B32937301443957')  # Toamasina I, Madagascar
refresh <- FALSE          # TRUE to fetch the ADM2 names and windows again
max_files <- 8             # stations per ADM2 to download (longest records)
station_first <- 2005     # stations must start by this year ...
station_last <- 2015      # ... and run to at least this year
rain_cut_mm <- 75         # exposure threshold, for the lines and agreement
min_shared <- 30          # table: storms a station or pair of stations needs
prep <- 'output/prep'     # data folder
prep_years <- '1980_2025' # year range in the prep file names
ghcn <- 'data/ghcnd'      # downloaded GHCN-Daily data
out <- 'output'           # figure folder

# ---- setup ----

sf_use_s2(FALSE)   # planar point-in-polygon, much faster for 45,000 ADM2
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

# ---- shortlist: ADM2 with stations near them and many storms ----

# ADM2 names and countries, kept in a file so reruns skip the download
file_adm2 <- paste0(prep, '/adm2_names.rds')
if (refresh || !file.exists(file_adm2)) {
  saveRDS(as.data.frame(gtropic_data(date_range = range(pairs$season),
                                     tables = 'adm2', confirm = FALSE,
                                     quiet = TRUE)$adm2) %>%
            select(ADM2_ID, ADM2_NAME, ADM2_GROUP, WHO_ENTITY), file_adm2)
}
adm2 <- readRDS(file_adm2)

# stations inside each ADM2 polygon or within buffer_km of its boundary
# (buffered in Equal Earth, a station can serve neighbouring ADM2 too)
buffered <- geometry %>% select(ADM2_ID) %>% st_transform('+proj=eqearth') %>%
  st_buffer(buffer_km * 1000)
near <- st_join(st_transform(stations, '+proj=eqearth'), buffered) %>%
  st_drop_geometry() %>% filter(!is.na(ADM2_ID)) %>%
  select(station = id, ADM2_ID)

# storms linked to each ADM2, those with rain at the cut, and the main basin
shortlist <- pairs %>% left_join(select(storms, STORM_ID, basin),
                                 by = 'STORM_ID') %>%
  group_by(ADM2_ID, basin) %>%
  summarise(n = n(), n_wet = sum(rain_mm >= rain_cut_mm), .groups = 'drop') %>%
  group_by(ADM2_ID) %>%
  summarise(n_storms = sum(n), n_wet = sum(n_wet),
            basin = basin[which.max(n)]) %>%
  inner_join(count(near, ADM2_ID, name = 'n_stations'), by = 'ADM2_ID') %>%
  inner_join(adm2, by = 'ADM2_ID') %>%
  filter(n_stations >= min_stations, n_storms >= min_storms,
         n_wet >= min_wet) %>%
  mutate(score = n_wet * pmin(n_stations, max_stations))
cat('\nshortlisted ADM2 by basin\n')
print(count(shortlist, basin))

# ---- centre of each shortlisted ADM2, in radians ----

centres <- geometry %>% filter(ADM2_ID %in% shortlist$ADM2_ID) %>%
  st_centroid() %>% mutate(lon = st_coordinates(geometry)[, 1] * pi / 180,
                           lat = st_coordinates(geometry)[, 2] * pi / 180) %>%
  st_drop_geometry() %>% select(ADM2_ID, lon, lat)
shortlist <- left_join(shortlist, centres, by = 'ADM2_ID')

# ---- pool: the best ADM2 of each basin, a few per country ----

if (length(candidates) > 0) {
  pool <- shortlist %>% filter(ADM2_ID %in% candidates)
} else {
  pool <- shortlist %>% group_by(basin, ADM2_GROUP) %>%
    slice_max(score, n = per_country, with_ties = FALSE) %>%
    group_by(basin) %>%
    slice_max(score, n = pool_size, with_ties = FALSE) %>% ungroup()
}
cat('\nADM2 in the pool:', nrow(pool), '\n')

# ---- rain window of each storm in the pooled ADM2, one year at a time ----

# kept in a file so reruns skip the 46 yearly downloads, unless the pool changed
file_windows <- paste0(prep, '/rain_windows.rds')
if (refresh || !file.exists(file_windows) ||
    !all(pool$ADM2_ID %in% readRDS(file_windows)$ADM2_ID)) {
  windows <- list()
  for (y in sort(unique(pairs$season))) {
    g <- gtropic_data(date_range = c(y, y), tables = 'storm_metadata',
                      confirm = FALSE, quiet = TRUE)
    windows[[as.character(y)]] <- as.data.frame(g$links) %>%
      filter(ADM2_ID %in% pool$ADM2_ID, PRECIP_IN_FIELD) %>%
      transmute(ADM2_ID, STORM_ID, start = as.Date(PRECIP_WINDOW_START),
                end = as.Date(PRECIP_WINDOW_END))
  }
  saveRDS(bind_rows(windows), file_windows)
}
windows <- readRDS(file_windows) %>% filter(ADM2_ID %in% pool$ADM2_ID) %>%
  # G-TROPIC rain and the storm's name for the same ADM2 and storm
  inner_join(select(pairs, ADM2_ID, STORM_ID, rain_mm),
             by = c('ADM2_ID', 'STORM_ID')) %>%
  left_join(select(storms, STORM_ID, STORM_NAME), by = 'STORM_ID')

# ---- station files: the longest records near each pooled ADM2 ----

used <- near %>% filter(ADM2_ID %in% pool$ADM2_ID) %>%
  inner_join(st_drop_geometry(stations) %>%
               transmute(station = id, years = last - first),
             by = 'station') %>%
  group_by(ADM2_ID) %>% slice_max(years, n = max_files, with_ties = FALSE) %>%
  ungroup()
need <- distinct(used, station) %>%
  mutate(file = paste0(ghcn, '/by_station/', station, '.csv.gz'))
for (i in seq_len(nrow(need))) {
  if (!file.exists(need$file[i])) {
    try(suppressWarnings(download.file(
      paste0(noaa, '/by_station/', need$station[i], '.csv.gz'), need$file[i],
      quiet = TRUE, mode = 'wb')), silent = TRUE)
  }
}
need <- need %>% filter(file.exists(file))
cat('\nstation files downloaded:', nrow(need), '\n')

# ---- daily rain at the pooled ADM2's stations, in mm ----

files <- lapply(need$file, read_csv, show_col_types = FALSE, col_names = FALSE,
                col_types = cols_only(X1 = 'c', X2 = 'c', X3 = 'c', X4 = 'd',
                                      X6 = 'c'))
obs <- bind_rows(files) %>%
  # rain only, and only values that passed NOAA's quality checks
  filter(X3 == 'PRCP', is.na(X6), !is.na(X4)) %>%
  transmute(station = X1, date = as.Date(X2, format = '%Y%m%d'),
            prcp = X4 / 10) %>%
  inner_join(select(used, station, ADM2_ID), by = 'station',
             relationship = 'many-to-many')

# ---- station rain over each storm window ----

# a station counts for a storm only if it reported every day of the window
station_storm <- windows %>%
  inner_join(obs, by = join_by(ADM2_ID, between(y$date, x$start, x$end))) %>%
  group_by(ADM2_ID, STORM_ID, STORM_NAME, rain_mm, station, start, end) %>%
  summarise(days = n(), station_mm = sum(prcp), .groups = 'drop') %>%
  filter(days == as.integer(end - start) + 1)

# average over the stations of each ADM2 for each storm
storm_rain <- station_storm %>%
  group_by(ADM2_ID, STORM_ID, STORM_NAME, rain_mm) %>%
  summarise(station_mm = mean(station_mm), n_stations = n(),
            .groups = 'drop')

# ---- coverage: how well each pooled ADM2's stations cover its storms ----

coverage <- storm_rain %>% group_by(ADM2_ID) %>%
  summarise(matched = n(), matched_wet = sum(rain_mm >= rain_cut_mm)) %>%
  left_join(station_storm %>% count(ADM2_ID, station) %>%
              filter(n >= min_station_storms) %>%
              count(ADM2_ID, name = 'stations'), by = 'ADM2_ID')
pool <- pool %>% select(-n_stations) %>%
  left_join(coverage, by = 'ADM2_ID') %>%
  mutate(across(c(matched, matched_wet, stations), ~ coalesce(.x, 0L)),
         cover_score = matched_wet * pmin(stations, max_stations))

# ---- pick ADM2 spread across each basin, by coverage ----

if (length(candidates) > 0) {
  picks <- pool
} else {
  eligible <- pool %>% filter(matched >= min_matched, matched_wet >= min_wet,
                              stations >= 1)
  picks <- eligible[0, ]
  # basins with the fewest eligible ADM2 choose first
  basin_order <- eligible %>% count(basin) %>% arrange(n) %>% pull(basin)
  for (b in intersect(basin_order, names(per_basin))) {
    # countries that already have their share of panels
    full <- picks %>% count(ADM2_GROUP) %>%
      mutate(cap = if_else(ADM2_GROUP %in% names(country_cap),
                           country_cap[ADM2_GROUP], default_cap)) %>%
      filter(n >= cap) %>% pull(ADM2_GROUP)
    # the best covered ADM2 of the basin, one per country
    best <- eligible %>% filter(basin == b, !ADM2_GROUP %in% full) %>%
      group_by(ADM2_GROUP) %>%
      slice_max(cover_score, n = 1, with_ties = FALSE) %>% ungroup() %>%
      slice_max(cover_score, n = spread_pool, with_ties = FALSE)
    # first the best, then each time the one farthest from those chosen
    chosen <- slice_max(best, cover_score, n = 1, with_ties = FALSE)
    while (nrow(chosen) < per_basin[[b]] & nrow(chosen) < nrow(best)) {
      far <- best %>% filter(!ADM2_ID %in% chosen$ADM2_ID) %>%
        cross_join(select(chosen, lon_c = lon, lat_c = lat)) %>%
        mutate(km = 6371 * acos(pmin(1, sin(lat) * sin(lat_c) + cos(lat) *
                                       cos(lat_c) * cos(lon - lon_c)))) %>%
        group_by(ADM2_ID) %>% summarise(km = min(km)) %>%
        slice_max(km, n = 1, with_ties = FALSE)
      chosen <- bind_rows(chosen, filter(best, ADM2_ID == far$ADM2_ID))
    }
    picks <- bind_rows(picks, chosen)
  }
}
saveRDS(pool, paste0(prep, '/rain_candidates.rds'))
cat('\npool coverage by basin: ADM2 with enough matched storms\n')
print(pool %>% group_by(basin) %>%
        summarise(pool = n(), eligible = sum(matched >= min_matched &
                                               matched_wet >= min_wet)))
cat('\npicks per basin against the quota\n')
print(count(picks, basin) %>% left_join(tibble(basin = names(per_basin),
                                               quota = per_basin),
                                        by = 'basin'))
cat('\npicked ADM2\n')
print(as.data.frame(select(picks, ADM2_NAME, ADM2_GROUP, basin, matched,
                           matched_wet, stations)))

# ---- summary for each picked ADM2 ----

storm_rain <- storm_rain %>% inner_join(select(picks, ADM2_ID, ADM2_NAME,
                                               ADM2_GROUP, WHO_ENTITY, basin,
                                               stations),
                                        by = 'ADM2_ID')
saveRDS(storm_rain, paste0(prep, '/rain_vs_stations.rds'))
summary <- storm_rain %>%
  group_by(ADM2_ID, ADM2_NAME, ADM2_GROUP, WHO_ENTITY, basin, stations) %>%
  summarise(storms = n(),
            rho = cor(rain_mm, station_mm, method = 'spearman'),
            rho_cut = cor(rain_mm[rain_mm >= rain_cut_mm],
                          station_mm[rain_mm >= rain_cut_mm],
                          method = 'spearman'),
            same_class = mean((rain_mm >= rain_cut_mm) ==
                                (station_mm >= rain_cut_mm)),
            .groups = 'drop') %>%
  mutate(basin = factor(basin, levels = names(per_basin))) %>%
  arrange(basin, desc(storms))
saveRDS(summary, paste0(prep, '/rain_station_summary.rds'))
cat('\nagreement of G-TROPIC rain with stations\n')
print(as.data.frame(summary), digits = 2)

# ---- supplementary table: agreement within and between stations ----

# each station against G-TROPIC, for stations with enough storms
per_station <- station_storm %>% semi_join(summary, by = 'ADM2_ID') %>%
  group_by(ADM2_ID, station) %>% filter(n() >= min_shared) %>%
  summarise(rho = cor(rain_mm, station_mm, method = 'spearman'),
            .groups = 'drop') %>%
  group_by(ADM2_ID) %>%
  summarise(rho_med = median(rho), rho_min = min(rho), rho_max = max(rho))

# each pair of stations in an ADM2 against each other
st_storm <- station_storm %>% semi_join(summary, by = 'ADM2_ID') %>%
  select(ADM2_ID, STORM_ID, station, station_mm)
between <- inner_join(st_storm, st_storm, by = c('ADM2_ID', 'STORM_ID'),
                      suffix = c('_a', '_b'),
                      relationship = 'many-to-many') %>%
  filter(station_a < station_b) %>% group_by(ADM2_ID, station_a, station_b) %>%
  filter(n() >= min_shared) %>%
  summarise(rho = cor(station_mm_a, station_mm_b, method = 'spearman'),
            .groups = 'drop') %>%
  group_by(ADM2_ID) %>% summarise(pairs = n(), rho_between = median(rho))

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
saveRDS(table_s2, paste0(prep, '/table_s_rain_station_agreement.rds'))
write.csv(table_s2, paste0(out, '/table_s_rain_station_agreement.csv'),
          row.names = FALSE)
cat('\nsupplementary table: agreement within and between stations\n')
print(as.data.frame(table_s2), right = FALSE)

# ---- plot: one small scatter per ADM2, one point per storm ----

# panel titles on 2 lines: ADM2 and country, then storm and station counts
labels <- summary %>%
  mutate(name = if_else(nchar(ADM2_NAME) > 22,
                        paste0(substr(ADM2_NAME, 1, 21), '…'), ADM2_NAME),
         label = paste0(name, ', ', sub(' \\(country\\)', '', WHO_ENTITY), '\n',
                        'storms: ', storms, '; stations: ', stations),
         label = factor(label, levels = label),
         rho_text = sprintf('rho = %.2f', rho))
plot_data <- storm_rain %>%
  left_join(select(labels, ADM2_ID, label, rho_text), by = 'ADM2_ID')

# each panel gets the same range on both axes, from zero to its largest value
limits <- plot_data %>% group_by(label) %>%
  summarise(top = max(rain_mm, station_mm)) %>%
  cross_join(tibble(side = c(0, 1))) %>% mutate(v = side * top)

p <- ggplot(plot_data, aes(rain_mm, station_mm)) +
  geom_vline(xintercept = rain_cut_mm, linetype = 2, colour = 'grey50',
             linewidth = 0.4) +
  geom_hline(yintercept = rain_cut_mm, linetype = 2, colour = 'grey50',
             linewidth = 0.4) +
  geom_point(shape = 16, size = 2, colour = '#3987e5', alpha = 0.3) +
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
  # plot style: classic theme, Avenir 11 pt, thin axes, no grid
  theme_classic(base_size = 11, base_family = 'Avenir') +
  theme(text = element_text(family = 'Avenir', size = 11, face = 'plain',
                            colour = 'black'),
        axis.text = element_text(family = 'Avenir', size = 11,
                                 colour = 'black'),
        axis.line = element_line(linewidth = 0.25 / .pt, colour = 'black'),
        axis.ticks = element_line(linewidth = 0.25 / .pt, colour = 'black'),
        strip.text = element_text(family = 'Avenir', size = 11, hjust = 0,
                                  margin = margin(4, 4, 4, 4)),
        strip.background = element_blank(), panel.grid = element_blank(),
        plot.margin = margin(10, 16, 10, 10), aspect.ratio = 1,
        panel.spacing = unit(1.2, 'lines'))
ggsave(paste0(out, '/fig5_rain_vs_stations.png'), p, width = 9,
       height = 2.9 * ceiling(nrow(labels) / 3) + 0.4,
       dpi = 300, bg = 'white')
