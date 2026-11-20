
# Average ADM2 exposures per decade to storm wind, rain and flood.

library(dplyr)
library(sf)
library(ggplot2)
library(patchwork)

# ---- settings (edit here) ----

wind_kt <- 34                 # wind: peak sustained knots
rain_cut_mm <- 75             # rain: total mm in the storm window
wind_years <- c(1980, 2025)   # period of record for wind
rain_years <- c(1980, 2025)   # period of record for rain
flood_years <- c(2016, 2025)  # period of record for flood (stable detection)
breaks <- c(0, 1, 2, 3, 4, 6, 8, 12, 16, 24, Inf)  # exposures per decade
lat_n <- 54                   # map frame: north edge
lat_s <- -42                  # map frame: south edge
prep <- 'output/prep'         # data folder
prep_years <- '1980_2025'     # year range in the data file names
out <- 'output'               # figure folder

# ---- setup ----

wind_ms <- round(wind_kt * 0.5144, 4)
eqearth <- '+proj=eqearth'
# one colour ramp for each hazard, as in the case storm figure
ramps <- list(wind = c('#cde2fb', '#9ec5f4', '#6da7ec', '#3987e5', '#1c5cab',
                       '#0d366b'),
              rain = c('#e4f1e8', '#b9ddc4', '#83c39b', '#4ba277', '#227d5c',
                       '#0c5240'),
              flood = c('#ece7f3', '#cfc3e3', '#ad99cf', '#8a6bb5', '#6a4696',
                        '#472a6b'))
bin_labels <- c('>0–1', '1–2', '2–3', '3–4', '4–6', '6–8', '8–12', '12–16',
                '16–24', '24+')
land_col <- '#e0ded7'
pairs <- readRDS(paste0(prep, '/pairs_', prep_years, '.rds'))
geometry <- readRDS(paste0(prep, '/geometry_', prep_years, '.rds'))
tracks <- readRDS(paste0(prep, '/tracks_', prep_years, '.rds'))

# ---- exposures per decade for each hazard ----

# exposed ADM2-storm pairs under each hazard, inside its period of record
exposed <- bind_rows(
  # wind: modelled peak wind at or above the threshold
  pairs %>% filter(max_wind_ms >= wind_ms,
                   between(season, wind_years[1], wind_years[2])) %>%
    mutate(metric = 'wind', decades = (diff(wind_years) + 1) / 10),
  # rain: window total at or above the threshold
  pairs %>% filter(rain_mm >= rain_cut_mm,
                   between(season, rain_years[1], rain_years[2])) %>%
    mutate(metric = 'rain', decades = (diff(rain_years) + 1) / 10),
  # flood: at least one flood event starting in the window
  pairs %>% filter(flood_events >= 1,
                   between(season, flood_years[1], flood_years[2])) %>%
    mutate(metric = 'flood', decades = (diff(flood_years) + 1) / 10))

# storms per decade of the record, in the classes of the legend
rates <- exposed %>% count(ADM2_ID, metric, decades) %>%
  mutate(rate = n / decades,
         bin = cut(rate, breaks, labels = bin_labels, right = FALSE))
cat('\nADM2 exposed at least once, and exposures per decade\n')
print(rates %>% group_by(metric) %>%
        summarise(adm2 = n(), max = max(rate), median = median(rate)))

# ---- panels, one letter each ----

panels <- tibble(metric = factor(c('wind', 'rain', 'flood'),
                                 levels = c('wind', 'rain', 'flood')),
                 letter = letters[1:3],
                 # what each hazard is, for the title of its colour bar
                 what = c(paste0('Wind ≥', wind_kt, ' knots'),
                          paste0('Rain ≥', rain_cut_mm, ' mm'),
                          'Flood event'))

# ---- map frame, graticule, land and exposed ADM2, in Equal Earth ----

frame <- st_sfc(st_polygon(list(rbind(
  cbind(seq(-180, 180, length.out = 361), lat_n),
  cbind(180, seq(lat_n, lat_s, length.out = 127)),
  cbind(seq(180, -180, length.out = 361), lat_s),
  cbind(-180, seq(lat_s, lat_n, length.out = 127))))), crs = 4326) %>%
  st_transform(eqearth)
grid <- st_graticule(lon = c(-120, -60, 0, 60, 120), lat = c(-30, 0, 30, 60),
                     ndiscr = 200) %>% st_geometry() %>%
  st_transform(eqearth) %>% st_intersection(frame)
land <- rnaturalearth::ne_countries(scale = 'medium', returnclass = 'sf') %>%
  st_geometry() %>% st_transform(eqearth)
hits <- geometry %>% filter(ADM2_ID %in% rates$ADM2_ID) %>%
  st_transform(eqearth) %>%
  inner_join(select(rates, ADM2_ID, metric, bin), by = 'ADM2_ID') %>%
  mutate(metric = factor(metric, levels = levels(panels$metric)),
         class = as.integer(bin))
box <- st_bbox(frame)

# tracks of the storms that exposed an ADM2 under each hazard, cut at 180
trk <- list()
for (m in c('wind', 'rain', 'flood')) {
  trk[[m]] <- tracks %>%
    filter(STORM_ID %in% exposed$STORM_ID[exposed$metric == m]) %>%
    arrange(STORM_ID, ISO_TIME) %>% group_by(STORM_ID) %>%
    mutate(lon = ((LON + 180) %% 360) - 180,
           seg = cumsum(abs(lon - lag(lon, default = first(lon))) > 180)) %>%
    group_by(STORM_ID, seg) %>% filter(n() > 1) %>% ungroup() %>%
    st_as_sf(coords = c('lon', 'LAT'), crs = 4326) %>%
    group_by(STORM_ID, seg) %>% summarise(do_union = FALSE) %>%
    st_cast('LINESTRING') %>% st_transform(eqearth)
}

# ---- plot ----

# thin colour bar, as in the other figures
bar <- theme(legend.key.width = unit(6, 'cm'),
             legend.key.height = unit(0.25, 'cm'))
w <- diff(box[c('xmin', 'xmax')])
h <- diff(box[c('ymin', 'ymax')])

# one map per hazard, exposed ADM2 coloured by class, tracks underneath
maps <- list()
for (i in seq_len(nrow(panels))) {
  m <- as.character(panels$metric[i])
  maps[[i]] <- ggplot() +
    geom_sf(data = frame, fill = '#f7f8f9', colour = '#c9c7c0',
            linewidth = 0.6 / .pt) +
    geom_sf(data = grid, colour = 'white', linewidth = 0.5 / .pt) +
    geom_sf(data = land, fill = land_col, colour = NA) +
    geom_sf(data = trk[[m]], colour = '#5f6b76', linewidth = 0.2 / .pt,
            alpha = 0.17) +
    geom_sf(data = filter(hits, metric == m), aes(fill = class),
            colour = NA) +
    annotate('text', x = box['xmin'] + 0.02 * w, y = box['ymax'] - 0.02 * h,
             label = panels$letter[i], hjust = 0, vjust = 1, size = 11 / .pt,
             family = 'Avenir') +
    scale_fill_stepsn(colours = colorRampPalette(ramps[[m]])(10),
                      breaks = seq(1.5, 9.5),
                      labels = c(1, 2, 3, 4, 6, 8, 12, 16, 24),
                      limits = c(0.5, 10.5),
                      name = paste0(panels$what[i],
                                    ': average ADM2 exposures per decade'),
                      guide = guide_coloursteps(even.steps = TRUE,
                                                title.position = 'top',
                                                direction = 'horizontal',
                                                theme = bar)) +
    coord_sf(crs = st_crs(eqearth), xlim = box[c('xmin', 'xmax')],
             ylim = box[c('ymin', 'ymax')], expand = FALSE, datum = NA) +
    # plot style: void theme, Avenir 11 pt, plain black text
    theme_void(base_size = 11, base_family = 'Avenir') +
    theme(text = element_text(family = 'Avenir', size = 11, face = 'plain',
                              colour = 'black'),
          legend.position = 'inside', legend.position.inside = c(0.27, 0.11),
          legend.title = element_text(hjust = 0.5),
          legend.key = element_blank(), plot.margin = margin(4, 4, 4, 4))
}
p <- wrap_plots(maps, ncol = 1)

# page height from the map shape: three maps and their gaps
map_ratio <- w / h
page_h <- 3 * (9 / map_ratio) + 0.3
ggsave(paste0(out, '/fig2_anderson_metrics.png'), p, width = 9,
       height = page_h, dpi = 300, bg = 'white')
