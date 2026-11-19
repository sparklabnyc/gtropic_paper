
# Average ADM2 exposures per decade to storm wind, rain and flood.

library(dplyr)
library(sf)
library(ggplot2)

# ---- settings (edit here) ----

wind_kt <- 34                 # wind: peak sustained knots
rain_cut_mm <- 75             # rain: total mm in the storm window
wind_years <- c(1980, 2025)   # period of record for wind
rain_years <- c(1980, 2025)   # period of record for rain
flood_years <- c(2016, 2025)  # period of record for flood (stable detection)
breaks <- c(0, 1, 2, 3, 4, 6, 8, 12, 16, 24, Inf)  # exposures per decade
lat_n <- 68                   # map frame: north edge
lat_s <- -58                  # map frame: south edge
prep <- 'output/prep'         # data folder
prep_years <- '1980_2025'     # year range in the data file names
out <- 'output'               # figure folder

# ---- setup ----

wind_ms <- round(wind_kt * 0.5144, 4)
eqearth <- '+proj=eqearth'
ramp <- c('#f4e8d8', '#f0cfa0', '#e9ab6b', '#dd8246', '#c75c33', '#a63c2b',
          '#7d2622', '#511a1a')
bin_labels <- c('>0–1', '1–2', '2–3', '3–4', '4–6', '6–8', '8–12', '12–16',
                '16–24', '24+')
land_col <- '#e0ded7'
pairs <- readRDS(paste0(prep, '/pairs_', prep_years, '.rds'))
geometry <- readRDS(paste0(prep, '/geometry_', prep_years, '.rds'))

# ---- exposures per decade for each hazard ----

rates <- bind_rows(
  # wind: modelled peak wind at or above the threshold
  pairs %>% filter(max_wind_ms >= wind_ms,
                   between(season, wind_years[1], wind_years[2])) %>%
    count(ADM2_ID) %>%
    mutate(metric = 'wind', decades = (diff(wind_years) + 1) / 10),
  # rain: window total at or above the threshold
  pairs %>% filter(rain_mm >= rain_cut_mm,
                   between(season, rain_years[1], rain_years[2])) %>%
    count(ADM2_ID) %>%
    mutate(metric = 'rain', decades = (diff(rain_years) + 1) / 10),
  # flood: at least one flood event starting in the window
  pairs %>% filter(flood_events >= 1,
                   between(season, flood_years[1], flood_years[2])) %>%
    count(ADM2_ID) %>%
    mutate(metric = 'flood', decades = (diff(flood_years) + 1) / 10)) %>%
  # storms per decade of the record, in the classes of the legend
  mutate(rate = n / decades,
         bin = cut(rate, breaks, labels = bin_labels, right = FALSE))
cat('\nADM2 exposed at least once, and exposures per decade\n')
print(rates %>% group_by(metric) %>%
        summarise(adm2 = n(), max = max(rate), median = median(rate)))

# ---- panel titles, years and counts ----

panels <- tibble(metric = c('wind', 'rain', 'flood'),
                 title = c(paste0('a  Wind: sustained wind of ', wind_kt,
                                  ' kt or more'),
                           paste0('b  Rain: ', rain_cut_mm, ' mm or more, ',
                                  '-2 to +1 days, track within 500 km'),
                           paste0('c  Flood: event starting in the window, ',
                                  'track within 500 km')),
                 span = c(paste(wind_years, collapse = '–'),
                          paste(rain_years, collapse = '–'),
                          paste(flood_years, collapse = '–'))) %>%
  left_join(count(rates, metric, name = 'n_adm2'), by = 'metric') %>%
  mutate(title = factor(title, levels = title),
         note = paste0(span, '\n', format(n_adm2, big.mark = ','),
                       ' ADM2 exposed at least once'))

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
  left_join(select(panels, metric, title), by = 'metric')
box <- st_bbox(frame)

# ---- plot ----

# three maps stacked, exposed ADM2 coloured by class
p <- ggplot() +
  geom_sf(data = frame, fill = '#f7f8f9', colour = '#c9c7c0',
          linewidth = 0.6 / .pt) +
  geom_sf(data = grid, colour = 'white', linewidth = 0.5 / .pt) +
  geom_sf(data = land, fill = land_col, colour = NA) +
  geom_sf(data = hits, aes(fill = bin), colour = NA) +
  geom_text(data = panels, aes(x = box['xmax'], y = box['ymin'] + 4e5,
                               label = note), hjust = 1, vjust = 0,
            size = 11 / .pt, family = 'Avenir', lineheight = 1) +
  facet_wrap(~ title, ncol = 1) +
  scale_fill_manual(values = c(none = land_col,
                               setNames(colorRampPalette(ramp)(10),
                                        bin_labels)),
                    limits = c('none', bin_labels), drop = FALSE,
                    name = 'Average ADM2 exposures per decade') +
  guides(fill = guide_legend(nrow = 1, title.position = 'top',
                             label.position = 'bottom')) +
  coord_sf(crs = st_crs(eqearth), xlim = box[c('xmin', 'xmax')],
           ylim = box[c('ymin', 'ymax')], expand = FALSE, datum = NA) +
  # plot style: void theme, Avenir 11 pt, plain black text, bottom legend
  theme_void(base_size = 11, base_family = 'Avenir') +
  theme(text = element_text(family = 'Avenir', size = 11, face = 'plain',
                            colour = 'black'),
        strip.text = element_text(family = 'Avenir', size = 11, hjust = 0,
                                  margin = margin(4, 4, 4, 4)),
        legend.position = 'bottom', legend.key.width = unit(1.4, 'cm'),
        legend.key.height = unit(0.3, 'cm'),
        plot.margin = margin(10, 10, 10, 10))

# page height from the map shape: three maps, titles and a legend strip
map_ratio <- diff(box[c('xmin', 'xmax')]) / diff(box[c('ymin', 'ymax')])
page_h <- 0.8 + 3 * (8.6 * 0.95 / map_ratio + 0.35)
ggsave(paste0(out, '/fig2_anderson_metrics.png'), p, width = 8.6,
       height = page_h, dpi = 300, bg = 'white')
