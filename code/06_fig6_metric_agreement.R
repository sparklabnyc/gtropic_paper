
# Agreement between distance, wind, precipitation and flood exposure: heatmaps
# and one storm mapped in one figure.

library(dplyr)
library(tidyr)
library(sf)
library(cowplot)
library(ggnewscale)
library(ggplot2)

# ---- settings (edit here) ----

max_dist_km <- 100        # distance: km from track
wind_kt <- 34             # wind: peak sustained knots
min_rain_mm <- 75         # rain: total mm in the storm window
years <- 2000:2025        # storm genesis years (flood starts in 2000)
map_storm <- 'Patricia-2015'    # storm mapped in panels b to e
map_extent <- c(-111, -86, 11.35, 29.25)    # lon min, max, lat min, max
scale_km <- 500                # length of the scale bar
top_n <- 10               # heatmap shows this many storms per basin, most ADM2
prep <- 'output/prep'     # data folder
prep_years <- '1980_2025' # year range in the prep file names
out <- 'output'           # figure folder

# ---- setup ----

wind_ms <- round(wind_kt * 0.5144, 4)
metrics <- c('distance', 'wind', 'rain', 'flood')
pairs <- readRDS(paste0(prep, '/pairs_', prep_years, '.rds')) %>%
  filter(season %in% years)
storms <- readRDS(paste0(prep, '/storms_', prep_years, '.rds'))
tracks <- readRDS(paste0(prep, '/tracks_', prep_years, '.rds'))
geometry <- readRDS(paste0(prep, '/geometry_', prep_years, '.rds'))

# ---- exposed ADM2-storm pairs under each metric ----

exposed <- bind_rows(
  pairs %>% filter(dist_km <= max_dist_km) %>% transmute(ADM2_ID, STORM_ID,
                                                       metric = 'distance'),
  pairs %>% filter(max_wind_ms >= wind_ms) %>%
    transmute(ADM2_ID, STORM_ID, metric = 'wind'),
  pairs %>% filter(rain_mm >= min_rain_mm) %>%
    transmute(ADM2_ID, STORM_ID, metric = 'rain'),
  pairs %>% filter(flood_events >= 1) %>%
    transmute(ADM2_ID, STORM_ID, metric = 'flood'))
cat('\nexposed ADM2-storm pairs\n')
print(count(exposed, metric))

# ---- exposed ADM2 per storm and metric ----

counts <- exposed %>% distinct(ADM2_ID, STORM_ID) %>%
  count(STORM_ID, name = 'n_any') %>%
  left_join(select(storms, STORM_ID, STORM_NAME, season), by = 'STORM_ID')

# ---- jaccard index for each storm and pair of metrics ----

jaccard <- exposed %>% distinct(STORM_ID) %>%
  crossing(metric_a = metrics, metric_b = metrics) %>%
  filter(metric_a < metric_b) %>%
  left_join(count(exposed, STORM_ID, metric_a = metric, name = 'n_a'),
            by = c('STORM_ID', 'metric_a')) %>%
  left_join(count(exposed, STORM_ID, metric_b = metric, name = 'n_b'),
            by = c('STORM_ID', 'metric_b')) %>%
  left_join(inner_join(exposed, exposed, by = c('ADM2_ID', 'STORM_ID'),
                       suffix = c('_a', '_b'),
                       relationship = 'many-to-many') %>%
              count(STORM_ID, metric_a, metric_b, name = 'n_both'),
            by = c('STORM_ID', 'metric_a', 'metric_b')) %>%
  mutate(across(c(n_a, n_b, n_both), ~ coalesce(.x, 0L)),
         n_either = n_a + n_b - n_both,
         jaccard = if_else(n_either > 0, n_both / n_either, NA_real_)) %>%
  left_join(select(counts, STORM_ID, STORM_NAME, season, n_any),
            by = 'STORM_ID') %>%
  arrange(season, STORM_ID, metric_a, metric_b)

# ---- panels b to e: the storm mapped, ADM2 exposed under each metric ----

land <- rnaturalearth::ne_countries(scale = 'medium', returnclass = 'sf') %>%
  st_geometry()
land_col <- '#e0ded7'
metric_cols <- c(distance = '#e08a3c', wind = '#3987e5', rain = '#4ba277',
                 flood = '#6a4696')
metric_names <- c(distance = 'Distance', wind = paste0('Wind ≥', wind_kt,
                                                      ' knots'),
                  rain = paste0('Precipitation ≥', min_rain_mm, ' mm'),
                  flood = 'Flood event')

ext <- map_extent
sid <- storms$STORM_ID[storms$STORM_NAME == map_storm]
track <- tracks %>% filter(STORM_ID == sid) %>% arrange(ISO_TIME)
sel <- geometry %>%
  inner_join(exposed %>% filter(STORM_ID == sid) %>% select(ADM2_ID, metric),
             by = 'ADM2_ID') %>%
  mutate(metric = factor(metric, levels = metrics))
tags <- tibble(metric = factor(metrics, levels = metrics),
               label = paste0(letters[6:9], '  ', metric_names[metrics]),
               x = ext[1] + 0.02 * diff(ext[1:2]),
               y = ext[4] - 0.02 * diff(ext[3:4]))
lat0 <- ext[3] + 0.06 * diff(ext[3:4])
lon0 <- ext[1] + 0.06 * diff(ext[1:2])
lon1 <- lon0 + scale_km / (111.32 * cos(lat0 * pi / 180))
cap <- 0.012 * diff(ext[3:4])
bar <- tibble(metric = factor('distance', levels = metrics),
              x = c(lon0, lon0, lon1), y = c(lat0, lat0 - cap, lat0 - cap),
              xend = c(lon1, lon0, lon1), yend = c(lat0, lat0 + cap, lat0 + cap))

p_map <- ggplot() +
  geom_sf(data = land, fill = land_col, colour = NA) +
  geom_sf(data = sel, aes(fill = metric), colour = 'white', linewidth = 0.08) +
  geom_path(data = track, aes(LON, LAT), colour = 'white',
            linewidth = 2.6 / .pt) +
  geom_path(data = track, aes(LON, LAT), colour = 'black',
            linewidth = 1 / .pt) +
  geom_segment(data = bar, aes(x = x, y = y, xend = xend, yend = yend),
               linewidth = 0.6 / .pt, colour = 'black') +
  geom_text(data = distinct(bar, metric), aes(x = (lon0 + lon1) / 2,
            y = lat0 + 2 * cap, label = paste(scale_km, 'km')), hjust = 0.5,
            vjust = 0, size = 7 / .pt, family = 'Avenir') +
  geom_text(data = tags, aes(x = x, y = y, label = label), hjust = 0,
            vjust = 1, size = 11 / .pt, family = 'Avenir') +
  scale_fill_manual(values = metric_cols, guide = 'none') +
  coord_sf(xlim = ext[1:2], ylim = ext[3:4], expand = FALSE) +
  facet_wrap(~ metric, ncol = 1) +
  labs(tag = paste('Hurricane', sub('-.*', '', map_storm))) +
  theme_void(base_size = 11, base_family = 'Avenir') +
  theme(text = element_text(family = 'Avenir', size = 11, face = 'plain',
                            colour = 'black'),
        plot.tag = element_text(family = 'Avenir', size = 11, hjust = 0,
                                vjust = 0),
        plot.tag.position = c(0, 1.005), plot.tag.location = 'panel',
        strip.text = element_blank(), panel.spacing.y = unit(0.3, 'cm'),
        plot.margin = margin(3, 4, 0, 4),
        panel.background = element_rect(fill = '#eef2f6', colour = '#c9c7c0',
                                        linewidth = 0.6 / .pt))

# ---- panel a: agreement between metrics, one heatmap per basin ----

pair_labels <- c(distance_wind = 'Distance, wind',
                 distance_rain = 'Distance, precipitation',
                 rain_wind = 'Precipitation, wind',
                 distance_flood = 'Distance, flood',
                 flood_rain = 'Flood, precipitation',
                 flood_wind = 'Flood, wind')
basins <- tibble(basin = c('AL', 'EP', 'WP', 'IO', 'SH'),
                 name = c('North Atlantic', 'Eastern North Pacific',
                          'Western North Pacific', 'North Indian Ocean',
                          'Southern Hemisphere'))

defined <- jaccard %>% group_by(STORM_ID) %>%
  summarise(all_defined = !any(is.na(jaccard)))

top <- counts %>% semi_join(filter(defined, all_defined), by = 'STORM_ID') %>%
  left_join(select(storms, STORM_ID, basin), by = 'STORM_ID') %>%
  mutate(basin = recode(basin, CP = 'EP')) %>%
  inner_join(basins, by = 'basin') %>% group_by(basin) %>%
  slice_max(n_any, n = top_n, with_ties = FALSE) %>% ungroup()

heat <- jaccard %>% inner_join(select(top, STORM_ID, name), by = 'STORM_ID') %>%
  mutate(pair = factor(paste(metric_a, metric_b, sep = '_'),
                       levels = names(pair_labels), labels = pair_labels),
         name = factor(name, levels = basins$name))

storm_order <- heat %>% group_by(name, STORM_ID) %>%
  summarise(mean_j = mean(jaccard), .groups = 'drop') %>%
  arrange(name, mean_j) %>% mutate(storm = factor(STORM_ID, levels = STORM_ID))
heat <- heat %>% inner_join(select(storm_order, STORM_ID, storm),
                            by = 'STORM_ID')

cat('\nstorms in panel a:', n_distinct(heat$STORM_ID), ' ADM2 exposed under any metric',
    range(top$n_any), '\n')
print(heat %>% group_by(pair) %>%
  summarise(median = median(jaccard), min = min(jaccard), max = max(jaccard)))
cat('share of indices above 0.5:', mean(heat$jaccard > 0.5), '\n')
cat('storm with the highest index for each pair\n')
print(heat %>% group_by(pair) %>% slice_max(jaccard, n = 1) %>%
  select(pair, STORM_NAME, jaccard))
cat('highest index by basin, and indices of exactly 0\n')
print(heat %>% group_by(name) %>%
  summarise(max = round(max(jaccard), 2), zeros = sum(jaccard == 0),
            .groups = 'drop'))
cat('storms with distance-wind index above 0.5, by basin\n')
print(heat %>% filter(pair == 'Distance, wind', jaccard > 0.5) %>% count(name))
print(heat %>% group_by(STORM_NAME) %>% summarise(mean = mean(jaccard)) %>%
  arrange(desc(mean)) %>% slice(c(1:3, 48:50)))
print(heat %>% group_by(name, pair) %>%
  summarise(median = round(median(jaccard), 2), .groups = 'drop') %>%
  pivot_wider(names_from = pair, values_from = median))

x_levels <- c(pair_labels, 'Any metric')
heat_counts <- top %>% inner_join(select(storm_order, STORM_ID, storm),
                                  by = 'STORM_ID') %>%
  mutate(pair = factor('Any metric', levels = x_levels),
         name = factor(name, levels = basins$name))
heat <- mutate(heat, pair = factor(pair, levels = x_levels))

p_heat <- ggplot() +
  geom_tile(data = heat, aes(pair, storm, fill = jaccard),
            colour = 'white', linewidth = 0.2) +
  facet_wrap(~ name, ncol = 1, scales = 'free_y', axes = 'margins',
             labeller = as_labeller(setNames(paste0(letters[1:5], '  ', basins$name),
                                             basins$name))) +
  scale_y_discrete(labels = setNames(heat$STORM_NAME, heat$STORM_ID)) +
  scale_fill_viridis_c(option = 'magma', direction = -1, limits = c(0, 1),
                       breaks = c(0, 0.5, 1),
                       name = 'Jaccard index',
                       guide = guide_colourbar(
                         order = 1, title.position = 'top',
                         direction = 'horizontal',
                         theme = theme(legend.key.width = unit(5, 'cm'),
                                       legend.key.height = unit(0.25, 'cm')))) +
  new_scale_fill() +
  geom_tile(data = heat_counts, aes(pair, storm, fill = n_any),
            colour = 'white', linewidth = 0.2) +
  scale_fill_gradient(low = 'grey90', high = 'grey10',
                      name = 'ADM2 exposed under\nany metric',
                      guide = guide_colourbar(
                        order = 2, title.position = 'top',
                        direction = 'horizontal',
                        theme = theme(legend.key.width = unit(5, 'cm'),
                                      legend.key.height = unit(0.25, 'cm')))) +
  labs(x = NULL, y = NULL) +
  theme_classic(base_size = 11, base_family = 'Avenir') +
  theme(text = element_text(family = 'Avenir', size = 11, face = 'plain',
                            colour = 'black'),
        axis.text = element_text(family = 'Avenir', size = 11,
                                 colour = 'black'),
        axis.text.x = element_text(angle = 45, hjust = 1),
        axis.line = element_blank(),
        axis.ticks = element_line(linewidth = 0.25 / .pt, colour = 'black'),
        strip.text = element_text(family = 'Avenir', size = 11, hjust = 0,
                                  margin = margin(4, 4, 4, 4)),
        strip.background = element_blank(), strip.clip = 'off',
        panel.grid = element_blank(), panel.spacing.x = unit(0.5, 'cm'),
        plot.margin = margin(5.5, 15, 5.5, 5.5),
        plot.tag = element_text(family = 'Avenir', size = 11, hjust = 0,
                                vjust = 1),
        plot.tag.position = c(0, 1), plot.tag.location = 'plot',
        legend.position = 'bottom', legend.box = 'vertical',
        legend.box.just = 'left',
        legend.text = element_text(family = 'Avenir', size = 11),
        legend.title = element_text(family = 'Avenir', size = 11),
        legend.key = element_blank())

# ---- save ----

p_leg <- cowplot::get_legend(p_heat)
fig_w <- 9
fig_h <- 11.4
heat_w <- 6.1
map_w <- fig_w - heat_w
map_h <- 9.7
p_both <- ggdraw() +
  draw_plot(p_heat + theme(legend.position = 'none'), x = 0, y = 0,
            width = heat_w / fig_w, height = 1, halign = 0, valign = 1) +
  draw_plot(p_map, x = heat_w / fig_w, y = 1 - map_h / fig_h + 0.09 / fig_h,
            width = map_w / fig_w, height = map_h / fig_h, halign = 0,
            valign = 1) +
  draw_plot(ggdraw(p_leg), x = heat_w / fig_w, y = 1 - (map_h + 1.5) / fig_h,
            width = map_w / fig_w, height = 1.5 / fig_h)

dir.create(out, showWarnings = FALSE, recursive = TRUE)
ggsave(paste0(out, '/fig6_metric_agreement.png'), p_both, width = fig_w,
       height = fig_h, dpi = 300, bg = 'white')
