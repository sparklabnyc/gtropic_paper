
# Agreement between distance, wind, precipitation and flood exposure: map,
# heatmap and a supplementary histogram of the Jaccard index for each pair.

library(dplyr)
library(tidyr)
library(sf)
library(patchwork)
library(ggnewscale)
library(ggplot2)

# ---- settings (edit here) ----

max_dist_km <- 100        # distance: km from track
wind_kt <- 34             # wind: peak sustained knots
min_rain_mm <- 75         # rain: total mm in the storm window
flood_rule <- 'any'       # flood rule: 'prop_pop', 'centroid' or 'any'
min_flood_prop <- 0.10    # cutoff, used if rule is prop_pop
years <- 2000:2025        # storm genesis years (flood starts in 2000)
map_storms <- c('Ivan-2004', 'Patricia-2015')    # storms to map, in Figure 6
map_extents <- list(c(-98, -58, 8, 46),            # lon min, max, lat min, max
                    c(-107.8, -90, 11.35, 29.25))
scale_km <- 500                # length of the scale bar
top_n <- 10               # heatmap shows this many storms per basin, most ADM2
hist_min_adm2 <- 100      # supplement: storms exposing at least this many ADM2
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
  # distance: centroid close to the track
  pairs %>% filter(dist_km <= max_dist_km) %>% transmute(ADM2_ID, STORM_ID,
                                                       metric = 'distance'),
  # wind: modelled peak wind at or above the threshold
  pairs %>% filter(max_wind_ms >= wind_ms) %>%
    transmute(ADM2_ID, STORM_ID, metric = 'wind'),
  # rain: window total at or above the threshold
  pairs %>% filter(rain_mm >= min_rain_mm) %>%
    transmute(ADM2_ID, STORM_ID, metric = 'rain'),
  # flood: events starting in the window that pass the rule
  pairs %>% filter((flood_rule == 'prop_pop' &
                      flood_prop_pop >= min_flood_prop) |
                     (flood_rule == 'centroid' & flood_centroid) |
                     (flood_rule == 'any' & flood_events >= 1)) %>%
    transmute(ADM2_ID, STORM_ID, metric = 'flood'))
cat('\nexposed ADM2-storm pairs\n')
print(count(exposed, metric))

# ---- exposed ADM2 per storm and metric ----

counts <- exposed %>% count(STORM_ID, metric) %>%
  pivot_wider(names_from = metric, values_from = n, values_fill = 0,
              names_prefix = 'n_') %>%
  # add the number of ADM2 exposed under any metric
  left_join(exposed %>% distinct(ADM2_ID, STORM_ID) %>%
              count(STORM_ID, name = 'n_any'), by = 'STORM_ID') %>%
  left_join(select(storms, STORM_ID, STORM_NAME, season), by = 'STORM_ID')

# ---- jaccard index for each storm and pair of metrics ----

jaccard <- exposed %>% distinct(STORM_ID) %>%
  # every storm gets every pair of metrics, each pair once
  crossing(metric_a = metrics, metric_b = metrics) %>%
  filter(metric_a < metric_b) %>%
  # ADM2 exposed under each metric of the pair
  left_join(count(exposed, STORM_ID, metric_a = metric, name = 'n_a'),
            by = c('STORM_ID', 'metric_a')) %>%
  left_join(count(exposed, STORM_ID, metric_b = metric, name = 'n_b'),
            by = c('STORM_ID', 'metric_b')) %>%
  # ADM2 exposed under both metrics: join the exposed table to itself
  left_join(inner_join(exposed, exposed, by = c('ADM2_ID', 'STORM_ID'),
                       suffix = c('_a', '_b'),
                       relationship = 'many-to-many') %>%
              count(STORM_ID, metric_a, metric_b, name = 'n_both'),
            by = c('STORM_ID', 'metric_a', 'metric_b')) %>%
  # a missing count means zero ADM2
  mutate(across(c(n_a, n_b, n_both), ~ coalesce(.x, 0L)),
         n_either = n_a + n_b - n_both,
         jaccard = if_else(n_either > 0, n_both / n_either, NA_real_)) %>%
  left_join(select(counts, STORM_ID, STORM_NAME, season, n_any),
            by = 'STORM_ID') %>%
  arrange(season, STORM_ID, metric_a, metric_b)
saveRDS(jaccard, paste0(out, '/prep/jaccard_', min(years), '_', max(years),
                        '.rds'))

# ---- figure 1: two storms, ADM2 exposed under each metric ----

land <- rnaturalearth::ne_countries(scale = 'medium', returnclass = 'sf') %>%
  st_geometry()
land_col <- '#e0ded7'
# the colour of the exposed units, one for each metric
metric_cols <- c(distance = '#e08a3c', wind = '#3987e5', rain = '#4ba277',
                 flood = '#6a4696')
metric_names <- c(distance = 'Distance', wind = paste0('Wind ≥', wind_kt,
                                                      ' knots'),
                  rain = paste0('Precipitation ≥', min_rain_mm, ' mm'),
                  flood = 'Flood event')

# plot style: void theme, Avenir 11 pt, letters inside the maps, no legends
theme_map <- theme_void(base_size = 11, base_family = 'Avenir') +
  theme(text = element_text(family = 'Avenir', size = 11, face = 'plain',
                            colour = 'black'),
        legend.position = 'none', plot.margin = margin(4, 4, 4, 4),
        plot.tag = element_text(family = 'Avenir', size = 11, hjust = 0,
                                vjust = 1),
        plot.tag.position = c(0.02, 0.98), plot.tag.location = 'panel',
        panel.background = element_rect(fill = '#eef2f6', colour = '#c9c7c0',
                                        linewidth = 0.6 / .pt))

# one map per storm and metric, exposed units coloured, track on top
map_panels <- list()
for (i in seq_along(map_storms)) {
  ext <- map_extents[[i]]
  sid <- storms$STORM_ID[storms$STORM_NAME == map_storms[i]]
  track <- tracks %>% filter(STORM_ID == sid) %>% arrange(ISO_TIME)
  near_ids <- pairs %>% filter(STORM_ID == sid) %>% pull(ADM2_ID)
  for (j in seq_along(metrics)) {
    hit_ids <- exposed %>% filter(STORM_ID == sid, metric == metrics[j]) %>%
      pull(ADM2_ID)
    sel <- geometry %>% filter(ADM2_ID %in% near_ids) %>%
      mutate(hit = ADM2_ID %in% hit_ids)
    map_panels[[length(map_panels) + 1]] <- ggplot() +
      geom_sf(data = land, fill = land_col, colour = NA) +
      geom_sf(data = filter(sel, hit), fill = metric_cols[[metrics[j]]],
              colour = 'white', linewidth = 0.08) +
      # white casing keeps the track clear of the units
      geom_path(data = track, aes(LON, LAT), colour = 'white',
                linewidth = 2.6 / .pt) +
      geom_path(data = track, aes(LON, LAT), colour = 'black',
                linewidth = 1 / .pt) +
      coord_sf(xlim = ext[1:2], ylim = ext[3:4], expand = FALSE) +
      # a small 500 km scale bar, with end caps, in the first map of each row
      (if (j == 1) {
        lat0 <- ext[3] + 0.06 * diff(ext[3:4])
        lon0 <- ext[1] + 0.06 * diff(ext[1:2])
        lon1 <- lon0 + scale_km / (111.32 * cos(lat0 * pi / 180))
        cap <- 0.012 * diff(ext[3:4])
        bar_x <- c(lon0, lon0, lon1)    # the bar, then a cap at each end
        bar_y <- c(lat0, lat0 - cap, lat0 - cap)
        list(annotate('segment', x = bar_x, y = bar_y,
                      xend = c(lon1, lon0, lon1),
                      yend = c(lat0, lat0 + cap, lat0 + cap),
                      linewidth = 0.6 / .pt, colour = 'black'),
             annotate('text', x = (lon0 + lon1) / 2, y = lat0 + 2 * cap,
                      label = paste(scale_km, 'km'), hjust = 0.5, vjust = 0,
                      size = 7 / .pt, family = 'Avenir'))
      } else list()) +
      labs(tag = paste0(letters[(i - 1) * length(metrics) + j], '  ',
                        metric_names[[metrics[j]]])) + theme_map
  }
}

# a rotated row label for each storm
row_label <- function(txt) {
  ggplot() + annotate('text', x = 0, y = 0, label = txt, angle = 90,
                      size = 11 / .pt, family = 'Avenir') + theme_void()
}

# two rows of four maps, a label for each storm
labels <- paste('Hurricane', sub('-.*', '', map_storms))
p_map <- wrap_plots(row_label(labels[1]), map_panels[[1]], map_panels[[2]],
                    map_panels[[3]], map_panels[[4]], row_label(labels[2]),
                    map_panels[[5]], map_panels[[6]], map_panels[[7]],
                    map_panels[[8]], ncol = 5, widths = c(0.06, 1, 1, 1, 1))

# ---- figure 2: agreement between metrics, one heatmap per basin ----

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

# storms with a jaccard index for every pair of metrics
defined <- jaccard %>% group_by(STORM_ID) %>%
  summarise(all_defined = !any(is.na(jaccard)))

# the top_n of these storms in each basin with the most ADM2 exposed
top <- counts %>% semi_join(filter(defined, all_defined), by = 'STORM_ID') %>%
  left_join(select(storms, STORM_ID, basin), by = 'STORM_ID') %>%
  mutate(basin = recode(basin, CP = 'EP')) %>%
  inner_join(basins, by = 'basin') %>% group_by(basin) %>%
  slice_max(n_any, n = top_n, with_ties = FALSE) %>% ungroup()

# jaccard index for each of these storms and pair of metrics
heat <- jaccard %>% inner_join(select(top, STORM_ID, name), by = 'STORM_ID') %>%
  mutate(pair = factor(paste(metric_a, metric_b, sep = '_'),
                       levels = names(pair_labels), labels = pair_labels),
         name = factor(name, levels = basins$name))

# order storms within each basin by their mean jaccard
storm_order <- heat %>% group_by(name, STORM_ID) %>%
  summarise(mean_j = mean(jaccard), .groups = 'drop') %>%
  arrange(name, mean_j) %>% mutate(storm = factor(STORM_ID, levels = STORM_ID))
heat <- heat %>% inner_join(select(storm_order, STORM_ID, storm),
                            by = 'STORM_ID')

# one more column: the ADM2 exposed under any metric
x_levels <- c(pair_labels, 'Any metric')
heat_counts <- top %>% inner_join(select(storm_order, STORM_ID, storm),
                                  by = 'STORM_ID') %>%
  mutate(pair = factor('Any metric', levels = x_levels),
         name = factor(name, levels = basins$name))
heat <- mutate(heat, pair = factor(pair, levels = x_levels))

# one panel per basin, a tile for every storm and pair, then the count column
p_heat <- ggplot() +
  geom_tile(data = heat, aes(pair, storm, fill = jaccard),
            colour = 'white', linewidth = 0.2) +
  facet_wrap(~ name, ncol = 3, scales = 'free_y', axes = 'all_x') +
  scale_y_discrete(labels = setNames(heat$STORM_NAME, heat$STORM_ID)) +
  scale_fill_viridis_c(option = 'magma', direction = -1, limits = c(0, 1),
                       name = 'Jaccard index',
                       guide = guide_colourbar(
                         order = 1, title.position = 'top',
                         direction = 'horizontal',
                         theme = theme(legend.key.width = unit(5, 'cm'),
                                       legend.key.height = unit(0.25, 'cm')))) +
  # greyscale tiles for the count column, with their own colour scale
  new_scale_fill() +
  geom_tile(data = heat_counts, aes(pair, storm, fill = n_any),
            colour = 'white', linewidth = 0.2) +
  scale_fill_gradient(low = 'grey90', high = 'grey10',
                      name = 'ADM2 exposed under any metric',
                      guide = guide_colourbar(
                        order = 2, title.position = 'top',
                        direction = 'horizontal',
                        theme = theme(legend.key.width = unit(5, 'cm'),
                                      legend.key.height = unit(0.25, 'cm')))) +
  labs(x = NULL, y = NULL) +
  # plot style: classic theme, Avenir 11 pt, thin ticks, no grid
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
        legend.position = 'inside', legend.position.inside = c(0.84, 0.3),
        legend.box = 'vertical', legend.box.just = 'left',
        legend.text = element_text(family = 'Avenir', size = 11),
        legend.title = element_text(family = 'Avenir', size = 11),
        legend.key = element_blank())

# ---- supplementary figure: histogram of the jaccard index for each pair ----

# every storm that exposed hist_min_adm2 or more ADM2, one panel per pair
hist_data <- jaccard %>% filter(n_any >= hist_min_adm2, !is.na(jaccard)) %>%
  mutate(pair = factor(paste(metric_a, metric_b, sep = '_'),
                       levels = names(pair_labels), labels = pair_labels))
hist_med <- hist_data %>% group_by(pair) %>%
  summarise(med = median(jaccard), n = n())
print(hist_med)

# histogram of the index with its median as a dashed line
p_hist_pairs <- ggplot(hist_data, aes(jaccard)) +
  geom_histogram(binwidth = 0.05, boundary = 0, fill = 'grey70',
                 colour = 'white', linewidth = 0.2) +
  geom_vline(data = hist_med, aes(xintercept = med), linetype = 2,
             colour = 'black', linewidth = 0.4) +
  geom_text(data = hist_med, aes(x = med, y = Inf, label = sprintf('%.2f',
                                                                   med)),
            hjust = -0.2, vjust = 1.4, size = 11 / .pt, family = 'Avenir') +
  facet_wrap(~ pair, ncol = 2, scales = 'free_y', axes = 'all_x') +
  scale_x_continuous(breaks = c(0, 0.5, 1), guide = guide_axis(cap = 'upper')) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  coord_cartesian(xlim = c(-0.02, 1.02)) +
  labs(x = 'Jaccard index', y = 'Number of storms') +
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
        panel.spacing.x = unit(0.5, 'cm'), panel.spacing.y = unit(0.4, 'cm'),
        plot.margin = margin(5.5, 15, 5.5, 5.5))

# ---- save: the map, the heatmaps and the supplementary histograms ----

dir.create(out, showWarnings = FALSE, recursive = TRUE)
ggsave(paste0(out, '/fig_exposure_map.png'), p_map, width = 9, height = 4.9,
       dpi = 300, bg = 'white')
ggsave(paste0(out, '/fig4_jaccard_agreement.png'), p_heat, width = 9,
       height = 8, dpi = 300, bg = 'white')
ggsave(paste0(out, '/figS_jaccard_histograms.png'), p_hist_pairs,
       width = 9, height = 7, dpi = 300, bg = 'white')
