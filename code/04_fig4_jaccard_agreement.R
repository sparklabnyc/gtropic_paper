
# Agreement between distance, wind, rain and flood exposure, per storm.

library(dplyr)
library(tidyr)
library(sf)
library(ggplot2)
library(patchwork)

# ---- settings (edit here) ----

max_dist_km <- 100        # distance: km from track
wind_kt <- 34             # wind: peak sustained knots
min_rain_mm <- 75         # rain: total mm in the storm window
flood_rule <- 'prop_pop'  # flood rule: 'prop_pop', 'centroid' or 'any'
min_flood_prop <- 0.10    # prop_pop cutoff
years <- 2000:2025        # storm genesis years (flood starts in 2000)
map_storm <- 'Matthew-2016'  # storm to map, as 'Name-YYYY'
map_pad_deg <- 4          # map margin around the track (degrees)
heat_min_adm2 <- 1000     # heatmap shows storms exposing this many ADM2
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

# ---- panel a: one storm, ADM2 exposed under each metric ----

# the storm's id, track and the ADM2 near it
map_id <- storms$STORM_ID[storms$STORM_NAME == map_storm]
track <- tracks %>% filter(STORM_ID == map_id)
near_ids <- pairs %>% filter(STORM_ID == map_id) %>% pull(ADM2_ID)

# one row per ADM2 and metric, flagged if exposed to this storm
panel <- expand_grid(ADM2_ID = near_ids, metric = metrics) %>%
  left_join(exposed %>% filter(STORM_ID == map_id) %>%
              transmute(ADM2_ID, metric, hit = TRUE),
            by = c('ADM2_ID', 'metric')) %>%
  mutate(exposure = factor(if_else(coalesce(hit, FALSE), 'Exposed',
                                   'Not exposed'),
                           levels = c('Exposed', 'Not exposed')),
         label = factor(metric, levels = metrics,
                        labels = c('Distance-based', 'Wind-based',
                                   'Rain-based', 'Flood-based')))
map_data <- geometry %>% inner_join(panel, by = 'ADM2_ID')

# bounding box of every exposed ADM2, so none is cut off
hit_box <- st_bbox(filter(map_data, exposure == 'Exposed'))
# map extent: the track plus a margin, stretched to hold all exposed ADM2
ylim <- range(range(track$LAT) + c(-1, 1) * map_pad_deg,
              hit_box[c('ymin', 'ymax')] + c(-0.5, 0.5))
xrange <- range(track$LON, hit_box[c('xmin', 'xmax')] + c(-0.5, 0.5))
# widen longitude so the panels are square (degrees shrink with latitude)
xhalf <- max(diff(ylim) / 2 / cos(mean(ylim) * pi / 180), diff(xrange) / 2)
xlim <- mean(xrange) + c(-1, 1) * xhalf

# one panel per metric, exposed ADM2 coloured, track on top
p_map <- ggplot(map_data) +
  geom_sf(aes(fill = exposure), colour = NA) +
  geom_path(data = track, aes(LON, LAT), colour = '#5f6b76', linewidth = 0.4) +
  facet_wrap(~ label, nrow = 2) +
  scale_fill_manual(values = c('Exposed' = '#3987e5',
                               'Not exposed' = '#dde1e4')) +
  coord_sf(xlim = xlim, ylim = ylim, expand = FALSE) +
  labs(caption = map_storm) +
  # plot style: void theme, Avenir 11 pt, plain black text, bottom legend
  theme_void(base_size = 11, base_family = 'Avenir') +
  theme(text = element_text(family = 'Avenir', size = 11, face = 'plain',
                            colour = 'black'),
        strip.text = element_text(family = 'Avenir', size = 11, hjust = 0,
                                  margin = margin(4, 4, 4, 4)),
        plot.caption = element_text(hjust = 0),
        legend.position = 'bottom', legend.title = element_blank(),
        legend.key = element_blank(), plot.margin = margin(10, 10, 10, 10),
        panel.background = element_rect(fill = '#f7f8f9', colour = NA))

# ---- panel b: agreement between metrics, one row per storm ----

# storms shown, with one jaccard column per pair of metrics
pair_labels <- c(distance_wind = 'Distance, wind',
                 distance_rain = 'Distance, rain', rain_wind = 'Rain, wind',
                 distance_flood = 'Distance, flood', flood_rain = 'Flood, rain',
                 flood_wind = 'Flood, wind')
heat_wide <- jaccard %>% filter(n_any >= heat_min_adm2) %>%
  mutate(pair = paste(metric_a, metric_b, sep = '_')) %>%
  select(STORM_ID, STORM_NAME, pair, jaccard) %>%
  pivot_wider(names_from = pair, values_from = jaccard)

# order storms by clustering their jaccard values, undefined counted as 0
heat_matrix <- heat_wide %>% select(all_of(names(pair_labels))) %>%
  as.matrix() %>% replace(is.na(.), 0)
storm_order <- heat_wide$STORM_NAME[hclust(dist(heat_matrix))$order]

# left part: jaccard index for every storm and pair, grey if undefined
heat_jaccard <- heat_wide %>%
  pivot_longer(all_of(names(pair_labels)), names_to = 'pair',
               values_to = 'jaccard') %>%
  mutate(pair = factor(pair, levels = names(pair_labels),
                       labels = pair_labels),
         storm = factor(STORM_NAME, levels = rev(storm_order)))

# right part: number of ADM2 exposed under any metric, one column
heat_counts <- counts %>% filter(n_any >= heat_min_adm2) %>%
  mutate(storm = factor(STORM_NAME, levels = rev(storm_order)),
         metric = 'Any metric')

# plot style: classic theme, Avenir 11 pt, thin ticks, no grid, bottom legend
theme_heat <- theme_classic(base_size = 11, base_family = 'Avenir') +
  theme(text = element_text(family = 'Avenir', size = 11, face = 'plain',
                            colour = 'black'),
        axis.text = element_text(family = 'Avenir', size = 11,
                                 colour = 'black'),
        axis.text.x = element_text(angle = 45, hjust = 1),
        axis.line = element_blank(),
        axis.ticks = element_line(linewidth = 0.25 / .pt, colour = 'black'),
        legend.position = 'bottom', legend.key = element_blank())

# jaccard heatmap, one row per storm
p_jaccard <- ggplot(heat_jaccard, aes(pair, storm, fill = jaccard)) +
  geom_tile(colour = 'white', linewidth = 0.2) +
  scale_fill_viridis_c(option = 'magma', direction = -1, limits = c(0, 1),
                       na.value = 'grey60', name = 'Jaccard index') +
  guides(fill = guide_colourbar(title.position = 'top')) +
  labs(x = NULL, y = NULL) + theme_heat

# counts heatmap, same rows, no storm names, in greyscale
p_counts <- ggplot(heat_counts, aes(metric, storm, fill = n_any)) +
  geom_tile(colour = 'white', linewidth = 0.2) +
  scale_fill_gradient(low = 'grey90', high = 'grey10', name = 'ADM2 exposed') +
  guides(fill = guide_colourbar(title.position = 'top')) +
  labs(x = NULL, y = NULL) + theme_heat +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())

# the two heatmap parts side by side, one legend row below
p_heat <- p_jaccard + p_counts + plot_layout(widths = c(6, 1),
                                             guides = 'collect') &
  theme(legend.position = 'bottom')

# ---- figure: map on the left, heatmap on the right ----

p <- wrap_plots(p_map, wrap_elements(full = p_heat), widths = c(2, 1)) +
  plot_annotation(tag_levels = 'a')
ggsave(paste0(out, '/fig4_jaccard_agreement.png'), p, width = 13, height = 10,
       dpi = 300, bg = 'white')
