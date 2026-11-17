
# Flags each ADM2 as exposed or not to each storm, then gets Jaccard indices.

library(gtropic)
library(dplyr)
library(tidyr)
library(sf)
library(ggplot2)
library(patchwork)

# ---- thresholds (edit here) ----

dist_km <- 100            # distance: km from track
wind_kt <- 34             # wind: peak sustained knots
rain_mm <- 75             # rain: total mm in window
rain_radius_km <- 500     # rain: max km from track
rain_days_before <- 2     # rain window: days before closest approach
rain_days_after <- 1      # rain window: days after closest approach
flood_rule <- 'prop_pop'  # flood rule: 'prop_pop', 'centroid' or 'any'
flood_prop_pop <- 0.10    # prop_pop cutoff
flood_radius_km <- 500    # flood: max km from track
flood_days_before <- 2    # flood window: days before closest approach
flood_days_after <- 1     # flood window: days after closest approach
years <- 2000:2025        # storm genesis years (flood starts in 2000)
min_exposed_adm2 <- 100   # flag storms exposing this many ADM2
out <- 'output/jaccard'   # output folder
map_storm <- 'Matthew-2016'  # storm to map, as 'Name-YYYY'
map_pad_deg <- 4          # map margin around the track (degrees)
heat_min_adm2 <- 1000     # heatmap shows storms exposing this many ADM2

# ---- setup ----

wind_ms <- round(wind_kt * 0.5144, 4)
metrics <- c('distance', 'wind', 'rain', 'flood')
exposed <- list()  # exposed ADM2-storm pairs, one table per year
storms <- list()   # storm names, one table per year
gtropic_cache_enable()

# ---- classify each year ----
for (y in years) {
  # get one year of wind, rain and flood data
  g <- gtropic_data(date_range = c(y, y),
                    tables = c('wind', 'precip', 'flood', 'storm_metadata'),
                    precip_days_before = rain_days_before,
                    precip_days_after = rain_days_after,
                    precip_radius_km = rain_radius_km,
                    flood_days_before = flood_days_before,
                    flood_days_after = flood_days_after,
                    flood_radius_km = flood_radius_km, flood_match = 'start',
                    confirm = FALSE, quiet = TRUE)
  links <- as.data.frame(g$links)

  # distance: centroid close to the track
  distance <- links %>% filter(STORM_DIST_KM <= dist_km) %>%
    distinct(ADM2_ID, STORM_ID) %>% mutate(metric = 'distance')

  # wind: modelled peak wind at or above the threshold
  wind <- as.data.frame(g$wind) %>% filter(VMAX_SUST_MS >= wind_ms) %>%
    distinct(ADM2_ID, STORM_ID) %>% mutate(metric = 'wind')

  # rain: sum the daily rain inside each pair's window
  rain <- as.data.frame(g$precip) %>%
    mutate(LOCAL_DATE = as.Date(LOCAL_DATE)) %>%
    inner_join(filter(links, PRECIP_IN_FIELD),
               by = join_by(ADM2_ID, between(LOCAL_DATE, PRECIP_WINDOW_START,
                                             PRECIP_WINDOW_END))) %>%
    group_by(ADM2_ID, STORM_ID) %>%
    summarise(total_mm = sum(PRECIP_MM, na.rm = TRUE), .groups = 'drop') %>%
    filter(total_mm >= rain_mm) %>%
    transmute(ADM2_ID, STORM_ID, metric = 'rain')

  # flood: floods starting in each pair's window, kept if they pass the rule
  flood <- as.data.frame(g$flood) %>%
    mutate(FLOOD_START_DATE = as.Date(FLOOD_START_DATE)) %>%
    inner_join(filter(links, FLOOD_IN_FIELD),
               by = join_by(ADM2_ID, between(FLOOD_START_DATE,
                                             FLOOD_WINDOW_START,
                                             FLOOD_WINDOW_END))) %>%
    group_by(ADM2_ID, STORM_ID) %>%
    summarise(max_flooded = max(coalesce(PROP_FLOODED_POP, 0)),
              centroid_flooded = any(as.logical(FLOODED_POP_CENTROID),
                                     na.rm = TRUE), .groups = 'drop') %>%
    filter((flood_rule == 'prop_pop' & max_flooded >= flood_prop_pop) |
             (flood_rule == 'centroid' & centroid_flooded) |
             flood_rule == 'any') %>%
    transmute(ADM2_ID, STORM_ID, metric = 'flood')

  # keep this year's exposed pairs and storm names
  exposed[[as.character(y)]] <- bind_rows(distance, wind, rain, flood)
  storms[[as.character(y)]] <- as.data.frame(g$storm_metadata) %>%
    transmute(STORM_ID, STORM_NAME, season = y)
  cat(y, 'storms', n_distinct(links$STORM_ID), 'distance', nrow(distance),
      'wind', nrow(wind), 'rain', nrow(rain), 'flood', nrow(flood), '\n')
}
exposed <- bind_rows(exposed)  # all years together
storms <- bind_rows(storms)

# ---- exposed ADM2 per storm and metric ----

counts <- exposed %>% count(STORM_ID, metric) %>%
  pivot_wider(names_from = metric, values_from = n, values_fill = 0,
              names_prefix = 'n_') %>%
  # add the number of ADM2 exposed under any metric
  left_join(exposed %>% distinct(ADM2_ID, STORM_ID) %>%
              count(STORM_ID, name = 'n_any'), by = 'STORM_ID') %>%
  left_join(storms, by = 'STORM_ID') %>%
  mutate(meets_min = n_any >= min_exposed_adm2)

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
  left_join(select(counts, STORM_ID, STORM_NAME, season, n_any, meets_min),
            by = 'STORM_ID') %>%
  arrange(season, STORM_ID, metric_a, metric_b)

# ---- save ----

dir.create(out, showWarnings = FALSE, recursive = TRUE)
suffix <- paste(min(years), max(years), sep = '_')  # year range in file names
config <- tibble(dist_km, wind_kt, rain_mm, rain_radius_km, rain_days_before,
                 rain_days_after, flood_rule, flood_prop_pop, flood_radius_km,
                 flood_days_before, flood_days_after, first_year = min(years),
                 last_year = max(years), min_exposed_adm2)
saveRDS(exposed, paste0(out, '/exposed_pairs_', suffix, '.rds'))
saveRDS(counts, paste0(out, '/storm_counts_', suffix, '.rds'))
saveRDS(jaccard, paste0(out, '/jaccard_by_storm_', suffix, '.rds'))
saveRDS(config, paste0(out, '/config_', suffix, '.rds'))

# ---- map one storm ----

# get the storm's track and ADM2 polygons
m <- gtropic_data(STORM_NAME = map_storm,
                  tables = c('storm_metadata', 'tracks', 'geometry'),
                  confirm = FALSE, quiet = TRUE)
map_id <- m$storm_metadata$STORM_ID
track <- as.data.frame(m$tracks)

# one row per ADM2 and metric, flagged if exposed to this storm
panel <- expand_grid(ADM2_ID = m$geometry$ADM2_ID, metric = metrics) %>%
  left_join(exposed %>% filter(STORM_ID == map_id) %>%
              transmute(ADM2_ID, metric, hit = TRUE),
            by = c('ADM2_ID', 'metric')) %>%
  mutate(exposure = factor(if_else(coalesce(hit, FALSE), 'Exposed',
                                   'Not exposed'),
                           levels = c('Exposed', 'Not exposed')),
         label = factor(metric, levels = metrics,
                        labels = c('Distance-based', 'Wind-based',
                                   'Rain-based', 'Flood-based')))

# attach the polygons to the panel table
map_data <- m$geometry %>% inner_join(panel, by = 'ADM2_ID')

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
p <- ggplot(map_data) +
  geom_sf(aes(fill = exposure), colour = NA) +
  geom_path(data = track, aes(LON, LAT), colour = '#5f6b76', linewidth = 0.4) +
  facet_wrap(~ label, nrow = 2) +
  scale_fill_manual(values = c('Exposed' = '#3987e5',
                               'Not exposed' = '#dde1e4')) +
  coord_sf(xlim = xlim, ylim = ylim, expand = FALSE) +
  # plot style: void theme, Avenir 11 pt, plain black text, bottom legend
  theme_void(base_size = 11, base_family = 'Avenir') +
  theme(text = element_text(family = 'Avenir', size = 11, face = 'plain',
                            colour = 'black'),
        strip.text = element_text(family = 'Avenir', size = 11,
                                  face = 'plain', margin = margin(4, 4, 4, 4)),
        legend.position = 'bottom', legend.title = element_blank(),
        legend.text = element_text(family = 'Avenir', size = 11),
        legend.key = element_blank(),
        plot.margin = margin(10, 10, 10, 10),
        panel.background = element_rect(fill = '#f7f8f9', colour = NA))
dir.create(out, showWarnings = FALSE, recursive = TRUE)
ggsave(paste0(out, '/map_', map_storm, '.png'), p, width = 8, height = 9,
       dpi = 300, bg = 'white')
saveRDS(map_data, paste0(out, '/map_data_', map_storm, '.rds'))

# ---- heatmap of agreement between metrics, one row per storm ----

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

# left panel: jaccard index for every storm and pair, grey if undefined
heat_jaccard <- heat_wide %>%
  pivot_longer(all_of(names(pair_labels)), names_to = 'pair',
               values_to = 'jaccard') %>%
  mutate(pair = factor(pair, levels = names(pair_labels),
                       labels = pair_labels),
         storm = factor(STORM_NAME, levels = rev(storm_order)))

# right panel: number of ADM2 exposed under any metric, one column
heat_counts <- counts %>% filter(n_any >= heat_min_adm2) %>%
  mutate(storm = factor(STORM_NAME, levels = rev(storm_order)),
         metric = 'Any metric')

# plot style: classic theme, Avenir 11 pt, thin axes, no grid, bottom legend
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

# put the two panels side by side
p_heat <- p_jaccard + p_counts + plot_layout(widths = c(6, 1),
                                             guides = 'collect') &
  theme(legend.position = 'bottom')
ggsave(paste0(out, '/jaccard_heatmap_', suffix, '.png'), p_heat, width = 4.5,
       height = 10, dpi = 300, bg = 'white')
saveRDS(heat_wide %>% mutate(order = match(STORM_NAME, storm_order)),
        paste0(out, '/jaccard_heatmap_data_', suffix, '.rds'))
