
# Agreement of modelled wind with IBTrACS wind radii, by basin and storm.
# Each storm: percent of the ADM2 within 500 km of its track in the same band.

library(gtropic)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

# ---- settings (edit here) ----

top_n <- 10               # storms shown per basin, most ADM2 at 34 kt
years <- 2002:2025        # radii are unreported before 2002
reach_km <- 500           # study ADM2 of a storm: within this distance of it
refresh <- FALSE          # TRUE to redo the download loop
out <- 'output'           # figure folder
prep <- 'output/prep'     # data folder

# ---- setup ----

b34 <- round(34 * 0.5144, 4)  # wind bands in m/s
b50 <- round(50 * 0.5144, 4)
b64 <- round(64 * 0.5144, 4)
file_storms <- paste0(prep, '/radii_storms_', min(years), '_', max(years),
                      '.rds')
gtropic_cache_enable()
dir.create(prep, showWarnings = FALSE, recursive = TRUE)

# ---- agreement for each storm, one pass over the years ----
if (refresh | !file.exists(file_storms)) {
  storms <- list()   # one table per year
  for (y in years) {
    # get one year of wind and the below-threshold pairs
    g <- gtropic_data(date_range = c(y, y),
                      tables = c('wind', 'zero_pairs', 'storm_metadata'),
                      confirm = FALSE, quiet = TRUE)
    w <- as.data.frame(g$wind)
    z <- as.data.frame(g$zero_pairs)
    sm <- as.data.frame(g$storm_metadata) %>%
      transmute(STORM_ID, STORM_NAME, season = y,
                basin = recode(substr(USA_ATCF_ID, 1, 2), CP = 'EP'))

    # keep storms that have any wind radii
    keep <- w %>% group_by(STORM_ID) %>%
      summarise(has_radii = any(!is.na(WIND_RADII_VMAX_SUST_MS))) %>%
      filter(has_radii) %>% pull(STORM_ID)

    # wind band of each pair, from the model and from the radii
    wk <- w %>% filter(STORM_ID %in% keep) %>%
      mutate(mod_band = case_when(is.na(VMAX_SUST_MS) ~ 0L,
                                  VMAX_SUST_MS < b34 ~ 0L,
                                  VMAX_SUST_MS < b50 ~ 1L,
                                  VMAX_SUST_MS < b64 ~ 2L, TRUE ~ 3L),
             radii_band = case_when(is.na(WIND_RADII_VMAX_SUST_MS) ~ 0L,
                                    WIND_RADII_VMAX_SUST_MS < b34 ~ 0L,
                                    WIND_RADII_VMAX_SUST_MS < b50 ~ 1L,
                                    WIND_RADII_VMAX_SUST_MS < b64 ~ 2L,
                                    TRUE ~ 3L))

    # ADM2 at 34 kt or more in the model and in the radii, for each storm
    size <- wk %>% group_by(STORM_ID) %>%
      summarise(n_mod34 = sum(mod_band > 0), n_radii34 = sum(radii_band > 0))

    # study ADM2: within reach_km of the track; below-threshold pairs agree
    near <- wk %>% filter(STORM_DIST_KM <= reach_km) %>%
      group_by(STORM_ID) %>%
      summarise(n_wind = n(), n_disagree = sum(mod_band != radii_band))
    zero <- z %>% filter(STORM_ID %in% keep, STORM_DIST_KM <= reach_km) %>%
      count(STORM_ID, name = 'n_zero')

    # keep this year's summary
    storms[[as.character(y)]] <- size %>%
      left_join(near, by = 'STORM_ID') %>% left_join(zero, by = 'STORM_ID') %>%
      left_join(sm, by = 'STORM_ID')
    cat(y, 'storms', nrow(size), '\n')
  }

  # percent of the study ADM2 in the same band, for each storm
  storms <- bind_rows(storms) %>%
    mutate(across(c(n_wind, n_disagree, n_zero), ~ coalesce(.x, 0L)),
           n_study = n_wind + n_zero) %>%
    filter(n_radii34 > 0, n_study > 0) %>%
    mutate(pct = 100 * (n_study - n_disagree) / n_study)
  saveRDS(storms, file_storms)
} else {
  storms <- readRDS(file_storms)
}

# ---- numbers for the text ----

basins <- tibble(basin = c('AL', 'EP', 'WP', 'IO', 'SH'),
                 name = c('North Atlantic', 'Eastern North Pacific',
                          'Western North Pacific', 'North Indian Ocean',
                          'Southern Hemisphere'))
storms <- storms %>% filter(basin %in% basins$basin)
cat('storms', nrow(storms), '\n')
cat('median study ADM2 per storm', median(storms$n_study), '\n')
cat('pooled agree %', round(100 * (sum(storms$n_study) -
    sum(storms$n_disagree)) / sum(storms$n_study), 1), '\n')
cat('median per storm %', round(median(storms$pct), 1), '\n')
print(storms %>% group_by(basin) %>%
        summarise(median = round(median(pct), 1), min = round(min(pct), 1)))
cat('storms with 100+ ADM2 at 34 kt:', sum(storms$n_mod34 >= 100),
    'median %', round(median(storms$pct[storms$n_mod34 >= 100]), 1), '\n')
print(storms %>% arrange(pct) %>% select(STORM_NAME, basin, pct, n_mod34) %>%
        head(3))

# ---- storms shown ----

# top storms per basin, ordered by agreement within each panel
top <- storms %>% group_by(basin) %>%
  slice_max(n_mod34, n = top_n, with_ties = FALSE) %>% ungroup() %>%
  inner_join(basins, by = 'basin') %>%
  mutate(name = factor(name, levels = basins$name)) %>%
  arrange(name, pct) %>%
  mutate(storm = factor(STORM_ID, levels = STORM_ID))
lo <- 0  # left end of the axis in panel b

# ---- plot ----

# plot style: classic theme, Avenir 11 pt, thin axes, no grid
theme_fig <- theme_classic(base_size = 11, base_family = 'Avenir') +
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
        plot.margin = margin(5.5, 15, 5.5, 5.5))

vmax <- max(storms$n_mod34)

# fill by the number of ADM2 at 34 kt, shared by both panels
fill_scale <- scale_fill_gradientn(
  colours = c('#ebe3f6', '#cbb8e8', '#a78ad7', '#8059c2', '#57309f',
              '#2b0a62'),
  transform = scales::new_transform('pn', function(x) sqrt(x - 1),
                                    function(y) y^2 + 1),
  limits = c(1, vmax), breaks = c(1, 100, 500, 1000),
  name = 'ADM2 with modelled winds\nof 34 knots or more')

# a: one dot per storm against the number of ADM2 at 34 kt, all basins
p_all <- ggplot(filter(storms, n_mod34 >= 1), aes(n_mod34, pct)) +
  geom_point(aes(fill = n_mod34), shape = 21, size = 1.8, stroke = 0.2,
             colour = 'black', alpha = 0.8) +
  geom_smooth(method = 'loess', formula = y ~ x, se = FALSE,
              colour = 'black', linewidth = 0.4) +
  fill_scale + guides(fill = 'none') +
  scale_x_continuous(trans = scales::pseudo_log_trans(base = 10),
                     breaks = c(1, 10, 100, 1000)) +
  labs(x = 'ADM2 at 34 knots or more',
       y = 'Percent of ADM2\nin the same band') +
  theme_fig

# b: the largest storms of each basin, one dot per storm
p_dots <- ggplot(top, aes(pct, storm)) +
  geom_segment(aes(x = lo, xend = 100, yend = storm), colour = 'grey85',
               linewidth = 0.25) +
  geom_point(aes(fill = n_mod34), shape = 21, size = 3, stroke = 0.3,
             colour = 'black') +
  facet_wrap(~ name, ncol = 3, scales = 'free_y') +
  scale_y_discrete(labels = setNames(top$STORM_NAME, top$STORM_ID)) +
  scale_x_continuous(limits = c(lo - 2, 102), breaks = c(0, 50, 100),
                     labels = scales::label_percent(scale = 1)) +
  fill_scale +
  guides(fill = guide_colourbar(
    title.position = 'top', direction = 'horizontal',
    theme = theme(legend.key.width = unit(5, 'cm'),
                  legend.key.height = unit(0.25, 'cm')))) +
  labs(x = 'Percent of ADM2 in the same band', y = NULL) +
  theme_fig +
  theme(legend.position = 'inside', legend.position.inside = c(0.84, 0.25),
        legend.text = element_text(family = 'Avenir', size = 11),
        legend.title = element_text(family = 'Avenir', size = 11),
        legend.key = element_blank())

# the scatter is not aligned with the panels below, so its label stays close
p_radii <- wrap_elements(full = p_all) / p_dots +
  plot_layout(heights = c(1, 2.3))
dir.create(out, showWarnings = FALSE, recursive = TRUE)
ggsave(paste0(out, '/fig_radii_agreement.png'), p_radii, width = 9,
       height = 9, dpi = 300, bg = 'white')
