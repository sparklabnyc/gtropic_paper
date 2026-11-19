
# Agreement between modelled wind and IBTrACS wind radii, by basin and storm.

library(gtropic)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

# ---- settings (edit here) ----

metric <- 'fixed'         # agreement shown: 'fixed', 'frame' or 'strict'
top_n <- 20               # storms shown per basin, most ADM2 at 34 kt
years <- 2002:2025        # radii are unreported before 2002
frame_km <- 500           # frame: ADM2 within this distance of the track
fixed_km <- 250           # fixed set: ADM2 within this distance of a track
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
  frames <- list()   # frame and strict summaries, one table per year
  pairs <- list()    # ADM2-storm pairs in a band, one table per year
  near <- list()     # ADM2 near any track of a basin, one table per year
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

    # below-threshold pairs agree by definition, so only count them
    zf <- z %>% filter(STORM_ID %in% keep, STORM_DIST_KM <= frame_km) %>%
      count(STORM_ID, name = 'n_zero')

    # frame: every ADM2 within frame_km of the track
    frame <- wk %>% filter(STORM_DIST_KM <= frame_km) %>%
      group_by(STORM_ID) %>%
      summarise(n_wind = n(), n_wind_agree = sum(mod_band == radii_band)) %>%
      full_join(zf, by = 'STORM_ID') %>%
      mutate(across(c(n_wind, n_wind_agree, n_zero), ~ coalesce(.x, 0L)),
             n_frame = n_wind + n_zero,
             pct_frame = 100 * (n_wind_agree + n_zero) / n_frame)

    # pairs in a band under either method
    p <- wk %>% filter(mod_band > 0 | radii_band > 0) %>%
      select(ADM2_ID, STORM_ID, mod_band, radii_band)

    # strict: only ADM2 in a band under either method
    strict <- p %>% group_by(STORM_ID) %>%
      summarise(n_strict = n(), n_mod34 = sum(mod_band > 0),
                n_radii34 = sum(radii_band > 0),
                mod_higher = sum(mod_band > radii_band),
                radii_higher = sum(radii_band > mod_band),
                pct_strict = 100 * sum(mod_band == radii_band) / n())

    # ADM2 near any track of each basin, for the fixed set
    near[[as.character(y)]] <- bind_rows(
      select(filter(wk, STORM_DIST_KM <= fixed_km), ADM2_ID, STORM_ID),
      select(filter(z, STORM_ID %in% keep, STORM_DIST_KM <= fixed_km),
             ADM2_ID, STORM_ID)) %>%
      inner_join(sm, by = 'STORM_ID') %>% distinct(ADM2_ID, basin)

    # keep this year's summaries and pairs
    frames[[as.character(y)]] <- frame %>%
      left_join(strict, by = 'STORM_ID') %>% left_join(sm, by = 'STORM_ID')
    pairs[[as.character(y)]] <- p
    cat(y, 'storms', nrow(frame), 'frame ADM2', sum(frame$n_frame),
        'pairs', nrow(p), '\n')
  }
  frames <- bind_rows(frames)
  pairs <- bind_rows(pairs)

  # fixed set: ADM2 near any track of the basin, the same for every storm
  near <- bind_rows(near) %>% distinct(ADM2_ID, basin)
  n_fixed <- count(near, basin, name = 'n_fixed')

  # fixed: disagreeing pairs inside the basin's set, over the set size
  disagree <- pairs %>% inner_join(select(frames, STORM_ID, basin),
                                   by = 'STORM_ID') %>%
    semi_join(near, by = c('ADM2_ID', 'basin')) %>%
    group_by(STORM_ID) %>%
    summarise(n_disagree = sum(mod_band != radii_band))
  storms <- frames %>% left_join(n_fixed, by = 'basin') %>%
    left_join(disagree, by = 'STORM_ID') %>%
    mutate(n_disagree = coalesce(n_disagree, 0L),
           pct_fixed = 100 * (n_fixed - n_disagree) / n_fixed)
  saveRDS(storms, file_storms)
} else {
  storms <- readRDS(file_storms)
}

# ---- storms and numbers shown ----

basins <- tibble(basin = c('AL', 'EP', 'WP', 'IO', 'SH'),
                 name = c('North Atlantic', 'Eastern and Central North Pacific',
                          'Western North Pacific', 'North Indian Ocean',
                          'Southern Hemisphere'))
storms <- storms %>% filter(basin %in% basins$basin) %>%
  mutate(pct = .data[[paste0('pct_', metric)]])  # the chosen agreement

# panel titles with the number of storms in each basin
basins <- basins %>% left_join(count(storms, basin), by = 'basin') %>%
  mutate(label = factor(paste0(name, ' (n = ', n, ' storms)'),
                        levels = paste0(name, ' (n = ', n, ' storms)')))

# top storms per basin, ordered by agreement within each panel
top <- storms %>% group_by(basin) %>%
  slice_max(n_mod34, n = top_n, with_ties = FALSE) %>% ungroup() %>%
  left_join(select(basins, basin, label), by = 'basin') %>%
  arrange(label, pct) %>%
  mutate(storm = factor(STORM_ID, levels = STORM_ID))
lo <- if_else(min(top$pct) < 40, 0, 60)  # cut the axis only if nothing is low
vmax <- max(storms$n_mod34)

# ---- notes shown in the empty sixth panel ----

pct_all <- tibble(
  fixed = 100 * (sum(storms$n_fixed) - sum(storms$n_disagree)) /
    sum(storms$n_fixed),
  frame = 100 * sum(storms$n_wind_agree + storms$n_zero) /
    sum(storms$n_frame),
  strict = 100 * sum(storms$n_strict - storms$mod_higher -
                       storms$radii_higher) / sum(storms$n_strict))
notes <- paste0(
  format(nrow(storms), big.mark = ','), ' storms, ', min(years), '-',
  max(years), '\n\n',
  sprintf('Fixed basin study set: %.1f%% agree\n', pct_all$fixed),
  sprintf('Within %d km of track: %.1f%% agree\n', frame_km, pct_all$frame),
  sprintf('ADM2 in a band by either: %.1f%% agree\n\n', pct_all$strict),
  'Bands are <34, 34-49, 50-63 and 64+ knots.\n',
  'Radii are unreported before 2002.')

# ---- plot ----

x_label <- c(fixed = "Percent of the basin's fixed ADM2 set in the same band",
             frame = 'Percent of ADM2 near the track in the same band',
             strict = 'Percent of ADM2 in a band by either method, same band')

# one dot per storm, coloured by the number of ADM2 at 34 kt
p_dots <- ggplot(top, aes(pct, storm)) +
  geom_segment(aes(x = lo, xend = 100, yend = storm), colour = 'grey85',
               linewidth = 0.25) +
  geom_point(aes(fill = n_mod34), shape = 21, size = 3, stroke = 0.3,
             colour = 'black') +
  facet_wrap(~ label, ncol = 3, scales = 'free_y') +
  scale_y_discrete(labels = setNames(top$STORM_NAME, top$STORM_ID)) +
  scale_x_continuous(limits = c(lo - 3, 103), breaks = seq(lo, 100, 20),
                     labels = scales::label_percent(scale = 1)) +
  scale_fill_gradientn(colours = c('#cde2fb', '#9ec5f4', '#6da7ec', '#3987e5',
                                   '#1c5cab', '#0d366b'),
                       transform = scales::new_transform(
                         'pn', function(x) sqrt(x - 1), function(y) y^2 + 1),
                       limits = c(1, vmax),
                       breaks = c(1, 50, 200, 500, 1000, vmax),
                       name = 'Number of ADM2 at 34 knots or more (model)') +
  guides(fill = guide_colourbar(title.position = 'top',
                                direction = 'horizontal',
                                theme = theme(legend.key.width = unit(9, 'cm')
                                              ))) +
  labs(x = x_label[[metric]], y = NULL) +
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
        legend.position = 'inside', legend.position.inside = c(0.84, 0.30),
        legend.key = element_blank())

# put the notes under the colourbar in the sixth panel
p_notes <- ggplot() + annotate('text', x = 0, y = 1, label = notes, hjust = 0,
                               vjust = 1, size = 11 / .pt, family = 'Avenir',
                               lineheight = 1.2) +
  xlim(0, 1) + ylim(0, 1) + theme_void()
p_radii <- p_dots + inset_element(p_notes, left = 0.68, bottom = 0.03,
                                  right = 1, top = 0.24)
ggsave(paste0(out, '/fig_radii_agreement.png'), p_radii, width = 16,
       height = 12, dpi = 300, bg = 'white')
