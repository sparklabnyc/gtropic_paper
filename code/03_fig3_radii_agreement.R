
# Agreement of modelled wind with IBTrACS wind radii: percent of the ADM2 within
# 500 km of a storm's track in the same band, histograms (Fig 3) and dots (S1).

library(gtropic)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

# ---- settings (edit here) ----

top_n <- 10               # storms shown per basin, most ADM2 at 34 kt
diamond_w <- 3.6          # half width of a diamond, in percent
diamond_h <- 0.19         # half height of a diamond, in storm rows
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
    g <- gtropic_data(date_range = c(y, y),
                      tables = c('wind', 'zero_pairs', 'storm_metadata'),
                      confirm = FALSE, quiet = TRUE)
    w <- as.data.frame(g$wind)
    z <- as.data.frame(g$zero_pairs)
    sm <- as.data.frame(g$storm_metadata) %>%
      transmute(STORM_ID, STORM_NAME, season = y,
                basin = recode(substr(USA_ATCF_ID, 1, 2), CP = 'EP'))

    keep <- w %>% group_by(STORM_ID) %>%
      summarise(has_radii = any(!is.na(WIND_RADII_VMAX_SUST_MS))) %>%
      filter(has_radii) %>% pull(STORM_ID)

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

    size <- wk %>% group_by(STORM_ID) %>%
      summarise(n_mod34 = sum(mod_band > 0), n_radii34 = sum(radii_band > 0))

    near <- wk %>% filter(STORM_DIST_KM <= reach_km) %>%
      group_by(STORM_ID) %>%
      summarise(n_wind = n(), n_disagree = sum(mod_band != radii_band))
    zero <- z %>% filter(STORM_ID %in% keep, STORM_DIST_KM <= reach_km) %>%
      count(STORM_ID, name = 'n_zero')

    storms[[as.character(y)]] <- size %>%
      left_join(near, by = 'STORM_ID') %>% left_join(zero, by = 'STORM_ID') %>%
      left_join(sm, by = 'STORM_ID')
    cat(y, 'storms', nrow(size), '\n')
  }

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

top <- storms %>% group_by(basin) %>%
  slice_max(n_mod34, n = top_n, with_ties = FALSE) %>% ungroup() %>%
  inner_join(basins, by = 'basin') %>%
  mutate(name = factor(name, levels = basins$name)) %>%
  arrange(name, pct) %>%
  mutate(storm = factor(STORM_ID, levels = STORM_ID))
lo <- 0  # left end of the axis in panel b

# ---- plot ----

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
        plot.margin = margin(5.5, 24, 5.5, 5.5))

vmax <- max(storms$n_mod34)

fill_scale <- scale_fill_gradientn(
  colours = c('#ebe3f6', '#cbb8e8', '#a78ad7', '#8059c2', '#57309f',
              '#2b0a62'),
  transform = scales::new_transform('pn', function(x) sqrt(x - 1),
                                    function(y) y^2 + 1),
  limits = c(1, vmax), breaks = c(1, 100, 500, 1000),
  name = 'ADM2 with modelled winds\nof 34 knots or more')

panels <- list()
hists <- list()
for (b in basins$basin) {
  sb <- filter(storms, basin == b)     # every storm of the basin
  tb <- filter(top, basin == b)        # its largest storms
  med <- median(sb$pct)                # the median reported in the text
  ttl <- paste0(letters[match(b, basins$basin)], '  ',
                basins$name[basins$basin == b])

  hists[[b]] <- ggplot(sb, aes(pct)) +
    geom_histogram(binwidth = 5, boundary = 0, fill = 'grey70',
                   colour = 'white', linewidth = 0.2) +
    geom_vline(xintercept = med, linetype = 2, colour = 'black',
               linewidth = 0.4) +
    annotate('text', x = med, y = Inf, label = sprintf('%.1f%%', med),
             hjust = 1.15, vjust = 1.4, size = 11 / .pt, family = 'Avenir') +
    scale_x_continuous(breaks = c(0, 50, 100),
                       labels = scales::label_percent(scale = 1),
                       guide = guide_axis(cap = 'upper')) +
    coord_cartesian(xlim = c(lo - 2, 102)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.3))) +
    labs(title = ttl, x = 'Percent in the same band', y = 'Storms') +
    theme_fig +
    theme(plot.title = element_text(family = 'Avenir', size = 11, hjust = 0))

  tb <- tb %>% mutate(row = as.integer(droplevels(storm)))
  diamonds <- tb %>%
    reframe(x = pct + c(-1, 0, 1, 0) * diamond_w,
            y = row + c(0, 1, 0, -1) * diamond_h, .by = c(STORM_ID, n_mod34))
  panels[[b]] <- ggplot(tb) +
    geom_segment(aes(x = lo, xend = 100, y = row, yend = row),
                 colour = 'grey85', linewidth = 0.25) +
    geom_polygon(data = diamonds, aes(x, y, group = STORM_ID, fill = n_mod34),
                 colour = 'black', linewidth = 0.3) +
    scale_y_continuous(breaks = tb$row, labels = tb$STORM_NAME,
                       limits = c(0.5, max(tb$row) + 0.5),
                       expand = expansion(0)) +
    scale_x_continuous(limits = c(lo - 2, 102), breaks = c(0, 50, 100),
                       labels = scales::label_percent(scale = 1),
                       guide = guide_axis(cap = 'upper')) +
    fill_scale + guides(fill = 'none') +
    labs(title = ttl, x = if (b %in% c('WP', 'IO', 'SH'))
           'Percent in the same band' else NULL, y = NULL) +
    theme_fig +
    theme(plot.title = element_text(family = 'Avenir', size = 11, hjust = 0))
}

p_bar <- ggplot(tb, aes(pct, storm, fill = n_mod34)) + geom_point() +
  fill_scale +
  guides(fill = guide_colourbar(
    title.position = 'top', direction = 'horizontal',
    theme = theme(legend.key.width = unit(5, 'cm'),
                  legend.key.height = unit(0.25, 'cm')))) +
  theme_void(base_size = 11, base_family = 'Avenir') +
  theme(legend.position = 'bottom', legend.key = element_blank(),
        legend.title = element_text(family = 'Avenir', size = 11),
        legend.text = element_text(family = 'Avenir', size = 11))
bar_el <- wrap_elements(full = cowplot::get_legend(p_bar))

p_radii <- wrap_plots(panels[['AL']], panels[['EP']], panels[['WP']],
                      panels[['IO']], panels[['SH']], bar_el, ncol = 3)
p_hist <- wrap_plots(hists[['AL']], hists[['EP']], hists[['WP']],
                     hists[['IO']], hists[['SH']], ncol = 3)
dir.create(out, showWarnings = FALSE, recursive = TRUE)
ggsave(paste0(out, '/fig3_radii_agreement.png'), p_hist, width = 9,
       height = 4.6, dpi = 300, bg = 'white')
ggsave(paste0(out, '/figS1_radii_storms.png'), p_radii, width = 9,
       height = 6.6, dpi = 300, bg = 'white')
