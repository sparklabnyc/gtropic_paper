
# Two case storms in wind, precipitation and flood.

library(gtropic)
library(dplyr)
library(sf)
library(ggplot2)
library(ggnewscale)
library(patchwork)

# ---- settings (edit here) ----

wind_kts <- c(34, 64)         # wind thresholds of the outlines
case_rows <- c('Hurricane Helene', 'Hurricane Patricia')  # row labels
case_storms <- c('Helene-2024', 'Patricia-2015')    # as 'Name-YYYY'
case_extents <- list(c(-98, -69.5, 17.5, 43.5),        # lon min, max, lat min, max
                     c(-108, -83, 7, 29.25))
frame_km <- 500               # case frame: ADM2 centroid within this of track
scale_km <- 500                # length of the scale bar
prep <- 'output/prep'         # data folder
prep_years <- '1980_2025'     # year range in the prep file names
out <- 'output'               # figure folder

# ---- setup ----

eqearth <- '+proj=eqearth'  # for the wind outlines
blue <- c('#cde2fb', '#9ec5f4', '#6da7ec', '#3987e5', '#1c5cab', '#0d366b')
green <- c('#e4f1e8', '#b9ddc4', '#83c39b', '#4ba277', '#227d5c', '#0c5240')
purple <- c('#ece7f3', '#cfc3e3', '#ad99cf', '#8a6bb5', '#6a4696', '#472a6b')
case_ramps <- list(blue, green, purple)
case_cols <- c('max_wind_ms', 'rain_mm', 'flood_prop_pop')
case_names <- c('Maximum sustained wind (m/s)', 'Precipitation (mm)',
                'Proportion of population flooded')
ring_cols <- c('34' = '#c2410c', '64' = '#1a1a1a')  # wind outlines in cases
land_col <- '#e0ded7'
zero_col <- '#bcc1c6'     # framed unit with none of the exposure
pairs <- readRDS(paste0(prep, '/pairs_', prep_years, '.rds'))
storms <- readRDS(paste0(prep, '/storms_', prep_years, '.rds'))
tracks <- readRDS(paste0(prep, '/tracks_', prep_years, '.rds'))
geometry <- readRDS(paste0(prep, '/geometry_', prep_years, '.rds'))
land <- rnaturalearth::ne_countries(scale = 'medium', returnclass = 'sf') %>%
  st_geometry()

# plot style: void theme, Avenir 11 pt, plain black text, bottom legend
theme_map <- theme_void(base_size = 11, base_family = 'Avenir') +
  theme(text = element_text(family = 'Avenir', size = 11, face = 'plain',
                            colour = 'black'),
        legend.position = 'bottom', legend.justification = 'center',
        legend.title = element_text(hjust = 0.5),
        legend.key = element_blank(), plot.margin = margin(4, 4, 4, 4),
        plot.tag = element_text(family = 'Avenir', size = 11, hjust = 0,
                                vjust = 1))

# thin colour bars, 5 cm long, as in the other figures
bar <- theme(legend.key.width = unit(5, 'cm'),
             legend.key.height = unit(0.25, 'cm'))

# ---- case storms: data for the three hazards ----

cs <- list()
for (i in seq_along(case_storms)) {
  sid <- storms$STORM_ID[storms$STORM_NAME == case_storms[i]]
  # every ADM2 linked to the storm, and the framed ones near the track
  sp <- pairs %>% filter(STORM_ID == sid) %>%
    mutate(max_wind_ms = coalesce(max_wind_ms, 0))
  fr <- sp %>% filter(dist_km <= frame_km)
  cs[[i]] <- list(sp = sp, fr = fr,
                  track = tracks %>% filter(STORM_ID == sid) %>%
                    arrange(ISO_TIME))
}

# colour scales shared by both storms, so a colour means the same in each
wind_max <- max(sapply(cs, function(x) max(x$sp$max_wind_ms)))
rain_max <- max(sapply(cs, function(x) max(x$sp$rain_mm)))
case_limits <- list(c(0, wind_max), c(0, rain_max), c(0, 1))
case_breaks <- list(c(10, 20, 30, 40, wind_max),
                    c(130, 260, 390, rain_max), c(0.25, 0.5, 0.75, 1))
case_labels <- list(c(10, 20, 30, 40, round(wind_max)),
                    c(130, 260, 390, round(rain_max)),
                    c(0.25, 0.5, 0.75, 1))
cat('shared scales: wind 0 to', round(wind_max, 1), 'm/s, rain 0 to',
    round(rain_max), 'mm\n')

# ---- case storms: one row of three maps each, wind, rain and flood ----

# key to the wind outlines and the track, drawn apart for the bottom line
key <- tibble(x = 1:3, y = 1, what = factor(
  c('Winds ≥34 knots', 'Winds ≥64 knots', 'Storm track'),
  levels = c('Winds ≥34 knots', 'Winds ≥64 knots', 'Storm track')))
p_key <- ggplot(key, aes(x, y, colour = what, linewidth = what)) +
  geom_path(aes(group = what)) +
  scale_colour_manual(values = c(ring_cols[['34']], ring_cols[['64']],
                                 'black'), name = NULL) +
  scale_linewidth_manual(values = c(0.9, 0.9, 1.4) / .pt, name = NULL) +
  theme_map + theme(legend.position = 'right',
                    legend.key.width = unit(0.8, 'cm'),
                    legend.margin = margin(0, 0, 0, 0),
                    legend.box.margin = margin(0, 0, 0, 0))
key_el <- wrap_elements(full = cowplot::get_legend(p_key))

p_cases <- list()   # six panels, row by row
legends <- list()   # one colour bar for each column
for (i in seq_along(case_storms)) {
  ext <- case_extents[[i]]
  fr <- cs[[i]]$fr
  track <- cs[[i]]$track

  # outline of the ADM2 that reached each wind threshold
  rings <- list()
  for (kt in wind_kts) {
    ids <- cs[[i]]$sp$ADM2_ID[cs[[i]]$sp$max_wind_ms >=
                                round(kt * 0.5144, 4)]
    # buffer out and back in (3 km) so slivers between ADM2 do not show
    rings[[as.character(kt)]] <- geometry %>% filter(ADM2_ID %in% ids) %>%
      st_transform(eqearth) %>% st_buffer(3000) %>% st_union() %>%
      st_buffer(-3000) %>% st_transform(4326) %>% st_sf(geometry = .)
  }

  for (j in seq_along(case_cols)) {
    # framed ADM2 with a value, split into none and some
    sel <- geometry %>% inner_join(fr, by = 'ADM2_ID') %>%
      mutate(value = .data[[case_cols[j]]])
    p <- ggplot() +
      geom_sf(data = land, fill = land_col, colour = NA) +
      geom_sf(data = filter(sel, value <= 0), aes(fill = 'none'),
              colour = 'white', linewidth = 0.08) +
      scale_fill_manual(values = c(none = zero_col), limits = 'none',
                        labels = '0', drop = FALSE, name = NULL,
                        guide = if (j == 1) guide_legend(order = 1) else 'none') +
      new_scale_fill() +
      geom_sf(data = filter(sel, value > 0), aes(fill = value),
              colour = 'white', linewidth = 0.08) +
      scale_fill_gradientn(colours = case_ramps[[j]],
                           limits = case_limits[[j]],
                           breaks = case_breaks[[j]], labels = case_labels[[j]],
                           name = case_names[j],
                           guide = guide_colourbar(
                             order = 2, title.position = 'top',
                             theme = bar)) +
      geom_sf(data = rings[['34']], fill = NA, colour = ring_cols[['34']],
              linewidth = 0.9 / .pt) +
      geom_sf(data = rings[['64']], fill = NA, colour = ring_cols[['64']],
              linewidth = 0.9 / .pt) +
      # white casing keeps the track apart from the near-black 64 kt outline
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
      labs(tag = letters[(i - 1) * 3 + j]) + theme_map +
      theme(panel.background = element_rect(fill = '#eef2f6',
                                            colour = '#c9c7c0',
                                            linewidth = 0.6 / .pt),
            plot.tag.position = c(0.02, 0.98), plot.tag.location = 'panel',
            legend.box = 'horizontal', legend.box.just = 'bottom')
    # the colour bar of each column comes from the first storm, drawn apart
    if (i == 1) {
      legends[[j]] <- wrap_elements(full = cowplot::get_legend(p))
    }
    p <- p + theme(legend.position = 'none')
    p_cases[[length(p_cases) + 1]] <- p
  }
}

# ---- figure: the storms, with a label for each row ----

# a rotated row label for each storm, like a row title
row_label <- function(txt) {
  ggplot() + annotate('text', x = 0, y = 0, label = txt, angle = 90,
                      size = 11 / .pt, family = 'Avenir') + theme_void()
}

# the colour bars, the zero key and the outline key all on one line
legend_row <- wrap_plots(legends[[1]], legends[[2]], legends[[3]], key_el,
                         nrow = 1, widths = c(6.8, 5.8, 6.2, 4.6))

# rows of label and three maps, then the legend line
p_storms <- wrap_plots(wrap_plots(row_label(case_rows[1]), p_cases[[1]],
                                  p_cases[[2]], p_cases[[3]],
                                  row_label(case_rows[2]), p_cases[[4]],
                                  p_cases[[5]], p_cases[[6]], ncol = 4,
                                  widths = c(0.06, 1, 1, 1)),
                       legend_row, ncol = 1, heights = c(6.1, 0.8))
p <- p_storms
ggsave(paste0(out, '/fig2_case_storms.png'), p, width = 9, height = 7.3,
       dpi = 300, bg = 'white')
