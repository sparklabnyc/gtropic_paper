# Schematic of the G-TROPIC pipeline: sources, pipeline, dataset, package and
# maps of one storm. Positions are in inches on a 9 x 4.65 page.

library(dplyr)
library(sf)
library(ggplot2)
library(cowplot)

# ---- settings (edit here) ----

case_storm <- 'Helene-2024'           # example storm, as 'Name-YYYY'
case_extent <- c(-91, -75, 24.5, 37.5)   # lon min, max, lat min, max
frame_km <- 500               # maps show ADM2 units within this of the track
logo_file <- 'data/gtropic_logo.png'  # G-TROPIC logo
prep <- 'output/prep'         # data folder
prep_years <- '1980_2025'     # year range in the prep file names
out <- 'output'               # figure folder
fig_w <- 9                    # figure width in inches
fig_h <- 4.65                 # figure height in inches
map_in <- 1.1                 # width and height of each map in inches

# ---- setup ----

grey <- c('#3a3a3a', '#6e6e6e', '#a3a3a3', '#cfcfcf', '#ededed')
blue <- c('#cde2fb', '#9ec5f4', '#6da7ec', '#3987e5', '#1c5cab', '#0d366b')
green <- c('#e4f1e8', '#b9ddc4', '#83c39b', '#4ba277', '#227d5c', '#0c5240')
purple <- c('#ece7f3', '#cfc3e3', '#ad99cf', '#8a6bb5', '#6a4696', '#472a6b')
pairs <- readRDS(paste0(prep, '/pairs_', prep_years, '.rds'))
storms <- readRDS(paste0(prep, '/storms_', prep_years, '.rds'))
tracks <- readRDS(paste0(prep, '/tracks_', prep_years, '.rds'))
geometry <- readRDS(paste0(prep, '/geometry_', prep_years, '.rds'))
land <- rnaturalearth::ne_countries(scale = 'medium', returnclass = 'sf') %>%
  st_geometry()
logo <- grid::rasterGrob(png::readPNG(logo_file), interpolate = TRUE)

# ---- example storm: its track and the ADM2 units near the track ----

sid <- storms$STORM_ID[storms$STORM_NAME == case_storm]
track <- tracks %>% filter(STORM_ID == sid) %>% arrange(ISO_TIME)
units <- geometry %>%
  inner_join(pairs %>% filter(STORM_ID == sid, dist_km <= frame_km),
             by = 'ADM2_ID') %>%
  mutate(max_wind_ms = coalesce(max_wind_ms, 0),
         flood_prop_pop = coalesce(flood_prop_pop, 0))

# ---- maps: one per exposure metric, with the storm track on top ----

maps <- tribble(
  ~x,   ~y,   ~label,          ~column,          ~ramp,
  6.53, 2.18, 'Distance',      'dist_km',        grey,
  7.72, 2.18, 'Wind',          'max_wind_ms',    blue,
  6.53, 0.48, 'Precipitation', 'rain_mm',        green,
  7.72, 0.48, 'Flood',         'flood_prop_pop', purple
)

p_maps <- list()
for (i in seq_len(nrow(maps))) {
  p_maps[[i]] <- ggplot() +
    geom_sf(data = land, fill = 'grey93', colour = NA) +
    geom_sf(data = units, aes(fill = .data[[maps$column[i]]]), colour = NA) +
    scale_fill_gradientn(colours = maps$ramp[[i]]) +
    geom_path(data = track, aes(LON, LAT), linewidth = 0.4) +
    coord_sf(xlim = case_extent[1:2], ylim = case_extent[3:4],
             expand = FALSE) +
    theme_void(base_size = 11, base_family = 'Avenir') +
    theme(legend.position = 'none',
          panel.border = element_rect(colour = 'black', fill = NA,
                                      linewidth = 0.4))
}

# ---- boxes: one row per box, corners in inches ----

src_top <- 4.25 - (0:4) * 0.858   # top edge of the five source boxes
src_mid <- src_top - 0.359        # their centre height

boxes <- bind_rows(
  tibble(xmin = 0.10, xmax = 2.55, ymin = src_top - 0.718, ymax = src_top,
         label = c('geoBoundaries\nADM2 boundaries',
                   'GHS-POP\npopulation grid', 'IBTrACS\nstorm tracks',
                   'ERA5-Land\nprecipitation',
                   'Groundsource\nflood polygons')),
  tribble(
    ~xmin, ~xmax, ~ymin, ~ymax, ~label,
    3.05,  5.95,  3.40,  4.25,  'Backend pipeline\nrebuilt weekly',
    3.05,  5.95,  1.60,  3.08,  '',
    3.05,  5.95,  0.10,  1.28,
    'gtropic R package\nretrieves, links, and maps\nthe tables',
    6.45,  8.90,  0.10,  4.25,  '')
) %>%
  mutate(x = (xmin + xmax) / 2, y = (ymin + ymax) / 2)

# ---- loose text: labels that sit outside a box or beside a picture ----

titles <- bind_rows(
  tribble(
    ~x,    ~y,   ~hjust, ~label,
    0.10,  4.45, 0,      'Source data',
    4.50,  1.98, 0.5,
    'Dataset on Harvard Dataverse\nversioned Parquet tables',
    7.675, 3.98, 0.5,    'Exposure of each ADM2 unit'),
  tibble(x = maps$x + map_in / 2, y = maps$y + map_in + 0.13, hjust = 0.5,
         label = maps$label))

# ---- lines and arrows: the sources join one line that feeds the pipeline ----

lines <- bind_rows(
  tibble(x = 2.55, xend = 2.80, y = src_mid, yend = src_mid),
  tibble(x = 2.80, xend = 2.80, y = min(src_mid), yend = max(src_mid)))

arrows <- tribble(
  ~x,   ~xend, ~y,           ~yend,
  2.80, 3.03,  max(src_mid), max(src_mid),
  4.50, 4.50,  3.38,         3.10,
  4.50, 4.50,  1.58,         1.30,
  5.95, 6.43,  0.69,         0.69
)

# ---- draw boxes, text, lines and arrows ----

p <- ggplot() +
  geom_rect(data = boxes, aes(xmin = xmin, xmax = xmax, ymin = ymin,
                              ymax = ymax), fill = 'white',
            colour = 'black', linewidth = 0.4) +
  geom_text(data = boxes, aes(x = x, y = y, label = label),
            size = 11 / .pt, family = 'Avenir', lineheight = 1) +
  geom_text(data = titles, aes(x = x, y = y, label = label, hjust = hjust),
            size = 11 / .pt, family = 'Avenir', lineheight = 1) +
  geom_segment(data = lines, aes(x = x, xend = xend, y = y, yend = yend),
               linewidth = 0.4) +
  geom_segment(data = arrows, aes(x = x, xend = xend, y = y, yend = yend),
               linewidth = 0.4,
               arrow = arrow(length = unit(0.08, 'in'), type = 'closed')) +
  coord_fixed(xlim = c(0, fig_w), ylim = c(0, fig_h), expand = FALSE) +
  theme_void(base_size = 11, base_family = 'Avenir') +
  theme(plot.margin = margin(0, 0, 0, 0))

# ---- add the logo and the maps, placed as fractions of the page ----

p <- ggdraw(p) +
  draw_grob(logo, 3.50 / fig_w, 2.37 / fig_h, 2.00 / fig_w, 0.56 / fig_h)
for (i in seq_len(nrow(maps))) {
  p <- p + draw_plot(p_maps[[i]], maps$x[i] / fig_w, maps$y[i] / fig_h,
                     map_in / fig_w, map_in / fig_h)
}

# ---- save ----

dir.create(out, showWarnings = FALSE, recursive = TRUE)
ggsave(paste0(out, '/fig_schematic.png'), p, width = fig_w, height = fig_h,
       dpi = 300, bg = 'white')
