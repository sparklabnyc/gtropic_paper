# Schematic of the G-TROPIC pipeline: source data, backend, Dataverse dataset
# and the gtropic R package. Positions are in inches on a 9 x 8 page.

library(dplyr)
library(ggplot2)

# ---- settings (edit here) ----

out <- 'output'           # figure folder
fig_w <- 9                # figure width in inches
fig_h <- 8                # figure height in inches
fill_stage <- 'grey95'    # fill of the wide stage boxes
iy <- 7.30                # centre height of the source icons

# ---- source data: one row per source, with how often it is updated ----

sources <- tribble(
  ~x,   ~label,                                    ~update,
  0.92, 'geoBoundaries\nADM2 unit\nboundaries',
  'One fixed set\nfor all years',
  2.71, 'GHS-POP\npopulation\ngrid',
  'Fixed release,\nfive-year epochs',
  4.50, 'IBTrACS\nstorm tracks\nand intensity',
  'Updated three\ntimes a week',
  6.29, 'ERA5-Land\nhourly\nprecipitation',
  'Updated daily,\nfive days behind',
  8.08, 'Groundsource\nflood polygons\nfrom news reports',
  'Fixed release,\n2000 to Jan 2026'
)

# ---- boxes: one row per box, corners in inches ----

boxes <- tribble(
  ~xmin, ~xmax, ~ymin, ~ymax, ~fill,      ~label,
  0.10,  1.74,  5.75,  7.65,  'white',    '',
  1.89,  3.53,  5.75,  7.65,  'white',    '',
  3.68,  5.32,  5.75,  7.65,  'white',    '',
  5.47,  7.11,  5.75,  7.65,  'white',    '',
  7.26,  8.90,  5.75,  7.65,  'white',    '',
  0.10,  8.90,  3.65,  5.40,  fill_stage, '',
  0.25,  3.53,  3.80,  4.90,  'white',
  'Population-weighted centroid\nof each ADM2 unit and year',
  3.68,  5.32,  3.80,  4.90,  'white',
  'Distance to\nstorm track and\nmodeled wind',
  5.47,  7.11,  3.80,  4.90,  'white',
  'Daily\nprecipitation\nper ADM2 unit',
  7.26,  8.75,  3.80,  4.90,  'white',
  'Flood polygons\noverlaid on\nADM2 units',
  0.10,  8.90,  2.35,  3.30,  fill_stage,
  paste0('G-TROPIC dataset on Harvard Dataverse\n',
         'Historical dataset (1980 to the last complete year) and ',
         'current-year dataset (updated weekly)\n',
         'Versioned Parquet tables with a machine-readable codebook'),
  0.10,  8.90,  1.05,  2.00,  fill_stage,
  paste0('gtropic R package\n',
         'gtropic_data() retrieves, filters, and links the tables to each ',
         'storm; gtropic_plot() maps them\n',
         'A saved manifest replays any retrieval exactly'),
  0.10,  8.90,  0.10,  0.70,  'white',
  paste0('Exposure of each ADM2 unit to each storm: distance, wind, ',
         'precipitation, flood, and population')
) %>%
  mutate(x = (xmin + xmax) / 2, y = (ymin + ymax) / 2,
         # text in the full-width boxes moves right to clear the icon
         x = if_else(xmax - xmin > 8, 4.80, x))

# ---- loose text: stage titles that sit outside or on top of a box ----

titles <- tribble(
  ~x,   ~y,   ~label,
  0.10, 7.85, 'Source data',
  0.25, 5.15,
  paste0('Backend pipeline, rebuilt every week in a fixed software ',
         'environment (Docker and renv)')
)

# ---- arrows: one row per arrow, pointing down the page ----

arrows <- tribble(
  ~x,   ~y,   ~yend,
  0.92, 5.73, 5.43,
  2.71, 5.73, 5.43,
  4.50, 5.73, 5.43,
  6.29, 5.73, 5.43,
  8.08, 5.73, 5.43,
  4.50, 3.63, 3.33,
  4.50, 2.33, 2.03,
  4.50, 1.03, 0.73
)

# ---- icons: small line drawings, one block per icon ----

ang <- tibble(a = seq(0, 2 * pi, length.out = 73))  # angles for round shapes

# boundaries: an outline split into four units that meet at one point
units_outline <- tibble(
  x = 0.92 + c(-0.32, -0.22, 0.02, 0.30, 0.33, 0.10, -0.15),
  y = iy + c(-0.12, 0.18, 0.22, 0.12, -0.10, -0.22, -0.20))
units_lines <- tibble(x = 0.92, y = iy - 0.02,
                      xend = 0.92 + c(0.02, -0.32, 0.33, 0.10),
                      yend = iy + c(0.22, -0.12, -0.10, -0.22))

# population: a grid of cells, darker where more people live
pop_grid <- tibble(col = rep(1:4, times = 3), row = rep(1:3, each = 4),
                   shade = c('grey95', 'grey80', 'grey90', 'grey95',
                             'grey80', 'grey30', 'grey55', 'grey90',
                             'grey95', 'grey70', 'grey85', 'grey95')) %>%
  mutate(x = 2.71 + (col - 2.5) * 0.15, y = iy + (row - 2) * 0.15)

# storm tracks: the cyclone symbol, an eye with two spiral arms
eye <- ang %>% mutate(x = 4.50 + 0.09 * cos(a), y = iy + 0.09 * sin(a))
arms <- tibble(t = rep(seq(0, 1, length.out = 30), times = 2),
               arm = rep(1:2, each = 30)) %>%
  mutate(a = (arm - 1) * pi + pi / 3 + 2 * t, r = 0.09 + 0.15 * t,
         x = 4.50 + r * cos(a), y = iy + r * sin(a))

# precipitation: a cloud of three circles on a flat base, with rain below
cloud <- tibble(part = 1:3, cx = 6.29 + c(-0.13, 0.02, 0.16),
                cy = iy + c(0.06, 0.13, 0.06), r = c(0.11, 0.15, 0.10)) %>%
  cross_join(ang)
rain <- tibble(x = 6.29 + c(-0.10, 0.03, 0.16), y = iy - 0.12) %>%
  mutate(xend = x - 0.04, yend = iy - 0.24)

# flood: three wavy lines
waves <- tibble(s = rep(seq(-0.3, 0.3, length.out = 61), times = 3),
                line = rep(1:3, each = 61)) %>%
  mutate(x = 8.08 + s, y = iy + (line - 2) * 0.13 + 0.035 * sin(s * 10 * pi))

# dataset: a cylinder, the usual drawing of a database
drum_top <- ang %>% mutate(x = 0.70 + 0.26 * cos(a), y = 3.025 + 0.07 * sin(a))
drum_low <- tibble(level = rep(c(2.825, 2.625), each = 37),
                   a = rep(seq(pi, 2 * pi, length.out = 37), times = 2)) %>%
  mutate(x = 0.70 + 0.26 * cos(a), y = level + 0.07 * sin(a))
drum_sides <- tibble(x = c(0.44, 0.96), y = 2.625, yend = 3.025)

# package: a hexagon, the usual shape of an R package logo
hex <- tibble(a = pi / 6 + (0:5) * pi / 3) %>%
  mutate(x = 0.70 + 0.36 * cos(a), y = 1.525 + 0.36 * sin(a))

# output: a small table with a shaded header row
table_lines <- tibble(x = c(0.45, 0.45, 0.62, 0.78),
                      xend = c(0.95, 0.95, 0.62, 0.78),
                      y = c(0.35, 0.46, 0.24, 0.24),
                      yend = c(0.35, 0.46, 0.56, 0.56))

# ---- draw boxes, text and arrows ----

p <- ggplot() +
  geom_rect(data = boxes, aes(xmin = xmin, xmax = xmax, ymin = ymin,
                              ymax = ymax, fill = fill),
            colour = 'black', linewidth = 0.4) +
  scale_fill_identity() +
  geom_text(data = boxes, aes(x = x, y = y, label = label),
            size = 11 / .pt, family = 'Avenir', lineheight = 1) +
  geom_text(data = sources, aes(x = x, y = 6.66, label = label),
            size = 11 / .pt, family = 'Avenir', lineheight = 1) +
  geom_text(data = sources, aes(x = x, y = 6.02, label = update),
            size = 11 / .pt, family = 'Avenir', lineheight = 1) +
  geom_text(data = titles, aes(x = x, y = y, label = label), hjust = 0,
            size = 11 / .pt, family = 'Avenir') +
  geom_segment(data = arrows, aes(x = x, xend = x, y = y, yend = yend),
               linewidth = 0.4,
               arrow = arrow(length = unit(0.08, 'in'), type = 'closed'))

# ---- add the source icons ----

p <- p +
  geom_polygon(data = units_outline, aes(x = x, y = y), fill = 'white',
               colour = 'black', linewidth = 0.4) +
  geom_segment(data = units_lines, aes(x = x, y = y, xend = xend,
                                       yend = yend), linewidth = 0.4) +
  geom_tile(data = pop_grid, aes(x = x, y = y, fill = shade), width = 0.15,
            height = 0.15, colour = 'black', linewidth = 0.25) +
  geom_path(data = eye, aes(x = x, y = y), linewidth = 0.6) +
  geom_path(data = arms, aes(x = x, y = y, group = arm), linewidth = 0.6) +
  # the cloud is drawn in black, then again slightly smaller in white
  geom_polygon(data = cloud, aes(x = cx + (r + 0.016) * cos(a),
                                 y = cy + (r + 0.016) * sin(a),
                                 group = part), fill = 'black') +
  annotate('rect', xmin = 6.16, xmax = 6.45, ymin = iy - 0.066,
           ymax = iy + 0.06, fill = 'black') +
  geom_polygon(data = cloud, aes(x = cx + r * cos(a), y = cy + r * sin(a),
                                 group = part), fill = 'white') +
  annotate('rect', xmin = 6.16, xmax = 6.45, ymin = iy - 0.05,
           ymax = iy + 0.06, fill = 'white') +
  geom_segment(data = rain, aes(x = x, y = y, xend = xend, yend = yend),
               linewidth = 0.4) +
  geom_path(data = waves, aes(x = x, y = y, group = line), linewidth = 0.4)

# ---- add the dataset, package and output icons ----

p <- p +
  geom_polygon(data = drum_top, aes(x = x, y = y), fill = 'white',
               colour = 'black', linewidth = 0.4) +
  geom_path(data = drum_low, aes(x = x, y = y, group = level),
            linewidth = 0.4) +
  geom_segment(data = drum_sides, aes(x = x, xend = x, y = y, yend = yend),
               linewidth = 0.4) +
  geom_polygon(data = hex, aes(x = x, y = y), fill = 'white',
               colour = 'black', linewidth = 0.4) +
  annotate('text', x = 0.70, y = 1.525, label = 'R', size = 11 / .pt,
           family = 'Avenir') +
  annotate('rect', xmin = 0.45, xmax = 0.95, ymin = 0.24, ymax = 0.56,
           fill = 'white', colour = 'black', linewidth = 0.4) +
  annotate('rect', xmin = 0.45, xmax = 0.95, ymin = 0.46, ymax = 0.56,
           fill = 'grey80', colour = 'black', linewidth = 0.4) +
  geom_segment(data = table_lines, aes(x = x, xend = xend, y = y,
                                       yend = yend), linewidth = 0.25) +
  coord_fixed(xlim = c(0, fig_w), ylim = c(0, fig_h), expand = FALSE) +
  theme_void(base_size = 11, base_family = 'Avenir') +
  theme(plot.margin = margin(0, 0, 0, 0))

# ---- save ----

dir.create(out, showWarnings = FALSE, recursive = TRUE)
ggsave(paste0(out, '/fig_schematic.png'), p, width = fig_w, height = fig_h,
       dpi = 300)
