# Agreement between G-TROPIC and Global Flood Database (GFD) flood exposure:
# storms by year (a) and source (b), two mapped storms (c, d), ADM2 flooded (e).

library(dplyr)
library(readr)
library(sf)
library(ggplot2)
library(patchwork)

# ---- settings (edit here) ----

gfd_file <- 'data/storm_adm2_flood_gfd.csv.gz' # storm-ADM2 flood comparison
min_gfd_area <- 0         # GFD flood: share of ADM2 area flooded above this
map_storms <- c('Irene-2011', 'Damrey-2005') # storms to map, in c and d
text_storms <- c(map_storms, 'Jose-2005', 'Matthew-2016') # storms printed
scale_km <- 500           # length of the scale bar
map_aspect <- 1.25        # map height over width
map_in <- 3               # height of the maps and of panel e, in inches
top_in <- 2.1             # height of panels a and b, in inches
top_wide <- c(4.9, 2.8)   # widths of panels a and b, in inches
gfd_first <- 2000         # first year the GFD maps floods
gfd_last <- 2018          # last year the GFD maps floods
prep <- 'output/prep'     # data folder
prep_years <- '1980_2025' # year range in the prep file names
out <- 'output'           # figure folder

# ---- setup ----

storms <- readRDS(paste0(prep, '/storms_', prep_years, '.rds'))
tracks <- readRDS(paste0(prep, '/tracks_', prep_years, '.rds'))
geometry <- readRDS(paste0(prep, '/geometry_', prep_years, '.rds'))

# ---- classify each ADM2-storm pair the GFD observed ----

class_names <- c('Flooded in both', 'G-TROPIC only', 'GFD only', 'Neither')
map_cols <- setNames(c('#6a4696', '#e08a3c', '#3987e5', '#c9c7c0'), class_names)
raw <- read_csv(gfd_file, na = c('', 'NA'), show_col_types = FALSE)
pairs <- raw %>%
  filter(!is.na(GFD_FLOOD_EXPOSURE)) %>%
  mutate(gtropic = FLOOD_EXPOSURE == 1,
         gfd = GFD_PROP_FLOODED_AREA > min_gfd_area,
         class = factor(case_when(gtropic & gfd ~ class_names[1],
                                  gtropic ~ class_names[2],
                                  gfd ~ class_names[3],
                                  TRUE ~ class_names[4]),
                        levels = class_names))

# ---- storms: units flooded in each source ----

linked <- unique(pairs$STORM_ID)
storm_n <- raw %>%
  mutate(year = as.integer(substr(LOCAL_DATE_STORM_CLOSEST, 1, 4))) %>%
  filter(between(year, gfd_first, gfd_last),
         !is.na(GFD_FLOOD_EXPOSURE) | !(STORM_ID %in% linked)) %>%
  group_by(STORM_ID) %>%
  summarise(year = min(year), gtropic = sum(FLOOD_EXPOSURE == 1),
            gfd = sum(GFD_PROP_FLOODED_AREA > min_gfd_area, na.rm = TRUE),
            .groups = 'drop') %>%
  filter(gtropic > 0 | gfd > 0) %>%
  mutate(class = factor(case_when(gtropic > 0 & gfd > 0 ~ class_names[1],
                                  gtropic > 0 ~ class_names[2],
                                  TRUE ~ class_names[3]),
                        levels = class_names))
cat('\nstorms', gfd_first, 'to', gfd_last, 'with a flood in either source:',
    nrow(storm_n), '\n')
print(table(storm_n$class))
cat('with a G-TROPIC flood:', sum(storm_n$gtropic > 0),
    ' of which no GFD event:', sum(storm_n$gtropic > 0 & !storm_n$STORM_ID %in%
                                     linked), '\n')

n_both <- storm_n %>% filter(class == class_names[1])
cat('\nstorms flooded in both sources:', nrow(n_both), ' GFD more units in',
    sum(n_both$gfd > n_both$gtropic), '; flooded pairs: G-TROPIC',
    sum(n_both$gtropic), ' GFD', sum(n_both$gfd), '\n')

cat('\ncase storms: pairs by class\n')
print(pairs %>%
  inner_join(select(storms, STORM_ID, STORM_NAME), by = 'STORM_ID') %>%
  filter(STORM_NAME %in% text_storms) %>% count(STORM_NAME, class) %>%
  tidyr::pivot_wider(names_from = class, values_from = n, values_fill = 0))

cat('\ncase storms with no GFD event: units and units flooded in G-TROPIC\n')
print(raw %>%
  inner_join(select(storms, STORM_ID, STORM_NAME), by = 'STORM_ID') %>%
  filter(STORM_NAME %in% text_storms, !STORM_ID %in% linked) %>%
  group_by(STORM_NAME) %>%
  summarise(units = n(), flooded = sum(FLOOD_EXPOSURE == 1)))

theme_panel <- theme_classic(base_size = 11, base_family = 'Avenir') +
  theme(text = element_text(family = 'Avenir', size = 11, face = 'plain',
                            colour = 'black'),
        axis.text = element_text(family = 'Avenir', size = 11,
                                 colour = 'black'),
        axis.line = element_line(linewidth = 0.25 / .pt, colour = 'black'),
        axis.ticks = element_line(linewidth = 0.25 / .pt, colour = 'black'),
        panel.grid = element_blank(), plot.margin = margin(4, 4, 4, 4),
        plot.title = element_text(family = 'Avenir', size = 11, hjust = 0,
                                  face = 'plain', margin = margin(b = 4)),
        plot.title.position = 'plot',
        legend.position = 'bottom', legend.margin = margin(0, 0, 0, 0),
        legend.box.spacing = unit(2, 'pt'), legend.key = element_blank(),
        legend.text = element_text(family = 'Avenir', size = 11))

# ---- panel b: storms with a flood in one source only or in both ----

bar_names <- c('G-TROPIC\nonly', 'GFD\nonly', 'Both')
by_class <- storm_n %>% count(class) %>%
  mutate(bar = factor(bar_names[match(class, class_names[c(2, 3, 1)])],
                      levels = bar_names))
p_class <- ggplot(by_class, aes(bar, n, fill = class)) +
  geom_col(width = 0.6) +
  geom_text(aes(label = n), vjust = -0.5, size = 11 / .pt, family = 'Avenir') +
  scale_fill_manual(values = map_cols, guide = 'none') +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.12))) +
  labs(x = NULL, y = 'Storms', title = 'b') +
  theme_panel + theme(legend.position = 'none')

# ---- panel e: units flooded in each source, one dot per storm ----

axis_max <- max(storm_n$gtropic, storm_n$gfd)
axis_breaks <- c(0, 10, 100, 1000, 10000)
p_units <- ggplot(storm_n, aes(gtropic, gfd)) +
  geom_abline(slope = 1, intercept = 0, linewidth = 0.25 / .pt,
              colour = 'grey40', linetype = 'dashed') +
  geom_point(shape = 16, size = 2, alpha = 0.5, colour = 'grey30') +
  scale_x_continuous(transform = scales::pseudo_log_trans(base = 10),
                     breaks = axis_breaks, labels = scales::comma,
                     limits = c(0, axis_max), expand = expansion(mult = 0.03)) +
  scale_y_continuous(transform = scales::pseudo_log_trans(base = 10),
                     breaks = axis_breaks, labels = scales::comma,
                     limits = c(0, axis_max), expand = expansion(mult = 0.03)) +
  labs(x = 'ADM2 flooded in G-TROPIC', y = 'ADM2 flooded in the GFD',
       title = 'e') +
  theme_panel + theme(aspect.ratio = 1, legend.position = 'none')

# ---- panel a: storms with a flood in each source, by year ----

by_year <- storm_n %>% group_by(year) %>%
  summarise(`G-TROPIC` = sum(gtropic > 0), GFD = sum(gfd > 0)) %>%
  tidyr::pivot_longer(-year, names_to = 'source', values_to = 'n')
print(by_year %>% tidyr::pivot_wider(names_from = source, values_from = n),
      n = 19)
p_year <- ggplot(by_year, aes(year, n, group = source)) +
  geom_line(linewidth = 0.5, colour = 'grey20') +
  geom_text(data = filter(by_year, year == gfd_last),
            aes(label = source), hjust = 0, nudge_x = 0.4, size = 11 / .pt,
            family = 'Avenir', colour = 'grey20') +
  scale_x_continuous(breaks = seq(2000, 2018, 6),
                     expand = expansion(mult = c(0.03, 0.28))) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
  labs(x = 'Year of storm', y = 'Storms with a flood', title = 'a') +
  theme_panel + theme(legend.position = 'none')

# ---- panels c and d: two storms mapped by source ----

land <- rnaturalearth::ne_countries(scale = 'medium', returnclass = 'sf') %>%
  st_geometry()

map_panels <- list()
for (i in seq_along(map_storms)) {
  sid <- storms$STORM_ID[storms$STORM_NAME == map_storms[i]]
  track <- tracks %>% filter(STORM_ID == sid) %>% arrange(ISO_TIME)
  sel <- geometry %>%
    inner_join(pairs %>% filter(STORM_ID == sid) %>% select(ADM2_ID, class),
               by = 'ADM2_ID')
  bb <- st_bbox(sel)
  half <- 0.55 * max(bb['xmax'] - bb['xmin'], bb['ymax'] - bb['ymin'])
  half_y <- map_aspect * half
  xc <- mean(c(bb['xmin'], bb['xmax']))
  yc <- mean(c(bb['ymin'], bb['ymax']))
  # wider in longitude away from the equator, so every map has the same shape
  half_x <- half / cos(yc * pi / 180)
  lat0 <- yc - 0.9 * half_y
  lon1 <- xc + 0.92 * half_x
  lon0 <- lon1 - scale_km / (111.32 * cos(lat0 * pi / 180))
  cap <- 0.012 * 2 * half
  map_panels[[i]] <- ggplot() +
    geom_sf(data = land, fill = '#e0ded7', colour = NA) +
    geom_sf(data = sel, aes(fill = class), colour = 'white',
            linewidth = 0.08) +
    geom_path(data = track, aes(LON, LAT), colour = 'white',
              linewidth = 2.6 / .pt) +
    geom_path(data = track, aes(LON, LAT), colour = 'black',
              linewidth = 1 / .pt) +
    annotate('segment', x = c(lon0, lon0, lon1),
             y = c(lat0, lat0 - cap, lat0 - cap), xend = c(lon1, lon0, lon1),
             yend = c(lat0, lat0 + cap, lat0 + cap), linewidth = 0.6 / .pt,
             colour = 'black') +
    annotate('text', x = (lon0 + lon1) / 2, y = lat0 + 2 * cap,
             label = paste(scale_km, 'km'), hjust = 0.5, vjust = 0,
             size = 7 / .pt, family = 'Avenir') +
    scale_fill_manual(values = map_cols, drop = FALSE, name = NULL) +
    guides(fill = guide_legend(nrow = 1)) +
    coord_sf(xlim = c(xc - half_x, xc + half_x),
             ylim = c(yc - half_y, yc + half_y), expand = FALSE) +
    labs(title = paste0(letters[i + 2], '  ', sub('-', ' ', map_storms[i]))) +
    theme_void(base_size = 11, base_family = 'Avenir') +
    theme(text = element_text(family = 'Avenir', size = 11, face = 'plain',
                              colour = 'black'),
          plot.margin = margin(4, 4, 4, 4),
          plot.title = element_text(family = 'Avenir', size = 11, hjust = 0,
                                    face = 'plain', margin = margin(b = 4)),
          plot.title.position = 'plot',
          panel.background = element_rect(fill = '#eef2f6', colour = '#c9c7c0',
                                          linewidth = 0.6 / .pt),
          legend.key = element_blank(), legend.key.size = unit(0.4, 'cm'),
          legend.key.spacing.x = unit(10, 'pt'),
          legend.text = element_text(family = 'Avenir', size = 11))
}

# ---- layout: a and b on top, c to e below, legend at the bottom ----

# panel sizes are fixed in inches, so that no white space is left around them
map_legend <- cowplot::get_legend(map_panels[[1]])
p_top <- (p_year | p_class) +
  plot_layout(widths = unit(top_wide, 'in'), heights = unit(top_in, 'in'))
p_bottom <- ((map_panels[[1]] + theme(legend.position = 'none')) |
  (map_panels[[2]] + theme(legend.position = 'none')) | p_units) +
  plot_layout(widths = unit(c(map_in / map_aspect, map_in / map_aspect,
                              map_in), 'in'), heights = unit(map_in, 'in'))
row_in <- c(top_in + 1, map_in + 0.8, 0.3)   # rows with letters and axes
p_all <- wrap_elements(full = p_top) / wrap_elements(full = p_bottom) /
  wrap_elements(full = map_legend) + plot_layout(heights = row_in)

# ---- save ----

dir.create(out, showWarnings = FALSE, recursive = TRUE)
ggsave(paste0(out, '/fig5_gfd_flood_agreement.png'), p_all, width = 9,
       height = sum(row_in) + 0.35, dpi = 300, bg = 'white')
