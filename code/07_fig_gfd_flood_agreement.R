
# Agreement between G-TROPIC and Global Flood Database (GFD) flood exposure:
# the Jaccard index of each storm (a) and two example storms mapped (b, c).

library(dplyr)
library(readr)
library(sf)
library(ggplot2)
library(patchwork)

# ---- settings (edit here) ----

gfd_file <- 'data/storm_adm2_flood_gfd.csv.gz' # storm-ADM2 flood comparison
min_gfd_area <- 0         # GFD flood: share of ADM2 area flooded above this
map_storms <- c('Irene-2011', 'Jose-2005')   # storms to map, in b and c
scale_km <- 500           # length of the scale bar
prep <- 'output/prep'     # data folder
prep_years <- '1980_2025' # year range in the prep file names
out <- 'output'           # figure folder

# ---- setup ----

storms <- readRDS(paste0(prep, '/storms_', prep_years, '.rds'))
tracks <- readRDS(paste0(prep, '/tracks_', prep_years, '.rds'))
geometry <- readRDS(paste0(prep, '/geometry_', prep_years, '.rds'))

# ---- classify each ADM2-storm pair the GFD observed ----

class_names <- c('Flooded in both', 'G-TROPIC only', 'GFD only', 'Neither')
pairs <- read_csv(gfd_file, na = c('', 'NA'), show_col_types = FALSE) %>%
  filter(!is.na(GFD_FLOOD_EXPOSURE)) %>%
  # G-TROPIC flood: any flood event starting in the window (FLOOD_EXPOSURE)
  mutate(gtropic = FLOOD_EXPOSURE == 1,
         gfd = GFD_PROP_FLOODED_AREA > min_gfd_area,
         class = factor(case_when(gtropic & gfd ~ class_names[1],
                                  gtropic ~ class_names[2],
                                  gfd ~ class_names[3],
                                  TRUE ~ class_names[4]),
                        levels = class_names))

# ---- jaccard index of each storm with a flood in either source ----

basins <- tibble(basin = c('AL', 'EP', 'WP', 'IO', 'SH'),
                 name = c('North Atlantic', 'Eastern North Pacific',
                          'Western North Pacific', 'North Indian Ocean',
                          'Southern Hemisphere'))
storm_j <- pairs %>% group_by(STORM_ID) %>%
  summarise(both = sum(gtropic & gfd), either = sum(gtropic | gfd),
            .groups = 'drop') %>%
  filter(either > 0) %>% mutate(jaccard = both / either) %>%
  left_join(select(storms, STORM_ID, STORM_NAME, basin), by = 'STORM_ID') %>%
  mutate(basin = recode(basin, CP = 'EP')) %>%
  inner_join(basins, by = 'basin') %>%
  mutate(name = factor(name, levels = rev(basins$name)))
basin_med <- storm_j %>% group_by(name) %>%
  summarise(med = median(jaccard), n = n())
cat('\nstorms with a flood in either source:', nrow(storm_j), '\n')
print(basin_med)

# summary numbers for the text: all pairs, then each storm
cat('\npairs by class\n')
print(table(pairs$class))
cat('agreement', mean(pairs$gtropic == pairs$gfd), ' jaccard',
    sum(pairs$gtropic & pairs$gfd) / sum(pairs$gtropic | pairs$gfd), '\n')
cat('storm jaccard: median', median(storm_j$jaccard), ' max',
    max(storm_j$jaccard), ' zero', sum(storm_j$jaccard == 0), ' above 0.5',
    sum(storm_j$jaccard > 0.5), '\n')

# ---- panel a: one dot per storm and basin, size by pairs flooded ----

set.seed(1)
p_dots <- ggplot(storm_j, aes(jaccard, name)) +
  geom_point(aes(size = either), colour = 'grey40', alpha = 0.9,
             position = position_jitter(height = 0.12, width = 0)) +
  scale_size(range = c(0.8, 4), name = 'Pairs flooded in either source') +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25),
                     expand = expansion(mult = 0.02)) +
  labs(x = 'Jaccard index between G-TROPIC and GFD flood exposure',
       y = NULL, tag = 'a') +
  # plot style: classic theme, Avenir 11 pt, thin axes, no grid
  theme_classic(base_size = 11, base_family = 'Avenir') +
  theme(text = element_text(family = 'Avenir', size = 11, face = 'plain',
                            colour = 'black'),
        axis.text = element_text(family = 'Avenir', size = 11,
                                 colour = 'black'),
        axis.line = element_line(linewidth = 0.25 / .pt, colour = 'black'),
        axis.ticks = element_line(linewidth = 0.25 / .pt, colour = 'black'),
        panel.grid = element_blank(), plot.margin = margin(4, 4, 4, 4),
        plot.tag = element_text(family = 'Avenir', size = 11, hjust = 0,
                                vjust = 1),
        plot.tag.position = c(0.01, 0.98), plot.tag.location = 'panel',
        legend.position = 'bottom', legend.box = 'horizontal',
        legend.box.spacing = unit(2, 'pt'), legend.margin = margin(0, 0, 0, 0),
        legend.key = element_blank(),
        legend.text = element_text(family = 'Avenir', size = 11),
        legend.title = element_text(family = 'Avenir', size = 11))

# ---- panels b and c: the ADM2 observed by the GFD, coloured by source ----

land <- rnaturalearth::ne_countries(scale = 'medium', returnclass = 'sf') %>%
  st_geometry()
map_cols <- setNames(c('#6a4696', '#e08a3c', '#3987e5', '#c9c7c0'),
                     class_names)

# one map per storm, units coloured, track on top, a square extent
map_panels <- list()
for (i in seq_along(map_storms)) {
  sid <- storms$STORM_ID[storms$STORM_NAME == map_storms[i]]
  track <- tracks %>% filter(STORM_ID == sid) %>% arrange(ISO_TIME)
  cls <- pairs %>% filter(STORM_ID == sid) %>% select(ADM2_ID, class)
  sel <- geometry %>% inner_join(cls, by = 'ADM2_ID')
  # extent: the observed units, padded, as a square in degrees
  bb <- st_bbox(sel)
  half <- 0.55 * max(bb['xmax'] - bb['xmin'], bb['ymax'] - bb['ymin'])
  xc <- mean(c(bb['xmin'], bb['xmax']))
  yc <- mean(c(bb['ymin'], bb['ymax']))
  # the scale bar sits in the bottom right corner
  lat0 <- yc - 0.9 * half
  lon1 <- xc + 0.92 * half
  lon0 <- lon1 - scale_km / (111.32 * cos(lat0 * pi / 180))
  cap <- 0.012 * 2 * half
  map_panels[[i]] <- ggplot() +
    geom_sf(data = land, fill = '#e0ded7', colour = NA) +
    geom_sf(data = sel, aes(fill = class), colour = 'white',
            linewidth = 0.08) +
    # white casing keeps the track clear of the units
    geom_path(data = track, aes(LON, LAT), colour = 'white',
              linewidth = 2.6 / .pt) +
    geom_path(data = track, aes(LON, LAT), colour = 'black',
              linewidth = 1 / .pt) +
    # a small scale bar with end caps
    annotate('segment', x = c(lon0, lon0, lon1), y = c(lat0, lat0 - cap,
                                                       lat0 - cap),
             xend = c(lon1, lon0, lon1), yend = c(lat0, lat0 + cap,
                                                  lat0 + cap),
             linewidth = 0.6 / .pt, colour = 'black') +
    annotate('text', x = (lon0 + lon1) / 2, y = lat0 + 2 * cap,
             label = paste(scale_km, 'km'), hjust = 0.5, vjust = 0,
             size = 7 / .pt, family = 'Avenir') +
    scale_fill_manual(values = map_cols, drop = FALSE, name = NULL) +
    guides(fill = guide_legend(nrow = 1)) +
    coord_sf(xlim = c(xc - half, xc + half), ylim = c(yc - half, yc + half),
             expand = FALSE) +
    labs(tag = paste0(letters[i + 1], '  ', sub('-', ' ', map_storms[i]))) +
    # plot style: void theme, Avenir 11 pt, letters inside the maps
    theme_void(base_size = 11, base_family = 'Avenir') +
    theme(text = element_text(family = 'Avenir', size = 11, face = 'plain',
                              colour = 'black'),
          plot.margin = margin(4, 4, 4, 4),
          plot.tag = element_text(family = 'Avenir', size = 11, hjust = 0,
                                  vjust = 1),
          plot.tag.position = c(0.02, 0.98), plot.tag.location = 'panel',
          panel.background = element_rect(fill = '#eef2f6', colour = '#c9c7c0',
                                          linewidth = 0.6 / .pt),
          legend.key = element_blank(), legend.key.size = unit(0.4, 'cm'),
          legend.text = element_text(family = 'Avenir', size = 11))
}

# the map legend once, centred under both maps
map_legend <- cowplot::get_legend(map_panels[[1]])
p_maps <- (map_panels[[1]] | map_panels[[2]]) &
  theme(legend.position = 'none')

# dots on top, the two maps, then the map legend
p_all <- p_dots / p_maps / wrap_elements(full = map_legend) +
  plot_layout(heights = c(1, 1.9, 0.1))

# ---- save ----

dir.create(out, showWarnings = FALSE, recursive = TRUE)
ggsave(paste0(out, '/fig_gfd_flood_agreement.png'), p_all, width = 9,
       height = 7.4, dpi = 300, bg = 'white')
