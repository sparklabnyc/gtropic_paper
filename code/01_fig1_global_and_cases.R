
# World wind-exposure maps beside two case storms in wind, rain and flood.

library(gtropic)
library(dplyr)
library(sf)
library(ggplot2)
library(ggnewscale)
library(patchwork)

# ---- settings (edit here) ----

wind_kts <- c(34, 64)         # wind thresholds of the two world maps
world_titles <- c('Tropical cyclone-force exposures by ADM2, 1980–2025',
                  'Hurricane-force exposures by ADM2, 1980–2025')
world_rows <- c('Tropical cyclone-force\n≥34 kt', 'Hurricane-force\n≥64 kt')
world_ticks <- list(c(1, 5, 10, 20, 40, 60), c(1, 3, 5, 10, 15))
case_storms <- c('Helene-2024', 'Patricia-2015')    # as 'Name-YYYY'
case_extents <- list(c(-94, -73, 19, 41.5),         # lon min, max, lat min, max
                     c(-106.6, -91.2, 11.35, 29.25))
frame_km <- 300               # case frame: ADM2 centroid within this of track
lat_n <- 68                   # world map frame: north edge
lat_s <- -58                  # world map frame: south edge
prep <- 'output/prep'         # data folder
prep_years <- '1980_2025'     # year range in the prep file names
out <- 'output'               # figure folder

# ---- setup ----

eqearth <- '+proj=eqearth'
blue <- c('#cde2fb', '#9ec5f4', '#6da7ec', '#3987e5', '#1c5cab', '#0d366b')
red <- c('#fad6d2', '#f1aea8', '#e4857e', '#d75853', '#9e3432', '#621b1a')
green <- c('#e4f1e8', '#b9ddc4', '#83c39b', '#4ba277', '#227d5c', '#0c5240')
purple <- c('#ece7f3', '#cfc3e3', '#ad99cf', '#8a6bb5', '#6a4696', '#472a6b')
world_ramps <- list(blue, red)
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
        legend.position = 'bottom', legend.justification = 'left',
        legend.key = element_blank(), plot.margin = margin(8, 8, 8, 8))

# ---- world maps: ADM2 exposures and storm tracks, in Equal Earth ----

frame <- st_sfc(st_polygon(list(rbind(
  cbind(seq(-180, 180, length.out = 361), lat_n),
  cbind(180, seq(lat_n, lat_s, length.out = 127)),
  cbind(seq(180, -180, length.out = 361), lat_s),
  cbind(-180, seq(lat_s, lat_n, length.out = 127))))), crs = 4326) %>%
  st_transform(eqearth)
grid <- st_graticule(lon = c(-120, -60, 0, 60, 120), lat = c(-30, 0, 30, 60),
                     ndiscr = 200) %>% st_geometry() %>%
  st_transform(eqearth) %>% st_intersection(frame)
land_ee <- st_transform(land, eqearth)
box <- st_bbox(frame)

p_world <- list()
for (i in seq_along(wind_kts)) {
  # pairs at or above this wind, and the ADM2 exposed with their counts
  hit_pairs <- pairs %>% filter(max_wind_ms >= round(wind_kts[i] * 0.5144, 4))
  counts <- count(hit_pairs, ADM2_ID, name = 'n')
  hits <- geometry %>% inner_join(counts, by = 'ADM2_ID') %>%
    st_transform(eqearth)
  vmax <- max(counts$n)

  # tracks of the storms that exposed an ADM2, cut where they cross 180
  trk <- tracks %>% filter(STORM_ID %in% hit_pairs$STORM_ID) %>%
    arrange(STORM_ID, ISO_TIME) %>% group_by(STORM_ID) %>%
    mutate(lon = ((LON + 180) %% 360) - 180,
           seg = cumsum(abs(lon - lag(lon, default = first(lon))) > 180)) %>%
    group_by(STORM_ID, seg) %>% filter(n() > 1) %>% ungroup() %>%
    st_as_sf(coords = c('lon', 'LAT'), crs = 4326) %>%
    group_by(STORM_ID, seg) %>% summarise(do_union = FALSE) %>%
    st_cast('LINESTRING') %>% st_transform(eqearth)
  cat(wind_kts[i], 'kt:', nrow(counts), 'ADM2,', nrow(trk), 'track pieces,',
      'max', vmax, '\n')

  # counts coloured on a square-root scale starting at one
  p_world[[i]] <- ggplot() +
    geom_sf(data = frame, fill = '#f7f8f9', colour = '#c9c7c0',
            linewidth = 0.6 / .pt) +
    geom_sf(data = grid, colour = 'white', linewidth = 0.5 / .pt) +
    geom_sf(data = land_ee, fill = land_col, colour = NA) +
    geom_sf(data = trk, colour = '#5f6b76', linewidth = 0.2 / .pt,
            alpha = 0.17) +
    geom_sf(data = hits, aes(fill = n), colour = NA) +
    scale_fill_gradientn(colours = if (i == 1) blue else red,
                         transform = scales::new_transform(
                           'pn', function(x) sqrt(x - 1),
                           function(y) y^2 + 1),
                         limits = c(1, vmax),
                         breaks = c(world_ticks[[i]], vmax),
                         name = world_titles[i]) +
    guides(fill = guide_colourbar(title.position = 'top',
                                  theme = theme(legend.key.width =
                                                  unit(11, 'cm')))) +
    coord_sf(crs = st_crs(eqearth), xlim = box[c('xmin', 'xmax')],
             ylim = box[c('ymin', 'ymax')], expand = FALSE, datum = NA) +
    labs(y = world_rows[i], tag = letters[(i - 1) * 4 + 1]) + theme_map +
    theme(axis.title.y = element_text(angle = 90, margin = margin(r = 6)),
          plot.tag.position = c(0, 1))
}

# ---- case storms: data for the three hazards ----

cs <- list()
for (i in seq_along(case_storms)) {
  sid <- storms$STORM_ID[storms$STORM_NAME == case_storms[i]]
  # every ADM2 linked to the storm, and the framed ones near the track
  sp <- pairs %>% filter(STORM_ID == sid) %>%
    mutate(max_wind_ms = coalesce(max_wind_ms, 0))
  # population of each ADM2 in the storm's year
  pop <- as.data.frame(gtropic_data(STORM_NAME = case_storms[i],
                                    tables = 'pop', confirm = FALSE,
                                    quiet = TRUE)$pop) %>%
    select(ADM2_ID, pop = POP)
  fr <- sp %>% filter(dist_km <= frame_km) %>%
    left_join(pop, by = 'ADM2_ID')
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

# ---- case storms: one row of three maps each ----

p_cases <- list()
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

  # text box: units and people at each wind, and what stayed below 34 kt
  w34 <- fr %>% filter(max_wind_ms >= round(34 * 0.5144, 4))
  w64 <- fr %>% filter(max_wind_ms >= round(64 * 0.5144, 4))
  low <- fr %>% filter(max_wind_ms < round(34 * 0.5144, 4))
  box_text <- tibble(
    label = c(sprintf('≥34 kt: %d units · %.1f M people', nrow(w34),
                      sum(w34$pop, na.rm = TRUE) / 1e6),
              sprintf('≥64 kt: %d units · %.1f M people', nrow(w64),
                      sum(w64$pop, na.rm = TRUE) / 1e6),
              sprintf(paste0('below 34 kt, within %d km:\n%d units · ',
                             '%.1f M people\nup to %.0f mm · %d flooded'),
                      frame_km, nrow(low), sum(low$pop, na.rm = TRUE) / 1e6,
                      max(low$rain_mm), sum(low$flood_events >= 1,
                                            na.rm = TRUE))),
    y = ext[4] - c(0.8, 2.1, 3.3), key = c('34', '64', NA))
  cat(case_storms[i], ':', gsub('\n', ' ', box_text$label), '\n')

  # storm title with the dates of the track
  d <- range(as.Date(track$ISO_TIME))
  title <- paste0('Hurricane ', sub('-.*', '', case_storms[i]), ', ',
                  as.integer(format(d[1], '%d')), '–',
                  as.integer(format(d[2], '%d')), format(d[2], ' %B %Y'))

  p_cases[[i]] <- list()
  for (j in seq_along(case_cols)) {
    # framed ADM2 with a value, split into none and some
    sel <- geometry %>% inner_join(fr, by = 'ADM2_ID') %>%
      mutate(value = .data[[case_cols[j]]])
    p <- ggplot() +
      geom_sf(data = land, fill = land_col, colour = NA) +
      geom_sf(data = filter(sel, value <= 0), aes(fill = 'none'),
              colour = 'white', linewidth = 0.08) +
      scale_fill_manual(values = c(none = zero_col), limits = 'none',
                        labels = '0', drop = FALSE, name = ' ') +
      guides(fill = guide_legend(order = 1, title.position = 'top',
                                 label.position = 'bottom')) +
      new_scale_fill() +
      geom_sf(data = filter(sel, value > 0), aes(fill = value),
              colour = 'white', linewidth = 0.08) +
      scale_fill_gradientn(colours = case_ramps[[j]],
                           limits = case_limits[[j]],
                           breaks = case_breaks[[j]], labels = case_labels[[j]],
                           name = case_names[j]) +
      guides(fill = guide_colourbar(order = 2, title.position = 'top',
                                    theme = theme(legend.key.width =
                                                    unit(3.2, 'cm')))) +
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
      labs(tag = letters[(i - 1) * 4 + 1 + j]) + theme_map +
      theme(panel.background = element_rect(fill = '#eef2f6',
                                            colour = '#c9c7c0',
                                            linewidth = 0.6 / .pt),
            plot.tag.position = c(0, 1))

    # the text box sits in the first map of each row
    if (j == 1) {
      p <- p +
        annotate('rect', xmin = ext[1], xmax = ext[2], ymin = ext[4] - 6.6,
                 ymax = ext[4], fill = 'white', alpha = 0.78) +
        annotate('text', x = ext[1] + 2, y = box_text$y, label = box_text$label,
                 hjust = 0, vjust = 1, size = 9 / .pt, family = 'Avenir',
                 lineheight = 1) +
        annotate('segment', x = ext[1] + 0.3, xend = ext[1] + 1.5,
                 y = box_text$y[1:2] - 0.3, colour = ring_cols,
                 linewidth = 1.5 / .pt)
    }
    p_cases[[i]][[j]] <- p
  }
  p_cases[[i]] <- wrap_plots(p_cases[[i]], nrow = 1) +
    plot_annotation(title = title,
                    theme = theme(plot.title = element_text(
                      family = 'Avenir', size = 11, hjust = 0.5)))
}

# ---- figure: world map and case storm side by side, two rows ----

row_1 <- wrap_plots(p_world[[1]], wrap_elements(full = p_cases[[1]]),
                    widths = c(2.25, 3))
row_2 <- wrap_plots(p_world[[2]], wrap_elements(full = p_cases[[2]]),
                    widths = c(2.25, 3))
p <- row_1 / row_2
ggsave(paste0(out, '/fig1_global_and_case.png'), p, width = 17.4,
       height = 8.6, dpi = 300, bg = 'white')
