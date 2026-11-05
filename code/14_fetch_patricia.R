# Extract the second Figure 1 case storm (Hurricane Patricia, 2015) from gtropic.
# Mirrors code/10_fetch_helene.R exactly - same package defaults link precip and
# flood to the storm (+/- 2 days before, 1 day after local closest approach,
# within 500 km of track) - so the two case rows of Figure 1 are built the same
# way and differ only in the storm.
suppressMessages({library(gtropic); library(dplyr); library(arrow)})

SID <- '2015293N13266'          # Patricia-2015, EP202015
OUT <- 'output/patricia'
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

gtropic_cache_enable()
g <- gtropic_data(STORM_ID = SID,
                  tables = c('wind', 'precip', 'flood', 'pop', 'adm2', 'tracks'),
                  confirm = FALSE, quiet = TRUE)

w  <- as.data.frame(g$wind)
p  <- as.data.frame(g$precip)
fl <- as.data.frame(g$flood)
lk <- as.data.frame(g$links)
tr <- as.data.frame(g$tracks)
po <- as.data.frame(g$pop)
a  <- as.data.frame(g$adm2)

frame <- lk |>
  filter(PRECIP_IN_FIELD | FLOOD_IN_FIELD) |>
  select(ADM2_ID, STORM_DIST_KM, WIND_EXPOSURE, PRECIP_IN_FIELD, FLOOD_IN_FIELD) |>
  left_join(select(a, ADM2_ID, ADM2_NAME, ADM2_GROUP), by = 'ADM2_ID') |>
  left_join(select(po, ADM2_ID, POP), by = 'ADM2_ID')

wind <- w |>
  group_by(ADM2_ID) |>
  summarise(VMAX_SUST_MS = max(VMAX_SUST_MS, na.rm = TRUE),
            VMAX_KT      = VMAX_SUST_MS / 0.5144,   # the line above, in knots
            SUST_DUR_MINUTES = max(SUST_DUR_MINUTES, na.rm = TRUE),
            STORM_DIST_KM    = min(STORM_DIST_KM, na.rm = TRUE), .groups = 'drop')

# NB: summarise() evaluates its expressions in order, and a column referenced
# after being redefined sees the NEW value. Taking the daily max AFTER
# PRECIP_MM had been replaced by its own sum therefore returned the window
# total, not the wettest day. The max is computed first so neither line
# depends on evaluation order.
precip <- p |>
  group_by(ADM2_ID) |>
  summarise(PRECIP_MM_MAX_DAY = max(PRECIP_MM, na.rm = TRUE),
            PRECIP_MM         = sum(PRECIP_MM, na.rm = TRUE), .groups = 'drop') |>
  select(ADM2_ID, PRECIP_MM, PRECIP_MM_MAX_DAY)

flood <- fl |>
  group_by(ADM2_ID) |>
  summarise(PROP_FLOODED_POP  = max(PROP_FLOODED_POP,  na.rm = TRUE),
            PROP_FLOODED_AREA = max(PROP_FLOODED_AREA, na.rm = TRUE),
            FLOODED_POP_CENTROID = any(FLOODED_POP_CENTROID), .groups = 'drop')

write_parquet(frame,  file.path(OUT, 'frame.parquet'))
write_parquet(wind,   file.path(OUT, 'wind.parquet'))
write_parquet(precip, file.path(OUT, 'precip.parquet'))
write_parquet(flood,  file.path(OUT, 'flood.parquet'))
write_parquet(tr,     file.path(OUT, 'track.parquet'))
saveRDS(gtropic_manifest(g), file.path(OUT, 'manifest.rds'))

cat(sprintf('frame  %5d ADM2\nwind   %5d ADM2  (>=34kt %d, >=64kt %d)\nprecip %5d ADM2  max %.0f mm\nflood  %5d ADM2  max prop pop %.3f\ntrack  %5d points  %s .. %s\n',
  nrow(frame), nrow(wind), sum(wind$VMAX_KT >= 34), sum(wind$VMAX_KT >= 64),
  nrow(precip), max(precip$PRECIP_MM), nrow(flood), max(flood$PROP_FLOODED_POP),
  nrow(tr), min(tr$ISO_TIME), max(tr$ISO_TIME)))
