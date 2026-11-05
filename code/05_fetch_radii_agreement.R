# Per-storm agreement between the parametric best-track wind model and IBTrACS
# wind radii, by ADM2, worldwide. Radii coverage begins in 2002.
#
# Two denominators are recorded, because they answer different questions:
#
#  FRAME  - every ADM2 within FRAME_KM of the track, zero-exposure units included.
#           This is the analogue of Anderson et al.'s fixed eastern-US county set:
#           it keeps the true negatives, so it measures classification agreement
#           over a storm's plausible area of effect. Primary metric.
#
#  STRICT - only ADM2 reaching >=34 kt under either method. Every true negative is
#           excluded by construction, so it isolates the units where the methods
#           make competing claims. Useful as a diagnostic, misleading as a headline.
#
# Storms with no radii at all are dropped: from 2002 on these are almost entirely
# storms that never delivered >=34 kt to any population-weighted centroid, whereas
# before 2002 the radii are simply unreported.
suppressMessages({library(gtropic); library(dplyr); library(arrow)})

KT_MS    <- 0.5144                     # project convention: 34 kt = 17.4896 m/s
B34      <- round(34 * KT_MS, 4)
B50      <- round(50 * KT_MS, 4)
B64      <- round(64 * KT_MS, 4)
FRAME_KM <- 500
YEARS    <- 2002:2025
OUT      <- 'output/radii'

band <- function(v) {                  # NA -> 0: outside the reported 34 kt envelope
  ifelse(is.na(v) | v < B34, 0L, ifelse(v < B50, 1L, ifelse(v < B64, 2L, 3L)))
}

gtropic_cache_enable()
summaries <- list(); pairs <- list()

for (y in YEARS) {
  g  <- gtropic_data(date_range = c(y, y), tables = c('wind', 'zero_pairs'),
                     confirm = FALSE, quiet = TRUE)
  w  <- as.data.frame(g$wind)
  z  <- as.data.frame(g$zero_pairs)
  sm <- as.data.frame(g$storm_metadata)

  keep <- w |> group_by(STORM_ID) |>
          summarise(has_radii = any(!is.na(WIND_RADII_VMAX_SUST_MS)), .groups = 'drop') |>
          filter(has_radii) |> pull(STORM_ID)

  wk <- w |> filter(STORM_ID %in% keep) |>
        mutate(MOD_BAND   = band(VMAX_SUST_MS),
               RADII_BAND = band(WIND_RADII_VMAX_SUST_MS))

  # zero_pairs are zero under both methods, so inside the frame they always agree
  zf <- z |> filter(STORM_ID %in% keep, STORM_DIST_KM <= FRAME_KM) |>
        count(STORM_ID, name = 'N_ZERO_FRAME')

  frame <- wk |> filter(STORM_DIST_KM <= FRAME_KM) |>
           group_by(STORM_ID) |>
           summarise(N_WIND_FRAME = n(), N_WIND_AGREE = sum(MOD_BAND == RADII_BAND),
                     .groups = 'drop') |>
           full_join(zf, by = 'STORM_ID') |>
           mutate(across(c(N_WIND_FRAME, N_WIND_AGREE, N_ZERO_FRAME),
                         \(x) coalesce(as.integer(x), 0L)),
                  N_FRAME     = N_WIND_FRAME + N_ZERO_FRAME,
                  N_AGREE_FRM = N_WIND_AGREE + N_ZERO_FRAME,
                  PCT_AGREE_FRAME = 100 * N_AGREE_FRM / N_FRAME)

  p <- wk |> filter(MOD_BAND > 0 | RADII_BAND > 0) |>
       select(ADM2_ID, STORM_ID, STORM_DIST_KM, VMAX_SUST_MS,
              WIND_RADII_VMAX_SUST_MS, MOD_BAND, RADII_BAND)

  strict <- p |> group_by(STORM_ID) |>
            summarise(N_STRICT       = n(),
                      N_ADM2_MOD34   = sum(MOD_BAND   > 0),
                      N_ADM2_RADII34 = sum(RADII_BAND > 0),
                      PCT_AGREE_STRICT = 100 * sum(MOD_BAND == RADII_BAND) / n(),
                      MOD_HIGHER     = sum(MOD_BAND   > RADII_BAND),
                      RADII_HIGHER   = sum(RADII_BAND > MOD_BAND),
                      .groups = 'drop')

  s <- frame |> left_join(strict, by = 'STORM_ID') |>
       left_join(sm, by = 'STORM_ID') |>
       mutate(BASIN = substr(USA_ATCF_ID, 1, 2), SEASON = y, FRAME_KM = FRAME_KM)

  summaries[[as.character(y)]] <- s
  pairs[[as.character(y)]]     <- p |> mutate(SEASON = y)
  cat(sprintf('%d  storms=%3d  frame_units=%8d  strict_units=%6d\n',
              y, nrow(s), sum(s$N_FRAME), nrow(p)))
}

write_parquet(bind_rows(summaries), file.path(OUT, 'storm_agreement_2002_2025.parquet'))
write_parquet(bind_rows(pairs),     file.path(OUT, 'adm2_pairs_2002_2025.parquet'))
saveRDS(gtropic_manifest(g),        file.path(OUT, 'gtropic_manifest.rds'))
cat('\ndone\n')
