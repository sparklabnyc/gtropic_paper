# Complete list of every storm that exposed at least one ADM2 unit to >=34 kt
# sustained wind, 2002-2025, by either method. Basin-agnostic and unfiltered:
# unlike script 05 this does NOT drop storms that lack wind radii, since such a
# storm can still qualify on the modelled wind alone.
suppressMessages({library(gtropic); library(dplyr); library(arrow)})

KT_MS <- 0.5144
B34   <- round(34 * KT_MS, 4)
YEARS <- 2002:2025
OUT   <- 'output/radii'

gtropic_cache_enable()
rows <- list()
for (y in YEARS) {
  g  <- gtropic_data(date_range = c(y, y), tables = 'wind', confirm = FALSE, quiet = TRUE)
  w  <- as.data.frame(g$wind)
  sm <- as.data.frame(g$storm_metadata)

  rows[[as.character(y)]] <- w |> group_by(STORM_ID) |>
    summarise(N_ADM2_MOD34   = sum(VMAX_SUST_MS >= B34, na.rm = TRUE),
              N_ADM2_RADII34 = sum(WIND_RADII_VMAX_SUST_MS >= B34, na.rm = TRUE),
              HAS_RADII      = any(!is.na(WIND_RADII_VMAX_SUST_MS)),
              # 3 Atlantic storms have radii exposure but no modelled wind at all,
              # so guard the reductions rather than letting them return +/-Inf
              MAX_VMAX_SUST_MS  = if (all(is.na(VMAX_SUST_MS)))  NA_real_
                                  else max(VMAX_SUST_MS,  na.rm = TRUE),
              MIN_STORM_DIST_KM = if (all(is.na(STORM_DIST_KM))) NA_real_
                                  else min(STORM_DIST_KM, na.rm = TRUE),
              .groups = 'drop') |>
    filter(N_ADM2_MOD34 >= 1 | N_ADM2_RADII34 >= 1) |>
    left_join(sm, by = 'STORM_ID') |>
    mutate(BASIN = substr(USA_ATCF_ID, 1, 2), SEASON = y)
  cat(sprintf('%d  qualifying storms=%3d\n', y, nrow(rows[[as.character(y)]])))
}

lst <- bind_rows(rows)

# carry across the agreement metrics for the storms that have them
agr <- read_parquet(file.path(OUT, 'storm_agreement_2002_2025.parquet')) |>
       select(STORM_ID, PCT_AGREE_FIXED, PCT_AGREE_FRAME, PCT_AGREE_STRICT,
              N_FIXED, N_FRAME, N_STRICT)

lst <- lst |> left_join(agr, by = 'STORM_ID') |>
  mutate(QUALIFIES_BY = case_when(N_ADM2_MOD34 >= 1 & N_ADM2_RADII34 >= 1 ~ 'both',
                                  N_ADM2_MOD34 >= 1                       ~ 'model only',
                                  TRUE                                    ~ 'radii only')) |>
  arrange(desc(N_ADM2_MOD34)) |>
  select(STORM_ID, STORM_NAME, USA_ATCF_ID, BASIN, SEASON, STORM_GENESIS_DATE_UTC,
         N_ADM2_MOD34, N_ADM2_RADII34, QUALIFIES_BY, HAS_RADII,
         MAX_VMAX_SUST_MS, MIN_STORM_DIST_KM,
         PCT_AGREE_FIXED, PCT_AGREE_FRAME, PCT_AGREE_STRICT, N_FIXED, N_FRAME, N_STRICT)

write_parquet(lst, file.path(OUT, 'storm_list_34kt_2002_2025.parquet'))
write.csv(lst, file.path(OUT, 'storm_list_34kt_2002_2025.csv'), row.names = FALSE)

cat(sprintf('\ntotal qualifying storms: %d\n', nrow(lst)))
print(count(lst, QUALIFIES_BY))
cat(sprintf('\nstorms with no radii at all: %d\n', sum(!lst$HAS_RADII)))
cat(sprintf('storms absent from the agreement table: %d\n', sum(is.na(lst$PCT_AGREE_FIXED))))
print(count(lst, BASIN))
