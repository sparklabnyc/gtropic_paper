# Anderson et al. (2020, EHP 128:107009) replication of the denominator.
#
# Anderson held the denominator CONSTANT across storms: "we calculated the percent
# of study counties that were classified in the same wind category based on both
# data sources", where study counties = "all counties in the eastern half of the
# United States". Her 250 km threshold was a STORM inclusion filter, not a county
# filter ("all tropical cyclones ... that came within 250 km of at least one
# eastern U.S. county").
#
# There is no global equivalent of "the eastern half of the United States", so the
# analogue used here is per basin: the fixed set of ADM2 units that come within
# 250 km of any track in that basin over 2002-2025. Fixed across storms within a
# basin, exactly as Anderson's county set is fixed across her storms.
#
# Every ADM2 is evaluated against every storm, so units outside a storm's reach sit
# in zero_pairs (<34 kt by both methods) and therefore agree. Agreement is thus
# N_FIXED minus the disagreeing rows, which can only come from the nonzero wind
# table -- already saved as adm2_pairs_2002_2025.parquet by script 05.
suppressMessages({library(gtropic); library(dplyr); library(arrow)})

FRAME_KM <- 250                        # Anderson's storm-proximity threshold
YEARS    <- 2002:2025
OUT      <- 'output/radii'

summ  <- read_parquet(file.path(OUT, 'storm_agreement_2002_2025.parquet'))
pairs <- read_parquet(file.path(OUT, 'adm2_pairs_2002_2025.parquet'))
basin <- summ |> mutate(BASIN = recode(BASIN, CP = 'EP')) |> select(STORM_ID, BASIN)

gtropic_cache_enable()
near <- list()
for (y in YEARS) {
  g <- gtropic_data(date_range = c(y, y), tables = c('wind', 'zero_pairs'),
                    confirm = FALSE, quiet = TRUE)
  near[[as.character(y)]] <-
    bind_rows(as.data.frame(g$wind)[, c('ADM2_ID', 'STORM_ID', 'STORM_DIST_KM')],
              as.data.frame(g$zero_pairs)[, c('ADM2_ID', 'STORM_ID', 'STORM_DIST_KM')]) |>
    filter(STORM_DIST_KM <= FRAME_KM) |>
    inner_join(basin, by = 'STORM_ID') |>
    distinct(ADM2_ID, BASIN)
  cat(sprintf('%d  scanned\n', y))
}
fixed <- bind_rows(near) |> distinct(ADM2_ID, BASIN)
n_fixed <- count(fixed, BASIN, name = 'N_FIXED')
cat('\nfixed study set per basin:\n'); print(as.data.frame(n_fixed))

# a row can only disagree if at least one band is nonzero, so pairs holds them all
pf <- pairs |> inner_join(basin, by = 'STORM_ID') |>
      semi_join(fixed, by = c('ADM2_ID', 'BASIN'))

per_storm <- pf |> group_by(STORM_ID) |>
  summarise(N_DISAGREE         = sum(MOD_BAND != RADII_BAND),
            N_MOD34_FIXED      = sum(MOD_BAND   > 0),
            N_RADII34_FIXED    = sum(RADII_BAND > 0), .groups = 'drop')

out <- summ |> mutate(BASIN = recode(BASIN, CP = 'EP')) |>
  left_join(per_storm, by = 'STORM_ID') |>
  left_join(n_fixed,   by = 'BASIN') |>
  mutate(across(c(N_DISAGREE, N_MOD34_FIXED, N_RADII34_FIXED),
                \(x) coalesce(as.integer(x), 0L)),
         PCT_AGREE_FIXED = 100 * (N_FIXED - N_DISAGREE) / N_FIXED,
         # Anderson: storms where >=1 study unit reached >=34 kt BY THE RADII
         INCLUDED_ANDERSON = N_RADII34_FIXED >= 1)

write_parquet(out, file.path(OUT, 'storm_agreement_2002_2025.parquet'))
cat(sprintf('\nstorms meeting Anderson inclusion rule: %d of %d\n',
            sum(out$INCLUDED_ANDERSON), nrow(out)))
inc <- filter(out, INCLUDED_ANDERSON)
cat(sprintf('fixed-frame agreement: overall %.1f%%, median per storm %.1f%%\n',
            100 * (sum(inc$N_FIXED) - sum(inc$N_DISAGREE)) / sum(inc$N_FIXED),
            median(inc$PCT_AGREE_FIXED)))
cat(sprintf('storms with >90%% agreement: %.1f%%\n',
            100 * mean(inc$PCT_AGREE_FIXED > 90)))
