# Warm the local gtropic cache with every published table, 1980-2026.
# Downloads once into the package cache; later scripts read from there.
# Usage: Rscript code/09_fetch_all_gtropic.R
suppressMessages({library(gtropic)})

TABLES <- c('wind', 'zero_pairs', 'tracks', 'storm_metadata',
            'precip', 'flood', 'pop', 'adm2', 'geometry', 'codebook')
YEARS  <- 1980:2026

gtropic_cache_enable()
cat('cache dir:', gtropic_cache_dir(), '\n\n')

for (y in YEARS) {
  t0 <- Sys.time()
  ok <- tryCatch({
    g <- gtropic_data(date_range = c(y, y), tables = TABLES,
                      confirm = FALSE, quiet = TRUE, as = 'arrow')
    rm(g); gc(FALSE); TRUE
  }, error = function(e) { cat(sprintf('%d  ERROR %s\n', y, conditionMessage(e))); FALSE })
  if (ok) cat(sprintf('%d  ok  %5.1fs  cache=%s\n', y,
                      as.numeric(difftime(Sys.time(), t0, units = 'secs')),
                      format(structure(gtropic_cache_size(), class = 'object_size'),
                             units = 'auto')))
  flush.console()
}
cat('\ndone\n')
