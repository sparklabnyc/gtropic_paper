# G-TROPIC: a global dataset of population-weighted tropical cyclone wind, precipitation and flood exposure, 1980–2025

[Author 1], [Author 2], [Author 3], ...

## Project description

The dataset and code used for the paper introducing **G-TROPIC**, a global record of
tropical cyclone exposure at second administrative level (ADM2).

* Paper: [Insert link]

## 2. Code

All scripts are R and run from the repository root. Each figure script makes
one figure and reads its data from `output/prep/`.

**00_prep_exposure**: for every storm year 1980–2025, builds one table with a
row per ADM2 and storm (distance, peak wind, window rain, flood), plus the storm
list, track points and ADM2 polygons; writes `.rds` files to `output/prep/`

**01_fig1_hazard_maps**: Figure 1 — average ADM2 exposures per decade under wind,
rain and flood (a–c)

**02_fig2_case_storms**: Figure 2 — Hurricane Helene (2024) and
Hurricane Patricia (2015), each in wind, precipitation and flood

**03_fig3_radii_agreement**: Figure 3 and Supplementary Figure 1 — agreement between
modelled wind and the IBTrACS wind radii, 2002–2025

**04_fig4_rain_vs_stations**: Figure 4 — G-TROPIC (ERA5-Land) storm rain against
NOAA GHCN-Daily station rain in the two ADM2 of each basin with the most
stations (one per country, each with at least 30 storms that have station rain,
ten of them at 75 mm or more).
Also writes Supplementary Table 2, the agreement within and between stations

**05_fig5_gfd_flood_agreement**: Figure 5 — G-TROPIC flood exposure against the Global Flood Database (GFD). Reads
`data/storm_adm2_flood_gfd.csv.gz`

**06_fig6_metric_agreement**: Figure 6 — agreement between distance, wind,
precipitation and flood exposure

**07_tableS1_exposure_metrics**: Supplementary Table 1 — for each exposure metric
(distance, wind, precipitation, flood) and storm basin, the storms, the ADM2 exposed
at least once, the exposures per year and the storm exposing the most ADM2

**08_fig_schematic**: schematic of the pipeline — the five source datasets, the
backend pipeline, the Dataverse dataset, the gtropic R package and maps of
Hurricane Helene (2024) in each exposure metric. Reads `data/gtropic_logo.png`
