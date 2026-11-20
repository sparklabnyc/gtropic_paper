# G-TROPIC: a global dataset of population-weighted tropical cyclone wind, precipitation and flood exposure, 1980–2025

[Author 1], [Author 2], [Author 3], ...

## Project description

The dataset and code used for the paper introducing **G-TROPIC**, a global record of
tropical cyclone exposure at second administrative level (ADM2). Every storm in
IBTrACS since 1980 is linked to the ADM2 units it exposed, under three hazard
fields — modelled sustained wind, cumulative precipitation, and flood occurrence —
each evaluated at the population-weighted centroid of the unit. The repository
builds the dataset from raw sources, validates the modelled wind against the
IBTrACS wind radii, and produces the paper's figures.

* Paper: [Insert link]
* Repository: [Insert link]
* R package: G-tropic [https://demo.dataverse.org/dataset.xhtml?persistentId=doi:10.70122/FK2/DDSYYD]

## 2. Code

All scripts are R and run from the repository root. Each figure script makes
one figure and reads its data from `output/prep/`.

**00_prep_exposure**: for every storm year 1980–2025, builds one table with a
row per ADM2 and storm (distance, peak wind, window rain, flood), plus the storm
list, track points and ADM2 polygons; writes `.rds` files to `output/prep/`

**01_fig1_global_and_cases**: Figure 1 — global ADM2 exposure counts at 34 and
64 kt beside two worked cases, Hurricane Helene (2024) and Hurricane Patricia
(2015), each in wind, precipitation and flood

**02_fig2_hazard_maps**: Figure 2 — average ADM2 exposures per decade under wind,
rain and flood, after Anderson et al. (2020, EHP 128:107009) Figure 5

**03_fig3_radii_agreement**: Figure 3 — agreement between modelled wind and the
IBTrACS wind radii, 2002–2025 (radii coverage begins 2002): for each storm, the
percent of the ADM2 within `reach_km` (500) of its track placed in the same wind
band by both; one dot per storm against the number of ADM2 at 34 knots or more,
all basins together (a), and the `top_n` storms with the most ADM2 at 34 knots
or more in each basin (b), coloured by that number; downloads the data itself and
caches the storm summary in `output/prep/`

**04_fig4_jaccard_agreement**: Figure 4 — agreement between distance, wind, rain
and flood exposure: one storm mapped (a) and a clustered heatmap of the Jaccard
index for every storm exposing at least 1,000 ADM2 (b)

**05_table1_exposure_metrics**: Table 1 — the four exposure metrics (distance, wind,
rain, flood) with their criteria, years, ADM2 exposed and exposures per year, plus a
supplementary table of the same by storm basin

**06_fig5_rain_vs_stations**: Figure 5 — G-TROPIC (ERA5-Land) storm rain against
NOAA GHCN-Daily station rain in ADM2 spread across the basins, one scatter per ADM2
(at most `country_cap` per country; station coverage outside the USA is thin);
downloads the station inventory and per-station files into `data/ghcnd/`;
also writes a supplementary table of agreement between stations

### Dependencies:
Run 00 first; 01, 02, 04, 05 and 06 read its `.rds` files. 03 is standalone.
06 downloads about 100 MB of station files on first run.

## 3. Output

**fig1_global_and_case**: Figure 1

**fig2_anderson_metrics**: Figure 2

**fig_radii_agreement**: Figure 3

**fig4_jaccard_agreement**: Figure 4

**fig5_rain_vs_stations**: Figure 5

**table_s_rain_station_agreement**: supplementary table of agreement within and
between stations for the Figure 5 ADM2 (`.csv`)

**table1_exposure_metrics**, **table_s_exposure_by_basin**: Table 1 and the
supplementary table by basin (`.csv`)

## 4. Sensitivity analysis

## Directory structure

``` md
├── code
│   ├── 00_prep_exposure.R
│   ├── 01_fig1_global_and_cases.R
│   ├── 02_fig2_hazard_maps.R
│   ├── 03_fig3_radii_agreement.R
│   ├── 04_fig4_jaccard_agreement.R
│   ├── 05_table1_exposure_metrics.R
│   └── 06_fig5_rain_vs_stations.R
├── output
│   ├── fig1_global_and_case.png
│   ├── fig2_anderson_metrics.png
│   ├── fig_radii_agreement.png
│   ├── fig4_jaccard_agreement.png
│   ├── fig5_rain_vs_stations.png
│   ├── table1_exposure_metrics.csv
│   ├── table_s_exposure_by_basin.csv
│   └── prep
├── create_folder_structure.R
├── README.md
```

## Dependencies

* R 4.4.1: `gtropic`, `dplyr`, `tidyr`, `sf`, `ggplot2`, `patchwork`,
  `ggnewscale`, `rnaturalearth`, `scales`, `readr`; font Avenir for the figures

Versions are those the analysis was run under, not minimum requirements.

## Data availability

