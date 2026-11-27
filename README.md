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

**01_fig1_hazard_maps**: Figure 1 — average ADM2 exposures per decade under wind,
rain and flood (a–c), each in its own colour with the tracks of the storms that
exposed an ADM2, after Anderson et al. (2020, EHP 128:107009) Figure 5

**02_fig2_case_storms**: Figure 2 — Hurricane Helene (2024) and Hurricane
Patricia (2015), each in wind, precipitation and flood (a–f), with one colour
bar per hazard shared by both storms

**03_fig3_radii_agreement**: Figure 3 — agreement between modelled wind and the
IBTrACS wind radii, 2002–2025 (radii coverage begins 2002): for each storm, the
percent of the ADM2 within `reach_km` (500) of its track placed in the same wind
band by both; one dot per storm for the `top_n` storms with the most ADM2 at 34
knots or more in each basin, coloured by that number; downloads the data itself
and caches the storm summary in `output/prep/`

**04_fig4_jaccard_agreement**: two figures on the agreement between distance, wind,
rain and flood exposure: Hurricanes Ivan (2004) and Patricia (2015) mapped
under each metric, one row per storm (`fig_exposure_map`), and the Jaccard index between each pair of metrics for the
`top_n` storms of each basin with the most ADM2 exposed (among storms with a
Jaccard index for every pair), one heatmap per basin with the ADM2 exposed under
any metric as a last column (`fig4_jaccard_agreement`), and a supplementary figure with a histogram of the
Jaccard index of every storm exposing at least `hist_min_adm2` (100) ADM2 for each
pair of metrics, with the median (`figS_jaccard_histograms`)

**05_table1_exposure_metrics**: Supplementary Table 1 — for each exposure metric
(distance, wind, precipitation, flood) and storm basin, the storms, the ADM2 exposed
at least once, the exposures per year and the storm exposing the most ADM2

**06_fig5_rain_vs_stations**: Figure 4 — G-TROPIC (ERA5-Land) storm rain against
NOAA GHCN-Daily station rain in ADM2 spread across the basins, one scatter per ADM2
(at most `country_cap` per country; station coverage outside the USA is thin);
downloads the station inventory and per-station files into `data/ghcnd/`;
also writes a supplementary table of agreement between stations

**07_fig_gfd_flood_agreement**: agreement between G-TROPIC flood exposure (any
flood event starting in the storm's window) and the Global Flood Database (GFD)
in the ADM2-storm pairs the GFD observed, 2000–2018: the Jaccard index of each of
the 99 storms with a flood in either source, by basin, dots sized by the pairs
flooded in either source (a), and two storms in
`map_storms` mapped by whether each ADM2 was flooded in both sources, in only one
or in neither (b, c); reads `data/storm_adm2_flood_gfd.csv.gz`

### Dependencies:
Run 00 first; 01, 02, 04, 05, 06 and 07 read its `.rds` files. 03 is standalone.
06 downloads about 100 MB of station files on first run.

## 3. Output

**fig1_hazard_maps**: Figure 1

**fig2_case_storms**: Figure 2

**fig_radii_agreement**: Figure 3

**fig_exposure_map**: Figure 7, two storms mapped under each exposure metric

**fig4_jaccard_agreement**: Figure 6, Jaccard index heatmaps by basin

**figS_jaccard_histograms**: supplementary figure, histograms of the Jaccard index
for each pair of metrics

**fig5_rain_vs_stations**: Figure 4

**table_s_rain_station_agreement**: Supplementary Table 2, agreement within and
between stations for the Figure 4 ADM2 (`.csv`)

**table_s_exposure_by_basin**: Supplementary Table 1 (`.csv`)

**fig_gfd_flood_agreement**: Figure 5, G-TROPIC against the Global Flood Database, Jaccard
index of each storm and two example storms mapped

## 4. Sensitivity analysis

## Directory structure

``` md
├── code
│   ├── 00_prep_exposure.R
│   ├── 01_fig1_hazard_maps.R
│   ├── 02_fig2_case_storms.R
│   ├── 03_fig3_radii_agreement.R
│   ├── 04_fig4_jaccard_agreement.R
│   ├── 05_table1_exposure_metrics.R
│   ├── 06_fig5_rain_vs_stations.R
│   └── 07_fig_gfd_flood_agreement.R
├── output
│   ├── fig1_hazard_maps.png
│   ├── fig2_case_storms.png
│   ├── fig_radii_agreement.png
│   ├── fig_exposure_map.png
│   ├── fig4_jaccard_agreement.png
│   ├── figS_jaccard_histograms.png
│   ├── fig5_rain_vs_stations.png
│   ├── table_s_exposure_by_basin.csv
│   ├── fig_gfd_flood_agreement.png
│   └── prep
├── create_folder_structure.R
├── README.md
```

## Dependencies

* R 4.4.1: `gtropic`, `dplyr`, `tidyr`, `sf`, `ggplot2`, `patchwork`,
  `ggnewscale`, `rnaturalearth`, `scales`, `readr`; font Avenir for the figures

Versions are those the analysis was run under, not minimum requirements.

## Data availability

