# Global tropical cyclone wind, precipitation, and flood exposure of administrative units from 1980 to present

Anna Y. Palmer\*, Lingke Jiang\*, Lawrence G. Chillrud, Majd Abid, Andrea Schumacher, G. Brooke Anderson, Robbie M. Parks

\*These authors contributed equally.

## Project description

Dataset and code used for the paper introducing **G-TROPIC**

* Preprint: [Upcoming]

## 1. Data

Cyclone data are downloaded from Harvard Dataverse via the gtropic
R package. The `data/` folder contains

**storm_adm2_flood_gfd.csv.gz**: one row per storm and ADM2 unit, with the
G-TROPIC flood exposure and the share of the ADM2 area that the Global Flood
Database (GFD) mapped as flooded.

**ghcnd/**: the NOAA GHCN-Daily station inventory and daily station files, only available after running
`04_rain_vs_stations`, which downloads them.

## 2. Code

**00_prep_exposure**: for every storm year 1980–2025, builds one table with a
row per ADM2 and storm, plus the storm
list, track points and ADM2 polygons; writes to `output/prep/`

**01_hazard_maps**: Figure 2 — average ADM2 exposures per decade under wind,
precipitation, and flood (a–c)

**02_case_storms**: Figure 3 — Hurricane Helene (2024) and
Hurricane Patricia (2015), each in wind, precipitation, and flood

**03_radii_agreement**: Figure 4 and Supplementary Figure 1 — agreement between
modeled wind and the IBTrACS wind radii, 2002–2025

**04_rain_vs_stations**: Figure 5 — G-TROPIC (ERA5-Land) storm precipitation
against NOAA GHCN-Daily station precipitation in the 12 ADM2. 
Also writes Supplementary Table 2, the agreement within and between stations

**05_gfd_flood_agreement**: Figure 6 — G-TROPIC flood exposure against the Global Flood Database (GFD).

**06_metric_agreement**: Figure 7 — agreement between distance, wind,
precipitation, and flood exposure

**07_tableS1_exposure_metrics**: Supplementary Table 1 — for each exposure metric
(distance, wind, precipitation, flood) and storm basin, the storms, the ADM2 exposed
at least once, the exposures per year, and the storm exposing the most ADM2

**08_schematic**: Figure 1 — schematic of the pipeline: the five source datasets, the
backend pipeline, the Dataverse dataset, the gtropic R package, and maps of
Hurricane Helene (2024) in each exposure metric. Reads `data/gtropic_logo.png`
