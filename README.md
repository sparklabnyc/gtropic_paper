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
* R package (data access): `gtropic` — `gtropic_data()` serves the published tables
  read by the `R` scripts below

## 1. Data

**raw**: GHSL population rasters, 1980–2030 in 5-year epochs (`GHSL_POP/`, 12 GeoTIFFs,
30 arc-second); ADM2 boundaries from `geoboundaries.org` (`geoBoundariesCGAZ_ADM2.geojson`,
49,349 units); IBTrACS v04r01 best tracks since 1980 (`ibtracs.since1980.list.v04r01.csv`);
flood records (`groundsource_2026.parquet`); WHO region definitions (`who-regions.csv`)

**intermediate**: `01_pop` — population rasters linearly interpolated to annual
(`a_interpolated_pop_rasters`), aggregated to ADM2 (`b_pop_data_by_adm2`), with
coverage-loss diagnostics (`b_pop_data_loss`) and population-weighted centroids
(`c_pop_centroids`); `02_wind` — per-year ADM2 × storm wind exposure from the
`stormwindmodel` best-track model (`a_best_track_data`) and the parallel banding
from reported IBTrACS wind radii (`b_wind_radii_data`); `03_pop_centroids` — annual
centroid coordinates as CSV

**final**: the published G-TROPIC tables, one parquet per year — `01_pop`,
`02_wind/{exposures, storm_metadata, zero_pairs}`, `03_flood`, `04_precip`, plus
`metadata/adm2.parquet`. `read_data.R` reads one year of all tables.

Project convention throughout: 34 kt = 17.4896 m/s, 64 kt = 32.9216 m/s (0.5144 m/s per knot).

## 2. Code

**00_make_red_ramp**: derives a sequential red ramp matched step-for-step in OKLab
lightness to the 34 kt blue ramp, so the two exposure maps read at identical intensity

**01_tally_exposure**: tallies ADM2 exposure events at a wind threshold, 1980–2025,
and lists the storms responsible (`python3 code/01_tally_exposure.py 34|64`)

**02_extract_tracks**: pulls full IBTrACS tracks for every storm with ≥1 exposure event
at the threshold

**03_prep_geom**: loads, simplifies and re-cuts the ADM2 polygons at the antimeridian
so the map frame can be centred on an arbitrary meridian; caches the result

**04_make_figure**: single-threshold global map of ADM2 exposure counts with
contributing tracks, Equal Earth projection

**05_fetch_radii_agreement**: per-storm agreement between the modelled best-track wind
and the IBTrACS wind radii in banding ADM2 units, 2002–2025 (radii coverage begins 2002),
under two denominators — a fixed per-storm frame including true negatives (primary) and a
strict ≥34 kt-by-either-method set (diagnostic)

**06_plot_radii_agreement**: per-basin dot plots of that agreement
(`python3 code/06_plot_radii_agreement.py [top_n] [fixed|frame|strict]`)

**07_fixed_frame_agreement**: replicates Anderson et al.'s *constant* denominator —
a fixed per-basin set of ADM2 within 250 km of any track, 2002–2025 — the global analogue
of her fixed eastern-US county set

**08_storm_list_34kt**: complete, unfiltered list of every storm exposing ≥1 ADM2 to
≥34 kt by either method, 2002–2025

**09_fetch_all_gtropic**: warms the local `gtropic` cache with every published table,
1980–2026; later scripts read from there

**10_fetch_helene** / **14_fetch_patricia**: extract the two Figure 1 case storms —
Hurricane Helene (2024, Atlantic) and Hurricane Patricia (2015, eastern Pacific) —
with wind, precipitation, flood, population and track, linked under the package defaults

**11_make_figure1**: Figure 1 — global ADM2 exposure counts beside the two worked cases,
each in wind, precipitation and flood, with both wind thresholds outlined

**12_tally_anderson_metrics**: tallies worldwide ADM2 exposure, 1980–2025, under four
exposure metrics of Anderson et al. (2020, EHP 128:107009) — distance, rain, wind, flood;
tornado is dropped as US-only

**13_make_figure2**: Figure 2 — average ADM2 exposures per decade under three hazard
metrics, after Anderson et al. Figure 5, each panel normalised over its own period of record

## 3. Output

**fig1_global_and_case**: Figure 1

**fig2_anderson_metrics**: Figure 2

**fig_tc_exposure_map** / **fig_hurricane_exposure_map**: single-threshold global
exposure maps at 34 kt and 64 kt

**fig_radii_agreement** (+ `_frame`, `_strict`): wind-radii agreement by basin under
each denominator

**adm2_counts_{34,64}kt_1980_2025** / **exposing_storms_{34,64}kt_1980_2025** /
**tracks_{34,64}kt_1980_2025**: exposure tallies, contributing storms, and their tracks

**radii/**: per-storm agreement summaries, ADM2 × storm pairs, and the full 34 kt storm list

**anderson/**: per-year ADM2 metric counts and period-of-record coverage

**adm2_geom_rel.parquet**, **red_ramp.json**: cached map geometry and the derived red ramp

## 4. Sensitivity analysis

Validation of the modelled wind against reported IBTrACS wind radii (scripts 05–08),
reported under three denominators — fixed per-basin frame (Anderson's definition),
per-storm frame, and strict ≥34 kt — because the choice of denominator, not the method,
drives most of the apparent disagreement.

## Directory structure

``` md
├── data
│   ├── raw
│   │   ├── GHSL_POP
│   │   ├── geoBoundariesCGAZ_ADM2.geojson
│   │   ├── ibtracs.since1980.list.v04r01.csv
│   │   ├── groundsource_2026.parquet
│   │   └── who-regions.csv
│   ├── intermediate
│   │   ├── 01_pop
│   │   │   ├── a_interpolated_pop_rasters
│   │   │   ├── b_pop_data_by_adm2
│   │   │   ├── b_pop_data_loss
│   │   │   └── c_pop_centroids
│   │   ├── 02_wind
│   │   │   ├── a_best_track_data
│   │   │   └── b_wind_radii_data
│   │   └── 03_pop_centroids
│   ├── final
│   │   ├── 01_pop
│   │   ├── 02_wind
│   │   │   ├── exposures
│   │   │   ├── storm_metadata
│   │   │   └── zero_pairs
│   │   ├── 03_flood
│   │   ├── 04_precip
│   │   ├── metadata
│   │   └── read_data.R
├── code
│   ├── 00_make_red_ramp.py
│   ├── 01_tally_exposure.py
│   ├── 02_extract_tracks.py
│   ├── 03_prep_geom.py
│   ├── 04_make_figure.py
│   ├── 05_fetch_radii_agreement.R
│   ├── 06_plot_radii_agreement.py
│   ├── 07_fixed_frame_agreement.R
│   ├── 08_storm_list_34kt.R
│   ├── 09_fetch_all_gtropic.R
│   ├── 10_fetch_helene.R
│   ├── 11_make_figure1.py
│   ├── 12_tally_anderson_metrics.R
│   ├── 13_make_figure2.py
│   └── 14_fetch_patricia.R
├── output
│   ├── fig1_global_and_case.{pdf,png}
│   ├── fig2_anderson_metrics.{pdf,png}
│   ├── fig_tc_exposure_map.{pdf,png}
│   ├── fig_hurricane_exposure_map.{pdf,png}
│   ├── fig_radii_agreement[_frame|_strict].{pdf,png}
│   ├── adm2_counts_{34,64}kt_1980_2025.parquet
│   ├── exposing_storms_{34,64}kt_1980_2025.parquet
│   ├── tracks_{34,64}kt_1980_2025.parquet
│   ├── adm2_geom_rel.parquet
│   ├── red_ramp.json
│   ├── radii
│   ├── anderson
│   ├── helene
│   └── patricia
├── create_folder_structure.R
├── README.md
```

## How to run

``` sh
git clone <repo_url>
cd gtropic_paper

# warm the gtropic cache once (all tables, 1980-2026)
Rscript code/09_fetch_all_gtropic.R

# global exposure maps, per threshold
python3 code/00_make_red_ramp.py
python3 code/01_tally_exposure.py 34 && python3 code/02_extract_tracks.py 34
python3 code/01_tally_exposure.py 64 && python3 code/02_extract_tracks.py 64
python3 code/03_prep_geom.py
python3 code/04_make_figure.py 34
python3 code/04_make_figure.py 64

# wind-radii validation
Rscript code/05_fetch_radii_agreement.R
Rscript code/07_fixed_frame_agreement.R
Rscript code/08_storm_list_34kt.R
python3 code/06_plot_radii_agreement.py 20 fixed

# figures
Rscript code/10_fetch_helene.R && Rscript code/14_fetch_patricia.R
python3 code/11_make_figure1.py
Rscript code/12_tally_anderson_metrics.R
python3 code/13_make_figure2.py
```

Scripts 01–04 depend on each other in order within a threshold; 06 requires 05;
07–08 require 05; 11 requires 03, 10 and 14; 13 requires 03 and 12.

## Dependencies

* R (≥ 4.3): `gtropic`, `dplyr`, `tidyr`, `arrow`, `here`
* Python (≥ 3.11): `pandas`, `pyarrow`, `geopandas`, `shapely`, `numpy`, `matplotlib`

## Data availability


### Access notes: 
`data/raw` (≈5 GB) and `data/intermediate` (≈15 GB) are not tracked in git;
they are rebuilt from the sources above, or the published `data/final` tables can be read
directly through `gtropic`.
