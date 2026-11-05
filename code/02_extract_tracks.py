"""Pull full IBTrACS tracks for every storm that produced >=1 event at the threshold.
Usage: python3 code/02_extract_tracks.py <knots>"""
import pandas as pd, sys

KT   = int(sys.argv[1]) if len(sys.argv) > 1 else 34
keep = set(pd.read_parquet(f'output/exposing_storms_{KT}kt_1980_2025.parquet').STORM_ID)

cols = ['SID','SEASON','BASIN','NAME','ISO_TIME','LAT','LON','USA_WIND','WMO_WIND','NATURE']
it = pd.read_csv('data/raw/ibtracs.since1980.list.v04r01.csv', usecols=cols,
                 skiprows=[1], low_memory=False, chunksize=500_000,
                 keep_default_na=False, na_values=[''])  # 'NA' = North Atlantic basin
trk = pd.concat([c[c.SID.isin(keep)] for c in it], ignore_index=True)

for c in ('LAT','LON','USA_WIND','WMO_WIND'):
    trk[c] = pd.to_numeric(trk[c], errors='coerce')
trk = trk.dropna(subset=['LAT','LON']).sort_values(['SID','ISO_TIME'])
trk.to_parquet(f'output/tracks_{KT}kt_1980_2025.parquet', index=False)

print(f'{KT} kt | storms needed {len(keep):,} | matched {trk.SID.nunique():,} '
      f'| missing {len(keep - set(trk.SID))} | points {len(trk):,}')
