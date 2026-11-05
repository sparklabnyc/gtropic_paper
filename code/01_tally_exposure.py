"""Tally ADM2-events at a wind threshold, 1980-2025, and list the storms responsible.
Usage: python3 code/01_tally_exposure.py <knots>     (34 = TC-force, 64 = hurricane-force)
"""
import pandas as pd, pyarrow.parquet as pq, os, sys

KT     = int(sys.argv[1]) if len(sys.argv) > 1 else 34
MS     = round(KT * 0.5144, 4)      # project convention: 34 kt = 17.4896, 64 kt = 32.9216
YEARS  = range(1980, 2026)
SRC    = 'data/intermediate/02_wind/a_best_track_data'
print(f'threshold: {KT} kt = {MS} m/s')

counts, storms = {}, {}
for yr in YEARS:
    f = f'{SRC}/{yr}.parquet'
    if not os.path.exists(f):
        print(f'  !! missing {yr}'); continue
    df  = pq.read_table(f, columns=['ADM2_ID','STORM_ID','VMAX_SUST_MS','STORM_NAME']).to_pandas()
    hit = df[df.VMAX_SUST_MS >= MS].drop_duplicates(['ADM2_ID','STORM_ID'])
    for k, v in hit.ADM2_ID.value_counts().items():
        counts[k] = counts.get(k, 0) + int(v)
    for sid, g in hit.groupby('STORM_ID'):
        storms[sid] = (g.STORM_NAME.iloc[0], yr, len(g))

cnt = (pd.Series(counts, name='N_EVENTS').rename_axis('ADM2_ID').reset_index()
         .sort_values('N_EVENTS', ascending=False))
cnt.to_parquet(f'output/adm2_counts_{KT}kt_1980_2025.parquet', index=False)
st = pd.DataFrame([(k, *v) for k, v in storms.items()],
                  columns=['STORM_ID','STORM_NAME','SEASON','N_ADM2_EVENTS'])
st.to_parquet(f'output/exposing_storms_{KT}kt_1980_2025.parquet', index=False)

print(f'ADM2s with >=1 event : {len(cnt):,} of 49,349')
print(f'Total ADM2-events    : {cnt.N_EVENTS.sum():,}')
print(f'Storms responsible   : {len(st):,}')
print(f'Max for one ADM2     : {cnt.N_EVENTS.max()}')
print(f'median / q90 / q99   : {cnt.N_EVENTS.median():.0f} / {cnt.N_EVENTS.quantile(.9):.0f} / {cnt.N_EVENTS.quantile(.99):.0f}')
