"""Load ADM2 polygons, re-cut the world at CUT_LON so the frame can be centred
on LON0, simplify, cache. Output longitudes are relative to LON0, in [-180,180].
"""
import geopandas as gpd, pandas as pd, os
from shapely.geometry import box
from shapely.affinity import translate
from shapely.ops import unary_union

CUT_LON = 180.0                 # standard antimeridian cut: Equal Earth on its
LON0    = CUT_LON - 180.0       # default 0 deg central meridian

print('reading 550MB geojson ...', flush=True)
g = gpd.read_file('data/raw/geoBoundariesCGAZ_ADM2.geojson',
                  engine='pyogrio', columns=['shapeID'])
g = g.rename(columns={'shapeID': 'ADM2_ID'})
g['geometry'] = g.geometry.simplify(0.01).buffer(0)
g = g[~g.geometry.is_empty & g.geometry.notna()]
print(f'  {len(g):,} polygons simplified', flush=True)

W, E = box(-180, -90, CUT_LON, 90), box(CUT_LON, -90, 180, 90)
dW, dE = -LON0, -LON0 - 360.0

def recut(geom):
    minx, _, maxx, _ = geom.bounds
    if maxx <= CUT_LON: return translate(geom, xoff=dW)
    if minx >= CUT_LON: return translate(geom, xoff=dE)
    w, e = geom.intersection(W), geom.intersection(E)
    parts = [translate(p, xoff=d) for p, d in ((w, dW), (e, dE)) if not p.is_empty]
    return unary_union(parts) if parts else geom

straddle = ((g.bounds.minx < CUT_LON) & (g.bounds.maxx > CUT_LON)).sum()
print(f'  {straddle} polygons straddle {CUT_LON}E -> split', flush=True)
g['geometry'] = g.geometry.apply(recut)
g = g[~g.geometry.is_empty & g.geometry.notna()]

g.to_parquet('output/adm2_geom_rel.parquet')
print(f'cached {len(g):,} polygons (lon relative to {LON0}) -> output/adm2_geom_rel.parquet')

# Join check against whichever exposure tallies 01_tally_exposure.py has written.
# (An earlier version read a single hard-coded 'adm2_tc_event_counts' file that no
# script produces, so this step raised FileNotFoundError on every run.)
for kt in (34, 64):
    f = f'output/adm2_counts_{kt}kt_1980_2025.parquet'
    if not os.path.exists(f):
        print(f'  {kt} kt counts not built yet - skipping join check')
        continue
    cnt = pd.read_parquet(f)
    print(f'  {kt} kt counts join check: '
          f'{cnt.ADM2_ID.isin(set(g.ADM2_ID)).sum():,} of {len(cnt):,}')
