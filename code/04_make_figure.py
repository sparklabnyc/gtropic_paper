"""Global map: ADM2 wind-exposure event counts, 1980-2025, with the full IBTrACS
track of every storm that produced >=1 such event.
Equal Earth (equal-area) on its default 0 deg central meridian.
Usage: python3 code/04_make_figure.py <knots>"""
import geopandas as gpd, pandas as pd, numpy as np, shapely, json, sys
import matplotlib as mpl; mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import LinearSegmentedColormap, PowerNorm
from matplotlib.patches import Polygon as MplPolygon
from matplotlib.cm import ScalarMappable

KT = int(sys.argv[1]) if len(sys.argv) > 1 else 34
CFG = {
 34: dict(ramp=['#cde2fb','#9ec5f4','#6da7ec','#3987e5','#1c5cab','#0d366b'],
          ticks=[1,5,10,20,40,60], out='fig_tc_exposure_map',
          label='Counts of tropical cyclone-force exposure by ADM2, 1980–2025'),
 64: dict(ramp=json.load(open('output/red_ramp.json')),      # lightness-matched to blue
          ticks=[1,3,5,10,15], out='fig_hurricane_exposure_map',
          label='Counts of hurricane-force exposure by ADM2, 1980–2025'),
}[KT]

A1, A2, A3, A4 = 1.340264, -0.081106, 0.000893, 0.003796   # Equal Earth, Savric 2018
LON0, LAT_N, LAT_S = 0.0, 68.0, -58.0

def project(xy):
    lam = np.radians(np.asarray(xy[:, 0], float))
    phi = np.radians(np.clip(np.asarray(xy[:, 1], float), -90, 90))
    th  = np.arcsin(np.sqrt(3) / 2 * np.sin(phi)); t2 = th * th
    den = 3 * (9*A4*t2**4 + 7*A3*t2**3 + 3*A2*t2 + A1)
    return np.column_stack([2*np.sqrt(3)*lam*np.cos(th)/den,
                            th * (A1 + t2*(A2 + t2*(A3 + A4*t2)))])

def pline(lo, la):
    return project(np.column_stack([np.asarray(lo, float), np.asarray(la, float)]))

CMAP  = LinearSegmentedColormap.from_list('ramp', CFG['ramp'])
TRACK = '#5f6b76'
OCEAN, LAND, INK, INK2 = '#f7f8f9', '#e0ded7', '#0b0b0b', '#52514e'

geom = gpd.read_parquet('output/adm2_geom_rel.parquet')
cnt  = pd.read_parquet(f'output/adm2_counts_{KT}kt_1980_2025.parquet')
trk  = pd.read_parquet(f'output/tracks_{KT}kt_1980_2025.parquet')

geom['geometry'] = shapely.transform(geom.geometry.values, project)
g   = geom.merge(cnt, on='ADM2_ID', how='left')
hit = g[g.N_EVENTS.notna()]

trk['X'] = (trk.LON - LON0 + 180) % 360 - 180
segs = []
for _, d in trk.groupby('SID', sort=False):
    xy  = np.column_stack([d.X.to_numpy(), d.LAT.to_numpy()])
    cut = np.nonzero(np.abs(np.diff(xy[:, 0])) > 180)[0] + 1
    segs += [project(p) for p in np.split(xy, cut) if len(p) > 1]

fig = plt.figure(figsize=(16, 9.2), facecolor='white')
ax  = fig.add_axes([0.015, 0.115, 0.97, 0.845]); ax.set_axis_off()

lo, la = np.linspace(-180, 180, 721), np.linspace(LAT_S, LAT_N, 200)
frame = np.vstack([pline(lo, np.full_like(lo, LAT_N)),
                   pline(np.full_like(la, 180), la[::-1]),
                   pline(lo[::-1], np.full_like(lo, LAT_S)),
                   pline(np.full_like(la, -180), la)])
ax.add_patch(MplPolygon(frame, closed=True, facecolor=OCEAN,
                        edgecolor='#c9c7c0', lw=0.8, zorder=1))
ax.add_collection(LineCollection(
    [pline(lo, np.full_like(lo, v)) for v in (-30, 0, 30, 60)] +
    [pline(np.full_like(la, v), la) for v in (-120, -60, 0, 60, 120)],
    colors='white', linewidths=0.7, zorder=2))

g.plot(ax=ax, color=LAND, linewidth=0, zorder=3)
ax.add_collection(LineCollection(segs, colors=TRACK, linewidths=0.26,
                                 alpha=0.19, zorder=4, capstyle='round'))
vmax = int(hit.N_EVENTS.max())
norm = PowerNorm(gamma=0.5, vmin=1, vmax=vmax)
hit.plot(ax=ax, column='N_EVENTS', cmap=CMAP, norm=norm, linewidth=0, zorder=5)

ax.set_aspect('equal')
ax.set_xlim(frame[:, 0].min() - 0.03, frame[:, 0].max() + 0.03)
ax.set_ylim(frame[:, 1].min() - 0.03, frame[:, 1].max() + 0.03)

cax = fig.add_axes([0.015, 0.062, 0.28, 0.022])
cb  = fig.colorbar(ScalarMappable(norm=norm, cmap=CMAP), cax=cax, orientation='horizontal')
cb.set_ticks(CFG['ticks'] + [vmax])
cb.ax.tick_params(labelsize=9, colors=INK2, length=3, width=0.7, pad=2)
cb.outline.set_linewidth(0.6); cb.outline.set_edgecolor('#c9c7c0')
cax.set_title(CFG['label'], fontsize=9.5, fontweight='bold', color=INK, loc='left', pad=6)

for ext in ('png', 'pdf'):
    fig.savefig(f"output/{CFG['out']}.{ext}", dpi=300, facecolor='white')
print(f"{KT} kt -> output/{CFG['out']}.png  (ADM2s {len(hit):,}, storms {trk.SID.nunique():,}, max {vmax})")
