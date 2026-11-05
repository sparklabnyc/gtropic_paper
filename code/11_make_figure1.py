"""Figure 1. Global ADM2 wind-exposure counts (1980-2025) beside two worked
cases - Hurricane Helene (2024, Atlantic) and Hurricane Patricia (2015, eastern
Pacific) - each rendered in wind, precipitation and flood.

Rows are no longer one wind threshold each. The case panels previously repeated
the same three hazard fields twice, differing only in which wind set was
outlined, so both thresholds are now outlined in every case panel (orange
>=34 kt, near-black >=64 kt) and the freed row carries a second storm. The
world maps keep their own threshold, labelled at the left of each.

The case panels draw every ADM2 unit whose population-weighted centroid came
within FRAME_KM of the track, coloured by its realised exposure - not masked to
any wind threshold, because precipitation and flooding do not have to coincide
with wind. The gap between outline and colour is the point: within 300 km of
Helene, 572 units holding 45.0M people never reached 34 kt, yet 234 of them
flooded and one took 265 mm of rain.

Wind and precipitation ramps are normalised jointly across the two storms, so a
colour means the same exposure in both rows.

Usage: python3 code/11_make_figure1.py
"""
import geopandas as gpd, pandas as pd, numpy as np, shapely, json
import matplotlib as mpl; mpl.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.collections import LineCollection
from matplotlib.colors import LinearSegmentedColormap, PowerNorm, Normalize
from matplotlib.patches import Polygon as MplPolygon
from matplotlib.lines import Line2D
from matplotlib.cm import ScalarMappable
from matplotlib.gridspec import GridSpec

# ---------------------------------------------------------------- configuration
BLUE  = ['#cde2fb', '#9ec5f4', '#6da7ec', '#3987e5', '#1c5cab', '#0d366b']
RED   = json.load(open('output/red_ramp.json'))          # lightness-matched to blue
GREEN = ['#e4f1e8', '#b9ddc4', '#83c39b', '#4ba277', '#227d5c', '#0c5240']
PURPL = ['#ece7f3', '#cfc3e3', '#ad99cf', '#8a6bb5', '#6a4696', '#472a6b']

FRAME_KM = 300.0                 # pop-centroid distance defining the case frame
ZERO_G   = '#bcc1c6'             # framed unit with zero of this exposure. Kept
                                 # distinctly darker than LAND (#e0ded7), which
                                 # is background: at grey88 the two matched in
                                 # lightness and read as one category.

# Both wind sets are outlined in every case panel. They nest (>=64 kt is a
# strict subset of >=34 kt), so they are separated by hue at equal weight; the
# 64 kt outline is drawn last to stay legible where the two rings touch.
THRESH = [dict(kt=34, color='#c2410c'),       # orange
          dict(kt=64, color='#1a1a1a')]       # near-black

# World maps: one wind threshold each, labelled at the left of its own map.
WORLD = [
    dict(kt=34, ramp=BLUE, ticks=[1, 5, 10, 20, 40, 60],
         label='Tropical cyclone-force exposures by ADM2, 1980–2025',
         row_label='Tropical cyclone-force\n≥34 kt'),
    dict(kt=64, ramp=RED,  ticks=[1, 3, 5, 10, 15],
         label='Hurricane-force exposures by ADM2, 1980–2025',
         row_label='Hurricane-force\n≥64 kt'),
]

# Case storms. Each extent contains every ADM2 unit the storm drove to 34 kt -
# for Helene including the three on the Yucatan Peninsula, for Patricia
# including the mainland bodies of the two Colima/Jalisco municipalities whose
# offshore Revillagigedo holdings (to 114.8 W) are clipped. Longitude spans are
# set so both panels carry the same projected aspect and fill their grid cells
# identically.
CASES = [
    dict(dir='helene',   title='Hurricane Helene, 24–29 September 2024',
         extent=(-94.0, -73.0, 19.0, 41.5), lat0=30.25),
    dict(dir='patricia', title='Hurricane Patricia, 20–24 October 2015',
         extent=(-106.6, -91.2, 11.35, 29.25), lat0=20.30),
]

OCEAN, LAND, FRAME_G, INK, INK2 = '#f7f8f9', '#e0ded7', '#dde1e4', '#0b0b0b', '#52514e'
SEA_CASE = '#eef2f6'                     # case panels: cooler sea
TRACK, EDGE = '#5f6b76', '#c9c7c0'

A1, A2, A3, A4 = 1.340264, -0.081106, 0.000893, 0.003796   # Equal Earth, Savric 2018
LAT_N, LAT_S = 68.0, -58.0


def project(xy):
    lam = np.radians(np.asarray(xy[:, 0], float))
    phi = np.radians(np.clip(np.asarray(xy[:, 1], float), -90, 90))
    th  = np.arcsin(np.sqrt(3) / 2 * np.sin(phi)); t2 = th * th
    den = 3 * (9*A4*t2**4 + 7*A3*t2**3 + 3*A2*t2 + A1)
    return np.column_stack([2*np.sqrt(3)*lam*np.cos(th)/den,
                            th * (A1 + t2*(A2 + t2*(A3 + A4*t2)))])


def pline(lo, la):
    return project(np.column_stack([np.asarray(lo, float), np.asarray(la, float)]))


def cbar(fig, ax, norm, cmap, ticks, label, fmt=None, zero_swatch=False):
    """Thin horizontal colourbar tucked under a panel. `zero_swatch` prepends the
    grey chip used for a framed unit carrying none of that exposure; the world
    maps have no such class, so they pass False."""
    b = ax.get_position()
    off = 0.0
    if zero_swatch:
        sw = fig.add_axes([b.x0, b.y0 - 0.034, 0.0085, 0.011])
        sw.set_xticks([]); sw.set_yticks([])
        sw.set_facecolor(ZERO_G)
        for sp in sw.spines.values(): sp.set_linewidth(0.5); sp.set_edgecolor(EDGE)
        sw.set_xlabel('0', fontsize=6.2, color=INK2, labelpad=2.0)
        off = 0.0145
    cax = fig.add_axes([b.x0 + off, b.y0 - 0.034, b.width * 0.74 - off, 0.011])
    cb = fig.colorbar(ScalarMappable(norm=norm, cmap=cmap), cax=cax,
                      orientation='horizontal')
    cb.set_ticks(ticks)
    if fmt: cb.ax.set_xticklabels([fmt(t) for t in ticks])
    cb.ax.tick_params(labelsize=6.2, colors=INK2, length=2.2, width=0.5, pad=1.6)
    cb.outline.set_linewidth(0.5); cb.outline.set_edgecolor(EDGE)
    cax.set_title(label, fontsize=7.0, color=INK, loc='left', pad=3.2)
    return cb


def load_case(cfg, geom_ll):
    """Read one storm's gtropic extract and build its panel geodataframe."""
    d   = cfg['dir']
    fr  = pd.read_parquet(f'output/{d}/frame.parquet')
    wd  = pd.read_parquet(f'output/{d}/wind.parquet')
    pr  = pd.read_parquet(f'output/{d}/precip.parquet')
    flp = pd.read_parquet(f'output/{d}/flood.parquet')
    trk = pd.read_parquet(f'output/{d}/track.parquet').sort_values('ISO_TIME')

    lo0, lo1, la0, la1 = cfg['extent']
    case = geom_ll.cx[lo0:lo1, la0:la1] \
                  .merge(wd,  on='ADM2_ID', how='left') \
                  .merge(pr,  on='ADM2_ID', how='left') \
                  .merge(flp, on='ADM2_ID', how='left')
    frame_ids = set(fr.ADM2_ID[fr.STORM_DIST_KM <= FRAME_KM])
    case['IN_FRAME'] = case.ADM2_ID.isin(frame_ids)
    # inside the frame an absent record is a measured zero, not missing data:
    # every framed unit has a precipitation series, and a unit with no
    # intersecting flood polygon is one where no flood was detected.
    _vals = ['VMAX_SUST_MS', 'VMAX_KT', 'PRECIP_MM', 'PROP_FLOODED_POP']
    case.loc[case.IN_FRAME, _vals] = case.loc[case.IN_FRAME, _vals].fillna(0.0)

    print(f'  {d}:', flush=True)
    for t in THRESH:
        _need = set(wd.ADM2_ID[wd.VMAX_KT >= t['kt']])
        _have = _need & set(case.ADM2_ID)
        assert _have == _need, f"{d} {t['kt']} kt: {len(_need - _have)} unit(s) outside extent"
        print(f"    {t['kt']} kt set: all {len(_need)} units inside panel extent", flush=True)
    _in = set(case.ADM2_ID[case.geometry.bounds.eval(
        f'miny >= {la0} and maxy <= {la1} and minx >= {lo0} and maxx <= {lo1}')])
    print(f'    {FRAME_KM:.0f} km frame: {len(frame_ids & _in)} of {len(frame_ids)} '
          f'units fully inside extent ({len(frame_ids - _in)} clipped)', flush=True)
    print(f'    box {len(case):,} ADM2 ({case.IN_FRAME.sum():,} framed) | '
          f'precip max {pr.PRECIP_MM.max():.0f} mm | vmax {wd.VMAX_SUST_MS.max():.1f} m/s',
          flush=True)

    stat = fr.merge(wd.drop(columns='STORM_DIST_KM'), on='ADM2_ID', how='left') \
             .merge(pr, on='ADM2_ID', how='left') \
             .merge(flp, on='ADM2_ID', how='left')
    return dict(cfg, case=case, wd=wd, pr=pr, trk=trk,
                stat=stat[stat.STORM_DIST_KM <= FRAME_KM])


# ------------------------------------------------------------------------ data
print('loading ...', flush=True)
geom_ll = gpd.read_parquet('output/adm2_geom_rel.parquet')       # WGS84 lon/lat

# world-map geometry, projected once and shared by both rows
geom_ee = geom_ll.copy()
geom_ee['geometry'] = shapely.transform(geom_ee.geometry.values, project)

cases = [load_case(c, geom_ll) for c in CASES]

# one normalisation per hazard across both storms, so colour is comparable
KMAX = max(float(c['wd'].VMAX_SUST_MS.max()) for c in cases)
PMAX = max(float(c['pr'].PRECIP_MM.max())    for c in cases)
print(f'  shared scales: wind 0–{KMAX:.1f} m/s | precip 0–{PMAX:.0f} mm', flush=True)

PANELS = [
    ('VMAX_SUST_MS',     LinearSegmentedColormap.from_list('wd', BLUE),
     Normalize(0, KMAX), 'Maximum sustained wind (m/s)',
     [10, 20, 30, 40, round(KMAX)], lambda t: f'{t:g}'),
    ('PRECIP_MM',        LinearSegmentedColormap.from_list('pr', GREEN),
     Normalize(0, PMAX), 'Precipitation (mm)',
     [130, 260, 390, round(PMAX)], lambda t: f'{t:g}'),
    ('PROP_FLOODED_POP', LinearSegmentedColormap.from_list('fl', PURPL),
     Normalize(0, 1), 'Proportion of population flooded',
     [0.25, 0.5, 0.75, 1.0], lambda t: f'{t:g}'),
]

# ---------------------------------------------------------------------- figure
fig = plt.figure(figsize=(17.4, 8.6), facecolor='white')
gs  = GridSpec(2, 4, figure=fig, width_ratios=[2.25, 1, 1, 1],
               left=0.035, right=0.992, top=0.945, bottom=0.085,
               wspace=0.045, hspace=0.30)

row_case_axes = []

for r, (WCFG, C) in enumerate(zip(WORLD, cases)):
    # ---------------------------------------------------------- (a,e) world map
    KT   = WCFG['kt']
    CMAP = LinearSegmentedColormap.from_list(f'ramp{KT}', WCFG['ramp'])
    ax = fig.add_subplot(gs[r, 0]); ax.set_axis_off()
    cnt = pd.read_parquet(f'output/adm2_counts_{KT}kt_1980_2025.parquet')
    trw = pd.read_parquet(f'output/tracks_{KT}kt_1980_2025.parquet')

    lo, la = np.linspace(-180, 180, 721), np.linspace(LAT_S, LAT_N, 200)
    bound = np.vstack([pline(lo, np.full_like(lo, LAT_N)),
                       pline(np.full_like(la, 180), la[::-1]),
                       pline(lo[::-1], np.full_like(lo, LAT_S)),
                       pline(np.full_like(la, -180), la)])
    ax.add_patch(MplPolygon(bound, closed=True, facecolor=OCEAN,
                            edgecolor=EDGE, lw=0.6, zorder=1))
    ax.add_collection(LineCollection(
        [pline(lo, np.full_like(lo, v)) for v in (-30, 0, 30, 60)] +
        [pline(np.full_like(la, v), la) for v in (-120, -60, 0, 60, 120)],
        colors='white', linewidths=0.5, zorder=2))

    segs = []
    for _, d in trw.groupby('SID', sort=False):
        xy  = np.column_stack([((d.LON.to_numpy() + 180) % 360) - 180, d.LAT.to_numpy()])
        cut = np.nonzero(np.abs(np.diff(xy[:, 0])) > 180)[0] + 1
        segs += [project(p) for p in np.split(xy, cut) if len(p) > 1]

    g   = geom_ee.merge(cnt, on='ADM2_ID', how='left')
    hit = g[g.N_EVENTS.notna()]
    g.plot(ax=ax, color=LAND, linewidth=0, zorder=3)
    ax.add_collection(LineCollection(segs, colors=TRACK, linewidths=0.2,
                                     alpha=0.17, zorder=4, capstyle='round'))
    vmax  = int(hit.N_EVENTS.max())
    wnorm = PowerNorm(gamma=0.5, vmin=1, vmax=vmax)
    hit.plot(ax=ax, column='N_EVENTS', cmap=CMAP, norm=wnorm, linewidth=0, zorder=5)

    ax.set_aspect('equal')
    ax.set_xlim(bound[:, 0].min() - 0.03, bound[:, 0].max() + 0.03)
    ax.set_ylim(bound[:, 1].min() - 0.03, bound[:, 1].max() + 0.03)
    cbar(fig, ax, wnorm, CMAP, WCFG['ticks'] + [vmax], WCFG['label'],
         fmt=lambda t: f'{t:g}')

    # threshold label, left of its own world map
    ax.text(-0.028, 0.5, WCFG['row_label'], transform=ax.transAxes, rotation=90,
            ha='center', va='center', fontsize=9.5, fontweight='bold', color=INK,
            linespacing=1.45)

    # ------------------------------------------- (b-d, f-h) one case storm, both
    #                                              wind sets outlined in each
    case, wd, trk, fs = C['case'], C['wd'], C['trk'], C['stat']
    lo0, lo1, la0, la1 = C['extent']

    keep  = {t['kt']: set(wd.ADM2_ID[wd.VMAX_KT >= t['kt']]) for t in THRESH}
    rings = {}
    for t in THRESH:
        # close simplification slivers before dissolving, otherwise interior
        # county edges survive as stray dashes
        ring = shapely.union_all(
            shapely.buffer(case.geometry[case.ADM2_ID.isin(keep[t['kt']])].values, 0.03))
        rings[t['kt']] = gpd.GeoSeries([shapely.buffer(ring, -0.03)])

    lines = []
    for t in THRESH:
        s = fs[fs.ADM2_ID.isin(keep[t['kt']])]
        lines.append((t['color'],
                      f"≥{t['kt']} kt:  {len(s):,} units · {s.POP.sum()/1e6:.1f} M people"))
    out = fs[~fs.ADM2_ID.isin(keep[34])]
    lines.append(('none',
                  f'below 34 kt, within {FRAME_KM:.0f} km:  {len(out):,} units · '
                  f'{out.POP.sum()/1e6:.1f} M people\nup to {out.PRECIP_MM.max():.0f} mm · '
                  f'{int(out.PROP_FLOODED_POP.notna().sum())} of them flooded'))
    print(f"  {C['dir']}: " + ' | '.join(l.replace(chr(10), ' ') for _, l in lines),
          flush=True)

    case_axes = []
    for c, (col, cmap, norm, lab, ticks, fmt) in enumerate(PANELS, start=1):
        ax = fig.add_subplot(gs[r, c]); ax.set_axis_off()
        ax.set_facecolor(SEA_CASE)
        ax.add_patch(plt.Rectangle((lo0, la0), lo1 - lo0, la1 - la0,
                                   facecolor=SEA_CASE, edgecolor=EDGE, lw=0.6, zorder=0))

        case.plot(ax=ax, color=LAND, linewidth=0, zorder=1)             # land
        sel = case[case.IN_FRAME & case[col].notna()]
        zero, pos = sel[sel[col] <= 0], sel[sel[col] > 0]
        if len(zero):
            zero.plot(ax=ax, color=ZERO_G, linewidth=0.08, edgecolor='white', zorder=2)
        if len(pos):
            pos.plot(ax=ax, column=col, cmap=cmap, norm=norm,
                     linewidth=0.08, edgecolor='white', zorder=3)
        print(f'      {col}: {len(zero)} zero / {len(pos)} positive', flush=True)

        for t in THRESH:                       # 34 kt first, 64 kt over it
            rings[t['kt']].boundary.plot(ax=ax, color=t['color'], linewidth=0.9,
                                         zorder=4 + THRESH.index(t))
        # white casing keeps the track separable from the near-black 64 kt ring
        ax.plot(trk.LON, trk.LAT, color=INK, lw=1.0, zorder=6, solid_capstyle='round',
                path_effects=[pe.withStroke(linewidth=2.6, foreground='white')])

        if c == 1:
            leg = ax.legend(
                [Line2D([], [], color=col_, lw=1.5) for col_, _ in lines],
                [txt for _, txt in lines],
                loc='upper right', fontsize=6.3, labelspacing=0.62,
                handlelength=1.25, handletextpad=0.55, borderpad=0.5,
                borderaxespad=0.45, framealpha=0.78, facecolor='white',
                edgecolor='none', labelcolor=INK)
            leg.set_zorder(7)
            for txt in leg.get_texts(): txt.set_linespacing(1.5)

        ax.set_aspect(1 / np.cos(np.radians(C['lat0'])))
        ax.set_xlim(lo0, lo1); ax.set_ylim(la0, la1)
        cbar(fig, ax, norm, cmap, ticks, lab, fmt=fmt, zero_swatch=True)
        case_axes.append(ax)
    row_case_axes.append(case_axes)

# panel letters
axes_main = [a for a in fig.axes if a.get_position().height > 0.05]
for ax, L in zip(axes_main, 'abcdefgh'):
    ax.text(0.0, 1.012, L, transform=ax.transAxes, fontsize=10.5,
            fontweight='bold', color=INK, ha='left', va='bottom')

# storm header over each case row
for C, axs in zip(CASES, row_case_axes):
    x0 = min(a.get_position().x0 for a in axs)
    x1 = max(a.get_position().x1 for a in axs)
    y1 = max(a.get_position().y1 for a in axs)
    fig.text((x0 + x1) / 2, y1 + 0.028, C['title'], fontsize=10.5,
             fontweight='bold', color=INK, ha='center', va='center')
    fig.lines.append(mpl.lines.Line2D([x0, x1], [y1 + 0.017, y1 + 0.017],
                                      transform=fig.transFigure, color=EDGE, lw=0.7))

for ext in ('png', 'pdf'):
    fig.savefig(f'output/fig1_global_and_case.{ext}', dpi=300, facecolor='white')
print('-> output/fig1_global_and_case.png')
