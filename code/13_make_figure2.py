"""Figure 2. Tropical cyclone exposure worldwide under three hazard metrics,
after Anderson et al. (2020, EHP 128:107009) Figure 5.

Average ADM2-level storm exposures per decade, stacked vertically on Equal
Earth as hers are. Each panel is normalised by its own period of record, as
hers were, because the metrics do not share a span.

Her Figure 5 has four panels: rain, wind, flood and tornado. Tornado is dropped
here because it came from NOAA Storm Events, which is US-only, and G-TROPIC
carries no global equivalent. The three shown are therefore exactly the subset
of her panels that generalise worldwide, under the same criteria.

Usage: python3 code/13_make_figure2.py
"""
import geopandas as gpd, pandas as pd, numpy as np, shapely
import matplotlib as mpl; mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import LinearSegmentedColormap, BoundaryNorm
from matplotlib.patches import Polygon as MplPolygon, Rectangle
from matplotlib.cm import ScalarMappable
from matplotlib.gridspec import GridSpec

RAMP = ['#f4e8d8', '#f0cfa0', '#e9ab6b', '#dd8246', '#c75c33', '#a63c2b',
        '#7d2622', '#511a1a']
OCEAN, LAND, INK, INK2, EDGE = '#f7f8f9', '#e0ded7', '#0b0b0b', '#52514e', '#c9c7c0'
TRACK = '#5f6b76'

A1, A2, A3, A4 = 1.340264, -0.081106, 0.000893, 0.003796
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


cnt = pd.read_parquet('output/anderson/adm2_metric_counts_by_year.parquet')
cov = pd.read_parquet('output/anderson/year_coverage.parquet')

# ---------------------------------------------------- periods of record (SPAN)
#
# Each metric is normalised by its own period of record, which is Anderson's
# method, not a departure from it: her four panels ran rain 1988-2011, wind
# 1988-2018, flood 1996-2018 and tornado 1988-2018, precisely because the
# metrics do not share a span. Unequal spans between panels here are expected.
#
# WIND and RAIN take the full record. Both are stable across it - 49,349 ADM2
# and 60-85 storms in every year from 1980 to 2025, and no trend in either
# annual exposure tally.
#
# FLOOD cannot take the full record, and this is the one judgement call in the
# figure. The Groundsource flood inventory is not a stationary observing system:
# it grows by three orders of magnitude, from 497 flood events globally in 2000
# to 399,147 in 2024. Storm-linked ADM2 exposures follow it exactly:
#
#     2000      12      2010   3,108      2018    7,555
#     2002      11      2012   2,406      2020   10,172
#     2004   1,018      2014   2,049      2022    8,010
#     2006     498      2016   5,098      2024   13,294
#     2008   2,039                        2025   11,137
#
# That is detection improving, not floods becoming a thousand times more common.
# Averaged over 2000-2025 it produces a number that is not a rate of anything:
# 77.7% of all exposures in that span fall in its last 10 years and 6.3% fall in
# its first 10, so the map would show where detection got good, labelled as
# climatology.
#
# This is the same trap Anderson avoided by starting her flood metric at 1996 -
# the year NOAA Storm Events coverage CHANGED, i.e. the first year of stable
# coverage. An earlier version of this script picked the start year with
#
#     SPAN['flood'] = (int(cov.SEASON[cov.HAS_FLOOD].min()), 2025)
#
# which finds the first year with ANY record (2000) rather than the first usable
# one, and so does the opposite of what she did. Do not reinstate it.
#
# 2016 is chosen on evidence. Fitting a log-linear trend to the annual global
# counts for every candidate start year, the trend is significant for every
# start through 2015 and first falls out of significance at 2016 (x1.8/decade,
# p = 0.07). Two things recommend that cut: it is the earliest window with no
# statistically detectable coverage trend, and it is exactly one decade, so
# "exposures per decade" is a direct count rather than a rate extrapolated
# across a span the data do not support.
#
# The honest caveat, which belongs in the manuscript caption: an undetectable
# trend is not a demonstrated absence of one. The point estimate still rises
# across 2016-2025, and ten points have little power. Panel c is detected flood
# exposure over one recent decade. It is not a flood climatology, and it must
# not be read against panels a and b as a like-for-like rate.
#
# Cost of reverting to 2000-2025, if anyone is tempted: 98.3% of ADM2 move to a
# different legend bin, 94.2% of them upward, and the median rate falls from
# 4.00 to 1.54 per decade purely by averaging in sixteen thin years.
SPAN = {
    'wind':     (1980, 2025),
    'rain':     (1980, 2025),                       # ERA5-Land reaches 1980
    'flood':    (2016, 2025),                       # see above - NOT cov-derived
    'distance': (1980, 2025),                       # tallied by 12_, not plotted
}
assert cov.loc[cov.SEASON.between(*SPAN['flood']), 'HAS_FLOOD'].all(), \
    'flood span covers a year with no flood records'

# (metric, title). What each panel actually means is written out below rather
# than drawn on the figure - it belongs in the manuscript caption, where it can
# be edited without re-rendering, and the figure stays legible at column width.
#
#   a  WIND   A unit is exposed when the modelled peak sustained wind at its
#             population-weighted centroid reaches gale force. Winds come from
#             stormwindmodel, the same parametric model Anderson used, so this
#             panel is directly comparable to hers. Wind is bound most tightly
#             to the storm core and is the most restrictive of the three.
#
#   b  RAIN   A unit is exposed when it receives at least 75 mm of rain over
#             the four days around the storm's closest approach, with the track
#             passing within 500 km of its centroid. Rain reaches far inland and
#             often to the left of the track, so this panel marks many units
#             that never saw gale-force wind.
#
#   c  FLOOD  A unit is exposed when a flood event begins within two days of
#             the storm's closest approach, with the track passing within
#             500 km. Detection in the underlying flood inventory grows roughly
#             a thousandfold across the record, so this panel covers one recent
#             decade only and shows detected flood extent, NOT flood
#             climatology. It should not be read against the other two panels
#             as though it were a like-for-like rate.
ORDER = [('wind',  'Wind  ·  modelled sustained wind ≥34 kt'),
         ('rain',  'Rain  ·  ≥75 mm over −2 to +1 d, track ≤500 km'),
         ('flood', 'Flood  ·  event starting within 2 d, track ≤500 km')]

rate = []
for m, _ in ORDER:
    y0, y1 = SPAN[m]
    dec = (y1 - y0 + 1) / 10.0
    s = (cnt[(cnt.METRIC == m) & cnt.SEASON.between(y0, y1)]
         .groupby('ADM2_ID', as_index=False).N.sum())
    s['RATE'] = s.N / dec
    s['METRIC'] = m
    rate.append(s)
    print(f'{m:9s} {y0}-{y1} ({dec:.1f} dec)  ADM2 {len(s):6,}  '
          f'max {s.RATE.max():6.1f}  q99 {s.RATE.quantile(.99):5.1f}  '
          f'median {s.RATE.median():4.1f}')
rate = pd.concat(rate)

# Anderson's unit-width bins are kept below 4/decade so the low end stays
# directly comparable to her Figure 5; the widening is all above it, where she
# had no US counties. The top breaks are set from the realised global range -
# rain reaches 45/decade, against 17-18 for wind and distance.
BINS = [0, 1, 2, 3, 4, 6, 8, 12, 16, 24, np.inf]
# '>0-1', not '0-1': units with no exposure of this kind are not in the lowest
# class, they are drawn in the land colour and called out by their own legend
# swatch below. Anderson's lowest class did include true zeros, because every
# county in her domain was drawn; on a world map most ADM2 are never near a
# storm, so folding them into the pale end would be misleading.
LBL  = ['>0–1', '1–2', '2–3', '3–4', '4–6', '6–8', '8–12', '12–16', '16–24', '24+']
CMAP = LinearSegmentedColormap.from_list('and', RAMP, N=len(LBL))
NORM = BoundaryNorm(range(len(LBL) + 1), CMAP.N)
rate['BIN'] = pd.cut(rate.RATE, BINS, labels=False, right=False)

geom = gpd.read_parquet('output/adm2_geom_rel.parquet')
geom['geometry'] = shapely.transform(geom.geometry.values, project)

# Three Equal Earth maps stacked vertically, as Anderson's Figure 5 is. The
# projected map is 2.408:1, so at this width each panel is ~3.48 in tall; hspace
# is set wide enough for the three-line caption that sits above each map.
lo, la = np.linspace(-180, 180, 721), np.linspace(LAT_S, LAT_N, 200)
bound = np.vstack([pline(lo, np.full_like(lo, LAT_N)),
                   pline(np.full_like(la, 180), la[::-1]),
                   pline(lo[::-1], np.full_like(lo, LAT_S)),
                   pline(np.full_like(la, -180), la)])
PAD = 0.03

# ------------------------------------------------------------------- layout
# The maps are placed by hand rather than by GridSpec. With aspect='equal' a
# GridSpec cell that is not exactly MAP_AR wide letterboxes the map inside it,
# which is what leaves white gutters down the sides. Sizing each axes to the
# projection's own ratio makes the map fill it exactly.
#
# MAP_AR is derived from the padded limits actually set on each axes, not from
# the raw boundary, so it stays correct if LAT_N/LAT_S or PAD are retuned.
MAP_AR   = ((np.ptp(bound[:, 0]) + 2 * PAD) / (np.ptp(bound[:, 1]) + 2 * PAD))
FIG_W    = 8.6
LEFT, AXW = 0.012, 0.976
TTL_H    = 0.32              # inches between one map and the next panel's title
LEG_H    = 0.55              # inches reserved for the legend strip
TOP_PAD  = 0.08

block_h  = TTL_H                               # title only - captions are prose
map_h    = AXW * FIG_W / MAP_AR                # inches, map fills its axes
FIG_H    = LEG_H + len(ORDER) * (map_h + block_h) + TOP_PAD

fig = plt.figure(figsize=(FIG_W, FIG_H), facecolor='white')
mh_f, blk_f = map_h / FIG_H, block_h / FIG_H   # as figure fractions
# bottoms, top panel first, so ORDER[0] is panel a at the top of the page
bottoms = [(LEG_H / FIG_H) + (len(ORDER) - 1 - i) * (mh_f + blk_f)
           for i in range(len(ORDER))]

for i, (m, title) in enumerate(ORDER):
    ax = fig.add_axes([LEFT, bottoms[i], AXW, mh_f]); ax.set_axis_off()
    ax.add_patch(MplPolygon(bound, closed=True, facecolor=OCEAN,
                            edgecolor=EDGE, lw=0.6, zorder=1))
    ax.add_collection(LineCollection(
        [pline(lo, np.full_like(lo, v)) for v in (-30, 0, 30, 60)] +
        [pline(np.full_like(la, v), la) for v in (-120, -60, 0, 60, 120)],
        colors='white', linewidths=0.5, zorder=2))

    g = geom.merge(rate[rate.METRIC == m], on='ADM2_ID', how='left')
    g.plot(ax=ax, color=LAND, linewidth=0, zorder=3)
    hit = g[g.BIN.notna()]
    hit.plot(ax=ax, column='BIN', cmap=CMAP, norm=NORM, linewidth=0, zorder=4)

    ax.set_aspect('equal')
    ax.set_xlim(bound[:, 0].min() - PAD, bound[:, 0].max() + PAD)
    ax.set_ylim(bound[:, 1].min() - PAD, bound[:, 1].max() + PAD)

    y0, y1 = SPAN[m]
    ttl_y   = 1.0 + 0.055 / map_h   # title sits just above its own map

    ax.text(0.0, ttl_y, f'{"abc"[i]}', transform=ax.transAxes, fontsize=11,
            fontweight='bold', color=INK, ha='left', va='bottom')
    ax.text(0.022, ttl_y, title, transform=ax.transAxes, fontsize=9.6,
            fontweight='bold', color=INK, ha='left', va='bottom')
    ax.text(0.998, ttl_y + 0.003, f'{y0}–{y1}', transform=ax.transAxes,
            fontsize=8.4, color=INK2, ha='right', va='bottom')
    ax.text(0.012, 0.055, f'{len(hit):,} ADM2 exposed ≥1×', transform=ax.transAxes,
            fontsize=7.6, color=INK2, ha='left', va='bottom')

# one shared discrete legend
CB_H = 0.112 / FIG_H           # inches -> fraction
CB_Y = 0.215 / FIG_H
cax = fig.add_axes([0.335, CB_Y, 0.40, CB_H])
cb = fig.colorbar(ScalarMappable(norm=NORM, cmap=CMAP), cax=cax,
                  orientation='horizontal', boundaries=range(len(LBL) + 1),
                  ticks=np.arange(len(LBL)) + 0.5)
cb.ax.set_xticklabels(LBL)
cb.ax.tick_params(labelsize=7.6, colors=INK2, length=0, pad=3)
cb.outline.set_linewidth(0.6); cb.outline.set_edgecolor(EDGE)
cax.set_title('Average ADM2 exposures per decade', fontsize=9, fontweight='bold',
              color=INK, pad=5)

# Units never exposed under a given metric keep the land colour. They are a real
# category, not missing data, so they get their own swatch rather than being left
# for the reader to infer from the absence of colour.
SW_W = (0.112 / FIG_W)         # square, matching the bar height
SW_X, SW_Y, SW_H = 0.335 - 0.045, CB_Y, CB_H
fig.patches.append(Rectangle((SW_X, SW_Y), SW_W, SW_H, transform=fig.transFigure,
                             facecolor=LAND, edgecolor=EDGE, lw=0.6, zorder=5))
fig.text(SW_X - 0.005, SW_Y + SW_H / 2, 'none', fontsize=7.6, color=INK2,
         ha='right', va='center')

for ext in ('png', 'pdf'):
    fig.savefig(f'output/fig2_anderson_metrics.{ext}', dpi=300, facecolor='white')
print(f'-> output/fig2_anderson_metrics.png  ({FIG_W:.2f} x {FIG_H:.2f} in, map AR {MAP_AR:.4f})')
