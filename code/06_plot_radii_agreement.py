"""Per-basin dot plots: agreement between the modelled best-track wind and the
IBTrACS wind radii in classifying ADM2 units into wind bands, 2002-2025.

One row per storm, x = % of ADM2 within 500 km of the track placed in the same band
by both methods (zero-exposure units included, as in Anderson et al.'s fixed county
frame), colour = number of ADM2 the model puts at >=34 kt. Blue ramp is the repo's
34 kt ramp, so this reads at the same intensity as the exposure maps.
Usage: python3 code/06_plot_radii_agreement.py [top_n_per_basin] [strict]
"""
import pandas as pd, numpy as np, sys
import matplotlib as mpl; mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, PowerNorm
from matplotlib.cm import ScalarMappable

args   = [a for a in sys.argv[1:]]
MODE   = next((a for a in args if a in ('strict', 'frame', 'fixed')), 'fixed')
TOP_N  = int(next((a for a in args if a.isdigit()), 20))
COL    = {'strict': 'PCT_AGREE_STRICT', 'frame': 'PCT_AGREE_FRAME',
          'fixed':  'PCT_AGREE_FIXED'}[MODE]
OUT    = 'fig_radii_agreement' + ('' if MODE == 'fixed' else '_' + MODE)

BLUE = ['#cde2fb', '#9ec5f4', '#6da7ec', '#3987e5', '#1c5cab', '#0d366b']
CMAP = LinearSegmentedColormap.from_list('gt_blue', BLUE)
INK, INK2, GRID = '#0b0b0b', '#52514e', '#e0ded7'

BASINS = [('AL', 'North Atlantic'),
          ('EP', 'Eastern & Central North Pacific'),
          ('WP', 'Western North Pacific'),
          ('IO', 'North Indian Ocean'),
          ('SH', 'Southern Hemisphere')]

s = pd.read_parquet('output/radii/storm_agreement_2002_2025.parquet')
s['BASIN'] = s.BASIN.replace({'CP': 'EP'})          # 3 Central Pacific storms fold into EP
s = s[s.BASIN.isin([b for b, _ in BASINS])]

sel  = pd.concat([s[s.BASIN == b].nlargest(TOP_N, 'N_ADM2_MOD34') for b, _ in BASINS])
lo   = 0 if sel[COL].min() < 40 else 60             # truncate only if nothing is near the floor
vmax = int(s.N_ADM2_MOD34.max())
norm = PowerNorm(gamma=0.5, vmin=1, vmax=vmax)

fig, axes = plt.subplots(2, 3, figsize=(16, 12), facecolor='white')
axes = axes.ravel()

for ax, (code, title) in zip(axes, BASINS):
    d = (sel[sel.BASIN == code].sort_values(COL).reset_index(drop=True))
    y = np.arange(len(d))

    ax.hlines(y, lo, 100, color=GRID, linewidth=0.7, zorder=1)
    ax.scatter(d[COL], y, c=d.N_ADM2_MOD34, cmap=CMAP, norm=norm,
               s=95, edgecolor=INK, linewidth=0.6, zorder=3)

    ax.set_yticks(y)
    ax.set_yticklabels(d.STORM_NAME, fontsize=7.5, color=INK)
    ax.set_ylim(-0.8, len(d) - 0.2)
    pad = (100 - lo) * 0.03
    ax.set_xlim(lo - pad, 100 + pad)
    ticks = np.arange(lo, 101, 20)
    ax.set_xticks(ticks)
    ax.set_xticklabels([f'{t:.0f}%' for t in ticks], fontsize=8, color=INK2)
    ax.tick_params(length=3, width=0.7, colors=INK2, pad=2)
    for side in ('top', 'right', 'left'):
        ax.spines[side].set_visible(False)
    ax.spines['bottom'].set_color(GRID)
    ax.set_title(f'{title}  (n={(s.BASIN == code).sum()} storms)',
                 fontsize=10, fontweight='bold', color=INK, loc='left', pad=8)

# sixth cell carries the legend and the reading notes
ax = axes[5]; ax.set_axis_off()
cax = ax.inset_axes([0.05, 0.62, 0.85, 0.028])
cb = fig.colorbar(ScalarMappable(norm=norm, cmap=CMAP), cax=cax, orientation='horizontal')
cb.outline.set_linewidth(0.6); cb.outline.set_edgecolor(INK2)
cb.set_ticks([1, 50, 200, 500, 1000, vmax])
cb.ax.tick_params(labelsize=8, colors=INK2, length=3, width=0.7, pad=2)
cax.set_title('Number of ADM2 units with modelled\nsustained winds of ≥ 34 knots',
              fontsize=9.5, fontweight='bold', color=INK, loc='left', pad=6)

frame_pct  = 100 * s.N_AGREE_FRM.sum() / s.N_FRAME.sum()
fixed_pct  = 100 * (s.N_FIXED.sum() - s.N_DISAGREE.sum()) / s.N_FIXED.sum()
strict_pct = 100 * (s.N_STRICT - s.MOD_HIGHER - s.RADII_HIGHER).sum() / s.N_STRICT.sum()
ax.text(0.05, 0.45,
        f'{len(s):,} storms, 2002–2025.\n\n'
        f'Fixed basin study set    {fixed_pct:5.1f}% agree\n'
        f'   (Anderson 2020 denominator)\n\n'
        f'Within 500 km of track   {frame_pct:5.1f}% agree\n'
        f'   ({s.N_FRAME.sum():,} ADM2–storm pairs)\n\n'
        f'Units at ≥34 kt by either  {strict_pct:5.1f}% agree\n'
        f'   ({s.N_STRICT.sum():,} pairs; the subset where\n'
        '    the methods make competing claims)\n\n'
        'Bands are those the radii resolve: <34,\n'
        '34–49, 50–63 and ≥64 knots sustained.\n'
        'Radii are unreported before 2002.',
        fontsize=8.5, color=INK2, va='top', family='monospace', linespacing=1.5)

lab = {'strict': '% of ADM2 units at ≥34 knots by either method placed in the same wind category',
       'frame':  '% of ADM2 units within 500 km of the track placed in the same wind category',
       'fixed':  "% of the basin's fixed study set of ADM2 units placed in the same wind category"}[MODE]
fig.suptitle('Agreement between modelled storm wind and IBTrACS wind radii in classifying '
             f'ADM2 wind exposure, 2002–2025\n{TOP_N} most widely exposing storms per basin',
             fontsize=13, fontweight='bold', color=INK, x=0.012, ha='left', y=0.985)
fig.supxlabel(lab + ', by modelled storm wind and by IBTrACS wind radii',
              fontsize=10, color=INK, y=0.015)
fig.tight_layout(rect=[0, 0.025, 1, 0.955])

for ext in ('png', 'pdf'):
    fig.savefig(f'output/{OUT}.{ext}', dpi=300, facecolor='white')
print(f'saved -> output/{OUT}.png / .pdf')
