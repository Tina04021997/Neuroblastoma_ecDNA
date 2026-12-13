# Figure 2B: MYCN expression, ecDNA+ vs ecDNA-.
# Usage: python3 06_figures/fig2B_MYCN_FPKM_boxplot.py <MYCN_FPKM.txt> <out_dir>
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
from scipy import stats

import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle
figstyle.apply()
IN_TABLE = sys.argv[1] if len(sys.argv) > 1 else '../results_v15/figure_tables/MYCN_FPKM.txt'
out_dir  = sys.argv[2] if len(sys.argv) > 2 else '.'
os.makedirs(out_dir, exist_ok=True)
df = pd.read_csv(IN_TABLE, sep='\t')

C_TRUE, C_FALSE, C_SPINE, FONT_COL = figstyle.C_POS, figstyle.C_NEG, figstyle.C_SPINE, figstyle.FONT_COL

amp     = df[df['MYCN_amp'] == True]['MYCN'].values
non_amp = df[df['MYCN_amp'] == False]['MYCN'].values

stat, pval = stats.mannwhitneyu(amp, non_amp, alternative='two-sided', method='exact')
if pval < 0.001:
    m, e = f'{pval:.1e}'.split('e')
    pval_str = f'p = {m} × 10$^{{{int(e)}}}$'
else:
    pval_str = f'p = {pval:.3f}'
print(f"Mann-Whitney U (two-sided, exact): U={stat:.0f}, p={pval:.3g}; "
      f"median ecDNA+ {np.median(amp):.2f} (n={len(amp)}), ecDNA- {np.median(non_amp):.2f} (n={len(non_amp)})")

fig, ax = plt.subplots(figsize=(1.45, 2.45))
positions = [0, 1]
data      = [non_amp, amp]
colors    = [C_FALSE, C_TRUE]
labels    = [f'ecDNA−\n(non-amp)\nn = {len(non_amp)}', f'ecDNA+\n(MYCN amp)\nn = {len(amp)}']

bp = ax.boxplot(data, positions=positions, widths=0.5, patch_artist=True, showfliers=False,
                medianprops=dict(color='white', linewidth=1.2),
                whiskerprops=dict(color=C_SPINE, linewidth=0.8), capprops=dict(color=C_SPINE, linewidth=0.8),
                boxprops=dict(linewidth=0))
for patch, color in zip(bp['boxes'], colors):
    patch.set_facecolor(color)
    patch.set_alpha(0.5)

np.random.seed(42)
for xi, vals, color in zip(positions, data, colors):
    jitter = np.random.uniform(-0.09, 0.09, len(vals))
    ax.scatter(xi + jitter, vals, color=color, s=10, zorder=3, edgecolors='white', linewidths=0.35)

y_max = max(np.max(amp), np.max(non_amp))
y_br  = y_max * 1.06
ax.set_ylim(-15, y_max * 1.16)
ax.set_xlim(-0.5, 1.5)
ax.plot([0, 0, 1, 1], [y_br * 0.98, y_br, y_br, y_br * 0.98], color=FONT_COL, linewidth=0.7, clip_on=False)
ax.text(0.5, y_br * 1.01, pval_str, ha='center', va='bottom', fontsize=figstyle.FS_TEXT, color=FONT_COL, clip_on=False)

ax.set_xticks(positions)
ax.set_xticklabels(labels, fontsize=figstyle.FS_TICK, color=FONT_COL, linespacing=1.15)
ax.set_ylabel('MYCN expression (FPKM)', color=FONT_COL)
ax.spines[['top', 'right']].set_visible(False)
ax.spines[['left', 'bottom']].set_color(C_SPINE)
ax.tick_params(axis='y', colors='#555')
ax.tick_params(axis='x', length=0)

figstyle.save(fig, f'{out_dir}/MYCN_FPKM_boxplot.pdf')
plt.close(fig)
print("Saved: MYCN_FPKM_boxplot.pdf")
