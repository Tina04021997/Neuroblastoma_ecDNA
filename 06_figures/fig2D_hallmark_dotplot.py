# Figure 2D: Hallmark GSEA dot plot (top 20 sets at FDR < 0.05 by |NES|, batch-adjusted model).
# Usage: python3 06_figures/fig2D_hallmark_dotplot.py <hallmark_GSEA_batch_adjusted.csv> <out.pdf>
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import figstyle
figstyle.apply()

if len(sys.argv) < 3:
    sys.exit('usage: python3 06_figures/fig2D_hallmark_dotplot.py <hallmark_GSEA_batch_adjusted.csv> <out.pdf>')
g = pd.read_csv(sys.argv[1])
d = g[g.padj < 0.05].assign(a=lambda x: x.NES.abs()).nlargest(20, 'a').sort_values('NES').reset_index(drop=True)
d['name'] = d.pathway.str.replace('HALLMARK_', '', regex=False).str.replace('_', ' ')
d['mlog'] = -np.log10(d.padj.clip(lower=1e-10))
size = lambda v: 2 + 30 * (v - 1) / 9
print(f'{len(d)} sets shown; MYC sets: {", ".join(d.name[d.pathway.str.contains("MYC_TARGETS")])}')

fig, ax = plt.subplots(figsize=(3.68, 3.2))
ax.axvline(0, color='#BBBBBB', lw=0.5, ls='--', zorder=0)
col = np.where(d.NES > 0, figstyle.C_POS, figstyle.C_DOWN)
ax.scatter(d.NES, d.index, s=size(d.mlog), c=col, alpha=0.85, linewidths=0, zorder=2)
ax.set_yticks(d.index)
ax.set_yticklabels(d.name)
for t, pw in zip(ax.get_yticklabels(), d.pathway):
    if 'MYC_TARGETS' in pw:
        t.set_fontweight('bold')
ax.set_ylim(-0.7, len(d) - 0.3)
ax.set_xlabel('Normalized enrichment score (NES)', color=figstyle.FONT_COL)
ax.spines[['top', 'right', 'left']].set_visible(False)
ax.spines['bottom'].set_color(figstyle.C_SPINE)
ax.tick_params(axis='y', length=0, colors='#333333')
ax.tick_params(axis='x', colors='#555')

h1 = [Line2D([], [], ls='', marker='o', ms=4, mfc=c, mec='none', label=l)
      for c, l in [(figstyle.C_POS, 'ecDNA+'), (figstyle.C_DOWN, 'ecDNA−')]]
h2 = [Line2D([], [], ls='', marker='o', ms=np.sqrt(size(v)), mfc='#555555', mec='none', label=str(v)) for v in (2, 5, 10)]
xy = ax.get_xaxis_transform()
l1 = ax.legend(handles=h1, title='Enriched in', loc='lower center', bbox_to_anchor=(3, 0.27), bbox_transform=xy, frameon=False,
               handletextpad=0.2, borderaxespad=0.2, title_fontsize=figstyle.FS_TEXT)
l1._legend_box.align = 'left'
ax.add_artist(l1)
l2 = ax.legend(handles=h2, title='−log$_{10}$ FDR', loc='lower center', bbox_to_anchor=(3, 0.0), bbox_transform=xy, frameon=False,
               handletextpad=0.2, borderaxespad=0.2, labelspacing=0.5, title_fontsize=figstyle.FS_TEXT)
l2._legend_box.align = 'left'
figstyle.save(fig, sys.argv[2])
print(f'Saved: {sys.argv[2]}')
