# Supplementary Figure S2: PCA of variance-stabilized counts (top 500 variable genes) by MYCN/ecDNA group and RNA-seq batch.
# Usage: python3 06_figures/suppS2_batch_pca.py <pca_vst_scores.tsv> <pca_variance_explained.tsv> <samples.tsv> <out.pdf>
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from adjustText import adjust_text
import figstyle
figstyle.apply()

if len(sys.argv) < 5:
    sys.exit('usage: python3 06_figures/suppS2_batch_pca.py <pca_vst_scores.tsv> <pca_variance_explained.tsv> <samples.tsv> <out.pdf>')
sc = pd.read_csv(sys.argv[1], sep='\t')
ve = pd.read_csv(sys.argv[2], sep='\t').set_index('PC')
lab = dict(pd.read_csv(sys.argv[3], sep='\t')[['sample_id', 'cell_line']].values)
C = {'amp': figstyle.C_POS, 'no_amp': '#7F8C8D'}
M = {'batch1': 'o', 'batch2': '^'}

fig, ax = plt.subplots(figsize=(3.4, 3.1))
for (g, b), d in sc.groupby(['group', 'batch']):
    ax.scatter(d.PC1, d.PC2, c=C[g], marker=M[b], s=14, edgecolors='white', linewidths=0.3, zorder=3)
FIXED = {'TR14': (0, -1.8, 'center', 'top')}
texts = []
for r in sc.itertuples():
    if r.sample_id in FIXED:
        dx, dy, ha, va = FIXED[r.sample_id]
        ax.text(r.PC1 + dx, r.PC2 + dy, lab[r.sample_id], fontsize=figstyle.FS_TEXT, color=C[r.group], ha=ha, va=va)
    else:
        texts.append(ax.text(r.PC1, r.PC2, lab[r.sample_id], fontsize=figstyle.FS_TEXT, color=C[r.group]))
adjust_text(texts, x=sc.PC1.values, y=sc.PC2.values, ax=ax, expand_points=(1.6, 1.8), expand_text=(1.15, 1.35),
            force_text=(0.6, 1.0), force_points=(0.3, 0.5), lim=2000,
            arrowprops=dict(arrowstyle='-', color='#BBBBBB', lw=0.3))
ax.set_xlabel(f'PC1 ({100 * ve.loc[1, "var_explained"]:.0f}% of variance)', color=figstyle.FONT_COL)
ax.set_ylabel(f'PC2 ({100 * ve.loc[2, "var_explained"]:.0f}% of variance)', color=figstyle.FONT_COL)
ax.spines[['top', 'right']].set_visible(False)
ax.spines[['left', 'bottom']].set_color(figstyle.C_SPINE)
ax.tick_params(colors='#555')
h = [Line2D([], [], ls='', marker='o', ms=4, mfc=C['amp'], mec='none', label='ecDNA+ (MYCN amp)'),
     Line2D([], [], ls='', marker='o', ms=4, mfc=C['no_amp'], mec='none', label='ecDNA− (MYCN non-amp)'),
     Line2D([], [], ls='', marker='o', ms=4, mfc='#444444', mec='none', label='RNA-seq batch 1'),
     Line2D([], [], ls='', marker='^', ms=4, mfc='#444444', mec='none', label='RNA-seq batch 2')]
ax.legend(handles=h, loc='lower center', bbox_to_anchor=(0.5, 1.0), ncol=2, frameon=False, handletextpad=0.2,
          columnspacing=1.0, borderaxespad=0.2)
figstyle.save(fig, sys.argv[4])
print(f'Saved: {sys.argv[4]}')
