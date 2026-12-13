# Figure 2A: MYCN copy number vs MYCN expression.
# Usage: python3 06_figures/fig2A_MYCN_CN_vs_FPKM.py <FPKM_CN_MYCN.txt> <out_dir> <samples.tsv>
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
from adjustText import adjust_text
figstyle.apply()
IN_TABLE = sys.argv[1] if len(sys.argv) > 1 else '../results_v15/figure_tables/FPKM_CN_MYCN.txt'
out_dir  = sys.argv[2] if len(sys.argv) > 2 else '.'
os.makedirs(out_dir, exist_ok=True)
df = pd.read_csv(IN_TABLE, sep='\t')

SAMPLES_TSV = sys.argv[3] if len(sys.argv) > 3 else '../samples.tsv'
_s = pd.read_csv(SAMPLES_TSV, sep='\t')
label_map = dict(zip(_s['sample_id'], _s['cell_line']))
_missing = [x for x in df['Sample'] if x not in label_map or not isinstance(label_map[x], str)]
if _missing:
    sys.exit(f'samples.tsv has no cell_line for: {_missing}')

C_TRUE, C_FALSE, C_SPINE, FONT_COL = figstyle.C_POS, figstyle.C_NEG, figstyle.C_SPINE, figstyle.FONT_COL

fig, ax = plt.subplots(figsize=(2.55, 2.45))
for amp, color, zorder, size in [(False, C_FALSE, 3, 9), (True, C_TRUE, 4, 16)]:
    sub = df[df['MYCNamp'] == amp]
    ax.scatter(sub['GE'], sub['CN'], color=color, s=size, zorder=zorder, edgecolors='white', linewidths=0.4)

texts = [ax.text(r['GE'], r['CN'], label_map[r['Sample']], fontsize=figstyle.FS_TEXT, color=FONT_COL, ha='left', va='center')
         for _, r in df[df['MYCNamp'].astype(bool)].iterrows()]

_amp = df['MYCNamp'].astype(bool)
r_all = stats.spearmanr(df['CN'], df['GE'])
r_amp = stats.spearmanr(df.loc[_amp, 'CN'], df.loc[_amp, 'GE'])
def fmt_p(p):
    if p >= 0.001:
        return f'{p:.2f}'
    m, e = f'{p:.1e}'.split('e')
    return f'{m} × 10$^{{{int(e)}}}$'
stat_txt = ax.text(0.02, 0.99, f"Spearman ρ = {r_all[0]:.2f}, p = {fmt_p(r_all[1])} (all, n = {len(df)})\n"
        f"ρ = {r_amp[0]:.2f}, p = {fmt_p(r_amp[1])} (amplified, n = {_amp.sum()})",
        transform=ax.transAxes, ha='left', va='top', fontsize=figstyle.FS_TEXT, color=FONT_COL, linespacing=1.3)
print(f"Spearman all {len(df)}: rho={r_all[0]:.3f} p={r_all[1]:.3g} | amplified {_amp.sum()}: rho={r_amp[0]:.3f} p={r_amp[1]:.3g}")

ax.set_xlim(-30, df['GE'].max() * 1.22)
ax.set_ylim(-15, df['CN'].max() * 1.25)
ax.set_xlabel('MYCN expression (FPKM)', color=FONT_COL)
ax.set_ylabel('MYCN copy number (CNVkit)', color=FONT_COL)
ax.spines[['top', 'right']].set_visible(False)
ax.spines[['left', 'bottom']].set_color(C_SPINE)
ax.tick_params(axis='both', colors='#555')
adjust_text(texts, x=df['GE'].values, y=df['CN'].values, ax=ax, add_objects=[stat_txt], lim=500,
            expand_text=(1.1, 1.3), expand_points=(1.3, 1.6), arrowprops=dict(arrowstyle='-', color=C_SPINE, lw=0.4))

legend_patches = [
    mpatches.Patch(facecolor=C_TRUE,  edgecolor='none', label='ecDNA+ (MYCN amp)'),
    mpatches.Patch(facecolor=C_FALSE, edgecolor='none', label='ecDNA− (MYCN non-amp)'),
]
ax.legend(handles=legend_patches, frameon=False, loc='lower center', ncol=2, bbox_to_anchor=(0.5, 1.0),
          handlelength=1.0, handletextpad=0.4, columnspacing=1.0, borderaxespad=0.2)

figstyle.save(fig, f'{out_dir}/MYCN_CN_vs_GE.pdf')
plt.close(fig)
print("Saved: MYCN_CN_vs_GE.pdf")
