# Figure 2C: volcano plot of the DESeq2 results.
# Usage: python3 06_figures/fig2C_volcano.py <volcano_input.csv> <out.pdf> [width_in height_in]
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle
figstyle.apply()
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np

if len(sys.argv) < 3:
    sys.exit('usage: python3 06_figures/fig2C_volcano.py <volcano_input.csv> <out.pdf> [width_in height_in]')
DESEQ2_CSV, OUT_PDF = sys.argv[1], sys.argv[2]
FIG_W, FIG_H = (float(sys.argv[3]), float(sys.argv[4])) if len(sys.argv) > 4 else (2.85, 2.45)
X_PAD = 0.05

print(f"python {sys.version.split()[0]} | pandas {pd.__version__} | matplotlib {matplotlib.__version__}")

df = pd.read_csv(DESEQ2_CSV)
df = df.rename(columns={'Unnamed: 0': 'ensembl'})
n_total = len(df)
df = df.dropna(subset=['padj', 'log2FoldChange']).reset_index(drop=True)
print(f"Genes in CSV: {n_total}; with padj (plotted): {len(df)}")

FC_THR  = 1.0
FDR_THR = 0.05
N_LABEL = 15

def categorise(row):
    sig  = row['padj'] < FDR_THR
    up   = row['log2FoldChange'] >  FC_THR
    down = row['log2FoldChange'] < -FC_THR
    if sig and up:   return 'up'
    elif sig and down: return 'down'
    else:             return 'ns'

df['category']       = df.apply(categorise, axis=1)
df['neg_log10_padj'] = -np.log10(df['padj'])

sig_df = df[df['category'] != 'ns'].copy()
top_n  = sig_df.nsmallest(N_LABEL, 'padj')['Symbol'].tolist()

C_UP, C_DOWN, C_NS = figstyle.C_POS, figstyle.C_DOWN, '#D5D8DC'
C_SPINE, FONT_COL = figstyle.C_SPINE, figstyle.FONT_COL
FS = figstyle.FS_TEXT

fig, ax = plt.subplots(figsize=(FIG_W, FIG_H))

y_cap = df['neg_log10_padj'].max() * 1.08
ax.set_ylim(-0.3, y_cap)

for cat, color, z, alpha in [
    ('ns',   C_NS,   1, 0.40),
    ('down', C_DOWN, 2, 0.80),
    ('up',   C_UP,   3, 0.80),
]:
    sub = df[df['category'] == cat]
    ax.scatter(sub['log2FoldChange'], sub['neg_log10_padj'],
               c=color, s=1.5, alpha=alpha, linewidths=0, zorder=z)

ax.axhline(-np.log10(FDR_THR), color=C_SPINE, lw=0.5, ls='--', zorder=0)
ax.axvline( FC_THR,             color=C_SPINE, lw=0.5, ls='--', zorder=0)
ax.axvline(-FC_THR,             color=C_SPINE, lw=0.5, ls='--', zorder=0)

x_lo, x_hi = df['log2FoldChange'].min(), df['log2FoldChange'].max()
ax.set_xlim(x_lo - X_PAD * (x_hi - x_lo), x_hi + 0.05 * (x_hi - x_lo))
label_df = df[df['Symbol'].isin(top_n)].sort_values('padj')
sig_xy = df.loc[df['category'] != 'ns', ['log2FoldChange', 'neg_log10_padj']].values
ax.set_xlabel('log$_2$ fold change (ecDNA+ / ecDNA−)', color=FONT_COL)
ax.set_ylabel('−log$_{10}$ (adjusted p-value)', color=FONT_COL)
ax.spines[['top','right']].set_visible(False)
ax.spines[['left','bottom']].set_color(C_SPINE)
ax.tick_params(axis='both', colors='#555')
ax.yaxis.grid(False)
ax.xaxis.grid(False)

n_up   = len(df[df['category'] == 'up'])
n_down = len(df[df['category'] == 'down'])
n_ns   = len(df[df['category'] == 'ns'])

patches = [
    mpatches.Patch(facecolor=C_UP,   edgecolor='none', label=f'Up in ecDNA+ (n = {n_up})'),
    mpatches.Patch(facecolor=C_DOWN, edgecolor='none', label=f'Up in ecDNA− (n = {n_down})'),
    mpatches.Patch(facecolor=C_NS,   edgecolor='none', label=f'NS (n = {n_ns})'),
]
ax.legend(handles=patches, frameon=False, loc='lower center', ncol=3, bbox_to_anchor=(0.5, 1.0),
          handlelength=0.8, handletextpad=0.3, columnspacing=0.6, borderaxespad=0.2)

figstyle.place_labels(ax, label_df['log2FoldChange'].values, label_df['neg_log10_padj'].values, label_df['Symbol'].tolist(),
                      [C_DOWN if v < 0 else C_UP for v in label_df['log2FoldChange']], avoid_xy=sig_xy)

figstyle.save(fig, OUT_PDF)
plt.close(fig)
print(f"Saved: {OUT_PDF}")
print(f"Up: {n_up}  |  Down: {n_down}  |  NS: {n_ns}")
print(f"Top {N_LABEL} labelled: {top_n}")
