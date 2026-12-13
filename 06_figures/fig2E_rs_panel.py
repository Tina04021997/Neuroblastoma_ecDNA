# Figure 2E: replication-stress gene panel, log2 fold change ecDNA+ vs ecDNA- (batch-adjusted DESeq2).
# Usage: python3 06_figures/fig2E_rs_panel.py <rs_panel_primary.csv> <out.pdf>
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import figstyle
figstyle.apply()

if len(sys.argv) < 3:
    sys.exit('usage: python3 06_figures/fig2E_rs_panel.py <rs_panel_primary.csv> <out.pdf>')
d = pd.read_csv(sys.argv[1]).sort_values('log2FoldChange').reset_index(drop=True)
C_NS = '#D5D8DC'
col = [figstyle.C_POS if (p < 0.05 and l > 0) else figstyle.C_DOWN if (p < 0.05 and l < 0) else C_NS
       for p, l in zip(d.padj, d.log2FoldChange)]
star = ['***' if p < 0.001 else '**' if p < 0.01 else '*' if p < 0.05 else '' for p in d.padj]
print('FDR < 0.05: ' + '; '.join(f'{s} ({l:.2f}, {p:.3g})' for s, l, p in zip(d.Symbol, d.log2FoldChange, d.padj) if p < 0.05))

fig, ax = plt.subplots(figsize=(2.6, 3.2))
ax.axvline(0, color='#BBBBBB', lw=0.5, ls='--', zorder=0)
ax.barh(d.index, d.log2FoldChange, height=0.7, color=col, edgecolor='white', linewidth=0.2, zorder=2)
for i, (l, s) in enumerate(zip(d.log2FoldChange, star)):
    if s:
        ax.text(l + (0.02 if l >= 0 else -0.02), i, s, ha='left' if l >= 0 else 'right', va='center_baseline',
                fontsize=figstyle.FS_AXIS, color=figstyle.FONT_COL)
ax.set_yticks(d.index)
ax.set_yticklabels(d.Symbol, fontstyle='italic')
ax.set_ylim(-0.6, len(d) - 0.4)
lo, hi = d.log2FoldChange.min(), d.log2FoldChange.max()
ax.set_xlim(min(0, lo) - 0.05, hi * 1.15)
ax.set_xlabel('log$_2$ fold change (ecDNA+ / ecDNA−)', color=figstyle.FONT_COL)
ax.spines[['top', 'right', 'left']].set_visible(False)
ax.spines['bottom'].set_color(figstyle.C_SPINE)
ax.tick_params(axis='y', length=0, colors='#333333')
ax.tick_params(axis='x', colors='#555')
h = [mpatches.Patch(color=figstyle.C_POS, label='Up in ecDNA+ (FDR < 0.05)'), mpatches.Patch(color=C_NS, label='Not significant')]
if figstyle.C_DOWN in col:
    h.insert(1, mpatches.Patch(color=figstyle.C_DOWN, label='Up in ecDNA− (FDR < 0.05)'))
ax.legend(handles=h, loc='lower right', bbox_to_anchor=(1.0, 0.0), frameon=False, handlelength=0.8,
          handletextpad=0.3, borderaxespad=0.2)
figstyle.save(fig, sys.argv[2])
print(f'Saved: {sys.argv[2]}')
