#!/usr/bin/env python3
# MYCN copy number vs expression (Spearman) and ecDNA+ vs ecDNA- expression (Mann-Whitney).
# Usage: python3 06_figures/02_mycn_cn_expression_stats.py --samples samples.tsv --out <results>/07_mycn_stats [--expr <csv>] [--normcounts <tsv>] [--cn-both <tsv>] [--cn-v14 <tsv>] [--fpkm-v14 <csv>]
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

ap = argparse.ArgumentParser()
ap.add_argument("--samples", required=True); ap.add_argument("--out", required=True)
ap.add_argument("--expr"); ap.add_argument("--normcounts"); ap.add_argument("--cn-both")
ap.add_argument("--cn-v14"); ap.add_argument("--fpkm-v14")
ap.add_argument("--figure-expr"); ap.add_argument("--figure-cn")
a = ap.parse_args()
out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
s = pd.read_csv(a.samples, sep="\t", dtype=str).set_index("sample_id")
amp = s.MYCN_amp.eq("amp")
assert amp.sum() == 15 and (~amp).sum() == 6

E, ELAB = {}, {}
if a.expr:
    x = pd.read_csv(a.expr, index_col=0)
    E["FPKM_v15"], ELAB["FPKM_v15"] = x.MYCN_FPKM_v15, "MYCN expression (FPKM)"
    E["TPM_v15"], ELAB["TPM_v15"] = x.MYCN_TPM_v15, "MYCN expression (TPM)"
if a.normcounts:
    nc = pd.read_csv(a.normcounts, sep="\t"); r = nc[nc.Symbol == "MYCN"]; assert len(r) == 1
    E["normcounts"], ELAB["normcounts"] = r.iloc[0][s.index].astype(float), "MYCN expression (normalized counts)"
if a.fpkm_v14:
    E["FPKM_v14"], ELAB["FPKM_v14"] = pd.read_csv(a.fpkm_v14).set_index("Sample").MYCN, "MYCN expression (FPKM, v14)"
C, CLAB = {}, {}
if a.cn_both:
    cb = pd.read_csv(a.cn_both, sep="\t").set_index("sample_id")
    C["CNVkit"], CLAB["CNVkit"] = cb.CNVkit_seg_CN.astype(float), "MYCN copy number (CNVkit segment)"
    C["AC_or_CNVkit"] = cb.AC_gene_cn.astype(float).fillna(cb.CNVkit_seg_CN.astype(float))
    CLAB["AC_or_CNVkit"] = "MYCN copy number (AmpliconClassifier; CNVkit if not amplified)"
if a.cn_v14:
    C["v14"], CLAB["v14"] = pd.read_csv(a.cn_v14, sep="\t").set_index("sample_id").MYCN_CN.astype(float), \
        "MYCN copy number (v14: AmpliconClassifier / CNVkit)"
assert E and C, "need at least one expression measure and one copy-number source"
for k in E: E[k] = E[k].reindex(s.index); assert E[k].notna().all(), k
for k in C: C[k] = C[k].reindex(s.index); assert C[k].notna().all(), k

def hodges_lehmann(x, y):
    return float(np.median(np.subtract.outer(np.asarray(x), np.asarray(y))))

rows, lines = [], []
def say(t=""):
    print(t); lines.append(t)
say("MYCN copy number vs expression and ecDNA+ vs ecDNA- expression (two-sided tests)")
for ek, ev in E.items():
    x1, x0 = ev[amp], ev[~amp]
    mw = stats.mannwhitneyu(x1, x0, alternative="two-sided", method="exact")
    say(f"\n[{ek}] ecDNA+ n=15 median {x1.median():.2f} (IQR {x1.quantile(.25):.2f}-{x1.quantile(.75):.2f}); "
        f"ecDNA- n=6 median {x0.median():.2f} (IQR {x0.quantile(.25):.2f}-{x0.quantile(.75):.2f}); "
        f"Mann-Whitney U={mw.statistic:.0f}, exact two-sided p={mw.pvalue:.3g}; HL shift {hodges_lehmann(x1, x0):.2f}; "
        f"min ecDNA+ {x1.min():.2f} vs max ecDNA- {x0.max():.2f}")
    rows.append(dict(expression=ek, cn_source="", test="MannWhitney_two_sided_exact", n=21, statistic=mw.statistic,
                     p=mw.pvalue, median_ecDNApos=x1.median(), median_ecDNAneg=x0.median()))
    for ck, cv in C.items():
        r_all = stats.spearmanr(cv, ev); r_amp = stats.spearmanr(cv[amp], ev[amp])
        say(f"   CN={ck:13s} Spearman all 21: rho={r_all[0]:.3f}, p={r_all[1]:.3g} | within 15 amplified: "
            f"rho={r_amp[0]:.3f}, p={r_amp[1]:.3g}")
        rows += [dict(expression=ek, cn_source=ck, test="Spearman_all21", n=21, statistic=r_all[0], p=r_all[1]),
                 dict(expression=ek, cn_source=ck, test="Spearman_within_amplified", n=15, statistic=r_amp[0], p=r_amp[1])]
if "CNVkit" in C and "AC_or_CNVkit" in C:
    d = pd.DataFrame({"CNVkit": C["CNVkit"], "AC": C["AC_or_CNVkit"]})[amp]
    say(f"\nAmplified lines, AmpliconClassifier vs CNVkit MYCN CN: Spearman rho={stats.spearmanr(d.AC, d.CNVkit)[0]:.3f}; "
        f"AC/CNVkit ratio median {np.median(d.AC / d.CNVkit):.2f} (range {(d.AC / d.CNVkit).min():.2f}-{(d.AC / d.CNVkit).max():.2f})")
    if "NGP" in d.index:
        say(f"NGP: CNVkit {d.loc['NGP','CNVkit']:.1f} (Fig 1B) vs AmpliconClassifier {d.loc['NGP','AC']:.1f} (v14 Fig 2A)")
pd.DataFrame(rows).to_csv(out / "mycn_cn_expression_stats.csv", index=False)
(out / "mycn_cn_expression_stats.txt").write_text("\n".join(lines) + "\n")

fe = a.figure_expr or next(k for k in ("FPKM_v15", "normcounts", "FPKM_v14") if k in E)
fc = a.figure_cn or next(k for k in ("CNVkit", "v14", "AC_or_CNVkit") if k in C)
C_T, C_F, SP, FC = "#C0392B", "#AEB6BF", "#BDC3C7", "#2C3E50"
leg = [mpatches.Patch(facecolor=C_T, label="ecDNA+ (MYCN amp)"), mpatches.Patch(facecolor=C_F, label="ecDNA− (MYCN non-amp)")]
def style(ax):
    ax.spines[["top", "right"]].set_visible(False); ax.spines[["left", "bottom"]].set_color(SP)
    ax.tick_params(colors="#555", labelsize=9)
    ax.legend(handles=leg, fontsize=10, frameon=False, loc="upper center", ncol=2, bbox_to_anchor=(0.5, 1.08))

ev, cv = E[fe], C[fc]
fig, ax = plt.subplots(figsize=(6, 6))
ax.scatter(ev[~amp], cv[~amp], color=C_F, s=18, edgecolors="white", lw=0.6, zorder=3)
ax.scatter(ev[amp], cv[amp], color=C_T, s=35, edgecolors="white", lw=0.6, zorder=4)
for sid in s.index[amp]:
    ax.annotate(s.loc[sid, "cell_line"], (ev[sid], cv[sid]), xytext=(5, 4), textcoords="offset points", fontsize=8.5, color=FC)
r_all, r_amp = stats.spearmanr(cv, ev), stats.spearmanr(cv[amp], ev[amp])
ax.text(0.98, 0.03, f"Spearman, all 21: ρ = {r_all[0]:.2f}, p = {r_all[1]:.2g}\n"
        f"amplified only (n = 15): ρ = {r_amp[0]:.2f}, p = {r_amp[1]:.2g}",
        transform=ax.transAxes, ha="right", va="bottom", fontsize=9, color=FC)
ax.set_xlabel(ELAB[fe], fontsize=11, color=FC); ax.set_ylabel(CLAB[fc], fontsize=11, color=FC); style(ax)
fig.savefig(out / f"fig2A_{fe}_{fc}.pdf", bbox_inches="tight"); plt.close(fig)

x1, x0 = ev[amp], ev[~amp]
p = stats.mannwhitneyu(x1, x0, alternative="two-sided", method="exact").pvalue
fig, ax = plt.subplots(figsize=(5, 6))
bp = ax.boxplot([x0, x1], positions=[0, 1], widths=0.45, patch_artist=True, showfliers=False,
                medianprops=dict(color="white", lw=2), whiskerprops=dict(color=SP, lw=1.2), capprops=dict(color=SP, lw=1.2),
                boxprops=dict(lw=0))
for b, c in zip(bp["boxes"], [C_F, C_T]): b.set_facecolor(c); b.set_alpha(0.5)
rng = np.random.default_rng(42)
for xi, v, c in [(0, x0, C_F), (1, x1, C_T)]:
    ax.scatter(xi + rng.uniform(-0.08, 0.08, len(v)), v, color=c, s=30, zorder=3, edgecolors="white", lw=0.5)
top = max(x1.max(), x0.max()); yb = top * 1.08
ax.plot([0, 0, 1, 1], [yb * 0.97, yb, yb, yb * 0.97], color=FC, lw=1.2)
ax.text(0.5, yb * 1.01, f"p = {p:.1e}" if p < 0.001 else f"p = {p:.3f}", ha="center", va="bottom", fontsize=10, color=FC)
ax.set_ylim(min(0, x0.min()) - 0.02 * top, top * 1.22)
ax.set_xticks([0, 1]); ax.set_xticklabels([f"ecDNA−\n(MYCN non-amp)\nn = {len(x0)}", f"ecDNA+\n(MYCN amp)\nn = {len(x1)}"], fontsize=11, color=FC)
ax.tick_params(axis="x", length=0); ax.set_ylabel(ELAB[fe], fontsize=11, color=FC); style(ax)
fig.savefig(out / f"fig2B_{fe}.pdf", bbox_inches="tight"); plt.close(fig)
print(f"\nfigures: fig2A_{fe}_{fc}.pdf, fig2B_{fe}.pdf (two-sided exact Mann-Whitney p = {p:.3g}) in {out}")
