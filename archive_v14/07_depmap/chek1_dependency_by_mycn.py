"""CHEK1 dependency in MYCN-amplified vs non-amplified neuroblastoma cell lines (DepMap Public 26Q3).

Usage:
    python -I chek1_dependency_by_mycn.py <DepMap download dir> <output dir>

Inputs (in the DepMap download dir):
    Model.csv                                             cell line annotations
    CRISPRGeneEffect.csv                                  CRISPR (Chronos) gene effect, all genes
    RNAi_(Achilles+DRIVE+Marcotte,_DEMETER2)_subsetted.csv  RNAi gene effect, CHEK1 + MYCN
    Copy_Number_WGS_Public_26Q3_(log2)_subsetted.csv      MYCN copy number (log2 scale)

MYCN amplification is called from the DepMap WGS copy-number value with a fixed threshold
(CN_THRESHOLD). Lines without a WGS copy-number value are left unclassified and excluded.
"""
import csv
import itertools
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DATA = Path(sys.argv[1])
OUT = Path(sys.argv[2])
OUT.mkdir(parents=True, exist_ok=True)

FOLD_THRESHOLD = 4.0  # MYCN amplified = relative copy number above 4-fold
CN_THRESHOLD = np.log2(FOLD_THRESHOLD + 1)  # same threshold on DepMap's log2(relative copy number + 1) scale (2.32)
COL_AMP, COL_NON = "#C0392B", "#7F8C8D"  # red / grey, matching Figure 2B (ecDNA+ / ecDNA-)

# ---------- load ----------
model = pd.read_csv(DATA / "Model.csv")
nb = model[model["OncotreePrimaryDisease"] == "Neuroblastoma"].set_index("ModelID")

with open(DATA / "CRISPRGeneEffect.csv", newline="", encoding="utf8") as fh:
    reader = csv.reader(fh)
    header = next(reader)
    ci = header.index("CHEK1 (1111)")
    crispr_all = {row[0]: float(row[ci]) for row in reader if row[ci] != ""}
crispr_all = pd.Series(crispr_all, name="CHEK1_CRISPR")

rnai = pd.read_csv(DATA / "RNAi_(Achilles+DRIVE+Marcotte,_DEMETER2)_subsetted.csv").set_index("depmap_id")
cn = pd.read_csv(DATA / "Copy_Number_WGS_Public_26Q3_(log2)_subsetted.csv").set_index("depmap_id")

df = pd.DataFrame({
    "cell_line": nb["StrippedCellLineName"],
    "MYCN_CN_log2": cn["MYCN"].reindex(nb.index),
    "CHEK1_CRISPR": crispr_all.reindex(nb.index),
    "CHEK1_RNAi": rnai["CHEK1"].reindex(nb.index),
})
df["MYCN_status"] = np.where(df["MYCN_CN_log2"].isna(), "unclassified",
                             np.where(df["MYCN_CN_log2"] > CN_THRESHOLD, "amplified", "non-amplified"))
df = df[df[["CHEK1_CRISPR", "CHEK1_RNAi"]].notna().any(axis=1)].sort_values("MYCN_CN_log2")
df.to_csv(OUT / "CHEK1_dependency_neuroblastoma_lines.csv")

lines = []
def say(s=""):
    print(s)
    lines.append(s)

say("CHEK1 dependency by MYCN amplification status, neuroblastoma cell lines, DepMap Public 26Q3")
say("=" * 95)
classified = df[df["MYCN_status"] != "unclassified"]
lo = classified.loc[classified["MYCN_status"] == "non-amplified", "MYCN_CN_log2"].max()
hi = classified.loc[classified["MYCN_status"] == "amplified", "MYCN_CN_log2"].min()
say(f"MYCN call: relative copy number > {FOLD_THRESHOLD:g}-fold = amplified "
    f"(DepMap log2(relative copy number + 1) > {CN_THRESHOLD:.2f}).")
say(f"  highest non-amplified line {2**lo - 1:.1f}-fold (value {lo:.2f}), lowest amplified line {2**hi - 1:.1f}-fold "
    f"(value {hi:.2f}) -> any threshold between them gives the same groups.")
say(f"  unclassified (no WGS copy number), excluded: "
    f"{', '.join(df.loc[df['MYCN_status'] == 'unclassified', 'cell_line'])}")
say()


def compare(col, label):
    d = classified.dropna(subset=[col])
    a = d.loc[d["MYCN_status"] == "amplified", col]
    n = d.loc[d["MYCN_status"] == "non-amplified", col]
    u, p = stats.mannwhitneyu(a, n, alternative="two-sided")
    rho, prho = stats.spearmanr(d["MYCN_CN_log2"], d[col])
    say(f"{label}")
    say(f"  MYCN-amplified      n={len(a):2d}  median {a.median():.3f}  (IQR {a.quantile(.25):.3f} to {a.quantile(.75):.3f})")
    say(f"  MYCN non-amplified  n={len(n):2d}  median {n.median():.3f}  (IQR {n.quantile(.25):.3f} to {n.quantile(.75):.3f})")
    say(f"  Mann-Whitney U (two-sided): U={u:.0f}, p={p:.3f}")
    say(f"  Spearman, CHEK1 score vs MYCN copy number: rho={rho:.2f}, p={prho:.3f}")
    say()
    return a, n, p


a_c, n_c, p_c = compare("CHEK1_CRISPR", "CRISPR (Chronos gene effect; more negative = more dependent)")
a_r, n_r, p_r = compare("CHEK1_RNAi", "RNAi (DEMETER2 gene effect; more negative = more dependent)")

# Sensitivity: the unclassified CRISPR lines could belong to either group. Try every assignment.
unc = df[(df["MYCN_status"] == "unclassified") & df["CHEK1_CRISPR"].notna()]["CHEK1_CRISPR"].values
ps = []
for assign in itertools.product([0, 1], repeat=len(unc)):
    aa = np.concatenate([a_c.values, unc[np.array(assign) == 1]])
    nn = np.concatenate([n_c.values, unc[np.array(assign) == 0]])
    ps.append(stats.mannwhitneyu(aa, nn, alternative="two-sided")[1])
say(f"Sensitivity (CRISPR): assigning the {len(unc)} unclassified lines to either group in all "
    f"{len(ps)} possible ways gives p from {min(ps):.3f} to {max(ps):.3f}.")
say()

# Context: how CHEK1 behaves across all DepMap lines
say("Context, all cancer cell lines in the CRISPR data set:")
say(f"  n={len(crispr_all)}, median CHEK1 gene effect {crispr_all.median():.3f}; "
    f"{(crispr_all < -1).mean() * 100:.0f}% of lines below -1 (the median score of known essential genes); "
    f"{(crispr_all < -0.5).mean() * 100:.0f}% below -0.5.")
nb_c = df["CHEK1_CRISPR"].dropna()
u, p = stats.mannwhitneyu(nb_c, crispr_all.drop(nb_c.index), alternative="two-sided")
say(f"  neuroblastoma (n={len(nb_c)}) median {nb_c.median():.3f} vs all other lines "
    f"(n={len(crispr_all) - len(nb_c)}) median {crispr_all.drop(nb_c.index).median():.3f}; Mann-Whitney p={p:.2g}")

(OUT / "CHEK1_dependency_stats.txt").write_text("\n".join(lines) + "\n")

# ---------- figure ----------
plt.rcParams.update({"font.family": "Arial", "font.size": 9, "axes.spines.top": False,
                     "axes.spines.right": False, "pdf.fonttype": 42})
fig, axes = plt.subplots(1, 2, figsize=(6.6, 3.5), gridspec_kw={"wspace": 0.45})
rng = np.random.default_rng(0)
for ax, (amp, non, p, ylabel, title) in zip(axes, [
        (a_c, n_c, p_c, "CHEK1 gene effect (Chronos)", "CRISPR"),
        (a_r, n_r, p_r, "CHEK1 gene effect (DEMETER2)", "RNAi")]):
    for x, vals, col in [(0, non, COL_NON), (1, amp, COL_AMP)]:
        ax.boxplot(vals, positions=[x], widths=0.5, showfliers=False, patch_artist=True,
                   boxprops=dict(facecolor="none", edgecolor="#333333", linewidth=0.8),
                   medianprops=dict(color="#333333", linewidth=1.4),
                   whiskerprops=dict(color="#333333", linewidth=0.8),
                   capprops=dict(color="#333333", linewidth=0.8))
        ax.scatter(x + rng.uniform(-0.14, 0.14, len(vals)), vals, s=22, color=col,
                   edgecolor="white", linewidth=0.5, zorder=3)
    top = max(amp.max(), non.max())
    span = top - min(amp.min(), non.min())
    y = top + 0.08 * span
    ax.plot([0, 1], [y, y], color="#333333", linewidth=0.8)
    ax.text(0.5, y + 0.02 * span, f"p = {p:.2f}", ha="center", va="bottom", fontsize=8)
    ax.set_ylim(top=y + 0.16 * span)
    ax.set_xticks([0, 1])
    ax.set_xticklabels([f"MYCN\nnon-amplified\n(n={len(non)})", f"MYCN\namplified\n(n={len(amp)})"])
    ax.set_xlim(-0.6, 1.6)
    ax.set_ylabel(ylabel)
    ax.set_title(title, fontsize=9, fontweight="bold", loc="left")
fig.savefig(OUT / "CHEK1_dependency_by_MYCN.pdf", bbox_inches="tight")
fig.savefig(OUT / "CHEK1_dependency_by_MYCN.png", dpi=300, bbox_inches="tight")
