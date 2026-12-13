#!/usr/bin/env python3
# DepMap CHEK1 dependency by MYCN status (Supplementary Figure S1, Table S4).
# Usage: python3 07_depmap/01_depmap_verify.py <depmap_dir> <out_dir>
import csv, itertools, sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DATA, OUT = Path(sys.argv[1]), Path(sys.argv[2])
OUT.mkdir(parents=True, exist_ok=True)
PRIMARY_FOLD = 4.0
ALT_FOLDS = [3.0, 8.0, 10.0]
lines = []
def say(s=""):
    print(s); lines.append(s)

model = pd.read_csv(DATA / "Model.csv")
nb = model[model.OncotreePrimaryDisease == "Neuroblastoma"].set_index("ModelID")
cn_all = pd.read_csv(DATA / "Copy_Number_WGS_Public_26Q3_(log2)_subsetted.csv").set_index("depmap_id")
rnai = pd.read_csv(DATA / "RNAi_(Achilles+DRIVE+Marcotte,_DEMETER2)_subsetted.csv").set_index("depmap_id")
CRISPR_F = next(f for f in (DATA / "CRISPRGeneEffect_CHEK1_subsetted.csv", DATA / "CRISPRGeneEffect.csv") if f.exists())
with open(CRISPR_F, newline="", encoding="utf8") as fh:
    rd = csv.reader(fh); hdr = next(rd); ci = hdr.index("CHEK1 (1111)")
    crispr_all = pd.Series({r[0]: float(r[ci]) for r in rd if r[ci] != ""})

v = cn_all["MYCN"].dropna()
say("1. Copy-number field: 'Copy_Number_WGS_Public_26Q3_(log2)', column MYCN (gene level)")
say(f"   all models with a value: n={len(v)}; median {v.median():.3f} (relative CN {2**v.median()-1:.2f}); "
    f"5th-95th pct {v.quantile(.05):.2f}-{v.quantile(.95):.2f}; min {v.min():.2f}")
say("   -> a median of ~1 fits log2(relative CN + 1), where 1 = ploidy level (relative CN 1).")
say(f"   threshold: relative CN > {PRIMARY_FOLD:g}-fold  <=>  value > log2({PRIMARY_FOLD:g}+1) = {np.log2(PRIMARY_FOLD+1):.3f} "
    f"(about > {2*PRIMARY_FOLD:g} absolute copies in a diploid line)")

df = pd.DataFrame({"cell_line": nb.StrippedCellLineName, "CellLineName": nb.CellLineName, "RRID": nb.RRID,
                   "PatientID": nb.PatientID, "MYCN_CN_log2p1": cn_all["MYCN"].reindex(nb.index),
                   "CHEK1_CRISPR_Chronos": crispr_all.reindex(nb.index), "CHEK1_RNAi_DEMETER2": rnai["CHEK1"].reindex(nb.index)})
df["MYCN_relative_CN"] = 2 ** df.MYCN_CN_log2p1 - 1
def status(fold):
    return np.where(df.MYCN_CN_log2p1.isna(), "unclassified",
                    np.where(df.MYCN_CN_log2p1 > np.log2(fold + 1), "amplified", "non-amplified"))
for f in [PRIMARY_FOLD] + ALT_FOLDS:
    df[f"MYCN_status_{f:g}fold"] = status(f)
df["MYCN_status"] = df[f"MYCN_status_{PRIMARY_FOLD:g}fold"]

say("\n2. Neuroblastoma models in Model.csv: %d" % len(df))
no_screen = df[df.CHEK1_CRISPR_Chronos.isna() & df.CHEK1_RNAi_DEMETER2.isna()]
say(f"   no CRISPR or RNAi CHEK1 score (not in analysis): {len(no_screen)}")
for assay, col in [("CRISPR", "CHEK1_CRISPR_Chronos"), ("RNAi", "CHEK1_RNAi_DEMETER2")]:
    d = df[df[col].notna()]
    unc = d[d.MYCN_status == "unclassified"]
    say(f"   {assay}: {len(d)} NB models screened; {len(unc)} excluded for no WGS copy number "
        f"({', '.join(unc.cell_line) or 'none'}); analysed {len(d) - len(unc)} = "
        f"{(d.MYCN_status == 'amplified').sum()} amplified + {(d.MYCN_status == 'non-amplified').sum()} non-amplified")
scr = df[df[["CHEK1_CRISPR_Chronos", "CHEK1_RNAi_DEMETER2"]].notna().any(axis=1)]
cls = scr[scr.MYCN_status != "unclassified"]
lo = cls.loc[cls.MYCN_status == "non-amplified", "MYCN_relative_CN"].max()
hi = cls.loc[cls.MYCN_status == "amplified", "MYCN_relative_CN"].min()
say(f"   gap: highest non-amplified relative CN {lo:.2f}-fold, lowest amplified {hi:.1f}-fold")
for f in ALT_FOLDS:
    ch = cls[cls[f"MYCN_status_{f:g}fold"] != cls.MYCN_status]
    say(f"   alternative threshold {f:g}-fold (value > {np.log2(f+1):.2f}): {len(ch)} screened model(s) change group"
        + (f" ({', '.join(ch.cell_line)})" if len(ch) else ""))

def hl_ci(x, y, alpha=0.05):
    d = np.sort(np.subtract.outer(np.asarray(x), np.asarray(y)).ravel()); m, n = len(x), len(y)
    k = int(np.floor(m * n / 2 - stats.norm.ppf(1 - alpha / 2) * np.sqrt(m * n * (m + n + 1) / 12)))
    k = max(k, 0)
    return np.median(d), d[k], d[m * n - k - 1]
def cliffs(x, y):
    x, y = np.asarray(x), np.asarray(y)
    return (np.sign(np.subtract.outer(x, y))).mean()
def boot_ci(f, x, y, B=10000, seed=1):
    rng = np.random.default_rng(seed); x, y = np.asarray(x), np.asarray(y)
    b = [f(rng.choice(x, len(x)), rng.choice(y, len(y))) for _ in range(B)]
    return np.percentile(b, [2.5, 97.5])

def analyse(d, col, label, status_col="MYCN_status"):
    d = d[d[col].notna() & (d[status_col] != "unclassified")]
    a, n = d.loc[d[status_col] == "amplified", col], d.loc[d[status_col] == "non-amplified", col]
    p = stats.mannwhitneyu(a, n, alternative="two-sided").pvalue
    hl, l, u = hl_ci(a, n); cd = cliffs(a, n); cl, cu = boot_ci(cliffs, a, n)
    md = a.median() - n.median(); ml, mu = boot_ci(lambda x, y: np.median(x) - np.median(y), a, n)
    rho, prho = stats.spearmanr(d.MYCN_CN_log2p1, d[col])
    say(f"   {label}: amplified n={len(a)} median {a.median():.3f} | non-amplified n={len(n)} median {n.median():.3f} | "
        f"Mann-Whitney two-sided p={p:.2f}")
    say(f"      difference in medians {md:+.3f} (bootstrap 95% CI {ml:+.3f} to {mu:+.3f}); Hodges-Lehmann shift "
        f"{hl:+.3f} (95% CI {l:+.3f} to {u:+.3f}); Cliff's delta {cd:+.2f} (95% CI {cl:+.2f} to {cu:+.2f})")
    say(f"      Spearman, continuous MYCN copy number (log2(relCN+1)) vs {label} CHEK1 gene effect: rho={rho:.2f}, p={prho:.2f}, n={len(d)}")
    return a, n, p

say("\n3. CHEK1 dependency by MYCN status (more negative = more dependent); amplified minus non-amplified")
res = {}
for assay, col in [("CRISPR (Chronos)", "CHEK1_CRISPR_Chronos"), ("RNAi (DEMETER2)", "CHEK1_RNAi_DEMETER2")]:
    res[assay] = analyse(df, col, assay)
say("   Wording: 'no significant difference was detected'; the CI shows the range of differences the data allow.")
say("\n   CRISPR at alternative thresholds:")
for f in ALT_FOLDS:
    analyse(df, "CHEK1_CRISPR_Chronos", f"CRISPR, {f:g}-fold", status_col=f"MYCN_status_{f:g}fold")

say("\n4. Sensitivity: one model per DepMap PatientID among the analysed models of each assay (lowest ModelID kept)")
for assay, col in [("CRISPR", "CHEK1_CRISPR_Chronos"), ("RNAi", "CHEK1_RNAi_DEMETER2")]:
    aset = df[df[col].notna() & (df.MYCN_status != "unclassified")].sort_index()
    dups = aset[aset.PatientID.notna() & aset.PatientID.duplicated(keep=False)]
    say(f"   related models in the {assay} analysis: " + ("; ".join(
        f"{pid}: {', '.join(g.cell_line)} (kept {g.cell_line.iloc[0]})" for pid, g in dups.groupby("PatientID")) or "none"))
    analyse(aset[~(aset.PatientID.notna() & aset.PatientID.duplicated())], col, f"{assay}, one per patient")

say("\n5. Sensitivity (CRISPR): the models excluded for no WGS copy number assigned to either group in every possible way")
a_c, n_c, _ = res["CRISPR (Chronos)"]
unc = df[(df.MYCN_status == "unclassified") & df.CHEK1_CRISPR_Chronos.notna()].CHEK1_CRISPR_Chronos.values
ps = []
for assign in itertools.product([0, 1], repeat=len(unc)):
    m = np.array(assign, dtype=bool)
    ps.append(stats.mannwhitneyu(np.concatenate([a_c.values, unc[m]]), np.concatenate([n_c.values, unc[~m]]),
                                 alternative="two-sided").pvalue)
say(f"   {len(unc)} models, {len(ps)} assignments: Mann-Whitney two-sided p from {min(ps):.3f} to {max(ps):.3f}")
say("\n6. Context, all cancer cell lines in the CRISPR data set")
say(f"   n={len(crispr_all)}, median CHEK1 gene effect {crispr_all.median():.3f}; "
    f"{(crispr_all < -1).mean() * 100:.0f}% of lines below -1 (the median score of known essential genes); "
    f"{(crispr_all < -0.5).mean() * 100:.0f}% below -0.5")
nb_c = df.CHEK1_CRISPR_Chronos.dropna(); rest = crispr_all.drop(nb_c.index)
say(f"   neuroblastoma (n={len(nb_c)}) median {nb_c.median():.3f} vs all other lines (n={len(rest)}) median "
    f"{rest.median():.3f}; Mann-Whitney two-sided p={stats.mannwhitneyu(nb_c, rest, alternative='two-sided').pvalue:.2g}")
(OUT / "depmap_verification.txt").write_text("\n".join(lines) + "\n")
cols = ["CellLineName", "cell_line", "RRID", "PatientID", "MYCN_CN_log2p1", "MYCN_relative_CN", "MYCN_status"] + \
       [f"MYCN_status_{f:g}fold" for f in ALT_FOLDS] + ["CHEK1_CRISPR_Chronos", "CHEK1_RNAi_DEMETER2"]
df[df[["CHEK1_CRISPR_Chronos", "CHEK1_RNAi_DEMETER2"]].notna().any(axis=1)][cols].sort_values("MYCN_CN_log2p1") \
    .to_csv(OUT / "TableS4_depmap_lines.csv", float_format="%.4f")

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "06_figures"))
import figstyle
figstyle.apply()
rng = np.random.default_rng(0)
for assay, ylabel, tag in [("CRISPR (Chronos)", "CHEK1 gene effect (Chronos)", "CRISPR"),
                           ("RNAi (DEMETER2)", "CHEK1 gene effect (DEMETER2)", "RNAi")]:
    amp, non, p = res[assay]
    fig, ax = plt.subplots(figsize=(1.75, 2.3))
    for x, vals, col in [(0, non, figstyle.C_NEG), (1, amp, figstyle.C_POS)]:
        bp = ax.boxplot(vals, positions=[x], widths=0.5, showfliers=False, patch_artist=True,
                        boxprops=dict(linewidth=0), medianprops=dict(color="white", linewidth=1.2),
                        whiskerprops=dict(color=figstyle.C_SPINE, linewidth=0.8), capprops=dict(color=figstyle.C_SPINE, linewidth=0.8))
        bp["boxes"][0].set_facecolor(col); bp["boxes"][0].set_alpha(0.5)
        ax.scatter(x + rng.uniform(-0.1, 0.1, len(vals)), vals, s=10, color=col, edgecolor="white", lw=0.35, zorder=3)
    top = max(amp.max(), non.max()); span = top - min(amp.min(), non.min()); y = top + 0.08 * span
    ax.plot([0, 0, 1, 1], [y - 0.02 * span, y, y, y - 0.02 * span], color=figstyle.FONT_COL, lw=0.7)
    ax.text(0.5, y + 0.02 * span, f"p = {p:.2f}", ha="center", va="bottom", fontsize=figstyle.FS_TEXT, color=figstyle.FONT_COL)
    ax.set_ylim(top=y + 0.14 * span); ax.set_xticks([0, 1]); ax.set_xlim(-0.5, 1.5)
    ax.set_xticklabels([f"MYCN\nnon-amp\nn = {len(non)}", f"MYCN\namp\nn = {len(amp)}"], color=figstyle.FONT_COL, linespacing=1.15)
    ax.tick_params(axis="x", length=0); ax.tick_params(axis="y", colors="#555")
    ax.spines[["top", "right"]].set_visible(False); ax.spines[["left", "bottom"]].set_color(figstyle.C_SPINE)
    ax.set_ylabel(ylabel, color=figstyle.FONT_COL)
    ax.set_title(assay, fontsize=figstyle.FS_TITLE, fontweight="bold", color=figstyle.FONT_COL, pad=3)
    figstyle.save(fig, OUT / f"SuppFig_S1_{tag}.pdf")
    plt.close(fig)
print(f"\nwrote {OUT}")
