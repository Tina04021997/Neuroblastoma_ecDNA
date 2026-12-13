#!/usr/bin/env python3
# DE and GSEA with and without SMS-KANR (one line per patient).
# Usage: python3 05_differential_expression/04_related_lines_compare.py --full <results> --sens <results>/05_related_lines --out <results>/05_related_lines
import argparse
from pathlib import Path
import pandas as pd
from scipy import stats

ap = argparse.ArgumentParser()
ap.add_argument("--full", required=True); ap.add_argument("--sens", required=True); ap.add_argument("--out", required=True)
ap.add_argument("--model", default="batch_adjusted")
a = ap.parse_args()
F, S = Path(a.full), Path(a.sens)
lines = []
def say(x=""):
    print(x); lines.append(x)

full = pd.read_csv(F / "03_deseq2" / f"deseq2_{a.model}_symbol_level.csv").set_index("Symbol")
sens = pd.read_csv(S / "deseq2" / f"deseq2_{a.model}_symbol_level.csv").set_index("Symbol")
say(f"Model ~rna_batch + MYCN_amp. Full: 21 lines (15 amp / 6 non-amp). One per patient: 20 lines (14 amp / 6 non-amp), "
    f"SMS-KANR removed (rule: keep the diagnostic, pre-treatment line SMS-KAN).")
say((S / "deseq2" / "design_check.txt").read_text().strip())
def sig(d):
    d = d[d.padj.notna() & (d.padj < 0.05)]
    return set(d.index[d.log2FoldChange > 1]), set(d.index[d.log2FoldChange < -1])
fu, fd = sig(full); su, sd = sig(sens)
say(f"\nDE genes (padj < 0.05, |log2FC| > 1): full {len(fu)} up / {len(fd)} down; one-per-patient {len(su)} up / {len(sd)} down")
kept = len(fu & su) + len(fd & sd)
say(f"full-model DE genes still DE: {kept} of {len(fu) + len(fd)} ({100 * kept / (len(fu) + len(fd)):.0f}%); "
    f"direction reversals among genes DE in either: {len((fu & sd) | (fd & su))}")
c = full.index.intersection(sens.index)
c = c[full.loc[c, 'stat'].notna() & sens.loc[c, 'stat'].notna()]
say(f"log2FC Pearson r = {stats.pearsonr(full.loc[c, 'log2FoldChange'], sens.loc[c, 'log2FoldChange'])[0]:.3f}; "
    f"Wald stat Spearman rho = {stats.spearmanr(full.loc[c, 'stat'], sens.loc[c, 'stat'])[0]:.3f} ({len(c)} genes)")
say("\nKey genes            full log2FC (FDR)      one-per-patient log2FC (FDR)")
for g in ["MYCN", "CHEK1", "MCM7", "FANCD2", "RRM1", "CDC45", "CDC6", "MRE11", "WEE1", "RPA1"]:
    say(f"  {g:7s}            {full.loc[g, 'log2FoldChange']:5.2f} ({full.loc[g, 'padj']:.3g})"
        f"          {sens.loc[g, 'log2FoldChange']:5.2f} ({sens.loc[g, 'padj']:.3g})")
hf = pd.read_csv(F / "04_gsea" / f"hallmark_GSEA_{a.model}.csv").set_index("pathway")
hs = pd.read_csv(S / "gsea" / f"hallmark_GSEA_{a.model}.csv").set_index("pathway")
say(f"\nHallmark FDR < 0.05: full {(hf.padj < 0.05).sum()}, one-per-patient {(hs.padj < 0.05).sum()}; "
    f"lost {sorted(set(hf.index[hf.padj < 0.05]) - set(hs.index[hs.padj < 0.05]))}; "
    f"gained {sorted(set(hs.index[hs.padj < 0.05]) - set(hf.index[hf.padj < 0.05]))}")
for pw in ["E2F_TARGETS", "G2M_CHECKPOINT", "MYC_TARGETS_V1", "MYC_TARGETS_V2", "MTORC1_SIGNALING", "OXIDATIVE_PHOSPHORYLATION",
           "MITOTIC_SPINDLE", "INTERFERON_ALPHA_RESPONSE", "INTERFERON_GAMMA_RESPONSE", "INFLAMMATORY_RESPONSE", "COMPLEMENT"]:
    k = "HALLMARK_" + pw
    say(f"  {pw:28s} NES {hf.loc[k, 'NES']:5.2f} (FDR {hf.loc[k, 'padj']:.2g})  ->  {hs.loc[k, 'NES']:5.2f} (FDR {hs.loc[k, 'padj']:.2g})")
Path(a.out).mkdir(parents=True, exist_ok=True)
(Path(a.out) / "related_lines_summary.txt").write_text("\n".join(lines) + "\n")
