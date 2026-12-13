#!/usr/bin/env python3
# Supplementary Table S1.
# Usage: python3 08_tables/02_table_S1.py --results <results> --out <results>/09_tables/TableS1_cell_lines.csv
import argparse
from pathlib import Path
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--results", required=True); ap.add_argument("--out", required=True)
a = ap.parse_args()
R = Path(a.results)
m = pd.read_csv(R / "01_metadata/metadata_21lines.tsv", sep="\t", dtype=str).set_index("sample_id")
assert len(m) == 21

t = pd.DataFrame(index=m.index)
t["Cell line"] = m.cell_line
t["RRID"] = m.DepMap_RRID
t["WGS ID"] = m.dna_id
t["RNA-seq batch"] = m.rna_batch
t["MYCN status"] = m.MYCN_amp.map({"amp": "amplified", "no_amp": "non-amplified"})
t["ecDNA status"] = m.ecDNA_group
t["ecDNA count (AmpliconClassifier)"] = m.ecDNA_count
t["MYCN amplicon class"] = m.AC_MYCN_amplicon_class
t["Oncogenes on ecDNA"] = m.oncogene_on_ecDNA
cn_f = R / "MYCN_CN_both_sources.tsv"
if cn_f.exists():
    cn = pd.read_csv(cn_f, sep="\t").set_index("sample_id").reindex(m.index)
    t["MYCN CN, CNVkit segment"] = cn.CNVkit_seg_CN.round(1)
    t["MYCN CN, AmpliconClassifier"] = cn.AC_gene_cn.round(1)
else:
    t["MYCN CN, v14 (AC amplified / CNVkit non-amplified)"] = m.MYCN_CN_v14
ex_f = R / "06_expression/MYCN_CHEK1_expression_v15.csv"
if ex_f.exists():
    ex = pd.read_csv(ex_f, index_col=0).reindex(m.index)
    for g in ("MYCN", "CHEK1"):
        t[f"{g} FPKM (StringTie -e)"] = ex[f"{g}_FPKM_v15"].round(2)
        t[f"{g} TPM (StringTie -e)"] = ex[f"{g}_TPM_v15"].round(2)
nc = pd.read_csv(R / "03_deseq2/normalized_counts.tsv", sep="\t")
for g in ("MYCN", "CHEK1"):
    r = nc[nc.Symbol == g]; assert len(r) == 1, g
    t[f"{g} normalized counts (DESeq2)"] = r.iloc[0][m.index].astype(float).round(1).values
t["Chromothripsis (ShatterSeek)"] = m.Chromothripsis_status.map({"1": "yes", "0": "no"}).fillna(m.Chromothripsis_status)
t["Chromothripsis regions"] = m.Chromothripsis_counts
t["Shared patient origin"] = m.related_group.fillna("")
t["DepMap model"] = m.DepMap_ModelID
t.index.name = "Sample ID"
out = Path(a.out); out.parent.mkdir(parents=True, exist_ok=True)
t.to_csv(out)
print(f"wrote {out}: {t.shape[0]} lines x {t.shape[1]} columns")
print("expression columns:", "StringTie -e + normalized counts" if ex_f.exists() else
      "normalized counts only (StringTie -e re-run not in yet)")
