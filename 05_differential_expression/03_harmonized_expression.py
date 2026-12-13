#!/usr/bin/env python3
# Harmonised FPKM/TPM matrix from the StringTie -e run, compared with v14.
# Usage: python3 05_differential_expression/03_harmonized_expression.py --stringtie <stringtie_e_dir> --samples samples.tsv --v14 data/MYCN_CHEK1_FPKM.csv --normcounts <results>/03_deseq2/normalized_counts.tsv --out <results>/06_expression
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

ap = argparse.ArgumentParser()
ap.add_argument("--stringtie", required=True)
ap.add_argument("--samples", required=True)
ap.add_argument("--v14", required=True)
ap.add_argument("--normcounts", required=True)
ap.add_argument("--out", required=True)
a = ap.parse_args()
out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
log = []
def say(s=""):
    print(s); log.append(s)

s = pd.read_csv(a.samples, sep="\t", dtype=str)
fp, tp, names = {}, {}, {}
for sid in s.sample_id:
    f = Path(a.stringtie) / f"{sid}.gene.abundance.txt"
    d = pd.read_csv(f, sep="\t", dtype={"Gene ID": str, "Gene Name": str})
    need = {"Gene ID", "Gene Name", "FPKM", "TPM"}
    assert need <= set(d.columns), f"{f}: columns {list(d.columns)}"
    assert not d["Gene ID"].str.startswith("STRG").any(), f"{f}: novel STRG loci -> not a reference-only (-e) run"
    g = d.groupby("Gene ID", sort=True)
    fp[sid], tp[sid] = g.FPKM.sum(), g.TPM.sum()
    names.update(g["Gene Name"].first().to_dict())
F, T = pd.DataFrame(fp), pd.DataFrame(tp)
assert F.shape[1] == 21 and F.notna().all().all(), "gene sets differ between samples (different GTF?)"
for M, nm in [(F, "FPKM"), (T, "TPM")]:
    M.insert(0, "Gene Name", pd.Series(names)); M.index.name = "Gene ID"
    M.to_csv(out / f"expression_{nm}_21lines.tsv", sep="\t", float_format="%.4f")
say(f"StringTie -e matrices: {F.shape[0]} genes x 21 samples; TPM column sums "
    f"{T.drop(columns='Gene Name').sum().min():.0f}-{T.drop(columns='Gene Name').sum().max():.0f}")

def gene(M, sym):
    r = M[M["Gene Name"] == sym].drop(columns="Gene Name")
    assert len(r) == 1, f"{sym}: {len(r)} rows"
    return r.iloc[0]

nc = pd.read_csv(a.normcounts, sep="\t")
v14 = pd.read_csv(a.v14).set_index("Sample")
tbl = s[["sample_id", "cell_line", "rna_batch", "ecDNA_group"]].set_index("sample_id")
for sym in ("MYCN", "CHEK1"):
    tbl[f"{sym}_FPKM_v15"] = gene(F, sym)
    tbl[f"{sym}_TPM_v15"] = gene(T, sym)
    r = nc[nc.Symbol == sym]; assert len(r) == 1
    tbl[f"{sym}_normcounts"] = r.iloc[0][tbl.index].astype(float)
    tbl[f"{sym}_FPKM_v14"] = v14[sym].reindex(tbl.index)
    tbl[f"{sym}_ratio_v15_v14"] = tbl[f"{sym}_FPKM_v15"] / tbl[f"{sym}_FPKM_v14"]
    say(f"\n{sym}: FPKM v15 / v14 ratio by batch (batch 1 = assembly mode in v14, batch 2 = -e in v14):")
    for b, d in tbl.groupby("rna_batch"):
        rr = d[f"{sym}_ratio_v15_v14"].replace([np.inf, -np.inf], np.nan)
        say(f"  batch {b}: median {rr.median():.3f}, range {rr.min():.3f}-{rr.max():.3f} (n={rr.notna().sum()})")
    rho = stats.spearmanr(tbl[f"{sym}_FPKM_v15"], tbl[f"{sym}_normcounts"])[0]
    rho14 = stats.spearmanr(tbl[f"{sym}_FPKM_v15"], tbl[f"{sym}_FPKM_v14"])[0]
    say(f"  Spearman across 21 lines: v15 FPKM vs normalised counts rho={rho:.3f}; v15 vs v14 FPKM rho={rho14:.3f}")
    for g_, d in tbl.groupby("ecDNA_group"):
        say(f"  {g_}: median FPKM v14 {d[f'{sym}_FPKM_v14'].median():.2f} -> v15 {d[f'{sym}_FPKM_v15'].median():.2f}; "
            f"median TPM v15 {d[f'{sym}_TPM_v15'].median():.2f}")
say("\nControl: batch-2 samples were already -e in v14 and must reproduce it (|v15/v14 - 1| <= 1%).")
b2 = tbl[tbl.rna_batch == "2"]
bad = []
for sym in ("MYCN", "CHEK1"):
    v15, v14v = b2[f"{sym}_FPKM_v15"], b2[f"{sym}_FPKM_v14"]
    ok = np.isclose(v15, v14v, rtol=0.01, atol=0.05)
    bad += [f"{i} {sym} v14 {v14v[i]:.3f} -> v15 {v15[i]:.3f}" for i in b2.index[~ok]]
if bad:
    say("  WARNING: batch-2 values changed; check GTF / BAM / StringTie version in run_info.txt:\n    " + "\n    ".join(bad))
else:
    say(f"  OK: all {len(b2)} batch-2 samples reproduce v14 MYCN and CHEK1 FPKM")
tsum = T.drop(columns="Gene Name").sum()
if (abs(tsum - 1e6) > 1e3).any():
    say(f"  WARNING: TPM column sums not 1e6 ({tsum.min():.0f}-{tsum.max():.0f}): incomplete abundance files?")
tbl.round(4).to_csv(out / "MYCN_CHEK1_expression_v15.csv")
(out / "expression_check.txt").write_text("\n".join(log) + "\n")
print(f"\nwrote {out}")
