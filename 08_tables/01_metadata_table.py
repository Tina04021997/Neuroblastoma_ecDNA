#!/usr/bin/env python3
# Sample metadata table for the 21 cell lines.
# Usage: python3 08_tables/01_metadata_table.py --repo <repo> --depmap-model <Model.csv> --out <results>/01_metadata
import argparse, sys
from pathlib import Path
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--repo", required=True)
ap.add_argument("--depmap-model", required=True, help="DepMap Model.csv (26Q3)")
ap.add_argument("--out", required=True)
a = ap.parse_args()
repo, out = Path(a.repo), Path(a.out)
out.mkdir(parents=True, exist_ok=True)
notes = []
def note(s):
    print(s); notes.append(s)

s = pd.read_csv(repo / "samples.tsv", sep="\t", dtype=str)
assert len(s) == 21 and s.sample_id.is_unique and s.dna_id.is_unique and s.wgs_id.is_unique

counts_cols = pd.read_csv(repo / "data/deseq2_gsea/counts_21lines.txt", sep="\t", nrows=0).columns[1:]
assert set(counts_cols) == set(s.sample_id), f"count matrix vs samples.tsv: {set(counts_cols) ^ set(s.sample_id)}"
master = pd.read_csv(repo / "data/master.csv")
assert set(master.Sample) == set(s.wgs_id), f"master.csv vs wgs_id: {set(master.Sample) ^ set(s.wgs_id)}"
cn = pd.read_csv(repo / "data/MYCN_CN.tsv", sep="\t")
assert set(cn.sample_id) == set(s.sample_id)
ac_dir = repo / "data/ampliconclassifier"
for d in s.dna_id:
    for suf in ("_amplicon_classification_profiles.tsv", "_ecDNA_counts.tsv"):
        assert (ac_dir / f"{d}{suf}").exists(), f"missing {d}{suf}"
note("ID check: count matrix, master.csv (wgs_id), MYCN_CN.tsv and AmpliconClassifier files (dna_id) all resolve "
     "for the 21 lines in samples.tsv.")
diff_ids = s[(s.sample_id != s.dna_id) | (s.sample_id != s.wgs_id)][["sample_id", "cell_line", "wgs_id", "dna_id"]]
note("Lines whose RNA / WGS / AmpliconSuite identifiers differ (mapped through samples.tsv):\n"
     + diff_ids.to_string(index=False))

rows = []
for _, r in s.iterrows():
    prof = pd.read_csv(ac_dir / f"{r.dna_id}_amplicon_classification_profiles.tsv", sep="\t", dtype=str)
    n_ec_amplicons = int((prof["ecDNA+"] == "Positive").sum()) if len(prof) else 0
    ec = pd.read_csv(ac_dir / f"{r.dna_id}_ecDNA_counts.tsv", sep="\t")
    n_ecdna = int(ec["ecDNA_count"].sum()) if len(ec) else 0
    gl_path = ac_dir / f"{r.dna_id}_gene_list.tsv"
    mycn_feat, mycn_cn_ac, mycn_amplicon, mycn_class = "", float("nan"), "", ""
    if gl_path.exists():
        gl = pd.read_csv(gl_path, sep="\t")
        m = gl[gl.gene == "MYCN"]
        if len(m):
            top = m.loc[m.gene_cn.idxmax()]
            mycn_feat, mycn_cn_ac, mycn_amplicon = top.feature, float(top.gene_cn), top.amplicon_number
            mycn_class = prof.loc[prof.amplicon_number == mycn_amplicon, "amplicon_decomposition_class"].iloc[0]
    rows.append(dict(sample_id=r.sample_id, AC_ecDNA_amplicons=n_ec_amplicons,
                     AC_ecDNA_count=n_ecdna,
                     AC_MYCN_feature=mycn_feat, AC_MYCN_amplicon=mycn_amplicon, AC_MYCN_amplicon_class=mycn_class,
                     AC_MYCN_gene_cn=round(mycn_cn_ac, 1) if mycn_feat else float("nan")))
ac = pd.DataFrame(rows)
t = s.merge(ac, on="sample_id")
t["derived_MYCN_amp"] = t.AC_MYCN_feature.ne("").map({True: "amp", False: "no_amp"})
t["derived_ecDNA_group"] = t.AC_ecDNA_count.gt(0).map({True: "ecDNA+", False: "ecDNA-"})
t["MYCN_on_ecDNA"] = t.AC_MYCN_feature.str.startswith("ecDNA")
bad = t[(t.derived_MYCN_amp != t.MYCN_amp) | (t.derived_ecDNA_group != t.ecDNA_group)
        | (t.AC_ecDNA_count != t.ecDNA_count.astype(int))]
if len(bad):
    note("DISCREPANCY between samples.tsv and AmpliconClassifier:\n" + bad[[
        "sample_id", "MYCN_amp", "derived_MYCN_amp", "ecDNA_group", "derived_ecDNA_group", "ecDNA_count",
        "AC_ecDNA_count", "AC_ecDNA_amplicons"]].to_string(index=False))
else:
    note("samples.tsv MYCN_amp / ecDNA_group / ecDNA_count agree with AmpliconClassifier for all 21 lines.")
n_amp = (t.derived_MYCN_amp == "amp").sum(); n_ec = (t.derived_ecDNA_group == "ecDNA+").sum()
n_both = ((t.derived_MYCN_amp == "amp") & t.MYCN_on_ecDNA).sum()
note(f"Counts: MYCN-amplified {n_amp}, ecDNA-positive {n_ec}, MYCN on an ecDNA feature {n_both}, "
     f"non-amplified & ecDNA-negative {((t.derived_MYCN_amp == 'no_amp') & (t.derived_ecDNA_group == 'ecDNA-')).sum()}.")
amp_not_ec = t[(t.derived_MYCN_amp == "amp") & ~t.MYCN_on_ecDNA]
if len(amp_not_ec):
    note("MYCN-amplified lines where the MYCN amplicon is NOT classified ecDNA: " + ", ".join(amp_not_ec.sample_id))
note("MYCN and ecDNA status are completely concordant in this panel (every amplified line carries MYCN on ecDNA, "
     "no non-amplified line has ecDNA), so the two cannot be separated statistically." if n_amp == n_ec == n_both
     else "MYCN and ecDNA status are NOT fully concordant -- see above.")

norm = lambda x: "".join(ch for ch in str(x).upper() if ch.isalnum())
model = pd.read_csv(a.depmap_model, dtype=str)
model["_key"] = model.StrippedCellLineName.map(norm)
cols = ["ModelID", "CellLineName", "RRID", "PatientID", "Age", "Sex", "PrimaryOrMetastasis",
        "SampleCollectionSite", "PatientTreatmentStatus"]
prov = []
for _, r in t.iterrows():
    key = {"SKNBE": "SKNBE2"}.get(norm(r.cell_line), norm(r.cell_line))
    hit = model[model._key == key]
    prov.append({"sample_id": r.sample_id, **({c: hit.iloc[0][c] for c in cols} if len(hit) == 1 else {c: "" for c in cols})})
prov = pd.DataFrame(prov).rename(columns={c: f"DepMap_{c}" for c in cols})
t = t.merge(prov, on="sample_id")
unmatched = t[t.DepMap_ModelID == ""].cell_line.tolist()
note("Not in DepMap Model.csv (provenance from supplier records needed): " + (", ".join(unmatched) or "none"))
if "SJ-NB-10" in t.cell_line.values and t.loc[t.cell_line == "SJ-NB-10", "DepMap_ModelID"].iloc[0] != "":
    note("CHECK: SJ-NB-10 matched a DepMap model by name; confirm it is the same line (RRID) before using its provenance.")
shared = t[t.DepMap_PatientID != ""].groupby("DepMap_PatientID").cell_line.apply(list)
shared = shared[shared.map(len) > 1]
if len(shared):
    for pid, lines in shared.items():
        note(f"SHARED PATIENT OF ORIGIN within the 21-line panel: {', '.join(lines)} (DepMap {pid})")
else:
    note("No two lines of the panel share a DepMap PatientID.")
t["related_group"] = t.DepMap_PatientID.map(lambda p: p if p in shared.index else "")

m2 = master.rename(columns={"Sample": "wgs_id"})[["wgs_id", "Chromothripsis_status", "Chromothripsis_counts",
                                                    "oncogene_on_ecDNA"]]
t = t.merge(m2, on="wgs_id", how="left").merge(cn.rename(columns={"MYCN_CN": "MYCN_CN_v14", "source": "MYCN_CN_v14_source"})
                                               [["sample_id", "MYCN_CN_v14", "MYCN_CN_v14_source"]], on="sample_id")
order = ["sample_id", "cell_line", "wgs_id", "dna_id", "rna_batch", "stringtie_mode", "MYCN_amp", "ecDNA_group",
         "ecDNA_count", "AC_ecDNA_count", "AC_ecDNA_amplicons", "AC_MYCN_amplicon", "AC_MYCN_feature", "AC_MYCN_amplicon_class",
         "AC_MYCN_gene_cn", "MYCN_CN_v14", "MYCN_CN_v14_source", "oncogene_on_ecDNA", "Chromothripsis_status",
         "Chromothripsis_counts", "related_group"] + [f"DepMap_{c}" for c in cols]
t[order].to_csv(out / "metadata_21lines.tsv", sep="\t", index=False)
(out / "metadata_notes.txt").write_text("\n".join(notes) + "\n")
print(f"\nwrote {out/'metadata_21lines.tsv'} and metadata_notes.txt")
print(pd.crosstab(t.MYCN_amp, t.rna_batch, margins=True))
