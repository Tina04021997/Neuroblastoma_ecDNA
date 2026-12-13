# Build the per-line tables for Figures 1A, 2A and 2B.
# Usage: python3 06_figures/00_build_figure_tables.py --samples samples.tsv --expr <MYCN_CHEK1_expression_v15.csv> --cn <MYCN_CN_both_sources.tsv> --master-in data/master.csv --out <results>/figure_tables
import argparse, sys
from pathlib import Path
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--samples", required=True)
ap.add_argument("--expr", required=True, help="MYCN_CHEK1_expression_v15.csv (final) or data/MYCN_CHEK1_FPKM.csv (v14, draft)")
ap.add_argument("--cn", required=True, help="MYCN_CN_both_sources.tsv from 02_ecDNA/05_mycn_cn_both_sources.py")
ap.add_argument("--master-in", required=True)
ap.add_argument("--out", required=True)
a = ap.parse_args()
out = Path(a.out); out.mkdir(parents=True, exist_ok=True)

samples = pd.read_csv(a.samples, sep="\t")
master = pd.read_csv(a.master_in)
assert len(samples) == 21, "expected 21 lines"

e = pd.read_csv(a.expr)
if "MYCN_FPKM_v15" in e.columns:
    e = e.rename(columns={e.columns[0]: "Sample", "MYCN_FPKM_v15": "MYCN", "CHEK1_FPKM_v15": "CHEK1"})
    source = f"FINAL: StringTie -e FPKM, one mode for all 21 lines ({a.expr})"
else:
    assert {"Sample", "MYCN", "CHEK1"} <= set(e.columns), f"{a.expr}: unexpected columns {list(e.columns)}"
    source = (f"DRAFT: v14 FPKM ({a.expr}); batch 1 was quantified in StringTie assembly mode. "
              "Re-run with the StringTie -e output before using these figures.")
    print("WARNING: " + source, file=sys.stderr)
fpkm = e[["Sample", "MYCN", "CHEK1"]].set_index("Sample")
assert set(fpkm.index) == set(samples.sample_id), "sample IDs differ between samples.tsv and the expression table"

cn = pd.read_csv(a.cn, sep="\t").set_index("sample_id")
assert set(cn.index) == set(samples.sample_id), "MYCN_CN_both_sources.tsv does not cover the 21 lines"
assert cn.CNVkit_seg_CN.notna().all(), "missing CNVkit MYCN copy number for some lines"
cn_map = cn.CNVkit_seg_CN.astype(float).round(1).to_dict()

id_map = dict(zip(samples.wgs_id, samples.sample_id))
missing = [s for s in master.Sample if s not in id_map]
assert not missing, f"master.csv samples not in samples.tsv wgs_id column: {missing}"
master["_sid"] = master.Sample.map(id_map)
old = dict(zip(master._sid, master.MYCN_CN))
changed = {s: (old[s], cn_map[s]) for s in cn_map if abs(float(old[s]) - cn_map[s]) > 0.05}
print(f"MYCN_CN = CNVkit segment for all 21 lines; {len(changed)} differ from master_in.csv (v14 mixed sources):",
      file=sys.stderr)
for s, (o, n) in changed.items():
    print(f"  {s}: {o:g} -> {n:g}", file=sys.stderr)

tbl = samples[["sample_id", "MYCN_amp", "ecDNA_group"]].copy()
tbl["MYCN"]  = tbl.sample_id.map(fpkm.MYCN).round(2)
tbl["CHEK1"] = tbl.sample_id.map(fpkm.CHEK1)
tbl["CN"]    = tbl.sample_id.map(cn_map)
tbl["amp"]   = tbl.MYCN_amp.eq("amp")

TF = {True: "TRUE", False: "FALSE"}
fmt_cn = lambda v: f"{float(v):g}"

pd.DataFrame({"Sample": tbl.sample_id, "MYCN": tbl.MYCN, "MYCN_amp": tbl.amp.map(TF)}) \
  .to_csv(out / "MYCN_FPKM.txt", sep="\t", index=False)
t2 = tbl.sort_values("amp", ascending=False, kind="stable")
pd.DataFrame({"Sample": t2.sample_id, "GE": t2.MYCN, "CN": t2.CN.map(fmt_cn), "MYCNamp": t2.amp.map(TF)}) \
  .to_csv(out / "FPKM_CN_MYCN.txt", sep="\t", index=False)
master["MYCN_CN"]    = master._sid.map(cn_map)
master["MYCN_FPKM"]  = master._sid.map(dict(zip(tbl.sample_id, tbl.MYCN)))
master["CHEK1_FPKM"] = master._sid.map(dict(zip(tbl.sample_id, tbl.CHEK1)))
master.drop(columns="_sid").to_csv(out / "master.csv", index=False)
pd.DataFrame({"sample_id": tbl.sample_id, "MYCN_CN": tbl.CN, "source": "CNVkit"}) \
  .to_csv(out / "MYCN_CN.tsv", sep="\t", index=False)
pd.DataFrame({"Sample": tbl.sample_id, "ecDNA_group": tbl.ecDNA_group, "MYCN": tbl.MYCN, "CHEK1": tbl.CHEK1}) \
  .to_csv(out / "MYCN_CHEK1_FPKM.csv", index=False)
(out / "expression_source.txt").write_text(source + "\n")

print(f"wrote {out}: MYCN_FPKM.txt, FPKM_CN_MYCN.txt, master.csv, MYCN_CN.tsv, MYCN_CHEK1_FPKM.csv")
print(source)
print(f"MYCN FPKM  ecDNA+: median {tbl.MYCN[tbl.amp].median():.1f} (min {tbl.MYCN[tbl.amp].min():.1f}, max {tbl.MYCN[tbl.amp].max():.1f})"
      f" | ecDNA-: median {tbl.MYCN[~tbl.amp].median():.1f} (max {tbl.MYCN[~tbl.amp].max():.1f})")
print(f"MYCN CN (CNVkit) ecDNA+: median {tbl.CN[tbl.amp].median():.0f} (min {tbl.CN[tbl.amp].min():.0f}, "
      f"max {tbl.CN[tbl.amp].max():.0f})")
