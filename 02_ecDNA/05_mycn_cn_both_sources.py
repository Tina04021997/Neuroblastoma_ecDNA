#!/usr/bin/env python3
# MYCN copy number from CNVkit and AmpliconClassifier for all 21 lines.
# Usage: python3 02_ecDNA/05_mycn_cn_both_sources.py --dir <dir> [--dir <dir>] --samples samples.tsv --out MYCN_CN_both_sources.tsv
import argparse, glob, os, re, sys

MYCN = ("chr2", 15_940_549, 15_947_007)
ap = argparse.ArgumentParser()
ap.add_argument("--dir", required=True, action="append")
ap.add_argument("--samples", required=True)
ap.add_argument("--out", required=True)
ap.add_argument("--id-column", default="dna_id")
a = ap.parse_args()

def find(pattern):
    hits = []
    for root in a.dir:
        hits += glob.glob(os.path.join(root, "**", pattern), recursive=True)
    return sorted(set(hits))

def ac_cn(fid):
    best = None
    for gl in find(f"{fid}_gene_list.tsv"):
        for line in open(gl):
            f = line.rstrip("\n").split("\t")
            if len(f) >= 5 and f[3] == "MYCN":
                v = float(f[4])
                if best is None or v > best[0]:
                    best = (v, f"{os.path.basename(gl)} {f[1]} {f[2]}")
    return best

def cnvkit_cn(fid):
    pat = re.compile(rf"{re.escape(fid)}[._](tumor_)?(mkdp|cs\.rmdup)_CNV_CALLS\.bed")
    beds = [b for b in find("*_CNV_CALLS.bed") if pat.fullmatch(os.path.basename(b))]
    if not beds:
        return None
    if len(beds) > 1:
        sys.exit(f"ERROR {fid}: more than one CNV_CALLS bed matches: {beds}")
    segs = []
    for line in open(beds[0]):
        f = line.rstrip("\n").split("\t")
        if len(f) < 5 or line.startswith(("#", "track")):
            continue
        c = f[0] if f[0].startswith("chr") else "chr" + f[0]
        s, e = int(f[1]), int(f[2])
        if c == MYCN[0] and s < MYCN[2] and e > MYCN[1]:
            ov = min(e, MYCN[2]) - max(s, MYCN[1])
            segs.append((float(f[4]), ov, f"{c}:{s}-{e}={float(f[4]):g}"))
    if not segs:
        return None
    w = sum(x[1] for x in segs)
    return (sum(x[0] * x[1] for x in segs) / w, max(x[0] for x in segs), ";".join(x[2] for x in segs),
            os.path.basename(beds[0]))

hdr, *rows = [l.split("\t") for l in open(a.samples).read().splitlines() if l.strip()]
i_id, i_fid, i_amp = hdr.index("sample_id"), hdr.index(a.id_column), hdr.index("MYCN_amp")
out, err = [], []
for r in rows:
    sid, fid, amp = r[i_id], r[i_fid], r[i_amp]
    ck, ac = cnvkit_cn(fid), ac_cn(fid)
    if ck is None:
        err.append(f"{sid}: no CNVkit segment overlapping MYCN in {fid}*_CNV_CALLS.bed")
    if amp == "amp" and ac is None:
        err.append(f"{sid}: labelled amp but no MYCN row in {fid}_gene_list.tsv")
    if amp != "amp" and ac is not None:
        err.append(f"{sid}: labelled no_amp but MYCN is in an amplicon ({ac[1]})")
    out.append([sid, fid, amp,
                f"{ck[0]:.2f}" if ck else "", f"{ck[1]:.2f}" if ck else "", ck[2] if ck else "", ck[3] if ck else "",
                f"{ac[0]:.2f}" if ac else "", ac[1] if ac else ""])
with open(a.out, "w") as fh:
    fh.write("\t".join(["sample_id", "dna_id", "MYCN_amp", "CNVkit_seg_CN", "CNVkit_seg_CN_max", "CNVkit_segments",
                        "CNVkit_file", "AC_gene_cn", "AC_source"]) + "\n")
    for o in out:
        fh.write("\t".join(o) + "\n")
        print("\t".join(o[:5] + o[7:8]))
if err:
    print("\n".join("ERROR: " + e for e in err), file=sys.stderr); sys.exit(1)
print(f"wrote {a.out}")
