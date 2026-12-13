#!/bin/bash
# StringTie -e quantification of all 21 RNA-seq samples (TSCC).
# Usage: bash 04_rnaseq/06_stringtie_all21.sh <samples.tsv> <batch1_STAR_dir> <batch2_STAR_dir> <GTF> <out_dir> [jobs] [threads]
set -euo pipefail
if [ $# -lt 5 ]; then sed -n '2,3p' "$0"; exit 1; fi
SAMPLES=$1; STAR1=$2; STAR2=$3; GTF=$4; OUT=$5; JOBS=${6:-8}; THREADS=${7:-4}
mkdir -p "$OUT"
[ -s "$GTF" ] || { echo "GTF not found: $GTF" >&2; exit 1; }
command -v stringtie >/dev/null || { echo "stringtie not on PATH (conda activate rna-seq)" >&2; exit 1; }
VER=$(stringtie --version)
[ "$VER" = "2.2.1" ] || echo "WARNING: StringTie $VER (v14 used 2.2.1); record this in the Methods" >&2

if [ "$STAR1" != "-" ]; then
  awk -F'\t' -v s1="$STAR1" -v s2="$STAR2" 'NR==1{for(i=1;i<=NF;i++){if($i=="sample_id")a=i; if($i=="rna_batch")b=i}; next}
       {d=($b==1)?s1:s2; printf "%s\t%s/%s/%s_PASS2_resultAligned.sortedByCoord.out.bam\n",$a,d,$a,$a}' "$SAMPLES" > "$OUT/bam_list.tsv"
fi
[ -s "$OUT/bam_list.tsv" ] || { echo "no $OUT/bam_list.tsv" >&2; exit 1; }
n=$(wc -l < "$OUT/bam_list.tsv"); [ "$n" -eq 21 ] || { echo "bam_list.tsv has $n lines, expected 21" >&2; exit 1; }
missing=0
while IFS=$'\t' read -r s bam; do
  [ -s "$bam" ] || { echo "MISSING BAM for $s: $bam" >&2; missing=1; }
done < "$OUT/bam_list.tsv"
[ $missing -eq 0 ] || exit 1

{ echo "date: $(date -u +%Y-%m-%dT%H:%MZ)"; echo "host: $(hostname)"; echo "stringtie: $VER"
  echo "GTF: $GTF"; echo "GTF md5: $(md5sum "$GTF" | cut -d' ' -f1)"
  echo "command per sample: stringtie <bam> -e -G <GTF> -p $THREADS -A <s>.gene.abundance.txt -o <s>.transcripts.gtf"
  echo "BAMs:"; cat "$OUT/bam_list.tsv"; } > "$OUT/run_info.txt"

run_one() {
  set -euo pipefail
  local s=$1 bam=$2
  if [ -s "$OUT/$s.gene.abundance.txt" ]; then echo "skip $s (done)"; return 0; fi
  local try
  for try in 1 2 3; do
    rm -f "$OUT/$s.gene.abundance.tmp"
    if stringtie "$bam" -e -G "$GTF" -p "$THREADS" -A "$OUT/$s.gene.abundance.tmp" -o "$OUT/$s.transcripts.gtf" \
         > "$OUT/$s.log" 2>&1; then
      mv "$OUT/$s.gene.abundance.tmp" "$OUT/$s.gene.abundance.txt"
      echo "done $s$([ $try -gt 1 ] && echo " (attempt $try)")"; return 0
    fi
    cp "$OUT/$s.log" "$OUT/$s.attempt$try.log"
    echo "retry $s: attempt $try failed: $(tail -n 1 "$OUT/$s.log")" >&2
    sleep $((30 * try))
  done
  rm -f "$OUT/$s.gene.abundance.tmp"; echo "FAILED $s after 3 attempts (see $OUT/$s.attempt*.log)" >&2; return 1
}
export -f run_one; export OUT GTF THREADS
tr '\t' ' ' < "$OUT/bam_list.tsv" | xargs -P "$JOBS" -L 1 bash -c 'run_one "$0" "$1"'

nd=$(ls "$OUT"/*.gene.abundance.txt 2>/dev/null | wc -l)
echo "gene.abundance files: $nd / 21"; [ "$nd" -eq 21 ] || exit 1
for f in "$OUT"/*.gene.abundance.txt; do
  awk -F'\t' -v s="$(basename "$f" .gene.abundance.txt)" '$2=="MYCN"||$2=="CHEK1"{printf "%s\t%s\tFPKM=%s\tTPM=%s\n", s, $2, $8, $9}' "$f"
done | sort | tee "$OUT/MYCN_CHEK1_quick.tsv"
