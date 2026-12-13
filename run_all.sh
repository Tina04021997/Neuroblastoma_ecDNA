#!/bin/bash
# Run the final (v15) analysis and figures locally.
# Usage: bash run_all.sh [results_dir]
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
R="${1:-$REPO/results_v15}"; mkdir -p "$R/logs"; R="$(cd "$R" && pwd)"
if [ -z "${RSCRIPT:-}" ]; then [ -x /usr/local/bin/Rscript ] && RSCRIPT=/usr/local/bin/Rscript || RSCRIPT=Rscript; fi
PY="${PY:-python3}"
DEPMAP="$REPO/data/depmap_26Q3"
cd "$REPO"
step() { echo "== $1"; }
fail() { echo "FAILED: $1 (see $2)" >&2; tail -20 "$2" >&2; exit 1; }

step "1.1 sample metadata (08_tables/01_metadata_table.py)"
$PY -I 08_tables/01_metadata_table.py --repo "$REPO" --depmap-model "$DEPMAP/Model.csv" --out "$R/01_metadata" > "$R/logs/01_metadata.log" 2>&1 \
  || fail "metadata" "$R/logs/01_metadata.log"

step "2.2 MYCN copy number, CNVkit + AmpliconClassifier (02_ecDNA/05_mycn_cn_both_sources.py)"
$PY -I 02_ecDNA/05_mycn_cn_both_sources.py --dir data/cnvkit_calls --dir data/ampliconclassifier --samples samples.tsv \
    --out "$R/MYCN_CN_both_sources.tsv" > "$R/logs/02_mycn_cn.log" 2>&1 || fail "copy number" "$R/logs/02_mycn_cn.log"

step "1.3 DESeq2, batch-adjusted and unadjusted (05_differential_expression/01_deseq2_batch.R)"
V14_DESEQ2_CSV="$REPO/data/deseq2_gsea/deseq2_results_ecDNA.csv" "$RSCRIPT" 05_differential_expression/01_deseq2_batch.R \
    data/deseq2_gsea/counts_21lines.txt samples.tsv "$R/03_deseq2" > "$R/logs/03_deseq2.log" 2>&1 || fail "DESeq2" "$R/logs/03_deseq2.log"
cat "$R/03_deseq2/de_summary.txt"

step "2.1 GSEA + RS panel (05_differential_expression/02_gsea_rs_panel.R)"
"$RSCRIPT" 05_differential_expression/02_gsea_rs_panel.R "$R/03_deseq2" data/deseq2_gsea/hallmark_genesets_msigdbr_26.1.0.tsv \
    "$R/04_gsea" data/deseq2_gsea/hallmark_GSEA_results.csv > "$R/logs/04_gsea.log" 2>&1 || fail "GSEA" "$R/logs/04_gsea.log"
sed -n '1,/^$/p' "$R/04_gsea/gsea_summary.txt"

step "2.3 one line per patient, SMS-KANR removed (01 + 02 with exclude=KANR, 04_related_lines_compare.py)"
"$RSCRIPT" 05_differential_expression/01_deseq2_batch.R data/deseq2_gsea/counts_21lines.txt samples.tsv \
    "$R/05_related_lines/deseq2" exclude=KANR > "$R/logs/05_deseq2_exclKANR.log" 2>&1 || fail "DESeq2 without KANR" "$R/logs/05_deseq2_exclKANR.log"
"$RSCRIPT" 05_differential_expression/02_gsea_rs_panel.R "$R/05_related_lines/deseq2" data/deseq2_gsea/hallmark_genesets_msigdbr_26.1.0.tsv \
    "$R/05_related_lines/gsea" > "$R/logs/05_gsea_exclKANR.log" 2>&1 || fail "GSEA without KANR" "$R/logs/05_gsea_exclKANR.log"
$PY -I 05_differential_expression/04_related_lines_compare.py --full "$R" --sens "$R/05_related_lines" --out "$R/05_related_lines" \
    > "$R/logs/05_related_lines.log" 2>&1 || fail "related-lines comparison" "$R/logs/05_related_lines.log"
sed -n '/^DE genes/,/^log2FC/p' "$R/05_related_lines/related_lines_summary.txt"

EXPR_ARGS=()
if ls "$R"/stringtie_e/*.gene.abundance.txt >/dev/null 2>&1; then
  step "1.2 harmonised StringTie -e expression (05_differential_expression/03_harmonized_expression.py)"
  $PY -I 05_differential_expression/03_harmonized_expression.py --stringtie "$R/stringtie_e" --samples samples.tsv \
      --v14 data/MYCN_CHEK1_FPKM.csv --normcounts "$R/03_deseq2/normalized_counts.tsv" --out "$R/06_expression" \
      > "$R/logs/06_expression.log" 2>&1 || fail "harmonised expression" "$R/logs/06_expression.log"
  cat "$R/06_expression/expression_check.txt"
  EXPR_ARGS=(--expr "$R/06_expression/MYCN_CHEK1_expression_v15.csv")
else
  echo "   (no $R/stringtie_e yet: StringTie part of 1.2 skipped; statistics use normalised counts and v14 FPKM)"
fi

step "2.2 MYCN copy number vs expression statistics (06_figures/02_mycn_cn_expression_stats.py)"
$PY -I 06_figures/02_mycn_cn_expression_stats.py --samples samples.tsv --out "$R/07_mycn_stats" ${EXPR_ARGS[@]+"${EXPR_ARGS[@]}"} \
    --normcounts "$R/03_deseq2/normalized_counts.tsv" --fpkm-v14 data/MYCN_CHEK1_FPKM.csv --cn-v14 data/MYCN_CN.tsv \
    --cn-both "$R/MYCN_CN_both_sources.tsv" > "$R/logs/07_mycn_stats.log" 2>&1 || fail "MYCN statistics" "$R/logs/07_mycn_stats.log"
cat "$R/07_mycn_stats/mycn_cn_expression_stats.txt"

step "3 DepMap verification (07_depmap/01_depmap_verify.py)"
$PY -I 07_depmap/01_depmap_verify.py "$DEPMAP" "$R/08_depmap" > "$R/logs/08_depmap.log" 2>&1 || fail "DepMap" "$R/logs/08_depmap.log"
sed -n '/^2\./,/^   RNAi (DEMETER2)/p' "$R/08_depmap/depmap_verification.txt"

step "5 Tables S1-S4 (08_tables/02_table_S1.py, 03_tables_S1_to_S4_xlsx.py)"
$PY -I 08_tables/02_table_S1.py --results "$R" --out "$R/09_tables/TableS1_cell_lines.csv"
$PY -I 08_tables/03_tables_S1_to_S4_xlsx.py "$R" "$R/09_tables" > "$R/logs/09_tables_xlsx.log" 2>&1 || fail "Tables S1-S4" "$R/logs/09_tables_xlsx.log"
cat "$R/logs/09_tables_xlsx.log"

step "figures (06_figures/make_figures.sh)"
PYTHON="$PY" bash 06_figures/make_figures.sh "$R"
echo "== done: $R (logs in $R/logs)"
