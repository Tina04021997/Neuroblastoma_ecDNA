#!/bin/bash
# Build Figures 1-2 and the supplementary figures from the v15 results.
# Usage: bash 06_figures/make_figures.sh [results_dir]
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(dirname "$HERE")"
R="$(cd "${1:-$REPO/results_v15}" && pwd)"
OUT="$R/figures"; TAB="$R/figure_tables"; LOG="$OUT/logs"; PAN="$OUT/panels"
rm -rf "$OUT"; mkdir -p "$LOG" "$TAB" "$PAN"
PYTHON="${PYTHON:-python3}"; JUPYTER="${JUPYTER:-jupyter}"; JUPYTER_KERNEL="${JUPYTER_KERNEL:-python3}"
DATA="$REPO/data"
for f in "$DATA/master.csv" "$DATA/chr2_cn/NGP_cn.txt" "$DATA/chr2_cn/SKNYrI_cn.txt" "$DATA/cycleviz/NGP_amplicon1_cycles_cycle_1.pdf" "$R/MYCN_CN_both_sources.tsv" \
         "$R/03_deseq2/volcano_input_batch_adjusted_mle.csv" "$R/04_gsea/hallmark_GSEA_batch_adjusted.csv" \
         "$R/04_gsea/rs_panel_primary.csv" "$R/03_deseq2/pca_vst_scores.tsv" "$R/08_depmap/SuppFig_S1_CRISPR.pdf" "$REPO/samples.tsv"; do
  [ -s "$f" ] || { echo "missing input: $f (run run_all.sh first)" >&2; exit 1; }
done
for tool in "$PYTHON" "$JUPYTER"; do command -v "$tool" >/dev/null || { echo "not found: $tool" >&2; exit 1; }; done
label_of() { awk -F'\t' -v id="$1" 'NR==1{for(i=1;i<=NF;i++) if($i=="cell_line") c=i} NR>1 && $1==id {print $c}' "$REPO/samples.tsv"; }
NGP_LABEL=$(label_of NGP); SKNFI_LABEL=$(label_of SKNrI)
fail() { echo "FAILED: $1 (see $2)" >&2; tail -20 "$2" >&2; exit 1; }

EXPR="$R/06_expression/MYCN_CHEK1_expression_v15.csv"
if [ ! -s "$EXPR" ]; then
  EXPR="$DATA/MYCN_CHEK1_FPKM.csv"
  echo "!! DRAFT: no StringTie -e expression in $R/06_expression yet; Figs 1A/2A/2B use the v14 FPKM (mixed modes)."
fi

echo "== figure tables (00_build_figure_tables.py) and cross-checks"
"$PYTHON" "$HERE/00_build_figure_tables.py" --samples "$REPO/samples.tsv" --expr "$EXPR" --cn "$R/MYCN_CN_both_sources.tsv" \
    --master-in "$DATA/master.csv" --out "$TAB" > "$LOG/build_tables.log" 2>&1 || fail "figure tables" "$LOG/build_tables.log"
cp "$TAB/expression_source.txt" "$OUT/"
grep -q '^DRAFT' "$TAB/expression_source.txt" && cp "$TAB/expression_source.txt" "$OUT/DRAFT_README.txt"
"$PYTHON" "$REPO/02_ecDNA/04_check_ecDNA_columns.py" --master "$DATA/master.csv" --samples "$REPO/samples.tsv" \
    --dir "$DATA/ampliconclassifier" > "$LOG/check_ecDNA.log" 2>&1 || fail "ecDNA column check" "$LOG/check_ecDNA.log"
tail -1 "$LOG/check_ecDNA.log"
"$PYTHON" "$HERE/01_check_figure_tables.py" --samples "$REPO/samples.tsv" --data "$TAB" > "$LOG/check_figure_tables.log" 2>&1 \
  || fail "figure-table cross-check" "$LOG/check_figure_tables.log"
tail -1 "$LOG/check_figure_tables.log"

echo "== Fig 1A oncoprint (notebook, kernel $JUPYTER_KERNEL)"
rm -f "$HERE/neuroblastoma_heatmap.pdf" "$HERE/neuroblastoma_heatmap.png"
( cd "$HERE" && MASTER_CSV="$TAB/master.csv" "$JUPYTER" nbconvert --to notebook --execute fig1A_oncoprint.ipynb \
    --output "$LOG/fig1A_oncoprint_executed.ipynb" --ExecutePreprocessor.kernel_name="$JUPYTER_KERNEL" \
    --ExecutePreprocessor.timeout=600 ) > "$LOG/fig1A_nbconvert.log" 2>&1 || fail "Fig 1A notebook" "$LOG/fig1A_nbconvert.log"
[ -s "$HERE/neuroblastoma_heatmap.pdf" ] || fail "Fig 1A notebook produced no neuroblastoma_heatmap.pdf" "$LOG/fig1A_nbconvert.log"
mv "$HERE/neuroblastoma_heatmap.pdf" "$PAN/fig1A_oncoprint.pdf"; rm -f "$HERE/neuroblastoma_heatmap.png"

echo "== Fig 1B chr2 copy number (NGP ecDNA+, SK-N-FI ecDNA-)"
"$PYTHON" "$HERE/fig1B_chr2_copy_number.py" --cn "$DATA/chr2_cn/NGP_cn.txt"    --sample NGP   --label "$NGP_LABEL"   --out_dir "$PAN" > "$LOG/fig1B_NGP.log" 2>&1 || fail "Fig 1B NGP" "$LOG/fig1B_NGP.log"
"$PYTHON" "$HERE/fig1B_chr2_copy_number.py" --cn "$DATA/chr2_cn/SKNYrI_cn.txt" --sample SKNFI --label "$SKNFI_LABEL" --ecdna_negative --out_dir "$PAN" > "$LOG/fig1B_SKNFI.log" 2>&1 || fail "Fig 1B SKNFI" "$LOG/fig1B_SKNFI.log"
mv "$PAN/NGP_chr2_cn.pdf" "$PAN/fig1B_NGP_chr2_cn.pdf"; mv "$PAN/SKNFI_chr2_cn.pdf" "$PAN/fig1B_SKNFI_chr2_cn.pdf"
cp "$DATA/cycleviz/NGP_amplicon1_cycles_cycle_1.pdf" "$PAN/fig1B_NGP_cycleviz.pdf"

echo "== Fig 2A / 2B"
"$PYTHON" "$HERE/fig2A_MYCN_CN_vs_FPKM.py" "$TAB/FPKM_CN_MYCN.txt" "$PAN" "$REPO/samples.tsv" > "$LOG/fig2A.log" 2>&1 || fail "Fig 2A" "$LOG/fig2A.log"
mv "$PAN/MYCN_CN_vs_GE.pdf" "$PAN/fig2A_MYCN_CN_vs_FPKM.pdf"; grep Spearman "$LOG/fig2A.log"
"$PYTHON" "$HERE/fig2B_MYCN_FPKM_boxplot.py" "$TAB/MYCN_FPKM.txt" "$PAN" > "$LOG/fig2B.log" 2>&1 || fail "Fig 2B" "$LOG/fig2B.log"
mv "$PAN/MYCN_FPKM_boxplot.pdf" "$PAN/fig2B_MYCN_FPKM_boxplot.pdf"; grep Mann "$LOG/fig2B.log"

echo "== Fig 2C volcano (batch-adjusted DESeq2; MLE log2FC main, shrunken versions in S3)"
"$PYTHON" "$HERE/fig2C_volcano.py" "$R/03_deseq2/volcano_input_batch_adjusted_mle.csv" "$PAN/fig2C_volcano.pdf" > "$LOG/fig2C.log" 2>&1 || fail "Fig 2C" "$LOG/fig2C.log"
grep -E "^Up:" "$LOG/fig2C.log"
for v in normal apeglm; do
  "$PYTHON" "$HERE/fig2C_volcano.py" "$R/03_deseq2/volcano_input_batch_adjusted_$v.csv" "$PAN/supp_fig2C_volcano_${v}_shrunken.pdf" 3.45 2.6 \
    > "$LOG/fig2C_$v.log" 2>&1 || fail "Fig 2C $v" "$LOG/fig2C_$v.log"
done

echo "== Fig 2D / 2E (tables from 05_differential_expression/02_gsea_rs_panel.R)"
"$PYTHON" "$HERE/fig2D_hallmark_dotplot.py" "$R/04_gsea/hallmark_GSEA_batch_adjusted.csv" "$PAN/fig2D_hallmark_dotplot.pdf" > "$LOG/fig2D.log" 2>&1 || fail "Fig 2D" "$LOG/fig2D.log"
"$PYTHON" "$HERE/fig2E_rs_panel.py" "$R/04_gsea/rs_panel_primary.csv" "$PAN/fig2E_RS_genes_log2FC.pdf" > "$LOG/fig2E.log" 2>&1 || fail "Fig 2E" "$LOG/fig2E.log"

echo "== supplementary: S1 DepMap CHEK1 dependency, S2 batch PCA"
for t in CRISPR RNAi; do cp "$R/08_depmap/SuppFig_S1_$t.pdf" "$PAN/"; done
"$PYTHON" "$HERE/suppS2_batch_pca.py" "$R/03_deseq2/pca_vst_scores.tsv" "$R/03_deseq2/pca_variance_explained.tsv" "$REPO/samples.tsv" \
    "$PAN/supp_batch_PCA.pdf" > "$LOG/suppS2.log" 2>&1 || fail "Supp S2 PCA" "$LOG/suppS2.log"

echo "== assemble Figures 1-2, Supplementary Figures S1-S3 (PDF + 900 dpi PNG)"
"$PYTHON" "$HERE/03_assemble_figures.py" "$PAN" "$OUT" > "$LOG/assemble.log" 2>&1 || fail "assembly" "$LOG/assemble.log"
cat "$LOG/assemble.log"
[ -e "$OUT/DRAFT_README.txt" ] && echo "!! DRAFT figures (v14 expression): see $OUT/DRAFT_README.txt"
ls -1 "$OUT" | grep -E '\.(pdf|png)$'
