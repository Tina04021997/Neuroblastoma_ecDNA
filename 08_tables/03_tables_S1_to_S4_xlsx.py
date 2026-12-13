# Supplementary Tables S1-S4 as Excel files (S2: DESeq2 both models; S3: Hallmark GSEA both models), each with a legend sheet.
# Usage: python3 08_tables/03_tables_S1_to_S4_xlsx.py <results_dir> <out_dir>
import sys
from pathlib import Path
import pandas as pd

if len(sys.argv) < 3:
    sys.exit('usage: python3 08_tables/03_tables_S1_to_S4_xlsx.py <results_dir> <out_dir>')
R, OUT = Path(sys.argv[1]), Path(sys.argv[2])
OUT.mkdir(parents=True, exist_ok=True)


def write(name, sheets, legend):
    path = OUT / f'{name}.xlsx'
    with pd.ExcelWriter(path, engine='openpyxl') as xw:
        pd.DataFrame({'Legend': legend}).to_excel(xw, sheet_name='Legend', index=False)
        for sheet, df in sheets.items():
            df.to_excel(xw, sheet_name=sheet, index=False)
            ws = xw.sheets[sheet]
            ws.freeze_panes = 'B2'
            for col in ws.columns:
                ws.column_dimensions[col[0].column_letter].width = min(45, max(10, len(str(col[0].value)) + 2))
        xw.sheets['Legend'].column_dimensions['A'].width = 140
    print(f'wrote {path}: ' + ', '.join(f'{k} ({len(v)} rows)' for k, v in sheets.items()))


s1 = pd.read_csv(R / '09_tables/TableS1_cell_lines.csv')
write('TableS1_cell_lines', {'Table S1': s1}, [
    'Table S1. The 21 neuroblastoma cell lines: identifiers, RNA-seq batch, MYCN and ecDNA status, copy number, expression, chromothripsis.',
    'MYCN amplification: MYCN inside an AmpliconArchitect amplicon (seed CN > 4.5, >= 50 kb); ecDNA status: AmpliconClassifier ecDNA call.',
    'Copy number: CNVkit segment overlapping MYCN (used in Figures 1A, 2A) and the AmpliconClassifier amplicon copy number.',
    'Expression: StringTie 2.2.1 -e (reference-only), GENCODE v44 basic, same settings for all 21 lines; DESeq2 normalized counts.',
])

COLS = ['Ensembl', 'Symbol', 'baseMean', 'log2FoldChange', 'lfcSE', 'stat', 'pvalue', 'padj',
        'log2FC_shrunk_apeglm', 'log2FC_shrunk_normal']
de = {}
for model, sheet in [('batch_adjusted', 'Primary ~ batch + group'), ('unadjusted', 'Unadjusted ~ group')]:
    d = pd.read_csv(R / f'03_deseq2/deseq2_{model}_all_genes.csv')[COLS]
    de[sheet] = d.sort_values(['padj', 'pvalue'], na_position='last')
write('TableS2_DESeq2', de, [
    'Table S2. DESeq2 (1.36.0) differential expression, ecDNA+ / MYCN-amplified (n = 15) vs ecDNA- / non-amplified (n = 6).',
    'Primary model: design = ~ rna_batch + MYCN_amp (both RNA-seq batches contain both groups; design full rank).',
    'Sensitivity model: design = ~ MYCN_amp (the v14 model).',
    'Input: raw featureCounts gene-level counts (GENCODE v44 basic). log2FoldChange = MLE; padj = Benjamini-Hochberg (independent filtering).',
    'Shrunken log2 fold changes (apeglm, normal) are given for genes with very low counts; significance: padj < 0.05 and |log2FC| > 1.',
])

gs = {}
for model, sheet in [('batch_adjusted', 'Primary ~ batch + group'), ('unadjusted', 'Unadjusted ~ group')]:
    d = pd.read_csv(R / f'04_gsea/hallmark_GSEA_{model}.csv').drop(columns=['model'], errors='ignore')
    gs[sheet] = d.sort_values('NES', ascending=False)
gs['v14 vs v15'] = pd.read_csv(R / '04_gsea/hallmark_comparison.csv')
write('TableS3_Hallmark_GSEA', gs, [
    'Table S3. Preranked GSEA (fgsea 1.22.0) of all 50 MSigDB Hallmark gene sets (msigdbr 26.1.0).',
    'Ranking: DESeq2 Wald statistic; genes without padj removed; duplicate symbols resolved by keeping the highest baseMean.',
    'NES > 0: enriched in ecDNA+ / MYCN-amplified lines. padj: Benjamini-Hochberg across the 50 sets.',
    'Sheet "v14 vs v15" compares NES and padj with the v14 analysis (unbatched model).',
])

s4 = pd.read_csv(R / '08_depmap/TableS4_depmap_lines.csv')
write('TableS4_DepMap', {'Table S4': s4}, [
    'Table S4. DepMap 26Q3 neuroblastoma models with a CHEK1 CRISPR (Chronos) or RNAi (DEMETER2) score.',
    'MYCN_CN_log2p1: DepMap relative copy number, log2(relative CN + 1). MYCN amplified: relative CN > 4-fold (value > 2.32).',
    'Alternative thresholds 3-, 8- and 10-fold change no group assignment. More negative gene effect = stronger dependency.',
    'Models without DepMap copy number (MYCN_status = unclassified) are listed but not analysed (CRISPR 34 and RNAi 9 analysed).',
    'Statistics (Mann-Whitney U, Hodges-Lehmann shift, Cliff delta, Spearman) are in depmap_verification.txt.',
])
