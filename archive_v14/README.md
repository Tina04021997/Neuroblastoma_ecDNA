# archive_v14: scripts replaced in the v15 revision

Kept unchanged so the v14 numbers stay traceable. They are not run by `run_all.sh`, and their relative paths refer to the
v14 layout (e.g. `06_figures/make_figures.sh` here expects the v14 `data/` tables and `05_differential_expression/`
scripts next to it). To re-run v14 exactly, use the v14 commit of the repository.

| v14 script (here) | Replaced by | Why (PI audit item) |
|---|---|---|
| `02_ecDNA/03_extract_MYCN_CN.py` | `02_ecDNA/05_mycn_cn_both_sources.py` | 2.2: one copy-number source (CNVkit) for all 21 lines instead of AmpliconClassifier for amplified / CNVkit for non-amplified |
| `04_rnaseq/06_stringtie_batch1.sh`, `06_stringtie_batch2.sh` | `04_rnaseq/06_stringtie_all21.sh` | 1.2: batch 1 was run in assembly mode, batch 2 with `-e`; now `-e` for all 21 |
| `05_differential_expression/01_deseq2_ecDNA.R` | `05_differential_expression/01_deseq2_batch.R` | 1.3: batch-adjusted model, PCA, design check, shrinkage (the unadjusted model is still fitted and reproduces v14 exactly) |
| `05_differential_expression/02_gsea_and_RS_genes.R` | `05_differential_expression/02_gsea_rs_panel.R` | 2.1: Wald-statistic ranking, all Hallmark sets incl. MYC, RS panel at FDR < 0.05 |
| `05_differential_expression/03_export_FPKM_tables.R` | `05_differential_expression/03_harmonized_expression.py` | 1.2: expression from the single-mode StringTie run |
| `05_differential_expression/04_batch_sensitivity.R` | `05_differential_expression/01_deseq2_batch.R` | 1.3: the batch model is now the primary model |
| `06_figures/*` | `06_figures/*` (edited in place) | 2.2, 4: v15 inputs, two-sided exact test, Spearman statistics, "non-amplified" label |
| `07_depmap/chek1_dependency_by_mycn.py` | `07_depmap/01_depmap_verify.py` | 3: field/threshold checks, alternative thresholds, effect sizes with CIs, one line per patient; keeps the v14 checks (excluded lines assigned both ways, pan-cancer context) |
