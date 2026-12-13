# ecDNA-MYCN-neuroblastoma

Analysis and figure code for:

> Yang T, *et al.* **Extrachromosomal *MYCN* Amplification Defines a Replication Stress-Addicted Neuroblastoma Subset with Selective Vulnerability to CHK1 Inhibition.**

This repository covers the whole-genome sequencing (WGS) and RNA-seq analyses of 21 neuroblastoma cell lines behind **Figures 1 and 2**:
- ecDNA detection
- chromothripsis calling
- differential expression and gene set enrichment
- figure generation

Figures 3 and 4 (functional assays) are not generated from this repository.

## Figure-to-code map (final, v15)

All panels are drawn at final size (7 in / 178 mm wide for full-width figures, Arial 6-7 pt, bold A/B/C labels; shared
style in `06_figures/figstyle.py`) and assembled by `06_figures/03_assemble_figures.py` into one PDF and one 900 dpi PNG
per figure in `results_v15/figures/` (single panels in `results_v15/figures/panels/`).

| Panel | Input (from `results_v15/` unless noted) | Plot script (`06_figures/`) |
|---|---|---|
| 1A oncoprint | `figure_tables/master.csv` (CNVkit MYCN CN, StringTie `-e` MYCN/CHEK1 FPKM, ecDNA and chromothripsis columns), `data/ecDNA_summary/` | `fig1A_oncoprint.ipynb` |
| 1B NGP ecDNA cycle + chr2 copy number (NGP, SK-N-FI) | `data/cycleviz/NGP_amplicon1_cycles_cycle_1.pdf` (CycleViz, drawn on TSCC), `data/chr2_cn/NGP_cn.txt`, `data/chr2_cn/SKNYrI_cn.txt` | `fig1B_chr2_copy_number.py` (cycle placed as is) |
| 2A MYCN CN vs FPKM | `figure_tables/FPKM_CN_MYCN.txt` | `fig2A_MYCN_CN_vs_FPKM.py` |
| 2B MYCN FPKM by group | `figure_tables/MYCN_FPKM.txt` | `fig2B_MYCN_FPKM_boxplot.py` |
| 2C volcano | `03_deseq2/volcano_input_batch_adjusted_mle.csv` | `fig2C_volcano.py` |
| 2D Hallmark GSEA | `04_gsea/hallmark_GSEA_batch_adjusted.csv` | `fig2D_hallmark_dotplot.py` |
| 2E replication-stress panel | `04_gsea/rs_panel_primary.csv` | `fig2E_rs_panel.py` |
| Supp Fig S1 DepMap CHEK1 | `08_depmap/SuppFig_S1_{CRISPR,RNAi}.pdf` (from `data/depmap_26Q3/`) | `07_depmap/01_depmap_verify.py` |
| Supp Fig S2 batch PCA | `03_deseq2/pca_vst_scores.tsv`, `pca_variance_explained.tsv` | `suppS2_batch_pca.py` |
| Supp Fig S3 shrunken volcanos | `03_deseq2/volcano_input_batch_adjusted_{normal,apeglm}.csv` | `fig2C_volcano.py` |
| Tables S1-S4 (`.xlsx`) | `09_tables/TableS1_cell_lines.csv`, `03_deseq2/deseq2_*_all_genes.csv`, `04_gsea/hallmark_*.csv`, `08_depmap/TableS4_depmap_lines.csv` | `08_tables/03_tables_S1_to_S4_xlsx.py` |

The tables behind these inputs come from `05_differential_expression/01_deseq2_batch.R` (DESeq2 `~ rna_batch + MYCN_amp`,
VST PCA), `02_gsea_rs_panel.R` (GSEA, RS panel), `03_harmonized_expression.py` (StringTie `-e` FPKM/TPM),
`02_ecDNA/05_mycn_cn_both_sources.py` (MYCN copy number), `06_figures/00_build_figure_tables.py` and
`02_mycn_cn_expression_stats.py`. The NGP ecDNA cycle diagram in Fig 1B is drawn by CycleViz on the cluster
(`02_ecDNA/02_run_cycleviz.sh`) and copied to `data/cycleviz/`; it is a reconstructed circular amplicon, consistent with ecDNA. `REVISION_v15.md` maps each PI-audit item to its script; the replaced v14 scripts are in
`archive_v14/`.

## Workflow

One pass through the folders in numeric order. Cluster steps (SLURM/PBS, TSCC) read `config.sh`; local steps take their
paths as arguments. `<s>` = sample ID (`samples.tsv`; WGS files use `dna_id`).

| # | Stage | Script(s) | Environment | Input | Output |
|---|---|---|---|---|---|
| 1 | WGS alignment | `01_wgs_alignment/bwa_mem_markduplicates.pbs` | `evc_main` | `$WGS_FASTQ_DIR/<s>_{1,2}.fastq.gz`, `$WGS_REF_FASTA` | `$WGS_ALIGN_DIR/<s>/<s>_tumor_mkdp.bam` |
| 2 | ecDNA | `02_ecDNA/01_run_ampliconsuite.sh` → `02_run_cycleviz.sh` (NGP) → `04_check_ecDNA_columns.py` → `05_mycn_cn_both_sources.py` | `ampsuite`; local Python | duplicate-marked BAM | `$ECDNA_DIR/<s>/` (CNVkit calls, AA cycles/graphs, AC classification: archived in `data/ecDNA_summary/`, `data/ampliconclassifier/`, `data/cnvkit_calls/`); `results_v15/MYCN_CN_both_sources.tsv` |
| 3 | Chromothripsis | `03_chromothripsis/01_delly_call.sh` → `02_filter_delly_vcf.sh` → `03_format_sv_for_shatterseek.py` → `04_format_cn_for_shatterseek.py` → `05_run_shatterseek.R` (per sample) → `06_call_high_confidence_chromothripsis.ipynb` | DELLY binary; `ASCAT` (R 4.2.2, ShatterSeek 1.1); local Python | BAM; CNVkit `*_CNV_CALLS.bed` from stage 2 | `$DELLY_DIR/<s>/<s>.vcf` → `<s>_sv.txt` → `sv_<s>.txt`; `<s>_cn.txt` (`data/chr2_cn/` for NGP, SKNFI); `<results_dir>/<s>_summary.txt`, `<s>_CT.pdf`; `chromothripsis_summary.tsv` → `Chromothripsis_*`, `SV_burden` columns of `data/master.csv` |
| 4 | RNA-seq | `04_rnaseq/01`–`05`, `07`–`08b` per batch; `06_stringtie_all21.sh` once for all 21 lines | `rna-seq` | `$RNA_FASTQ_DIR/<s>/<s>_{1,2}.fq.gz`, STAR index, GENCODE v44 GTF | STAR BAMs; `results_v15/stringtie_e/<s>.gene.abundance.txt` (StringTie `-e`); `$FC_DIR/final_counts.txt` per batch → `counts_21lines.txt` (archived: `data/deseq2_gsea/counts_21lines.txt`) |
| 5 | DE / GSEA / expression | `05_differential_expression/01_deseq2_batch.R` → `02_gsea_rs_panel.R` → `03_harmonized_expression.py` → `04_related_lines_compare.py` | local R 4.2.2 (`envs/R_sessionInfo_local.txt`), Python | `data/deseq2_gsea/counts_21lines.txt`, `samples.tsv`; StringTie `-e` tables | `results_v15/03_deseq2/`, `04_gsea/`, `05_related_lines/`, `06_expression/` |
| 6 | Figures | `06_figures/02_mycn_cn_expression_stats.py`, `00_build_figure_tables.py` → `make_figures.sh` (panels → `03_assemble_figures.py`) | local Python + Jupyter | `results_v15/`, `data/` | `results_v15/figure_tables/`, `results_v15/figures/` (Figure1/2, SuppFigure_S1-S3 `.pdf` + 900 dpi `.png`) |
| 7 | DepMap | `07_depmap/01_depmap_verify.py` | local Python | `data/depmap_26Q3/` | `results_v15/08_depmap/` |
| 8 | Tables | `08_tables/01_metadata_table.py` → `02_table_S1.py` → `03_tables_S1_to_S4_xlsx.py` | local Python | `samples.tsv`, `data/`, `results_v15/` | `results_v15/01_metadata/`, `09_tables/` (Tables S1-S4 `.xlsx`) |

Stages 1–4 need the sequencing data and a cluster; stages 5–8 run on a laptop from the files in `data/` and the
StringTie `-e` tables — `run_all.sh` runs them in order.

## Data availability

The raw sequencing data (WGS and RNA-seq FASTQ/BAM of the 21 cell lines) and the intermediate per-sample pipeline outputs are
not part of this repository (size; they live on the UCSD TSCC cluster under the paths set in `config.sh`). Everything needed
to reproduce stages 5–6 and every number in Figures 1–2 is archived under `data/`: the fragment-level count matrix, the
DESeq2 and GSEA results, the AmpliconArchitect / AmpliconClassifier summaries, the chromosome-2 copy-number tables and the
figure tables. Raw data are available from the corresponding author on request; see the manuscript's data-availability
statement for any accession numbers.

## Repository structure

```
├── README.md
├── REVISION_v15.md                      # PI audit (v15): item → script map, TSCC commands, decisions, input provenance
├── REANALYSIS.md                        # what was re-run during the October 2026 code audit, and what changed
├── AUDIT_RESPONSE.md                    # point-by-point response to the October audit checklist
├── run_all.sh                           # every laptop step of the final analysis + all figures -> results_v15/
├── samples.tsv                          # 21 lines: sample_id, cell_line (display name), rna_batch, list_order, MYCN_amp, ecDNA_group, ecDNA_count, wgs_id, stringtie_mode (v14), dna_id
├── config.example.sh                    # copy to config.sh (git-ignored): paths, scheduler, conda; sourced by the cluster scripts
├── data/                                # frozen inputs
│   ├── deseq2_gsea/                     # counts_21lines.txt (fragment counts), hallmark_genesets_msigdbr_26.1.0.tsv,
│   │                                    #   v14 deseq2_results_ecDNA.csv / hallmark_GSEA_results.csv (reproduction check)
│   ├── cnvkit_calls/                    # CNVkit *_CNV_CALLS.bed of the final AmpliconSuite runs (21 lines)
│   ├── ampliconclassifier/              # AmpliconClassifier output of the final runs (ecDNA counts, profiles, gene lists)
│   ├── ecDNA_summary/                   # AmpliconArchitect summaries; read by fig1A_oncoprint.ipynb
│   ├── chr2_cn/                         # Fig 1B chromosome-2 CN tables (NGP, SK-N-FI)
│   ├── depmap_26Q3/                     # Model.csv, MYCN copy number, RNAi and CRISPR (CHEK1 column) of DepMap 26Q3
│   ├── master.csv                       # ecDNA / chromothripsis columns of Fig 1A
│   ├── MYCN_CN.tsv, MYCN_CHEK1_FPKM.csv, CHEK1_FPKM.csv, MYCN_FPKM.txt, FPKM_CN_MYCN.txt   # v14 tables (for comparison)
│   └── original_2024_readcounts/        # 2024 read-level counts and results (REANALYSIS.md before/after)
├── envs/                                # conda exports, R sessionInfo, figures_python.txt, run records, versions.md
├── 01_wgs_alignment/
│   └── bwa_mem_markduplicates.pbs       # BWA-MEM → samtools sort → Picard MarkDuplicates (env evc_main)
├── 02_ecDNA/
│   ├── 01_run_ampliconsuite.sh          # PrepareAA: CNVkit (CBS) → AmpliconArchitect → AmpliconClassifier
│   ├── 02_run_cycleviz.sh               # ecDNA cycle visualization (Fig 1B)
│   ├── 04_check_ecDNA_columns.py        # asserts master.csv ecDNA columns == AmpliconClassifier output
│   └── 05_mycn_cn_both_sources.py       # MYCN CN per line: CNVkit segment (all 21) + AmpliconClassifier gene_cn
├── 03_chromothripsis/
│   ├── 01_delly_call.sh                 # SV calling (DELLY 1.7.2 static binary)
│   ├── 02_filter_delly_vcf.sh           # PASS calls, chr1–22, X
│   ├── 03_format_sv_for_shatterseek.py  # <s>_sv.txt -> sv_<s>.txt
│   ├── 04_format_cn_for_shatterseek.py  # CNVkit *_CNV_CALLS.bed → ShatterSeek CN tables (also Fig 1B input)
│   ├── 05_run_shatterseek.R             # env ASCAT
│   └── 06_call_high_confidence_chromothripsis.ipynb
├── 04_rnaseq/
│   ├── 01_fastqc.sh … 04_star_2pass.sh  # QC, trimming, rRNA removal, STAR 2-pass (per batch)
│   ├── 05_picard_markduplicates.sh      # batch 1 only; flags duplicates for QC, nothing is removed
│   ├── 06_stringtie_all21.sh            # StringTie 2.2.1 -e (reference-only) for all 21 lines, one run (TSCC)
│   ├── 07_featurecounts.sh              # fragment counts (-p --countReadPairs), duplicates retained
│   ├── 08_merge_counts.sh               # gene × sample matrix; runs 08b first and aborts on any gene-ID mismatch
│   └── 08b_featurecounts_sanity_check.sh
├── 05_differential_expression/
│   ├── 01_deseq2_batch.R                # design check, VST PCA, DESeq2 ~rna_batch + MYCN_amp (primary) and ~MYCN_amp, shrinkage
│   ├── 02_gsea_rs_panel.R               # Hallmark GSEA ranked by Wald statistic (all 50 sets), RS gene panel at FDR < 0.05
│   ├── 03_harmonized_expression.py      # FPKM / TPM matrices from the StringTie -e tables; v14 comparison, batch-2 control
│   └── 04_related_lines_compare.py      # one line per patient (SMS-KANR removed) vs full model
├── 06_figures/
│   ├── 00_build_figure_tables.py        # figure tables (CNVkit CN, StringTie -e FPKM) -> results_v15/figure_tables/
│   ├── 01_check_figure_tables.py        # asserts IDs / MYCN status / CN / FPKM agree across all figure tables
│   ├── 02_mycn_cn_expression_stats.py   # Fig 2A/2B statistics: Spearman (all / amplified), exact two-sided Mann–Whitney
│   ├── 03_assemble_figures.py           # panels -> Figure1/2, SuppFigure_S1-S3 (.pdf + 900 dpi .png), size/font report
│   ├── figstyle.py                      # shared style: Arial, 6-7 pt text, colours, label placement
│   ├── fig1A_oncoprint.ipynb, fig1B_chr2_copy_number.py, fig2A_MYCN_CN_vs_FPKM.py, fig2B_MYCN_FPKM_boxplot.py,
│   │   fig2C_volcano.py, fig2D_hallmark_dotplot.py, fig2E_rs_panel.py, suppS2_batch_pca.py
│   └── make_figures.sh                  # every panel, then assembly -> results_v15/figures/
├── 07_depmap/
│   └── 01_depmap_verify.py              # CHEK1 dependency by MYCN status (CRISPR, RNAi): Supp Fig S1, Table S4
├── 08_tables/
│   ├── 01_metadata_table.py             # 21-line metadata, ID checks, MYCN/ecDNA concordance, DepMap provenance
│   ├── 02_table_S1.py                   # Supplementary Table S1 (csv)
│   └── 03_tables_S1_to_S4_xlsx.py       # Supplementary Tables S1-S4 as .xlsx with legends
├── archive_v14/                         # the v14 scripts replaced in v15, unchanged (see archive_v14/README.md)
└── results_v15/                         # output of run_all.sh; not in the repository (git-ignored), except that
                                         #   results_v15/stringtie_e/ (StringTie -e tables from TSCC) is an input
```

## Usage

1. **Cluster steps** (stages 1–4): `cp config.example.sh config.sh`, fill in every value, and run the folders in numeric
   order. Job-generator scripts write one SLURM/PBS script per sample and stop on the first error. The StringTie step is
   run once for all 21 lines on an interactive node (`04_rnaseq/06_stringtie_all21.sh`; commands in `REVISION_v15.md`);
   copy its `*.gene.abundance.txt` and `run_info.txt` to `results_v15/stringtie_e/`.
2. **Everything else, on a laptop (macOS), one command.** Needs R 4.2.2 with DESeq2 1.36.0, apeglm, fgsea 1.22.0,
   org.Hs.eg.db, dplyr, stringr, ggplot2 (`envs/R_sessionInfo_local.txt`), Python 3.9 with the packages in
   `envs/figures_python.txt` (`pip install -r envs/figures_python.txt`), Jupyter, and the Arial font (standard on macOS).
   Put the 21 StringTie tables in `results_v15/stringtie_e/` (`<sample>.gene.abundance.txt`, `run_info.txt`), then:

```bash
bash run_all.sh            # RSCRIPT=... PY=... JUPYTER=... to pick interpreters; ~15 min
```

   It writes the metadata table, MYCN copy number, both DESeq2 models, GSEA and the RS panel, the one-line-per-patient
   sensitivity analysis, the harmonised expression, the Fig 2A/2B statistics, the DepMap verification, Tables S1-S4 and all
   figures. Figures only (after one full run): `bash 06_figures/make_figures.sh results_v15`. Without the StringTie tables
   the expression panels are built from the v14 FPKM and marked DRAFT. Figures 3 and 4 are not generated here.

Notes
- **STAR 2-pass:** run samples one at a time; each sample rebuilds a shared splice-junction index.
- **Two RNA-seq batches.** In v14, batch 1 (10 lines) was quantified with StringTie in reference-guided assembly mode on
  the Picard-flagged BAM and batch 2 (11 lines) in reference-only mode (`-e`) on the STAR BAM; v15 quantifies all 21 lines
  with `-e` on the STAR BAMs (`04_rnaseq/06_stringtie_all21.sh`), and the DE model adjusts for batch. StringTie ignores the duplicate flag
  (verified: identical gene FPKM for CHP212 with and without flagging), and featureCounts was run without duplicate
  filtering, so duplicates are retained in all quantifications. Both batches use the same STAR index and GENCODE v44 GTF.
- **Sample IDs.** Three lines carry different IDs in the WGS data (`dna_id` column of `samples.tsv`: NB10 = NBro,
  SKNBE2 = SKNEB2, SKNrI = SKNYrI); `wgs_id` holds the display names used in `master.csv` (e.g. SKN-BE2, SMS-KCNR, SJ-NB10).
- **MYCN copy number** (Figs 1A/2A) is the CNVkit segment overlapping MYCN for all 21 lines (v15; the same calls as
  Fig 1B). v14 used the AmpliconClassifier `gene_cn` for amplified lines and CNVkit for the rest; both values are in Table S1.
- **Superseded AmpliconSuite run.** An earlier run (PrepareAA from FASTQ, CNVkit `hmm-tumor` segmentation) was replaced by
  the run documented here (from the duplicate-marked BAM, CBS segmentation). The hand-entered copy numbers in the original
  `master.csv` came from the earlier run and were replaced by scripted values from the final run (`REANALYSIS.md`).
- `master.csv` columns `ecDNA_counts` and `oncogene_on_ecDNA` are curated from AmpliconClassifier output; `04_check_ecDNA_columns.py`
  asserts them against the final-run `*_ecDNA_counts.tsv` / `*_gene_list.tsv` in `data/ampliconclassifier/` (all 21 lines agree), and
  `fig1A_oncoprint.ipynb` takes the per-amplicon oncogene assignment from the AmpliconArchitect summaries in `data/ecDNA_summary/`;
  `Chromothripsis_status` / `Chromothripsis_counts` are reproduced by `03_chromothripsis/06_call_high_confidence_chromothripsis.ipynb`;
  the MYCN/CHEK1 columns are rebuilt by the scripts above. Two columns of the 2024 table that no figure or manuscript
  statement uses and that are not derivable from this repository (`SV_burden`, `Chromothripsis_in_amplicon`) were dropped
  from `data/master.csv`; they remain in `data/original_2024_readcounts/master_2024.csv`.

## Software versions

Run-time versions; the evidence for each (conda export, run record or log) is listed in `envs/versions.md`.

| Tool | Version |
|---|---|
| Reference genome (WGS) | GRCh38.d1.vd1 |
| Reference genome / annotation (RNA-seq) | GENCODE GRCh38 primary assembly, GENCODE v44 basic |
| BWA-MEM | 0.7.17-r1188 |
| SAMtools | 1.9 (WGS alignment), 1.6 (AmpliconSuite env) |
| Picard MarkDuplicates | 2.18.27 (WGS), 3.0.0 (RNA-seq batch 1, flag only) |
| AmpliconSuite-pipeline (PrepareAA) | 1.2.2 |
| AmpliconArchitect | 1.3.r7 |
| AmpliconClassifier | 1.1.1 |
| CNVkit | 0.9.10 (CBS segmentation) |
| CycleViz | 0.2.2 |
| DELLY | 1.7.2 |
| ShatterSeek | 1.1 (R 4.2.2) |
| FastQC | 0.12.1 |
| Trim Galore | 0.6.10 |
| SortMeRNA | 4.3.6 |
| STAR | 2.7.10b |
| StringTie | 2.2.1 |
| Subread (featureCounts) | 2.0.6 |
| R | 4.2.2 |
| DESeq2 | 1.36.0 |
| fgsea | 1.22.0 |
| msigdbr (MSigDB) | 26.1.0 (v2026.1.Hs) |
| org.Hs.eg.db | 3.15.0 |
| apeglm | 1.18.0 |

## Reanalysis (October 2026 code audit) and v15 revision

The RNA-seq count matrix was rebuilt with fragment counting (`featureCounts -p --countReadPairs`) and an ID-keyed merge,
and DESeq2/GSEA were re-run; the ecDNA+ vs ecDNA− signature changed from 498/374 to 486/404 genes (FDR < 0.05,
|log2FC| > 1) with the same Hallmark enrichments. The MYCN FPKM and copy-number tables were rebuilt from pipeline output.
Original outputs are preserved in `data/original_2024_readcounts/`; all changes, the reasons for them and a before/after
validation table are recorded in `REANALYSIS.md`.

The v15 revision (PI audit, December 2026) is described in `REVISION_v15.md`.
