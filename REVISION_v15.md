# v15 analytical revisions (PI audit "Neuroblastoma_v14_Analytical_Revisions_Tina", 2026-12-01)

The final scripts sit in the pipeline folders; the v14 versions they replace are in the repository's git history.
`run_all.sh` runs every laptop step and the figures; outputs go to `results_v15/`. Local steps use R 4.2.2 with
DESeq2 1.36.0, fgsea 1.22.0 and apeglm 1.18.0 (the same R as v14). Only the StringTie re-run needs the cluster.

| Audit item | Script | Where | Main outputs (`results_v15/`) |
|---|---|---|---|
| 1.1 metadata, 15/6 groups, related lines | `08_tables/01_metadata_table.py` | laptop | `01_metadata/metadata_21lines.tsv`, `metadata_notes.txt` |
| 1.2 one StringTie mode for all 21 | `04_rnaseq/06_stringtie_all21.sh` | **TSCC** | `stringtie_e/<id>.gene.abundance.txt`, `run_info.txt` |
| 1.2 harmonised matrix + v14 comparison | `05_differential_expression/03_harmonized_expression.py` | laptop | `06_expression/` |
| 1.3 PCA, design rank, DESeq2 ±batch, shrinkage | `05_differential_expression/01_deseq2_batch.R` | laptop | `03_deseq2/` (Table S2, PCA, volcano inputs) |
| 2.1 GSEA (Wald rank, all 50 Hallmark sets incl. MYC), RS panel at FDR < 0.05 | `05_differential_expression/02_gsea_rs_panel.R` | laptop | `04_gsea/` (Table S3, Fig 2D, 2E) |
| 2.2 MYCN CN from one source (CNVkit) for all 21 | `02_ecDNA/05_mycn_cn_both_sources.py` | laptop | `MYCN_CN_both_sources.tsv` |
| 2.2 Spearman (all 21 / within 15), two-sided exact Mann–Whitney | `06_figures/02_mycn_cn_expression_stats.py` | laptop | `07_mycn_stats/` |
| 2.3 one line per patient (SMS-KANR out) | `01` + `02` with `exclude=KANR`, `05_differential_expression/04_related_lines_compare.py` | laptop | `05_related_lines/related_lines_summary.txt` |
| 3 DepMap verification | `07_depmap/01_depmap_verify.py` | laptop | `08_depmap/` (Supp Fig S1, Table S4) |
| 4 final figures | `06_figures/make_figures.sh` | laptop | `figures/`, `figure_tables/` |
| 5 Table S1 | `08_tables/02_table_S1.py` | laptop | `09_tables/TableS1_cell_lines.csv` |

## Order

1. Laptop: `bash run_all.sh` (~15 min). Without the StringTie output, Figs 1A/2A/2B are built from the v14 FPKM and
   `results_v15/figures/DRAFT_README.txt` says so.
2. TSCC: StringTie re-run (below).
3. Copy `stringtie_e/` into `results_v15/` and run `bash run_all.sh` again: step 1.2, the Fig 2A/2B statistics, Table S1
   and all figures then use the harmonised FPKM. Check `results_v15/06_expression/expression_check.txt`: the control line
   must read `OK: all 11 batch-2 samples reproduce v14`.

## TSCC (bash, interactive node)

The repository is also at `/tscc/lustre/restricted/alexandrov-ddn/users/tiy002/projects/CureBound/Neuroblastoma_ecDNA-main_final`.

```bash
srun -N 1 -c 32 --mem=64G -t 08:00:00 -p <partition> -A <account> --qos=<qos> --pty bash
P=/tscc/lustre/restricted/alexandrov-ddn/users/tiy002/projects/CureBound
cd $P/Neuroblastoma_ecDNA-main_final
conda activate rna-seq                                    # StringTie 2.2.1
bash 04_rnaseq/06_stringtie_all21.sh samples.tsv \
     $P/Pilot/RNA/20230717/RNA_analysis/STAR \
     $P/Second/RNA/rna_analysis/STAR \
     /tscc/lustre/restricted/alexandrov-ddn/users/tiy002/Databases/STAR/GRCh38/gencode.v44.basic.annotation.gtf \
     results_v15/stringtie_e 8 4
```

Batch 1 BAMs: `Pilot/RNA/20230717/RNA_analysis/STAR` (aligned July 2023, when the same GTF was mounted as
`/restricted/...`); batch 2: `Second/RNA/rna_analysis/STAR`. STAR logs of both batches name the GTF above. The script stops
before running if any of the 21 BAMs is missing; finished samples are skipped on a re-run.

Back on the laptop (fish):

```
mkdir -p ~/Desktop/LAB/Curebound/Neuroblastoma_ecDNA-main_final/results_v15/stringtie_e
scp 'tiy002@login1.tscc.sdsc.edu:/tscc/lustre/restricted/alexandrov-ddn/users/tiy002/projects/CureBound/Neuroblastoma_ecDNA-main_final/results_v15/stringtie_e/*.{txt,tsv}' ~/Desktop/LAB/Curebound/Neuroblastoma_ecDNA-main_final/results_v15/stringtie_e/
bash ~/Desktop/LAB/Curebound/Neuroblastoma_ecDNA-main_final/run_all.sh
```

## Decisions written into the code

- **Primary DE model** `~ rna_batch + MYCN_amp` (design full rank: batch 1 = 6 amp / 4 non-amp, batch 2 = 9 / 2).
  The unadjusted `~ MYCN_amp` model is kept as the sensitivity result; the script checks that it reproduces the v14
  export exactly (486 up / 404 down, identical padj).
- **Duplicate symbols**: highest baseMean per symbol, ties by Ensembl ID (v14: first in annotation order).
- **GSEA ranking**: signed Wald statistic, genes kept by DESeq2 independent filtering only (the removed genes have
  baseMean ≤ ~1 and about 13% share identical statistics, which would make the ranking order arbitrary). The archived
  Hallmark membership (`data/deseq2_gsea/hallmark_genesets_msigdbr_26.1.0.tsv`) is used.
- **Volcano (Fig 2C)**: MLE log2FC, so the coloured counts equal the reported DE-gene counts; `normal`- and
  `apeglm`-shrunken versions are drawn as supplementary panels (apeglm shrinks many moderate genes, e.g. CDC6, to ~0).
- **MYCN copy number (Figs 1A, 2A)**: the CNVkit segment overlapping MYCN for all 21 lines, the same calls as Fig 1B
  (NGP 238 in both). The AmpliconClassifier value (NGP 285) is reported next to it in Table S1. Spearman ρ between the
  two across the amplified lines is 0.97.
- **Expression (Figs 1A, 2A, 2B)**: StringTie `-e` FPKM for all 21 lines.
- **Related lines**: SMS-KAN / SMS-KANR share a patient (DepMap PT-UFmFPI). Keep the pre-treatment line (SMS-KAN).
- **DepMap**: copy-number value is log2(relative CN + 1), relative to ploidy. A 4-fold relative threshold (2.32)
  is about 8 absolute copies in a diploid line. The 3-, 8- and 10-fold thresholds give identical groups.
  The repository keeps the 26Q3 files it needs in `data/depmap_26Q3/` (CRISPR reduced to the CHEK1 column).
- **Names**: "non-amplified" instead of "wild-type" (Fig 1A legend); the figures and tables keep the manuscript name
  SK-N-BE; it is matched to DepMap SK-N-BE(2) (RRID CVCL_0528) in `08_tables/01_metadata_table.py`.

## Why the StringTie re-run matters

In the v14 batch-1 assembly-mode output (`~/Desktop/LAB/Curebound/ecDNA_CT/`), StringTie assigns part of the CHEK1 reads to
novel `STRG` loci spanning the same coordinates, so the annotated CHEK1 row is low (CHP134: CHEK1 5.4 FPKM, STRG.30128 over
the same span 8.8 FPKM; SK-N-SH: CHEK1 1.4 plus nine STRG fragments). Batch-2 files contain no STRG rows.
`03_harmonized_expression.py` refuses any file with STRG rows and checks that the 11 batch-2 samples reproduce v14 within 1%
(they were already `-e`), which catches a wrong GTF, BAM or StringTie version.

## Figure format (2026-12-12)

Panels are drawn at final size for Molecular Cancer Therapeutics (AACR): full-width figures 7 in (178 mm), Arial,
6-7 pt text (AACR: 6-12 pt at final size; only sub/superscripts are smaller), bold uppercase panel labels.
`06_figures/03_assemble_figures.py` writes `Figure1`, `Figure2`, `SuppFigure_S1` (DepMap), `S2` (batch PCA) and `S3`
(shrunken volcanos) as vector PDF + 900 dpi PNG and prints each figure's size, fonts and text sizes. Figures 2D, 2E and
S2 are drawn in Python from the tables the R scripts write (R's PDF device cannot embed Arial on this Mac); the R
scripts still write their own quick-look PDFs. Tables S1-S4: `08_tables/03_tables_S1_to_S4_xlsx.py`.

## How the 21 StringTie files were produced (TSCC, 2026-12-12)

Lustre OST 0 was unreadable that day: every BAM stored on it hung on read, BAMs on OSTs 1–3 read normally.
All files use StringTie 2.2.1 `-e`, GENCODE v44 basic GTF (md5 in `stringtie_e/run_info.txt`), `-p 4`.
`results_v15/stringtie_e/provenance.tsv` gives the source of each file:

- 9 lines (CHP212, KANR, KCNR, LAN1, NB1643, NBLS, SKNrI, SKNSH, TR14): STAR PASS2 BAM, run in place.
- 5 lines (CHP134, IMR32, Kelly, NGP, SKNBE2): STAR PASS2 BAM copied to node-local disk first.
- 2 lines (LAN6, SKNAS; STAR BAM on OST 0): the Picard-flagged copy of the same BAM (`Pilot/.../markDP/`, OSTs 1/2).
  CHP134 was run from both BAMs: identical in every row and column, so StringTie ignores the duplicate flag.
- 5 batch-2 lines (KPNYN, LANS, NB10, NB69, KAN; BAM on OST 0): the v14 `-e` files from `ecDNA_CT/`. The 6 batch-2
  lines rerun on 2026-12-12 (KANR, KCNR, LAN1, NB1643, SKNrI, SKNBE2) are identical to their v14 files in every row and
  column, so a rerun of these 5 would reproduce v14 exactly.


## Input provenance (checked 2026-12-12)

- `data/cnvkit_calls/`: the 21 `*_CNV_CALLS.bed` of the final AmpliconSuite runs (batch 1 CBS run 2024-02-25, batch 2
  2024-02-12; TSCC `Pilot/DNA/ecDNA_analysis_cbs`, `Second/DNA/ecDNA_analysis`). Byte-identical to the copies behind v14
  `MYCN_CN.tsv`, and identical after conversion to the ShatterSeek 2026 inputs (Fig 1B, chromothripsis) for all 21 lines.
- `data/deseq2_gsea/counts_21lines.txt`: the October 2026 fragment-level featureCounts matrix (REANALYSIS.md).
- `data/depmap_26Q3/`: the files of the original DepMap analysis; all 41 lines agree with it to < 1e-4.
