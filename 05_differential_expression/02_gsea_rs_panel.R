#!/usr/bin/env Rscript
# Hallmark GSEA and 29-gene replication-stress panel from the DESeq2 results.
# Usage: Rscript 05_differential_expression/02_gsea_rs_panel.R <deseq2_dir> <hallmark_genesets.tsv> <out_dir> [v14_hallmark_GSEA_results.csv]
suppressPackageStartupMessages({ library(fgsea); library(ggplot2); library(dplyr); library(stringr) })
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("usage: Rscript 05_differential_expression/02_gsea_rs_panel.R <deseq2_dir> <hallmark_genesets.tsv> <out_dir> [v14_hallmark.csv]")
DE_DIR <- args[1]; GS <- args[2]; OUT <- args[3]; V14 <- if (length(args) >= 4) args[4] else ""
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
FONT_SCALE <- 1.9
`%||%` <- function(a, b) if (length(a) && nzchar(a)) a else b
summ <- character(0); say <- function(...) { x <- sprintf(...); cat(x, "\n"); summ <<- c(summ, x) }

dc <- readLines(file.path(DE_DIR, "design_check.txt"))
PRIMARY <- sub("^PRIMARY model: ", "", grep("^PRIMARY model:", dc, value = TRUE))
stopifnot(PRIMARY %in% c("batch_adjusted", "unadjusted"))
say("Primary DESeq2 model (from design_check.txt): %s", PRIMARY)

gs_tbl <- read.delim(GS, stringsAsFactors = FALSE)
hallmark <- lapply(split(gs_tbl$gene_symbol, gs_tbl$gs_name), unique)
stopifnot(length(hallmark) == 50)

run_gsea <- function(model) {
  f <- file.path(DE_DIR, sprintf("deseq2_%s_symbol_level.csv", model))
  if (!file.exists(f)) return(NULL)
  d <- read.csv(f, stringsAsFactors = FALSE)
  d <- d[!is.na(d$stat) & !is.na(d$padj) & !is.na(d$Symbol), ]
  stopifnot(!anyDuplicated(d$stat))
  stopifnot(!anyDuplicated(d$Symbol))
  ranked <- sort(setNames(d$stat, d$Symbol), decreasing = TRUE)
  set.seed(42)
  r <- fgseaMultilevel(hallmark, ranked, minSize = 15, maxSize = 500, eps = 0)
  r <- r[order(-r$NES), ]
  r$leadingEdge <- vapply(r$leadingEdge, paste, "", collapse = ";")
  r$model <- model
  write.csv(r, file.path(OUT, sprintf("hallmark_GSEA_%s.csv", model)), row.names = FALSE)
  say("%-15s ranked genes %d; Hallmark sets tested %d; FDR < 0.05: %d (%d up in ecDNA+, %d up in ecDNA-)", model,
      length(ranked), nrow(r), sum(r$padj < 0.05), sum(r$padj < 0.05 & r$NES > 0), sum(r$padj < 0.05 & r$NES < 0))
  list(res = r, de = d)
}
g <- list(batch_adjusted = run_gsea("batch_adjusted"), unadjusted = run_gsea("unadjusted"))
g <- g[!vapply(g, is.null, TRUE)]
P <- g[[PRIMARY]]$res
stopifnot(nrow(P) == 50)

cmp <- data.frame(pathway = P$pathway, NES_v15 = P$NES, padj_v15 = P$padj)
if (!is.null(g$unadjusted) && PRIMARY != "unadjusted") {
  u <- g$unadjusted$res; cmp$NES_unadjusted <- u$NES[match(cmp$pathway, u$pathway)]; cmp$padj_unadjusted <- u$padj[match(cmp$pathway, u$pathway)]
}
if (nzchar(V14) && file.exists(V14)) {
  v <- read.csv(V14); cmp$NES_v14 <- v$NES[match(cmp$pathway, v$pathway)]; cmp$padj_v14 <- v$padj[match(cmp$pathway, v$pathway)]
  s14 <- cmp$pathway[!is.na(cmp$padj_v14) & cmp$padj_v14 < 0.05]; s15 <- cmp$pathway[cmp$padj_v15 < 0.05]
  say("Significant sets: v14 %d, v15 %d; lost: %s; gained: %s", length(s14), length(s15),
      paste(setdiff(s14, s15), collapse = ", ") %||% "none", paste(setdiff(s15, s14), collapse = ", ") %||% "none")
  flip <- cmp$pathway[!is.na(cmp$NES_v14) & sign(cmp$NES_v14) != sign(cmp$NES_v15) & (cmp$padj_v15 < 0.05 | cmp$padj_v14 < 0.05)]
  say("Sets significant in either version whose direction flipped: %s", if (length(flip)) paste(flip, collapse = ", ") else "none")
}
write.csv(cmp, file.path(OUT, "hallmark_comparison.csv"), row.names = FALSE)
for (pw in c("HALLMARK_MYC_TARGETS_V1", "HALLMARK_MYC_TARGETS_V2", "HALLMARK_E2F_TARGETS", "HALLMARK_G2M_CHECKPOINT",
             "HALLMARK_INTERFERON_GAMMA_RESPONSE", "HALLMARK_INTERFERON_ALPHA_RESPONSE")) {
  i <- match(pw, P$pathway); say("  %-38s NES %5.2f  FDR %.2e  (rank %d of 50 by |NES|)", pw, P$NES[i], P$padj[i],
                                 match(pw, P$pathway[order(-abs(P$NES))]))
}

pd <- P %>% filter(padj < 0.05) %>% slice_max(abs(NES), n = 20) %>% arrange(NES) %>%
  mutate(pathway_clean = str_replace_all(str_replace(pathway, "HALLMARK_", ""), "_", " "),
         direction = ifelse(NES > 0, "Enriched in ecDNA+", "Enriched in ecDNA-"),
         face = ifelse(grepl("MYC_TARGETS", pathway), "bold", "plain"),
         pathway_clean = factor(pathway_clean, levels = pathway_clean))
say("Dot plot shows %d sets; MYC target sets shown: %s", nrow(pd),
    paste(as.character(pd$pathway_clean[grepl("MYC", pd$pathway)]), collapse = ", ") %||% "none")
p1 <- ggplot(pd, aes(NES, pathway_clean)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey70", linewidth = 0.5) +
  geom_point(aes(colour = direction, size = -log10(pmax(padj, 1e-10))), alpha = 0.85) +
  scale_colour_manual(values = c("Enriched in ecDNA+" = "#C0392B", "Enriched in ecDNA-" = "#2471A3")) +
  scale_size_continuous(name = "-log10(FDR)", range = c(2, 8)) +
  guides(colour = guide_legend(order = 1, nrow = 1, override.aes = list(size = 5)),
         size = guide_legend(order = 2, nrow = 2, byrow = TRUE, title.position = "top")) +
  labs(x = "Normalized Enrichment Score (NES)", y = NULL, colour = NULL) +
  theme_minimal(base_size = 10 * FONT_SCALE) +
  theme(panel.grid = element_blank(), axis.line.x = element_line(colour = "grey80"), legend.position = "top",
        legend.box = "vertical", legend.direction = "horizontal", legend.text = element_text(size = 14),
        legend.title = element_text(size = 14), axis.text = element_text(size = 8 * FONT_SCALE),
        axis.text.y = element_text(size = 8 * FONT_SCALE, face = pd$face),
        axis.title.x = element_text(size = 8 * FONT_SCALE), plot.margin = margin(5, 20, 20, 5))
ggsave(file.path(OUT, "GSEA_hallmark_dotplot.pdf"), p1, width = 10, height = 8)

RS <- c("ATR","ATRIP","TOPBP1","CHEK1","CLSPN","TIMELESS","TIPIN","RAD17","WEE1","CHEK2","RPA1","RPA2","RPA3","RRM1",
        "RRM2","MCM2","MCM7","CDC45","PCNA","RFC1","POLD1","POLE","CDC6","FEN1","MRE11","RAD51","BRCA1","BRCA2","FANCD2")
de <- read.csv(file.path(DE_DIR, sprintf("deseq2_%s_symbol_level.csv", PRIMARY)), stringsAsFactors = FALSE)
rs <- de[match(RS, de$Symbol), c("Symbol", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")]
stopifnot(!anyNA(rs$Symbol), !anyNA(rs$padj))
rs <- rs %>% arrange(log2FoldChange) %>%
  mutate(fill = case_when(padj < 0.05 & log2FoldChange > 0 ~ "Higher in ecDNA+ (FDR < 0.05)",
                          padj < 0.05 & log2FoldChange < 0 ~ "Higher in ecDNA− (FDR < 0.05)",
                          TRUE ~ "Not significant"),
         star = case_when(padj < 0.001 ~ "***", padj < 0.01 ~ "**", padj < 0.05 ~ "*", TRUE ~ ""),
         Symbol = factor(Symbol, levels = Symbol))
write.csv(rs[order(-rs$log2FoldChange), ], file.path(OUT, "rs_panel_primary.csv"), row.names = FALSE)
say("RS panel (%s): FDR < 0.05 -> %s", PRIMARY,
    paste(sprintf("%s (log2FC %.2f, FDR %.3g)", rs$Symbol, rs$log2FoldChange, rs$padj)[rs$padj < 0.05], collapse = "; "))
for (gname in c("CHEK1", "MCM7", "FANCD2", "RRM1", "CDC45", "CDC6")) {
  i <- which(rs$Symbol == gname); say("  %-7s log2FC %.2f  FDR %.3g", gname, rs$log2FoldChange[i], rs$padj[i]) }
p2 <- ggplot(rs, aes(log2FoldChange, Symbol, fill = fill)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey70", linewidth = 0.5) +
  geom_col(colour = "white", linewidth = 0.3, width = 0.65) +
  geom_text(aes(label = star, x = log2FoldChange + ifelse(log2FoldChange >= 0, 0.03, -0.03),
                hjust = ifelse(log2FoldChange >= 0, 0, 1)), size = 3.5 * FONT_SCALE, fontface = "bold", colour = "#2C3E50") +
  scale_fill_manual(values = c("Higher in ecDNA+ (FDR < 0.05)" = "#C0392B", "Higher in ecDNA− (FDR < 0.05)" = "#2471A3",
                               "Not significant" = "#D5D8DC"), drop = TRUE) +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.15))) +
  labs(x = expression(log[2] ~ "fold change  (ecDNA+ / ecDNA-)"), y = NULL, fill = NULL) +
  theme_minimal(base_size = 10 * FONT_SCALE) +
  theme(panel.grid = element_blank(), axis.line.x = element_line(colour = "grey80"), legend.position = "top")
ggsave(file.path(OUT, "RS_genes_log2FC.pdf"), p2, width = 7, height = 10)
writeLines(c(summ, "", capture.output(sessionInfo())[1:12]), file.path(OUT, "gsea_summary.txt"))
