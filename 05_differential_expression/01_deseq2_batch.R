#!/usr/bin/env Rscript
# DESeq2, MYCN-amplified/ecDNA+ vs non-amplified/ecDNA-, with and without RNA-seq batch.
# Usage: Rscript 05_differential_expression/01_deseq2_batch.R <counts_21lines.txt> <samples.tsv> <out_dir> [exclude=ID,ID]
suppressPackageStartupMessages({ library(DESeq2); library(org.Hs.eg.db); library(ggplot2) })

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("usage: Rscript 05_differential_expression/01_deseq2_batch.R <counts_21lines.txt> <samples.tsv> <out_dir> [exclude=ID,ID]")
COUNTS <- args[1]; SAMPLES <- args[2]; OUT <- args[3]
EXCLUDE <- character(0)
if (length(args) >= 4 && grepl("^exclude=", args[4])) EXCLUDE <- strsplit(sub("^exclude=", "", args[4]), ",")[[1]]
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
log_lines <- character(0)
say <- function(...) { s <- sprintf(...); cat(s, "\n"); log_lines <<- c(log_lines, s) }

RS_GENES <- c("ATR","ATRIP","TOPBP1","CHEK1","CLSPN","TIMELESS","TIPIN","RAD17","WEE1","CHEK2","RPA1","RPA2","RPA3",
              "RRM1","RRM2","MCM2","MCM7","CDC45","PCNA","RFC1","POLD1","POLE","CDC6","FEN1","MRE11","RAD51","BRCA1",
              "BRCA2","FANCD2")
stopifnot(length(unique(RS_GENES)) == 29)

GE <- read.delim(COUNTS, row.names = "Geneid", check.names = FALSE)
rownames(GE) <- sub("\\..*$", "", rownames(GE))
stopifnot(!anyDuplicated(rownames(GE)), ncol(GE) == 21, all(GE == round(GE)), all(GE >= 0))
s <- read.delim(SAMPLES, stringsAsFactors = FALSE)
s <- s[match(colnames(GE), s$sample_id), ]
stopifnot(!anyNA(s$sample_id), all((s$MYCN_amp == "amp") == (s$ecDNA_group == "ecDNA+")))
if (length(EXCLUDE)) {
  stopifnot(all(EXCLUDE %in% s$sample_id))
  keep <- !(s$sample_id %in% EXCLUDE); GE <- GE[, keep]; s <- s[keep, ]
  say("Excluded (sensitivity analysis): %s -> %d samples", paste(EXCLUDE, collapse = ", "), ncol(GE))
}
md <- data.frame(row.names = s$sample_id,
                 MYCN_amp  = factor(s$MYCN_amp, levels = c("no_amp", "amp")),
                 rna_batch = factor(paste0("batch", s$rna_batch)))
stopifnot(all(colnames(GE) == rownames(md)))

tab <- table(group = md$MYCN_amp, batch = md$rna_batch)
mm  <- model.matrix(~ rna_batch + MYCN_amp, md)
full_rank <- qr(mm)$rank == ncol(mm) && all(tab > 0)
say("Group x batch:"); log_lines <- c(log_lines, capture.output(print(tab))); print(tab)
say("Model matrix ~ rna_batch + MYCN_amp: %d columns, rank %d, every group-batch cell non-empty: %s -> full rank: %s",
    ncol(mm), qr(mm)$rank, all(tab > 0), full_rank)
say("Fisher exact test, group vs batch: p = %.3f", fisher.test(tab)$p.value)
PRIMARY <- if (full_rank) "batch_adjusted" else "unadjusted"
say("PRIMARY model: %s", PRIMARY)
writeLines(log_lines, file.path(OUT, "design_check.txt"))

dds0 <- DESeqDataSetFromMatrix(GE, md, ~ MYCN_amp)
vsd  <- vst(dds0, blind = TRUE)
pc   <- prcomp(t(assay(vsd)[order(-apply(assay(vsd), 1, var))[1:500], ]))
ve   <- pc$sdev^2 / sum(pc$sdev^2)
sc   <- data.frame(sample_id = rownames(pc$x), pc$x[, 1:5], group = md$MYCN_amp, batch = md$rna_batch)
r2 <- t(sapply(1:5, function(k) c(PC = k, var_explained = ve[k],
        R2_group = summary(lm(sc[[paste0("PC", k)]] ~ sc$group))$r.squared,
        p_group  = anova(lm(sc[[paste0("PC", k)]] ~ sc$group))$`Pr(>F)`[1],
        R2_batch = summary(lm(sc[[paste0("PC", k)]] ~ sc$batch))$r.squared,
        p_batch  = anova(lm(sc[[paste0("PC", k)]] ~ sc$batch))$`Pr(>F)`[1])))
write.table(sc, file.path(OUT, "pca_vst_scores.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(round(r2, 4), file.path(OUT, "pca_variance_explained.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(round(r2, 3))
sc$label <- s$cell_line[match(sc$sample_id, s$sample_id)]
sc$group_lab <- ifelse(sc$group == "amp", "ecDNA+ (MYCN amp)", "ecDNA− (MYCN non-amp)")
p <- ggplot(sc, aes(PC1, PC2, colour = group_lab, shape = batch)) +
  geom_point(size = 3) +
  { if (requireNamespace("ggrepel", quietly = TRUE)) ggrepel::geom_text_repel(aes(label = label), size = 2.6, show.legend = FALSE, max.overlaps = Inf)
    else geom_text(aes(label = label), size = 2.6, vjust = -1, show.legend = FALSE) } +
  scale_colour_manual(values = c("ecDNA+ (MYCN amp)" = "#C0392B", "ecDNA− (MYCN non-amp)" = "#7F8C8D")) +
  labs(x = sprintf("PC1 (%.0f%%)", 100 * ve[1]), y = sprintf("PC2 (%.0f%%)", 100 * ve[2]), colour = NULL,
       shape = "RNA-seq batch") +
  theme_classic(base_size = 11)
ggsave(file.path(OUT, "pca_vst.pdf"), p, width = 6.5, height = 5)

COEF <- "MYCN_amp_amp_vs_no_amp"
fit <- function(design) {
  dds <- DESeq(DESeqDataSetFromMatrix(GE, md, design), quiet = TRUE)
  stopifnot(COEF %in% resultsNames(dds))
  res <- results(dds, name = COEF)
  shr <- lfcShrink(dds, coef = COEF, type = "apeglm", quiet = TRUE)
  shn <- lfcShrink(dds, coef = COEF, type = "normal", quiet = TRUE)
  out <- data.frame(Ensembl = rownames(res), baseMean = res$baseMean, log2FoldChange = res$log2FoldChange,
                    lfcSE = res$lfcSE, stat = res$stat, pvalue = res$pvalue, padj = res$padj,
                    log2FC_shrunk_apeglm = shr$log2FoldChange, log2FC_shrunk_normal = shn$log2FoldChange,
                    row.names = NULL)
  list(dds = dds, res = out)
}
models <- list(unadjusted = fit(~ MYCN_amp))
if (full_rank) models <- c(list(batch_adjusted = fit(~ rna_batch + MYCN_amp)), models)

sym <- mapIds(org.Hs.eg.db, rownames(GE), keytype = "ENSEMBL", column = "SYMBOL", multiVals = "first")
stopifnot(mean(!is.na(sym)) > 0.5)
to_symbol <- function(r) {
  r$Symbol <- unname(sym[r$Ensembl])
  r <- r[!is.na(r$Symbol), ]
  r <- r[order(r$Symbol, -r$baseMean, r$Ensembl), ]
  r[!duplicated(r$Symbol), ]
}
sig <- function(r) { r <- r[!is.na(r$padj) & r$padj < 0.05, ]
  list(up = r$Symbol[r$log2FoldChange > 1], down = r$Symbol[r$log2FoldChange < -1]) }

summ <- character(0); sl <- list()
for (m in names(models)) {
  r <- models[[m]]$res; r$Symbol <- unname(sym[r$Ensembl])
  write.csv(r, file.path(OUT, sprintf("deseq2_%s_all_genes.csv", m)), row.names = FALSE)
  sl[[m]] <- to_symbol(models[[m]]$res)
  write.csv(sl[[m]], file.path(OUT, sprintf("deseq2_%s_symbol_level.csv", m)), row.names = FALSE)
  g <- sig(sl[[m]])
  summ <- c(summ, sprintf("%-15s ~%s : %d up / %d down (padj < 0.05, |log2FC| > 1; symbol level, %d symbols, %d with padj)",
                          m, if (m == "unadjusted") "MYCN_amp" else "rna_batch + MYCN_amp", length(g$up), length(g$down),
                          nrow(sl[[m]]), sum(!is.na(sl[[m]]$padj))))
  for (sh in c("apeglm", "normal")) {
    v <- sl[[m]][[paste0("log2FC_shrunk_", sh)]]; ok <- !is.na(sl[[m]]$padj) & sl[[m]]$padj < 0.05
    summ <- c(summ, sprintf("%-15s   same padj filter, %s-shrunken |log2FC| > 1: %d up / %d down", "", sh,
                            sum(ok & v > 1), sum(ok & v < -1)))
  }
  big <- sl[[m]][!is.na(sl[[m]]$log2FoldChange) & abs(sl[[m]]$log2FoldChange) > 10, ]
  summ <- c(summ, sprintf("%-15s   |MLE log2FC| > 10: %d genes (median baseMean %.1f; %d with padj < 0.05); median |shrunken| apeglm %.2f, normal %.2f",
                          "", nrow(big), median(big$baseMean), sum(big$padj < 0.05, na.rm = TRUE),
                          median(abs(big$log2FC_shrunk_apeglm)), median(abs(big$log2FC_shrunk_normal))))
  for (lfc_col in c("log2FoldChange", "log2FC_shrunk_apeglm", "log2FC_shrunk_normal")) {
    v <- sl[[m]][, c("Symbol", lfc_col, "padj")]; names(v)[2] <- "log2FoldChange"
    write.csv(v, file.path(OUT, sprintf("volcano_input_%s_%s.csv", m, sub("log2FC_shrunk_", "", sub("^log2FoldChange$", "mle", lfc_col)))),
              row.names = FALSE)
  }
}
if (length(sl) == 2) {
  a <- sig(sl$unadjusted); b <- sig(sl$batch_adjusted)
  n_a <- length(a$up) + length(a$down); kept <- length(intersect(a$up, b$up)) + length(intersect(a$down, b$down))
  common <- intersect(sl$unadjusted$Symbol[!is.na(sl$unadjusted$stat)], sl$batch_adjusted$Symbol[!is.na(sl$batch_adjusted$stat)])
  x <- sl$unadjusted[match(common, sl$unadjusted$Symbol), ]; y <- sl$batch_adjusted[match(common, sl$batch_adjusted$Symbol), ]
  summ <- c(summ, sprintf("unadjusted DE genes still DE after batch adjustment: %d of %d (%.0f%%)", kept, n_a, 100 * kept / n_a),
            sprintf("log2FC (MLE) Pearson r = %.3f, Wald stat Spearman rho = %.3f (%d genes)",
                    cor(x$log2FoldChange, y$log2FoldChange), cor(x$stat, y$stat, method = "spearman"), length(common)))
}
V14 <- Sys.getenv("V14_DESEQ2_CSV", "")
if (nzchar(V14) && file.exists(V14) && !length(EXCLUDE)) {
  v <- read.csv(V14, row.names = 1)
  u <- models$unadjusted$res; u$Symbol <- unname(sym[u$Ensembl]); u <- u[!is.na(u$Symbol), ]; u <- u[!duplicated(u$Symbol), ]
  u <- u[match(rownames(v), u$Ensembl), ]
  same <- isTRUE(all.equal(u$padj, v$padj)) && isTRUE(all.equal(u$log2FoldChange, v$log2FoldChange))
  summ <- c(summ, "", sprintf("v14 reproduction (~MYCN_amp, v14 duplicate rule) vs %s: %s; %d up / %d down", V14,
                              if (same) "IDENTICAL padj and log2FC" else "DIFFERENT -- check inputs",
                              sum(v$padj < 0.05 & v$log2FoldChange > 1, na.rm = TRUE), sum(v$padj < 0.05 & v$log2FoldChange < -1, na.rm = TRUE)))
  stopifnot(same)
}
summ <- c(summ, "Symbol-level counts above use the v15 duplicate rule (highest baseMean), so they can differ slightly from v14.")
writeLines(summ, file.path(OUT, "de_summary.txt")); cat(summ, sep = "\n")

rs <- data.frame(Symbol = RS_GENES)
for (m in names(sl)) {
  x <- sl[[m]][match(RS_GENES, sl[[m]]$Symbol), c("log2FoldChange", "log2FC_shrunk_apeglm", "log2FC_shrunk_normal", "stat", "pvalue", "padj")]
  names(x) <- paste0(m, "_", names(x)); rs <- cbind(rs, x)
}
stopifnot(!anyNA(rs[[paste0(PRIMARY, "_log2FoldChange")]]))
rs <- rs[order(-rs[[paste0(PRIMARY, "_log2FoldChange")]]), ]
write.csv(rs, file.path(OUT, "rs_panel_both_models.csv"), row.names = FALSE)

dds_p <- models[[PRIMARY]]$dds
nc <- counts(dds_p, normalized = TRUE)
nc_df <- data.frame(Ensembl = rownames(nc), Symbol = unname(sym[rownames(nc)]), round(nc, 3), check.names = FALSE)
write.table(nc_df, file.path(OUT, "normalized_counts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
vs <- assay(vst(dds_p, blind = FALSE))
write.table(data.frame(Ensembl = rownames(vs), Symbol = unname(sym[rownames(vs)]), round(vs, 4), check.names = FALSE),
            file.path(OUT, "vst.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(data.frame(sample_id = names(sizeFactors(dds_p)), size_factor = sizeFactors(dds_p)),
            file.path(OUT, "size_factors.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
cat("done:", OUT, "\n")
