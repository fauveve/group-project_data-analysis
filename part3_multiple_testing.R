# =============================================================================
# LSABD group project - Part 3: Multiple testing study
# Dataset 2: GSE80655 (post-mortem brain RNA-seq, Ramaker et al. 2017)
#
# Contrast : Schizophrenia (SZ) vs Control, anterior cingulate cortex (AnCg)
# Model    : ~ age + PMI + brain_pH + sex + diagnosis   (per gene, DESeq2 NB-GLM)
# Filter   : label-independent (CPM-based), applied BEFORE testing
# Correction: Benjamini-Hochberg FDR
# =============================================================================

# ---- 0. Setup ---------------------------------------------------------------

#if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
#BiocManager::install(c("DESeq2", "edgeR", "apeglm", "org.Hs.eg.db", "AnnotationDbi"))
#install.packages(c("tidyverse", "pheatmap", "ggrepel"))

suppressPackageStartupMessages({
  library(DESeq2)
  library(edgeR)      # only used for cpm()
  library(tidyverse)
  library(ggrepel)
  library(pheatmap)
})

set.seed(42)

# ---- USER SETTINGS: adapt these paths ---------------------------------------
setwd("C:/Users/karen/Documents/Ugent/Academiejaar 26-27/Semester 1/Large scale analysis/project/DATA")

counts_file <- "GSE80655_counts.csv" # 57,905 Ensembl genes (rows) x 281 samples (SLxxxxx columns)
meta_file   <- "GSE80655_metadata.csv"
out_dir     <- "part3_output"
dir.create(out_dir, showWarnings = FALSE)

region      <- "AnCg"
case_group  <- "Schizophrenia"
ctrl_group  <- "Control"

fdr_cutoff  <- 0.05

# ---- 1. Load data -----------------------------------------------------------
meta <- read.csv(meta_file, stringsAsFactors = FALSE)

counts <- read.csv(counts_file, check.names = FALSE, stringsAsFactors = FALSE)
colnames(counts)[1] <- "gene_id"
counts <- counts[!duplicated(counts$gene_id), ]
rownames(counts) <- counts$gene_id
counts$gene_id <- NULL

cat("Count matrix:", nrow(counts), "genes x", ncol(counts), "samples\n")
cat("Metadata    :", nrow(meta), "samples\n")

# Sample IDs in the count matrix are the SL codes = 'description' in the metadata
stopifnot(all(meta$description %in% colnames(counts)))

# ---- 2. Select samples: one region, two groups ------------------------------
# Restricting to ONE region gives one sample per donor -> samples are independent
# (the same donor contributes up to 3 regions, which would be pseudo-replication).
meta_sub <- meta %>%
  filter(brain_region == region, diagnosis %in% c(case_group, ctrl_group))

cat("\nSamples per group before NA handling:\n")
print(table(meta_sub$diagnosis))
stopifnot(!any(duplicated(meta_sub$donor_id)))   # confirm 1 sample per donor

# Missing covariates (in AnCg SZ/Control, 1 sample has no brain_pH -> 47 samples remain)
na_rows <- !complete.cases(meta_sub[, c("age", "PMI", "brain_pH", "sex")])
if (any(na_rows)) {
  cat("\nRemoving", sum(na_rows), "sample(s) with missing covariates:\n")
  print(meta_sub[na_rows, c("description", "diagnosis", "age", "PMI", "brain_pH", "sex")])
  meta_sub <- meta_sub[!na_rows, ]
}
cat("\nFinal sample sizes:\n"); print(table(meta_sub$diagnosis))

meta_sub$diagnosis <- factor(meta_sub$diagnosis, levels = c(ctrl_group, case_group))
meta_sub$sex       <- factor(meta_sub$sex)
rownames(meta_sub) <- meta_sub$description

cnt <- as.matrix(counts[, meta_sub$description])
storage.mode(cnt) <- "integer"

# Quick covariate balance check between the groups (report in the paper if relevant)
cat("\nCovariate summary by group:\n")
print(meta_sub %>% group_by(diagnosis) %>%
        summarise(n = n(), age = mean(age), PMI = mean(PMI),
                  pH = mean(brain_pH), pct_male = mean(sex == "M") * 100))

# ---- 3. Label-independent filtering ----------------------------------------
# Keep genes with CPM > 1 in at least n_min samples, where n_min = size of the
# smallest group. The criterion uses NO information about diagnosis.
n_start <- nrow(cnt)
cpm_mat <- cpm(cnt)
n_min   <- min(table(meta_sub$diagnosis))
keep    <- rowSums(cpm_mat > 1) >= n_min
cnt_f   <- cnt[keep, ]

cat("\nGenes before filtering:", n_start,
    "\nGenes after filtering :", nrow(cnt_f),
    "\n  => number of features tested:", nrow(cnt_f), "\n")

# ---- 3b. Gene symbols + sample-level QC proxies for alignment/RNA quality ----
# The paper adjusted for the % of uniquely aligned reads (PRUA, from the STAR logs).
# That metric is NOT in the GEO files, so we derive proxies from the count matrix.
# They are computed on ALL genes (before filtering) and use NO diagnosis information.

# Gene symbols for all genes (also reused for the results table in section 6)
sym_all <- tryCatch(
  AnnotationDbi::mapIds(org.Hs.eg.db::org.Hs.eg.db,
                        keys = sub("\\..*$", "", rownames(cnt)),   # strip version if any
                        keytype = "ENSEMBL", column = "SYMBOL", multiVals = "first"),
  error = function(e) {
    message("Gene symbol mapping failed (install org.Hs.eg.db): ", e$message)
    rep(NA_character_, nrow(cnt))
  })
sym_all <- setNames(unname(sym_all), rownames(cnt))

is_mito <- !is.na(sym_all) & startsWith(sym_all, "MT-")
cat("\nMitochondrial genes found in count matrix:", sum(is_mito), "\n")
if (sum(is_mito) == 0) warning("No MT- genes found: pct_mito will be 0 for all samples.")

stopifnot(identical(colnames(cnt), rownames(meta_sub)))
meta_sub$pct_mito <- 100 * colSums(cnt[is_mito, , drop = FALSE]) / colSums(cnt)  # % reads on MT genes
meta_sub$n_genes  <- colSums(cnt > 0)                                            # genes with >= 1 read
meta_sub$log_lib  <- log10(colSums(cnt))                                         # sequencing depth

cat("\nQC proxies per diagnosis group (median):\n")
print(meta_sub %>% group_by(diagnosis) %>%
        summarise(pct_mito = median(pct_mito), n_genes = median(n_genes),
                  log_lib = median(log_lib)))
# ---- 4. QC: does the main axis of variation reflect biology or a technical factor? ----
dds_qc <- DESeqDataSetFromMatrix(countData = cnt_f, colData = meta_sub, design = ~ 1)
vsd    <- vst(dds_qc, blind = TRUE)      # blind = TRUE: transformation ignores diagnosis

pca <- prcomp(t(assay(vsd)))
pve <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)
qc_df <- data.frame(PC1 = pca$x[, 1], PC2 = pca$x[, 2], PC3 = pca$x[, 3], meta_sub)

# Spearman correlation of PC1-3 with candidate covariates (same |rho| > 0.5 rule as the paper)
covs <- c("age", "PMI", "brain_pH", "pct_mito", "n_genes", "log_lib")
cor_tab <- sapply(c("PC1", "PC2", "PC3"), function(pc)
  sapply(covs, function(v) cor(qc_df[[pc]], qc_df[[v]], method = "spearman")))
cat("\nSpearman correlation of PCs with covariates:\n"); print(round(cor_tab, 2))
write.csv(round(cor_tab, 3), file.path(out_dir, "PC_covariate_correlations.csv"))

cat("\nDo the PCs separate the diagnosis groups? (Wilcoxon p)\n")
print(sapply(c("PC1", "PC2", "PC3"), function(pc)
  signif(wilcox.test(qc_df[[pc]] ~ qc_df$diagnosis)$p.value, 3)))

# Choose QC covariates for the model: proxies with |rho| > 0.5 against any of PC1-3
# (max 2, to protect the degrees of freedom: only ~47 samples).
qc_candidates <- c("pct_mito", "n_genes", "log_lib")
rho_max <- sapply(qc_candidates, function(v) max(abs(cor_tab[v, ])))
qc_covariates <- as.character(names(head(sort(rho_max[rho_max > 0.5], decreasing = TRUE), 2)))

# Manual override if you prefer to decide yourself (e.g. c("pct_mito") or character(0)):
qc_covariates_override <- NULL
if (!is.null(qc_covariates_override)) qc_covariates <- qc_covariates_override

cat("\nQC covariates added to the model:",
    ifelse(length(qc_covariates) == 0, "none", paste(qc_covariates, collapse = ", ")), "\n")
if (length(qc_covariates) == 2)
  cat("Correlation between the two QC covariates (rho):",
      round(cor(meta_sub[[qc_covariates[1]]], meta_sub[[qc_covariates[2]]], method = "spearman"), 2), "\n")

# QC plots
p_pca <- ggplot(qc_df, aes(PC1, PC2, colour = diagnosis, shape = sex)) +
  geom_point(size = 2.8, alpha = 0.85) +
  scale_colour_manual(values = c("Control" = "#0072B2", "Schizophrenia" = "#D55E00")) +
  labs(x = paste0("PC1 (", pve[1], "%)"), y = paste0("PC2 (", pve[2], "%)"),
       colour = "Diagnosis", shape = "Sex",
       title = "PCA of variance-stabilised expression, AnCg") +
  theme_bw(base_size = 12)
ggsave(file.path(out_dir, "pca_diagnosis.png"), p_pca, width = 6.5, height = 4.8, dpi = 300)

p_qc <- qc_df %>%
  pivot_longer(all_of(covs), names_to = "covariate", values_to = "value") %>%
  ggplot(aes(value, PC1, colour = diagnosis)) +
  geom_point(alpha = 0.8) +
  geom_smooth(aes(group = 1), method = "lm", se = FALSE, colour = "grey30", linewidth = 0.6) +
  facet_wrap(~covariate, scales = "free_x", nrow = 1) +
  scale_colour_manual(values = c("Control" = "#0072B2", "Schizophrenia" = "#D55E00")) +
  labs(x = NULL, y = paste0("PC1 (", pve[1], "%)"), colour = "Diagnosis") +
  theme_bw(base_size = 11) + theme(legend.position = "bottom")
ggsave(file.path(out_dir, "pca_PC1_vs_covariates.png"), p_qc, width = 13, height = 3.8, dpi = 300)

# ---- 5. Per-gene model + test (base model vs QC-adjusted model) -------------
# Negative binomial GLM per gene; Wald test on the diagnosis coefficient.
# Continuous covariates are standardised (mean 0, sd 1) for numerical stability.
cov_df <- meta_sub
for (v in c("age", "PMI", "brain_pH", qc_covariates)) cov_df[[v]] <- as.numeric(scale(cov_df[[v]]))

run_de <- function(covariates) {
  design_f <- reformulate(c(covariates, "sex", "diagnosis"))      # diagnosis last
  cat("\nFitting model:", deparse(design_f), "\n")
  d <- DESeqDataSetFromMatrix(countData = cnt_f, colData = cov_df, design = design_f)
  d <- DESeq(d, quiet = TRUE)
  # independentFiltering = FALSE: we already filtered, so DESeq2 must not drop more genes.
  # Multiple-testing correction = Benjamini-Hochberg.
  r <- results(d, contrast = c("diagnosis", case_group, ctrl_group),
               alpha = fdr_cutoff, independentFiltering = FALSE, pAdjustMethod = "BH")
  as.data.frame(r) %>% rownames_to_column("gene_id") %>% arrange(pvalue)
}

res_base <- run_de(c("age", "PMI", "brain_pH"))                    # paper covariates, minus PRUA
res_adj  <- run_de(c("age", "PMI", "brain_pH", qc_covariates))     # + QC proxies (PRIMARY model)

# Sensitivity analysis: how much do the conclusions depend on the QC adjustment?
cmp <- inner_join(
  res_base %>% select(gene_id, lfc_base = log2FoldChange, p_base = pvalue, padj_base = padj),
  res_adj  %>% select(gene_id, lfc_adj  = log2FoldChange, p_adj  = pvalue, padj_adj  = padj),
  by = "gene_id")
sig_b <- cmp$gene_id[which(cmp$padj_base < fdr_cutoff)]
sig_a <- cmp$gene_id[which(cmp$padj_adj  < fdr_cutoff)]
sens <- tibble(
  `genes FDR<0.05, base model`     = length(sig_b),
  `genes FDR<0.05, adjusted model` = length(sig_a),
  `overlap`                        = length(intersect(sig_a, sig_b)),
  `Spearman rho of log2FC (all genes)` = round(cor(cmp$lfc_base, cmp$lfc_adj, method = "spearman"), 3),
  `raw p<0.05, base`               = sum(cmp$p_base < 0.05, na.rm = TRUE),
  `raw p<0.05, adjusted`           = sum(cmp$p_adj  < 0.05, na.rm = TRUE))
cat("\n=== Sensitivity analysis: base vs QC-adjusted model ===\n"); print(as.data.frame(t(sens)))
write.csv(as.data.frame(t(sens)), file.path(out_dir, "sensitivity_base_vs_adjusted.csv"))

p_sens <- cmp %>%
  mutate(group = case_when(padj_base < fdr_cutoff & padj_adj < fdr_cutoff ~ "Significant in both",
                           padj_base < fdr_cutoff ~ "Base model only",
                           padj_adj  < fdr_cutoff ~ "Adjusted model only",
                           TRUE ~ "Not significant")) %>%
  ggplot(aes(lfc_base, lfc_adj, colour = group)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey40") +
  geom_point(alpha = 0.6, size = 1) +
  scale_colour_manual(values = c("Significant in both" = "#009E73", "Base model only" = "#E69F00",
                                 "Adjusted model only" = "#CC79A7", "Not significant" = "grey80")) +
  labs(x = expression(log[2]~FC~"(base model)"), y = expression(log[2]~FC~"(QC-adjusted model)"),
       colour = NULL) +
  theme_bw(base_size = 12) + theme(legend.position = "bottom")
ggsave(file.path(out_dir, "sensitivity_log2FC.png"), p_sens, width = 6, height = 5.5, dpi = 300)

# The adjusted model is the primary result used for all downstream tables/plots
res_df <- res_adj

# ---- 6. Gene symbols (optional, needs internet-free local annotation pkg) ---
res_df$symbol <- tryCatch({
  AnnotationDbi::mapIds(org.Hs.eg.db::org.Hs.eg.db,
                        keys = sub("\\..*$", "", res_df$gene_id),  # strip version if any
                        keytype = "ENSEMBL", column = "SYMBOL", multiVals = "first")
}, error = function(e) {
  message("Gene symbol mapping skipped (install org.Hs.eg.db): ", e$message)
  rep(NA_character_, nrow(res_df))
})
res_df$label <- ifelse(is.na(res_df$symbol), res_df$gene_id, res_df$symbol)

# ---- 7. Summary numbers for the report -------------------------------------
n_tested <- sum(!is.na(res_df$pvalue))
n_raw    <- sum(res_df$pvalue < 0.05, na.rm = TRUE)
n_sig    <- sum(res_df$padj < fdr_cutoff, na.rm = TRUE)
n_up     <- sum(res_df$padj < fdr_cutoff & res_df$log2FoldChange > 0, na.rm = TRUE)
n_down   <- sum(res_df$padj < fdr_cutoff & res_df$log2FoldChange < 0, na.rm = TRUE)

cat("\n================ SUMMARY ================\n")
cat("Contrast                    :", case_group, "vs", ctrl_group, "in", region, "\n")
cat("Samples (control / case)    :", paste(table(meta_sub$diagnosis), collapse = " / "), "\n")
cat("Genes before filtering      :", n_start, "\n")
cat("Genes tested (after filter) :", n_tested, "\n")
cat("Uncorrected p < 0.05        :", n_raw,
    sprintf("(expected by chance alone: ~%.0f)", 0.05 * n_tested), "\n")
cat("FDR <", fdr_cutoff, "            :", n_sig, "(up:", n_up, "/ down:", n_down, ")\n")
cat("=========================================\n")

# Genes the paper highlighted (for a brief comparison in the Discussion)
cat("\nGenes highlighted in Ramaker et al. (EGR1, SST, KLHL14, GAD1, GAD2):\n")
print(res_df %>% filter(symbol %in% c("EGR1", "SST", "KLHL14", "GAD1", "GAD2")) %>%
        select(symbol, baseMean, log2FoldChange, pvalue, padj))

write.csv(res_df, file.path(out_dir, "DE_results_all_genes.csv"), row.names = FALSE)
write.csv(filter(res_df, padj < fdr_cutoff),
          file.path(out_dir, "DE_results_significant.csv"), row.names = FALSE)

# ---- 8. Visualisations ------------------------------------------------------
# 8a. P-value histogram: flat = no signal; spike near 0 = real signal
p_hist <- ggplot(res_df, aes(pvalue)) +
  geom_histogram(breaks = seq(0, 1, 0.05), fill = "grey60", colour = "white") +
  labs(x = "Raw p-value", y = "Number of genes",
       title = "P-value distribution") +
  theme_bw()
ggsave(file.path(out_dir, "pvalue_histogram.png"), p_hist, width = 5, height = 4, dpi = 300)

# 8b. Volcano plot
# 1. classify each gene
res_df <- res_df %>%
  mutate(status = case_when(
    !is.na(padj) & padj < fdr_cutoff & log2FoldChange > 0 ~ "Up in SZ",
    !is.na(padj) & padj < fdr_cutoff & log2FoldChange < 0 ~ "Down in SZ",
    TRUE ~ "Not significant"))

# 2. turn it into a factor with counts in the legend labels
res_df$status <- factor(res_df$status,
                        levels = c("Up in SZ", "Down in SZ", "Not significant"),
                        labels = c(paste0("Up in SZ (n = ", n_up, ")"),
                                   paste0("Down in SZ (n = ", n_down, ")"),
                                   "Not significant"))

# 3. raw p-value that corresponds to the FDR 5% cutoff (for the dashed line)
p_thr <- max(res_df$pvalue[res_df$padj < fdr_cutoff], na.rm = TRUE)

# 4. label the top 5 up and top 5 down genes that have a gene symbol
lab_df <- res_df %>%
  filter(!is.na(padj), padj < fdr_cutoff, !is.na(symbol)) %>%
  group_by(direction = sign(log2FoldChange)) %>%
  slice_min(pvalue, n = 5) %>%
  ungroup()

p_volc <- ggplot(filter(res_df, !is.na(pvalue)),
                 aes(log2FoldChange, -log10(pvalue), colour = status)) +
  geom_point(alpha = 0.6, size = 1.2) +
  geom_hline(yintercept = -log10(p_thr), linetype = "dashed", colour = "grey30") +
  geom_text_repel(data = lab_df, aes(label = symbol), colour = "black",
                  size = 3.5, max.overlaps = Inf, box.padding = 0.6) +
  scale_colour_manual(values = c("#D55E00", "#0072B2", "grey75")) +
  labs(x = expression(log[2]~"fold change (SZ vs control)"),
       y = expression(-log[10]~"(raw p-value)"),
       colour = NULL,
       title = "Differential expression in the anterior cingulate cortex") +
  theme_bw(base_size = 12) +
  theme(legend.position = "bottom")
ggsave(file.path(out_dir, "volcano.png"), p_volc, width = 6.5, height = 5.2, dpi = 300)

# 8c. Heatmap of the top 30 genes ranked by raw p-value (same order as by adjusted p)
n_top <- 30
top_genes <- res_df %>% filter(!is.na(pvalue)) %>% slice_min(pvalue, n = n_top)
mat <- assay(vsd)[top_genes$gene_id, ]
mat <- t(scale(t(mat)))                                   # z-score per gene
rownames(mat) <- top_genes$label
ann <- data.frame(Diagnosis = meta_sub$diagnosis, row.names = rownames(meta_sub))

png(file.path(out_dir, "heatmap_top_genes.png"), width = 2000, height = 2200, res = 300)
pheatmap(mat, annotation_col = ann, show_colnames = FALSE,
         clustering_method = "ward.D2",
         main = paste("Top", n_top, "genes by p-value"))
dev.off()

cat("\nDone. Outputs written to:", normalizePath(out_dir), "\n")
sessionInfo()

