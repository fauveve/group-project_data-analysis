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

# ---- 4. Quick QC: PCA on variance-stabilised data ---------------------------
dds <- DESeqDataSetFromMatrix(
  countData = cnt_f,
  colData   = meta_sub,
  design    = ~ age + PMI + brain_pH + sex + diagnosis
)

vsd <- vst(dds, blind = TRUE)        # blind = TRUE: transformation ignores design

pca <- prcomp(t(assay(vsd)))
pca_df <- data.frame(pca$x[, 1:2], meta_sub)
pve <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)

p_pca <- ggplot(pca_df, aes(PC1, PC2, colour = diagnosis)) +
  geom_point(size = 2.5) +
  labs(x = paste0("PC1 (", pve[1], "%)"), y = paste0("PC2 (", pve[2], "%)"),
       title = paste("PCA -", region)) +
  theme_bw()
ggsave(file.path(out_dir, "pca_QC.png"), p_pca, width = 6, height = 4.5, dpi = 300)

# ---- 5. Per-gene model + test ----------------------------------------------
# Negative binomial GLM per gene; Wald test on the diagnosis coefficient.
# Covariates (age, PMI, pH, sex) are adjusted for in every gene's model.
# Standardise continuous covariates for numerical stability
colData(dds)$age      <- as.numeric(scale(colData(dds)$age))
colData(dds)$PMI      <- as.numeric(scale(colData(dds)$PMI))
colData(dds)$brain_pH <- as.numeric(scale(colData(dds)$brain_pH))

dds <- DESeq(dds)
# Note: results() also flags extreme-count outliers via Cook's distance (padj = NA);
# those genes are counted as tested in n_tested only if they have a p-value.

# independentFiltering = FALSE: we already filtered, so we do not let DESeq2
# drop additional genes. Multiple-testing correction = Benjamini-Hochberg.
res <- results(dds,
               contrast = c("diagnosis", case_group, ctrl_group),
               alpha = fdr_cutoff,
               independentFiltering = FALSE,
               pAdjustMethod = "BH")

res_df <- as.data.frame(res) %>%
  rownames_to_column("gene_id") %>%
  arrange(pvalue)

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

# 8b. Volcano plot (publication version)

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
