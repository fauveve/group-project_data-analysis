# ============================================================
# LSABD group project - Part 4: Machine learning (DLPFC)
# Goal: guess "Schizophrenia" vs "Control" from gene activity
#       in the DLPFC brain region.
#
# What this script does, in plain words:
#   1. Loads the cleaned gene data and picks the right samples
#   2. Makes pictures of the data (checks before modelling)
#   3. Splits the samples: 70% to learn from (train), 30% to test
#   4. Trains several "guessers" (models) on the train samples only
#   5. Scores every model on the test samples it has never seen
#   6. Checks the result is not just luck (repeated splits and
#      a version trained on scrambled answers)
# ============================================================

# ---- BEFORE YOU RUN ------------------------------------------------------
# 1) Add these lines to the END of preprocessing_1.R and run that script:
#     dir.create("results", showWarnings = FALSE)
#      saveRDS(list(logcpm = logcpm_dlpfc, meta = meta_dlpfc),
#              "results/preprocessed_GSE80655.rds")
# 2) Install the packages once (type this in the console):
#      install.packages(c("tidyverse", "glmnet", "ranger", "pROC", "caret"))
# 3) Optional, for gene NAMES instead of ENSG codes in the results:
#      BiocManager::install("org.Hs.eg.db")
# 4) Open the RStudio Project of this folder, so R works in the right folder
#    (no setwd() needed).
# ---------------------------------------------------------------------------
setwd("/Users/sofiamiranda/Desktop/R_Studio_Data/Group Project/data" )

library(tidyverse)
library(glmnet)   # logistic regression that also picks useful genes
library(ranger)   # random forest
library(pROC)     # ROC curves and AUC
library(caret)    # splitting samples into train and test

set.seed(42)      # makes the random parts repeatable
dir.create("results", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)

# ---- Settings you can change ----------------------------------------------
n_var      <- 2000   # the models may use the 2000 most variable genes
min_logcpm <- 1      # a gene must average above this to count as "expressed"
train_frac <- 0.7    # 70% of samples to learn from, 30% to test
n_repeats  <- 50     # number of repeated random splits (stability check)
n_perm     <- 100    # number of scrambled-label runs (luck check)

# ============================================================
# 1. LOAD THE DATA AND PICK THE SAMPLES
# ============================================================
if (!file.exists("results/preprocessed_GSE80655.rds"))
  stop("Cannot find results/preprocessed_GSE80655.rds - see BEFORE YOU RUN, step 1")

obj    <- readRDS("results/preprocessed_GSE80655.rds")
logcpm <- obj$logcpm   # gene values: rows = genes, columns = samples
meta   <- obj$meta     # facts about each sample: one row per sample
ncol(logcpm)
# Safety check: the samples must be in the same order in both tables,
# otherwise a sample could get another sample's diagnosis.
stopifnot(identical(colnames(logcpm), meta$description))

print(table(meta$diagnosis))   # check the exact spelling of the diagnosis labels

# Keep: DLPFC samples, schizophrenia or control, with no missing age/PMI/pH/sex
keep <- meta$brain_region %in% "DLPFC" &
        meta$diagnosis %in% c("Control", "Schizophrenia") &
        complete.cases(meta[, c("age", "PMI", "brain_pH", "sex")])    # also "brain_pH"? 
stopifnot(sum(keep) > 0)

meta_sel   <- meta[keep, ]
print(table(meta_sel$diagnosis))  
logcpm_sel <- logcpm[, keep] 
ncol(logcpm_sel)
# Drop genes that are barely active (decided without looking at diagnosis): 
expressed  <- rowMeans(logcpm_sel) > min_logcpm
expressed
logcpm_sel <- logcpm_sel[expressed, ]
cat("Genes kept:", nrow(logcpm_sel), "of", nrow(logcpm), "\n")

n_var <- min(n_var, nrow(logcpm_sel))

X <- t(logcpm_sel)   # now rows = samples, columns = genes
y <- factor(meta_sel$diagnosis, levels = c("Control", "Schizophrenia"))
covs <- data.frame(age = meta_sel$age, PMI = meta_sel$PMI,
                   brain_pH = meta_sel$brain_pH, sex = factor(meta_sel$sex))
print(table(y))      # how many samples per group: this is a SMALL dataset

# ============================================================
# 2. LOOK AT THE DATA FIRST (feature distributions)
# ============================================================
# Picture 1: does every sample look similar? (one box per sample)
df_box <- tibble(
  sample    = rep(colnames(logcpm_sel), each = nrow(logcpm_sel)),
  value     = as.vector(logcpm_sel),
  diagnosis = rep(as.character(y), each = nrow(logcpm_sel))
)
p1 <- ggplot(df_box, aes(x = sample, y = value, fill = diagnosis)) +
  geom_boxplot(outlier.size = 0.2) +
  labs(x = "Sample", y = "Gene expression (log2 CPM)", fill = "Diagnosis") +
  theme_minimal() + theme(axis.text.x = element_blank())
p1
ggsave("figures/01_expression_per_sample.png", p1, width = 8, height = 4)

# Picture 2: PCA = a 2D map of the samples. Do they separate by diagnosis?
top_all <- names(sort(apply(X, 2, var), decreasing = TRUE))[1:n_var]
pca <- prcomp(X[, top_all], scale. = TRUE)
pve <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)
df_pca <- data.frame(PC1 = pca$x[, 1], PC2 = pca$x[, 2],
                     diagnosis = y, sex = covs$sex)
p2 <- ggplot(df_pca, aes(PC1, PC2, colour = diagnosis, shape = sex)) +
  geom_point(size = 2.5) +
  labs(x = paste0("PC1 (", pve[1], "% of variance)"),
       y = paste0("PC2 (", pve[2], "% of variance)"),
       colour = "Diagnosis", shape = "Sex") +
  theme_minimal()
p2
ggsave("figures/02_pca_diagnosis_sex.png", p2, width = 6, height = 4.5)

# ============================================================
# 3. SPLIT INTO TRAIN (learn) AND TEST (exam)
# ============================================================
# Each donor has only one DLPFC sample, so a normal split is safe
# (the same person can never be in both train and test).
train_idx <- createDataPartition(y, p = train_frac, list = FALSE)[, 1]
Xtr <- X[train_idx, ];  Xte <- X[-train_idx, ]
ytr <- y[train_idx];    yte <- y[-train_idx]
covs_tr <- covs[train_idx, ]; covs_te <- covs[-train_idx, ]
cat("Train:", length(ytr), " Test:", length(yte), "\n")
print(table(ytr)); print(table(yte))

# ============================================================
# 4. HELPER FUNCTIONS (small recipes used several times)
# ============================================================
# Put every gene on the same scale (average 0, spread 1)
zscore <- function(M, mu, s) sweep(sweep(M, 2, mu, "-"), 2, s, "/")

# Choose the most variable genes and scale them.
# Everything is worked out on the TRAIN samples only; the test samples
# are only transformed with the train numbers (no peeking).
prepare_data <- function(Xtr, Xte, n_var) {
  top <- names(sort(apply(Xtr, 2, var), decreasing = TRUE))[1:n_var]
  mu  <- colMeans(Xtr[, top])
  s   <- apply(Xtr[, top], 2, sd)
  list(top = top, Ztr = zscore(Xtr[, top], mu, s), Zte = zscore(Xte[, top], mu, s))
}

# Elastic net logistic regression. It tries three mixes (alpha) and picks the
# best using cross-validation (repeated practice tests inside the train set).
fit_enet <- function(Ztr, ytr, alphas = c(0.2, 0.5, 1), seed = 1) {
  set.seed(seed)
  foldid <- createFolds(ytr, k = 5, list = FALSE)
  fits <- lapply(alphas, function(a)
    cv.glmnet(Ztr, ytr, family = "binomial", alpha = a,
              type.measure = "deviance", foldid = foldid))
  best <- which.min(sapply(fits, function(f) min(f$cvm)))   # lower deviance = better
  list(fit = fits[[best]], alpha = alphas[best])
}

# Probability of "Schizophrenia" for each sample
predict_enet <- function(m, Z, s = "lambda.min")
  as.numeric(predict(m$fit, Z, s = s, type = "response"))

# The genes the model uses, biggest effect first
get_coefs <- function(m, s) {
  co <- as.matrix(coef(m$fit, s = s))
  tibble(ensembl_id = rownames(co), coef = co[, 1]) %>%
    filter(coef != 0, ensembl_id != "(Intercept)") %>%
    arrange(desc(abs(coef)))
}

# Turn ENSG codes into gene names (only if org.Hs.eg.db is installed)
symbol_lookup <- function(ids) {
  if (requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
    sy <- AnnotationDbi::mapIds(org.Hs.eg.db::org.Hs.eg.db, keys = ids,
                                column = "SYMBOL", keytype = "ENSEMBL",
                                multiVals = "first")
    unname(ifelse(is.na(sy), ids, sy))
  } else ids
}

# Score a model on the test samples
evaluate <- function(prob, truth, model_name, threshold = 0.5) {
  pred <- factor(ifelse(prob > threshold, "Schizophrenia", "Control"),
                 levels = levels(truth))
  tp <- sum(pred == "Schizophrenia" & truth == "Schizophrenia")
  tn <- sum(pred == "Control"       & truth == "Control")
  fp <- sum(pred == "Schizophrenia" & truth == "Control")
  fn <- sum(pred == "Control"       & truth == "Schizophrenia")
  sens <- tp / (tp + fn)                       # patients correctly found
  spec <- tn / (tn + fp)                       # controls correctly found
  prec <- if (tp + fp == 0) NA else tp / (tp + fp)
  f1   <- if (is.na(prec) || (prec + sens) == 0) NA else 2 * prec * sens / (prec + sens)
  auc_val <- as.numeric(auc(roc(truth, prob, levels = c("Control", "Schizophrenia"),
                                direction = "<", quiet = TRUE)))
  data.frame(model = model_name, AUC = auc_val, accuracy = (tp + tn) / length(truth),
             sensitivity = sens, specificity = spec,
             balanced_accuracy = (sens + spec) / 2, F1 = f1)
}

# Pick the k best genes: rank the genes with the elastic net (train samples only),
# at a penalty strength where at least k genes are active.
select_top_genes <- function(m, k = 10) {
  gf  <- m$fit$glmnet.fit
  lam <- gf$lambda[which(gf$df >= k)[1]]
  if (is.na(lam)) lam <- min(gf$lambda)
  ranked <- get_coefs(m, lam)
  list(ranked = ranked, genes = ranked$ensembl_id[seq_len(min(k, nrow(ranked)))])
}

# Model D in one go: ordinary (unpenalised) logistic regression on the top-k genes.
# m = an elastic net fitted on the training samples (it only ranks the genes).
top_genes_model <- function(m, Ztr, ytr, Zte, k = 10) {
  sel   <- select_top_genes(m, k)
  df_tr <- data.frame(Ztr[, sel$genes, drop = FALSE], label = ytr, check.names = FALSE)
  fit_k <- suppressWarnings(glm(label ~ ., data = df_tr, family = binomial))
  prob  <- suppressWarnings(predict(fit_k, data.frame(Zte[, sel$genes, drop = FALSE],
                                                      check.names = FALSE), type = "response"))
  list(prob = prob, genes = sel$genes, ranked = sel$ranked)
}

# ============================================================
# 5. TRAIN THE MODELS
# ============================================================
d <- prepare_data(Xtr, Xte, n_var)

# Picture 3: gene values before and after scaling (train samples)
df_scale <- bind_rows(
  tibble(value = as.vector(Xtr[, d$top]), stage = "Before scaling"),
  tibble(value = as.vector(d$Ztr),        stage = "After scaling")
) %>% mutate(stage = factor(stage, levels = c("Before scaling", "After scaling")))
p3 <- ggplot(df_scale, aes(value)) +
  geom_density(fill = "grey70") + facet_wrap(~stage, scales = "free") +
  labs(x = "Gene value", y = "Density") + theme_minimal()
p3
ggsave("figures/03_scaling.png", p3, width = 8, height = 3.5)


# --- Model A: elastic net (now only used to rank and choose the genes; it is not scored) ---
enet <- fit_enet(d$Ztr, ytr)
cat("Chosen alpha:", enet$alpha, "\n")

# --- Model D: ordinary logistic regression on the top 10 genes ---
# Genes are ranked by the size of their elastic net coefficient (train data only).
top10      <- top_genes_model(enet, d$Ztr, ytr, d$Zte, k = 10)
prob_top10 <- top10$prob
cat("Top 10 genes:", paste(symbol_lookup(top10$genes), collapse = ", "), "\n")

# --- Model E: random forest (many decision trees that vote) ---
rf_df <- data.frame(d$Ztr, label = ytr, check.names = FALSE)
rf <- ranger(dependent.variable.name = "label", data = rf_df, probability = TRUE,
             num.trees = 1000, importance = "permutation", seed = 42)
prob_rf <- predict(rf, data = data.frame(d$Zte, check.names = FALSE))$predictions[, "Schizophrenia"]

# --- Model F: baseline using ONLY age, PMI, pH and sex (no genes) ---
# If this does as well as the gene models, the genes add nothing.
cov_df   <- cbind(covs_tr, label = ytr)
glm_cov  <- glm(label ~ age + PMI + brain_pH + sex, data = cov_df, family = binomial)
prob_cov <- predict(glm_cov, covs_te, type = "response")

# ============================================================
# 6. SCORE EVERYTHING ON THE TEST SAMPLES
# ============================================================
results <- bind_rows(
  evaluate(prob_top10,       yte, "Logistic regression, top 10 genes"),
  evaluate(prob_rf,          yte, "Random forest"),
  evaluate(prob_cov,         yte, "Covariates only (no genes)")
)
results
print(results %>% mutate(across(where(is.numeric), ~ round(.x, 3))))
write.csv(results, "results/model_metrics.csv", row.names = FALSE)

# Confusion table for the three models:
pred_top10 <- factor(ifelse(prob_top10 > 0.5, "Schizophrenia", "Control"), levels = levels(y))
pred_rf    <- factor(ifelse(prob_rf    > 0.5, "Schizophrenia", "Control"), levels = levels(y))
pred_cov   <- factor(ifelse(prob_cov   > 0.5, "Schizophrenia", "Control"), levels = levels(y))

cm_df <- bind_rows(
  as.data.frame(table(Predicted = pred_top10, Truth = yte)) %>% mutate(model = "Top 10 genes"),
  as.data.frame(table(Predicted = pred_rf,    Truth = yte)) %>% mutate(model = "Random forest"),
  as.data.frame(table(Predicted = pred_cov,   Truth = yte)) %>% mutate(model = "Covariates only")
) %>%
  group_by(model, Truth) %>%
  mutate(pct = Freq / sum(Freq)) %>%        # share within each true group
  ungroup() %>%
  mutate(label = paste0(Freq, "\n(", round(100 * pct), "%)"),
         model = factor(model, levels = c("Top 10 genes", "Random forest", "Covariates only")))

cm_summary <- cm_df %>%
  mutate(type = case_when(
    Predicted == "Schizophrenia" & Truth == "Schizophrenia" ~ "TP",
    Predicted == "Control"       & Truth == "Control"       ~ "TN",
    Predicted == "Schizophrenia" & Truth == "Control"       ~ "FP",
    TRUE                                                    ~ "FN")) %>%
  select(model, type, Freq) %>%
  pivot_wider(names_from = type, values_from = Freq) %>%
  select(model, TP, FN, TN, FP)
print(cm_summary)

# Picture 4: ROC curves (closer to the top-left corner = better; diagonal = coin flip)
roc_of <- function(p) roc(yte, p, levels = c("Control", "Schizophrenia"),
                          direction = "<", quiet = TRUE)
roc_list <- list("Top 10 genes" = roc_of(prob_top10),
                 "Random forest" = roc_of(prob_rf),
                 "Covariates only" = roc_of(prob_cov))
roc_list
p4 <- ggroc(roc_list, legacy.axes = TRUE) +
  geom_abline(linetype = "dashed", colour = "grey60") +
  labs(x = "1 - specificity", y = "Sensitivity", colour = "Model") +
  theme_minimal()
p4
ggsave("figures/04_roc_curves.png", p4, width = 7, height = 5)

# Picture 5: AUC per model
p5 <- ggplot(results, aes(x = reorder(model, AUC), y = AUC)) +
  geom_col(fill = "steelblue") + geom_hline(yintercept = 0.5, linetype = "dashed") +
  coord_flip() + labs(x = NULL, y = "Test AUC (0.5 = coin flip)") + theme_minimal()
p5

ggsave("figures/05_auc_per_model.png", p5, width = 7, height = 3.5)

# ============================================================
# 7. WHICH GENES MATTER?
# ============================================================
co_named <- top10$ranked %>% mutate(gene = symbol_lookup(ensembl_id))
write.csv(co_named, "results/enet_coefficients.csv", row.names = FALSE)
print(head(co_named, 20))

if (nrow(co_named) > 0) {
  p6 <- co_named %>% slice_head(n = 10) %>%
    ggplot(aes(x = reorder(gene, coef), y = coef, fill = coef > 0)) +
    geom_col(show.legend = FALSE) + coord_flip() +
    labs(x = NULL, y = "Coefficient (positive = higher in schizophrenia)") +
    theme_minimal()
  ggsave("figures/06_top_genes.png", p6, width = 6, height = 5)
}

rf_imp <- sort(rf$variable.importance, decreasing = TRUE)
rf_imp_df <- tibble(ensembl_id = names(rf_imp), importance = rf_imp) %>%
  mutate(gene = symbol_lookup(ensembl_id))
write.csv(rf_imp_df, "results/rf_importance.csv", row.names = FALSE)
print(head(rf_imp_df, 15))

# ============================================================
# 8. IS THE RESULT STABLE, AND IS IT MORE THAN LUCK?
# ============================================================
# (a) One split has only ~13 test samples, so the score is noisy.
#     Repeat with many different random splits and look at the spread.
#     Models D, E and F are scored on the SAME splits.
#     This can take a few minutes.
set.seed(42)
rep_res <- t(replicate(n_repeats, {
  i <- createDataPartition(y, p = train_frac, list = FALSE)[, 1]
  get_auc <- function(p) as.numeric(auc(roc(y[-i], p, levels = c("Control", "Schizophrenia"),
                                            direction = "<", quiet = TRUE)))
  d_i <- prepare_data(X[i, ], X[-i, ], n_var)
  
  # Model D: top-10 gene logistic regression (genes chosen on this split's training samples)
  m_i     <- fit_enet(d_i$Ztr, y[i], seed = sample.int(1e6, 1))
  p_top10 <- top_genes_model(m_i, d_i$Ztr, y[i], d_i$Zte, k = 10)$prob
  
  # Model E: random forest (fixed seed, so it does not disturb the random splits)
  rf_i <- ranger(dependent.variable.name = "label",
                 data = data.frame(d_i$Ztr, label = y[i], check.names = FALSE),
                 probability = TRUE, num.trees = 1000, seed = 42)
  p_rf <- predict(rf_i, data = data.frame(d_i$Zte, check.names = FALSE))$predictions[, "Schizophrenia"]
  
  # Model F: age, PMI, brain pH and sex only (no genes)
  cov_i   <- cbind(covs[i, ], label = y[i])
  fit_cov <- glm(label ~ age + PMI + brain_pH + sex, data = cov_i, family = binomial)
  p_cov   <- predict(fit_cov, covs[-i, ], type = "response")
  
  c(top10 = get_auc(p_top10), forest = get_auc(p_rf), covariates = get_auc(p_cov))
}))
rep_auc_top10 <- rep_res[, "top10"]
rep_auc_rf    <- rep_res[, "forest"]
rep_auc_cov   <- rep_res[, "covariates"]
cat("Model D (top 10 genes): mean", round(mean(rep_auc_top10), 3), " sd", round(sd(rep_auc_top10), 3), "\n")
cat("Model E (forest):      mean", round(mean(rep_auc_rf), 3),    " sd", round(sd(rep_auc_rf), 3), "\n")
cat("Model F (covariates):  mean", round(mean(rep_auc_cov), 3),   " sd", round(sd(rep_auc_cov), 3), "\n")
cat("Average difference (model D minus model F):",
    round(mean(rep_auc_top10 - rep_auc_cov), 3), "\n")

# Picture 8: all 50 scores per model
df_rep <- tibble(`Top 10 genes` = rep_auc_top10, `Random forest` = rep_auc_rf,
                 `Covariates only` = rep_auc_cov) %>%
  pivot_longer(everything(), names_to = "model", values_to = "AUC")
p8 <- ggplot(df_rep, aes(model, AUC)) +
  geom_boxplot(outlier.shape = NA) + geom_jitter(width = 0.1, alpha = 0.4) +
  geom_hline(yintercept = 0.5, linetype = "dashed") +
  labs(x = NULL, y = "Test AUC over 50 random splits") + theme_minimal()
ggsave("figures/08_repeated_split_auc.png", p8, width = 6, height = 4)

# (b) Scramble the training labels and run the WHOLE pipeline again (including the
#     choice of the 10 genes). If the real average AUC of model D is clearly higher
#     than the scrambled AUCs, the genes carry real signal.
auc_obs <- mean(rep_auc_top10)
perm_auc <- replicate(n_perm, {
  ytr_perm <- sample(ytr)
  m <- fit_enet(d$Ztr, ytr_perm, seed = sample.int(1e6, 1))
  p <- top_genes_model(m, d$Ztr, ytr_perm, d$Zte, k = 10)$prob
  as.numeric(auc(roc(yte, p, levels = c("Control", "Schizophrenia"),
                     direction = "<", quiet = TRUE)))
})
cat("Scrambled-label AUC: mean", round(mean(perm_auc), 3), "\n")
cat("Permutation p-value:", (sum(perm_auc >= auc_obs) + 1) / (n_perm + 1), "\n")

p7 <- ggplot(data.frame(auc = perm_auc), aes(auc)) +
  geom_histogram(bins = 25, colour = "white", fill = "grey70") +
  geom_vline(xintercept = auc_obs, colour = "firebrick") +
  labs(x = "Test AUC with scrambled labels (red line = real model)", y = "Count") +
  theme_minimal()
ggsave("figures/07_permutation_auc.png", p7, width = 6, height = 4)
# ============================================================
# 9. HOW TO READ THE RESULTS (for the report)
# ============================================================
# - AUC: 0.5 = coin flip, 1.0 = perfect. Report TEST scores only.
# - Sensitivity = share of patients found; specificity = share of controls found.
# - With ~13 test samples the numbers jump around: report the repeated-split
#   mean and spread, not just one score.
# - Compare with the covariates-only model and the scrambled-label runs.
# - Limitations to mention: very small sample; the log CPM values and the
#   expression filter were computed on all samples without looking at the
#   diagnosis (a small, usually accepted form of leakage).
sessionInfo()
