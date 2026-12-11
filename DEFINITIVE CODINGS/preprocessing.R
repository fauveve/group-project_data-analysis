setwd("/Users/sofiamiranda/Desktop/R_Studio_Data/Group Project/data")
library(tidyverse)
library(edgeR)
library(limma)
library(pheatmap)

counts <- read.csv("GSE80655_counts.csv", row.names = 1, check.names = FALSE)
meta   <- read.csv("GSE80655_metadata.csv", stringsAsFactors = FALSE)


# 1. data exploration of the datasets before preprocessing

dim(counts)
dim(meta)
# number of samples per brain region
table(meta$brain_region)
table(meta$diagnosis)
# look how many samples are taken per donors
donor_counts <- table(meta$donor_id)
table(donor_counts)
# are there NA values?
anyNA(meta)
sum(is.na(meta))

# 2. data preprocessing and quality control

# make a subset of the metadataset that only contains DLPFC 
meta_dlpfc <- meta[meta$brain_region == "DLPFC", ]
nrow(meta_dlpfc)
n_distinct(meta_dlpfc$donor_id)
table(meta_dlpfc$diagnosis)
# are there NA values and in which feature?
anyNA(meta_dlpfc)
sum(is.na(meta_dlpfc))
idx <- which(is.na(meta_dlpfc), arr.ind = TRUE)
colnames(meta_dlpfc)[10]
# what is the distribution between men and female?
table(meta_dlpfc$sex)
tab <- table(meta_dlpfc$diagnosis, meta_dlpfc$sex)
addmargins(tab)

female_ids <- meta_dlpfc$description[which(meta_dlpfc$sex %in% c("F", "female", "Female"))] #nodig?
male_ids   <- meta_dlpfc$description[which(meta_dlpfc$sex %in% c("M", "male", "Male"))] #nodig?

# 3. data exploration of preprocessed dataset

# Check that all sample IDs exist in the counts matrix
missing <- setdiff(meta_dlpfc$description, colnames(counts))
if (length(missing) > 0) stop("Not in counts: ", paste(head(missing), collapse = ", "))
# Subset counts (as a numeric matrix) in metadata order
counts_dlpfc <- as.matrix(counts[, meta_dlpfc$description])
stopifnot(identical(colnames(counts_dlpfc), meta_dlpfc$description))

# is normalisation needed?
libsize <- colSums(counts_dlpfc)
libsize
# Normalising on all genes (library size and TMM) afterwards logCPM
dge <- DGEList(counts = counts_dlpfc)
dge <- calcNormFactors(dge)

# is log transformation needed?
cpm_nolog <- cpm(dge, log = FALSE)
logcpm_dlpfc <- cpm(dge, log = TRUE, prior.count = 1)

for (g in genes) hist(cpm_nolog[g, ], breaks = 20, main = paste(g, "CPM"), xlab = "CPM")
for (g in genes) hist(logcpm_dlpfc[g, ], breaks = 20, main = paste(g, "log2-CPM"), xlab = "log2-CPM")

par(mfrow = c(2, 2))
qqnorm(cpm_nolog["ENSG00000128683", ], main = paste("ENSG00000128683", "CPM")); qqline(cpm_nolog["ENSG00000128683", ])
qqnorm(cpm_nolog["ENSG00000157005", ], main = paste("ENSG00000157005", "CPM")); qqline(cpm_nolog["ENSG00000157005", ])
qqnorm(logcpm_dlpfc["ENSG00000128683", ], main = paste("ENSG00000128683", "log2-CPM")); qqline(logcpm_dlpfc["ENSG00000128683", ])
qqnorm(logcpm_dlpfc["ENSG00000157005", ], main = paste("ENSG00000157005", "log2-CPM")); qqline(logcpm_dlpfc["ENSG00000157005", ])

#for 'ENSG00000128683' log transformation seems not to help => solution: voom?
v <- voom(dge, plot = TRUE) 
qqnorm(cpm_nolog["ENSG00000128683", ], main = paste("ENSG00000128683", "CPM")); qqline(cpm_nolog["ENSG00000128683", ])
qqnorm(v$E["ENSG00000128683", ], main = "voom log2-CPM"); qqline(v$E["ENSG00000128683", ])

# select 2 genes
genes <- c(GAD1 = "ENSG00000128683", SST  = "ENSG00000157005")
genes <- c("ENSG00000128683", "ENSG00000157005")
ontbrekend <- setdiff(genes, rownames(logcpm_dlpfc))
if (length(ontbrekend) > 0) stop("Gene not found: ", paste(ontbrekend, collapse = ", "))
logcpm_4 <- logcpm_dlpfc[genes, , drop = FALSE]


# 4. Exporting the data
export <- function(ids, naam) {
  write.csv(logcpm_4[, ids, drop = FALSE], paste0("logcpm_4genen_", naam, ".csv"))
  write.csv(meta_dlpfc[meta_dlpfc$description %in% ids, ],
            paste0("meta_4genen_", naam, ".csv"), row.names = FALSE)
}

export(female_ids,                 "female")
export(male_ids,                   "male")
export(colnames(logcpm_4),        "alle")   # male + female samen

# Controle
c(female = length(female_ids), male = length(male_ids), alle = ncol(logcpm_4))

dir.create("results", showWarnings = FALSE)
saveRDS(list(logcpm = logcpm_dlpfc, meta = meta_dlpfc),
        "results/preprocessed_GSE80655.rds")
