# Import CALGB 40603

rm(list = ls())

library(SummarizedExperiment) |> suppressPackageStartupMessages()
library(devtools)
load_all("~/lab/Perou-Lab-Modules/")

x40603 <- read.table(file = "./data/calgb40603/salmon_ensemblgid_normalized.matrix.tsv", header = TRUE, check.names = FALSE, sep = "\t", row.names = 1)
meta40603 <- read.table(file = "./data/calgb40603/CALGB40603_355_clinical_data_Alliance_updated_August_2024.txt", header = TRUE, sep = "\t")
pre_samples <- intersect(meta40603$JUNCTION_ID, names(x40603))


x40603 <- x40603[, pre_samples]
meta40603 <- meta40603[match(x = pre_samples, table = meta40603$JUNCTION_ID), ]


row.names(x40603) <- gsub(
	pattern = ".[0-9]+$",
	replacement = "",
	x = row.names(x40603)
)

ensembl_annotation <- gene_map_human[match(row.names(x40603), table = as.character(gene_map_human$ensembl_id)), ]
row.names(ensembl_annotation) <- row.names(x40603)

human_calgb40603_ensembl_norm <- SummarizedExperiment(assays = x40603,
													  rowData = ensembl_annotation,
													  colData = meta40603)


modules40603 <- calculate_modules(x = x40603, input_species = "human", include_unpublished = FALSE, include_single_genes = FALSE, include_prognostic = FALSE)
modules40603_se <- SummarizedExperiment(assays = modules40603, colData = colData(human_calgb40603_ensembl_norm))

saveRDS(object = human_calgb40603_ensembl_norm, file = "./data/preprocessed/calgb40603/human_calgb40603_ensembl_norm.RDS")
saveRDS(object = modules40603_se, file = "./data/preprocessed/calgb40603/human_calgb40603_modules.RDS")
