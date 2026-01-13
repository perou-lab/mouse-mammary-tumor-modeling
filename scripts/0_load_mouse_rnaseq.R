rm(list = ls())

library(SummarizedExperiment) |> suppressPackageStartupMessages()
library(data.table) |> suppressPackageStartupMessages()
library(devtools)
load_all("~/lab/Perou-Lab-Modules")

source("./scripts/0_load_survival.R")

# Configurable file mapping
jUNCtion_location <- "./data/mouse/"
files <- list(
	genes_raw = "genes_raw.txt",
	genes_norm = "genes_norm.txt",
	entrez_raw = "entrez_raw.txt",
	entrez_norm = "entrez_norm.txt",
	ensembl_raw = "ensembl_raw.txt",
	ensembl_norm = "ensembl_norm.txt"
)
file_paths <- lapply(files, function(x) paste0(jUNCtion_location, x))
file_rnaseq_metadata <- "./data/mouse/mouse_rnaseq_meta.txt"

read_expression_matrix <- function(file) {
	mat <- fread(file, check.names = FALSE)
	as.matrix(mat, rownames = 1)
}

genes_raw <- read_expression_matrix(file_paths$genes_raw)
genes_norm <- read_expression_matrix(file_paths$genes_norm)
entrez_raw <- read_expression_matrix(file_paths$entrez_raw)
entrez_norm <- read_expression_matrix(file_paths$entrez_norm)
ensembl_raw <- read_expression_matrix(file_paths$ensembl_raw)
ensembl_norm <- read_expression_matrix(file_paths$ensembl_norm)

meta <- fread(file_rnaseq_metadata)
rownames(meta) <- meta$Sample_Name
meta$Tumor_Model <- factor(meta$Tumor_Model)
meta$Treatment <- relevel(factor(meta$Treatment), ref = "Untreated")

meta$Time <- mapply(
	FUN = function(tumor_model, treatment) {
		table_median_survival_time[tumor_model, treatment]
	},
	as.character(meta$Tumor_Model),
	as.character(meta$Treatment)
)

if (!setequal(colnames(genes_raw), row.names(meta))) {
	stop("Column names of genes_raw do not match row names of meta")
}
genes_raw <- genes_raw[, row.names(meta)]
genes_norm <- genes_norm[, row.names(meta)]
entrez_raw <- entrez_raw[, row.names(meta)]
entrez_norm <- entrez_norm[, row.names(meta)]
ensembl_raw <- ensembl_raw[, row.names(meta)]
ensembl_norm <- ensembl_norm[, row.names(meta)]

# Drop version number from ensembl row names
row.names(ensembl_raw) <- gsub(
	pattern = ".[0-9]+$",
	replacement = "",
	x = row.names(ensembl_raw)
)
row.names(ensembl_norm) <- gsub(
	pattern = ".[0-9]+$",
	replacement = "",
	x = row.names(ensembl_norm)
)

tumor_x_treatment <- expand.grid(
	"Tumor_Model" = levels(meta$Tumor_Model),
	"Treatment" = levels(meta$Treatment)
)

calc_group_medians <- function(mat, meta, tumor_x_treatment) {
	mat_median <- sapply(X = seq_len(nrow(tumor_x_treatment)), FUN = function(i) {
		samples_keep <- which(meta$Tumor_Model == tumor_x_treatment$Tumor_Model[i] &
							  	meta$Treatment == tumor_x_treatment$Treatment[i])
		2^matrixStats::rowMedians(log2(mat[, samples_keep, drop = FALSE] + 1)) - 1
	})
	names_median <- paste(
		tumor_x_treatment$Tumor_Model,
		tumor_x_treatment$Treatment,
		"Median",
		sep = "_"
	)
	colnames(mat_median) <- names_median
	mat_median
}

genes_norm_median <- calc_group_medians(genes_norm, meta, tumor_x_treatment)
entrez_norm_median <- calc_group_medians(entrez_norm, meta, tumor_x_treatment)
ensembl_norm_median <- calc_group_medians(ensembl_norm, meta, tumor_x_treatment)

meta_median <- data.frame(row.names = colnames(genes_norm_median), tumor_x_treatment)
meta_median$Time <- mapply(
	FUN = function(tumor_model, treatment) {
		table_median_survival_time[tumor_model, treatment]
	},
	as.character(meta_median$Tumor_Model),
	as.character(meta_median$Treatment)
)

gene_annotation <- gene_map_mouse[match(row.names(genes_norm), table = gene_map_mouse$gene_name), ]
row.names(gene_annotation) <- row.names(genes_norm)

entrez_annotation <- gene_map_mouse[match(row.names(entrez_norm), table = as.character(gene_map_mouse$entrez_id)), ]
row.names(entrez_annotation) <- as.character(row.names(entrez_norm))

ensembl_annotation <- gene_map_mouse[match(row.names(ensembl_norm), table = as.character(gene_map_mouse$ensembl_id)), ]
row.names(ensembl_annotation) <- row.names(ensembl_norm)

mouse_all_genes_raw <- SummarizedExperiment(assays = genes_raw,
											rowData = gene_annotation,
											colData = meta)
mouse_all_genes_norm <- SummarizedExperiment(assays = genes_norm,
											 rowData = gene_annotation,
											 colData = meta)

mouse_all_entrez_raw <- SummarizedExperiment(assays = entrez_raw,
											 rowData = entrez_annotation,
											 colData = meta)
mouse_all_entrez_norm <- SummarizedExperiment(assays = entrez_norm,
											  rowData = entrez_annotation,
											  colData = meta)

mouse_all_ensembl_raw <- SummarizedExperiment(assays = ensembl_raw,
											  rowData = ensembl_annotation,
											  colData = meta)
mouse_all_ensembl_norm <- SummarizedExperiment(assays = ensembl_norm,
											   rowData = ensembl_annotation,
											   colData = meta)

mouse_median_genes_norm <- SummarizedExperiment(assays = genes_norm_median,
												rowData = gene_annotation,
												colData = meta_median)
mouse_median_entrez_norm <- SummarizedExperiment(assays = entrez_norm_median,
												 rowData = entrez_annotation,
												 colData = meta_median)
mouse_median_ensembl_norm <- SummarizedExperiment(assays = ensembl_norm_median,
												  rowData = ensembl_annotation,
												  colData = meta_median)


saveRDS(object = mouse_all_genes_raw, file = "./data/preprocessed/mouse/mouse_all_genes_raw.RDS")
saveRDS(object = mouse_all_genes_norm, file = "./data/preprocessed/mouse/mouse_all_genes_norm.RDS")
saveRDS(object = mouse_all_entrez_raw, file = "./data/preprocessed/mouse/mouse_all_entrez_raw.RDS")
saveRDS(object = mouse_all_entrez_norm, file = "./data/preprocessed/mouse/mouse_all_entrez_norm.RDS")
saveRDS(object = mouse_all_ensembl_raw, file = "./data/preprocessed/mouse/mouse_all_ensembl_raw.RDS")
saveRDS(object = mouse_all_ensembl_norm, file = "./data/preprocessed/mouse/mouse_all_ensembl_norm.RDS")

saveRDS(object = mouse_median_genes_norm, file = "./data/preprocessed/mouse/mouse_median_genes_norm.RDS")
saveRDS(object = mouse_median_entrez_norm, file = "./data/preprocessed/mouse/mouse_median_entrez_norm.RDS")
saveRDS(object = mouse_median_ensembl_norm, file = "./data/preprocessed/mouse/mouse_median_ensembl_norm.RDS")

save.image(file = "./data/preprocessed/mouse/0_load_mouse_rnaseq.RData")
