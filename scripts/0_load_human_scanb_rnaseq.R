# Import SCAN-B

rm(list = ls())

library(SummarizedExperiment) |> suppressPackageStartupMessages()
library(devtools)
load_all("~/lab/Perou-Lab-Modules/")

file_metadata <- "./data/scanb/SCAN-B_6329_Clinical_Data.txt"
meta <- read.delim(file = file_metadata, row.names = 1, check.names = FALSE)

d <- "/datastore/lbcfs/projects/nextflow/peroulab/scan-b-10872/rna-seq-quant-3.0.3/hg38/GRCh38/GENCODE_v47/"

f_end <- ".salmon_ensemblgid.txt"
ensembl_ids <- read.csv(file = paste0(d, row.names(meta)[1], "/", row.names(meta)[1], f_end), sep = "\t")$Name
ensembl_raw <- sapply(X = 1:nrow(meta), FUN = function(i) {
	x <- read.csv(file = paste0(d, row.names(meta)[i], "/", row.names(meta)[i], f_end), sep = "\t")
	return(x$NumReads)
})
row.names(ensembl_raw) <- ensembl_ids
colnames(ensembl_raw) <- row.names(meta)

f_end <- ".salmon_ensemblgid_quantile75eq1k.txt"
ensembl_ids <- read.csv(file = paste0(d, row.names(meta)[1], "/", row.names(meta)[1], f_end), sep = "\t")$Name
ensembl_norm <- sapply(X = 1:nrow(meta), FUN = function(i) {
	x <- read.csv(file = paste0(d, row.names(meta)[i], "/", row.names(meta)[i], f_end), sep = "\t")
	return(x$NumReads)
})
row.names(ensembl_norm) <- ensembl_ids
colnames(ensembl_norm) <- row.names(meta)

f_end <- ".salmon_entrez_gene.txt"
entrez_ids <- read.csv(file = paste0(d, row.names(meta)[1], "/", row.names(meta)[1], f_end), sep = "\t")$Name
entrez_raw <- sapply(X = 1:nrow(meta), FUN = function(i) {
	x <- read.csv(file = paste0(d, row.names(meta)[i], "/", row.names(meta)[i], f_end), sep = "\t")
	return(x$NumReads)
})
row.names(entrez_raw) <- entrez_ids
colnames(entrez_raw) <- row.names(meta)

f_end <- ".salmon_entrez_gene_quantile75eq1k.txt"
entrez_ids <- read.csv(file = paste0(d, row.names(meta)[1], "/", row.names(meta)[1], f_end), sep = "\t")$Name
entrez_norm <- sapply(X = 1:nrow(meta), FUN = function(i) {
	x <- read.csv(file = paste0(d, row.names(meta)[i], "/", row.names(meta)[i], f_end), sep = "\t")
	return(x$NumReads)
})
row.names(entrez_norm) <- entrez_ids
colnames(entrez_norm) <- row.names(meta)

f_end <- ".salmon_gene.txt"
symbol_ids <- read.csv(file = paste0(d, row.names(meta)[1], "/", row.names(meta)[1], f_end), sep = "\t")$Name
genes_raw <- sapply(X = 1:nrow(meta), FUN = function(i) {
	x <- read.csv(file = paste0(d, row.names(meta)[i], "/", row.names(meta)[i], f_end), sep = "\t")
	return(x$NumReads)
})
row.names(genes_raw) <- symbol_ids
colnames(genes_raw) <- row.names(meta)

f_end <- ".salmon_gene_quantile75eq1k.txt"
symbol_ids <- read.csv(file = paste0(d, row.names(meta)[1], "/", row.names(meta)[1], f_end), sep = "\t")$Name
genes_norm <- sapply(X = 1:nrow(meta), FUN = function(i) {
	x <- read.csv(file = paste0(d, row.names(meta)[i], "/", row.names(meta)[i], f_end), sep = "\t")
	return(x$NumReads)
})
row.names(genes_norm) <- symbol_ids
colnames(genes_norm) <- row.names(meta)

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

gene_annotation <- gene_map_human[match(row.names(genes_norm), table = gene_map_human$gene_name), ]
row.names(gene_annotation) <- row.names(genes_norm)

entrez_annotation <- gene_map_human[match(row.names(entrez_norm), table = as.character(gene_map_human$entrez_id)), ]
row.names(entrez_annotation) <- as.character(row.names(entrez_norm))

ensembl_annotation <- gene_map_human[match(row.names(ensembl_norm), table = as.character(gene_map_human$ensembl_id)), ]
row.names(ensembl_annotation) <- row.names(ensembl_norm)

human_scanb_genes_raw <- SummarizedExperiment(assays = genes_raw,
											  rowData = gene_annotation,
											  colData = meta)
human_scanb_genes_norm <- SummarizedExperiment(assays = genes_norm,
											   rowData = gene_annotation,
											   colData = meta)

human_scanb_entrez_raw <- SummarizedExperiment(assays = entrez_raw,
											   rowData = entrez_annotation,
											   colData = meta)
human_scanb_entrez_norm <- SummarizedExperiment(assays = entrez_norm,
												rowData = entrez_annotation,
												colData = meta)

human_scanb_ensembl_raw <- SummarizedExperiment(assays = ensembl_raw,
												rowData = ensembl_annotation,
												colData = meta)
human_scanb_ensembl_norm <- SummarizedExperiment(assays = ensembl_norm,
												 rowData = ensembl_annotation,
												 colData = meta)

saveRDS(object = human_scanb_genes_raw, file = "./data/preprocessed/scanb/human_scanb_genes_raw.RDS")
saveRDS(object = human_scanb_genes_norm, file = "./data/preprocessed/scanb/human_scanb_genes_norm.RDS")
saveRDS(object = human_scanb_entrez_raw, file = "./data/preprocessed/scanb/human_scanb_entrez_raw.RDS")
saveRDS(object = human_scanb_entrez_norm, file = "./data/preprocessed/scanb/human_scanb_entrez_norm.RDS")
saveRDS(object = human_scanb_ensembl_raw, file = "./data/preprocessed/scanb/human_scanb_ensembl_raw.RDS")
saveRDS(object = human_scanb_ensembl_norm, file = "./data/preprocessed/scanb/human_scanb_ensembl_norm.RDS")

save.image(file = "./data/preprocessed/scanb/0_load_human_scanb_rnaseq.RData")
