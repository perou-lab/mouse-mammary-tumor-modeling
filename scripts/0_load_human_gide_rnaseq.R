rm(list = ls())

library(devtools)
library(SummarizedExperiment)
load_all("../Perou-Lab-Modules/")

ensembl_norm <- as.matrix(data.table::fread(file = "./data/gide/salmon_ensemblgid_normalized.matrix.tsv", check.names = FALSE), rownames = 1)
meta        <- read.delim(file = "./data/gide/Gide_2019_clinical.txt", row.names = 1, check.names = FALSE)

meta <- meta[colnames(ensembl_norm), ]
colnames(ensembl_norm) == row.names(meta)

row.names(ensembl_norm) <- gsub(pattern = ".[0-9]+$", replacement = "", x = row.names(ensembl_norm))

gene_annotation <- gene_map_human[match(row.names(ensembl_norm), table = gene_map_human$ensembl_id), ]
row.names(gene_annotation) <- row.names(ensembl_norm)
human_gide_ensembl_norm <- SummarizedExperiment(assays = ensembl_norm,
											   rowData = gene_annotation,
											   colData = meta)




gide_modules <- calculate_modules(x = ensembl_norm, input_species = "human", include_unpublished = FALSE, include_single_genes = FALSE, include_prognostic = FALSE)
gide_modules_se <- SummarizedExperiment(assays = gide_modules, colData = colData(human_gide_ensembl_norm))

gide_modules_prognostic <- calculate_modules(x = ensembl_norm, input_species = "human", include_unpublished = FALSE, include_single_genes = FALSE, include_prognostic = TRUE)
gide_modules_prognostic_se <- SummarizedExperiment(assays = gide_modules_prognostic, colData = colData(human_gide_ensembl_norm))


saveRDS(object = human_gide_ensembl_norm, file = "./data/preprocessed/gide/human_gide_ensembl_norm.RDS")
saveRDS(object = gide_modules_se, file = "./data/preprocessed/gide/human_gide_modules.RDS")
saveRDS(object = meta, file = "./data/preprocessed/gide/human_gide_clinical.RDS")

saveRDS(object = gide_modules_prognostic_se, file = "./data/preprocessed/gide/human_gide_modules_prognostic.RDS")
