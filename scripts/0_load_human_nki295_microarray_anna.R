# Import NKi-295

rm(list = ls())

library(devtools)
library(SummarizedExperiment)
load_all("../Perou-Lab-Modules/")

x <- read.csv(file = "./data/nki295/NKI295_genesymbols_filt_imp_cpsd_log2.txt", header = TRUE, sep = "\t", check.names = FALSE)
# x_clinical <- readxl::read_excel(path = "./data/nki295/NKI295_Metadata_subset_from_HARRELL.xlsx") |> as.data.frame()
x_clinical <- read.table(file = "./data/nki295/nki295_clinical_data.txt", header = TRUE, sep = "\t", row.names = 1, check.names = FALSE)

x <- x[, sort(names(x))]
# x_clinical <- x_clinical[order(x_clinical$Sample_ID), ]
# row.names(x_clinical) <- x_clinical$Sample_ID
x_clinical <- x_clinical[sort(row.names(x_clinical)), ]

gene_annotation <- gene_map_human[match(row.names(x), table = gene_map_human$gene_name), ]
row.names(gene_annotation) <- row.names(x)
human_nki295_genes_norm <- SummarizedExperiment(assays = x,
												 rowData = gene_annotation,
												 colData = x_clinical)

x_fill <- rbind(x, "CTSV" = rep(0, ncol(x)))

nki_modules <- calculate_modules(x = x_fill, input_species = "human", include_unpublished = FALSE, include_single_genes = FALSE, include_prognostic = FALSE)
nki_modules_se <- SummarizedExperiment(assays = nki_modules, colData = colData(human_nki295_genes_norm))

nki_modules_prognostic <- calculate_modules(x = x_fill, input_species = "human", include_unpublished = FALSE, include_single_genes = FALSE, include_prognostic = TRUE)
nki_modules_prognostic_se <- SummarizedExperiment(assays = nki_modules_prognostic, colData = colData(human_nki295_genes_norm))

saveRDS(object = human_nki295_genes_norm, file = "./data/preprocessed/nki295/human_nki295_genes_norm.RDS")
saveRDS(object = nki_modules_se, file = "./data/preprocessed/nki295/human_nki295_modules.RDS")
saveRDS(object = x_clinical, file = "./data/preprocessed/nki295/human_nki295_clinical.RDS")

saveRDS(object = nki_modules_prognostic_se, file = "./data/preprocessed/nki295/human_nki295_modules_prognostic.RDS")
