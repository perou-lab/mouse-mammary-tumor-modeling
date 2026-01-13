# Import UNC-337

rm(list = ls())

library(devtools)
library(SummarizedExperiment)
load_all("../Perou-Lab-Modules/")

x <- read.csv(file = "./data/unc337/unc337_gene_symbol.txt", header = TRUE, sep = "\t", check.names = FALSE)
gene_names <- x[[2]] |> strsplit(split = "|", fixed = TRUE) |> lapply(FUN = function(x_i) x_i[1]) |> unlist()
x <- x[!is.na(gene_names), ]
gene_names <- gene_names[!is.na(gene_names)]

not_numbers <- grepl("\\D", gene_names)
x <- x[not_numbers, ]
gene_names <- gene_names[not_numbers]
row.names(x) <- gene_names
x <- x[, 3:ncol(x)]

x_clinical <- read.csv(file = "./data/unc337/unc337_clinical.txt", sep = "\t", check.names = FALSE, row.names = 1)

gene_annotation <- gene_map_human[match(row.names(x), table = gene_map_human$gene_name), ]
row.names(gene_annotation) <- row.names(x)
human_unc337_genes_norm <- SummarizedExperiment(assays = x,
												rowData = gene_annotation,
												colData = x_clinical)

x_fill <- rbind(x, "BCL2" = rep(0, ncol(x)))
modules <- calculate_modules(x = x_fill, input_species = "human", include_single_genes = FALSE, include_unpublished = FALSE, include_prognostic = FALSE)
modules_se <- SummarizedExperiment(assays = modules, colData = colData(human_unc337_genes_norm))


saveRDS(object = x_clinical, file = "./data/preprocessed/unc337/human_unc337_clinical.RDS")
saveRDS(object = human_unc337_genes_norm, file = "./data/preprocessed/unc337/human_unc337_genes_norm.RDS")
saveRDS(object = modules_se, file = "./data/preprocessed/unc337/human_unc337_modules.RDS")

modules <- calculate_modules(x = x_fill, input_species = "human", include_single_genes = FALSE, include_unpublished = FALSE, include_prognostic = TRUE)
modules_se <- SummarizedExperiment(assays = modules, colData = colData(human_unc337_genes_norm))
saveRDS(object = modules_se, file = "./data/preprocessed/unc337/human_unc337_modules_prognostic.RDS")
