rm(list = ls())

library(devtools)
library(SummarizedExperiment)
load_all("../Perou-Lab-Modules/")


x <- read.table(file = "./data/bassez/human_scrnaseq_132_wBassezOnTx_pseudobulk_UQN.txt", header = TRUE, sep = "\t")
names(x) <- gsub(pattern = "\\.", replacement = "_", names(x))

x_symbol <- x
row.names(x_symbol) <- x$X
x_symbol <- x_symbol[, -1]

genes_norm <- x_symbol

# meta

expander <- c("BIOKEY_10", "BIOKEY_16", "BIOKEY_28", "BIOKEY_15", "BIOKEY_5", "BIOKEY_12",
			  "BIOKEY_31", "BIOKEY_18", "BIOKEY_11", "BIOKEY_33", "BIOKEY_35", "BIOKEY_36")
expander <- c(expander, paste0(expander, "_onTx"))

nonexpander <- c("BIOKEY_14", "BIOKEY_19", "BIOKEY_23", "BIOKEY_26", "BIOKEY_3", "BIOKEY_8", "BIOKEY_30", "BIOKEY_20", "BIOKEY_22", "BIOKEY_25", "BIOKEY_21",
				 "BIOKEY_29", "BIOKEY_4", "BIOKEY_9", "BIOKEY_7", "BIOKEY_2", "BIOKEY_6", "BIOKEY_17", "BIOKEY_27", "BIOKEY_24", "BIOKEY_38", "BIOKEY_41",
				 "BIOKEY_32", "BIOKEY_40", "BIOKEY_37", "BIOKEY_34", "BIOKEY_39", "BIOKEY_42")
nonexpander <- c(nonexpander, paste0(nonexpander, "_onTx"))

genes_norm <- genes_norm[, c(expander, nonexpander)]

meta <- data.frame(row.names = c(expander, nonexpander))
meta$expander <- ifelse(row.names(meta) %in% expander, "expander", "non-expander")
meta$on_treatment <- ifelse(grepl(pattern = "onTx", x = row.names(meta)), yes = 1, no = 0)



gene_annotation <- gene_map_human[match(row.names(genes_norm), table = gene_map_human$gene_name), ]
row.names(gene_annotation) <- row.names(genes_norm)
human_bassez_gene_norm <- SummarizedExperiment(assays = genes_norm,
											   rowData = gene_annotation,
											   colData = meta)


bassez_modules <- calculate_modules(x = genes_norm[rowSums(genes_norm) > 0, ], input_species = "human", include_unpublished = FALSE, include_single_genes = FALSE, include_prognostic = FALSE)
bassez_modules_se <- SummarizedExperiment(assays = bassez_modules, colData = colData(human_bassez_gene_norm))

bassez_modules_prognostic <- calculate_modules(x = genes_norm[rowSums(genes_norm) > 0, ], input_species = "human", include_unpublished = FALSE, include_single_genes = FALSE, include_prognostic = TRUE)
bassez_modules_prognostic_se <- SummarizedExperiment(assays = bassez_modules_prognostic, colData = colData(human_bassez_gene_norm))


saveRDS(object = human_bassez_gene_norm, file = "./data/preprocessed/bassez/human_bassez_genes_norm.RDS")
saveRDS(object = bassez_modules_se, file = "./data/preprocessed/bassez/human_bassez_modules.RDS")
saveRDS(object = meta, file = "./data/preprocessed/bassez/human_bassez_clinical.RDS")

saveRDS(object = bassez_modules_prognostic_se, file = "./data/preprocessed/bassez/human_bassez_modules_prognostic.RDS")
