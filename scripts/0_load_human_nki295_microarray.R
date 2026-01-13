# Import NKi-295

rm(list = ls())

library(devtools)
library(SummarizedExperiment)
load_all("../Perou-Lab-Modules/")

library(breastCancerNKI)
data(nki)
nki_entrez <- exprs(nki)
probe_to_entrez <- fData(nki)$EntrezGene.ID[match(x = row.names(exprs(nki)), table = fData(nki)$probe)]
nki_entrez <- nki_entrez[!is.na(probe_to_entrez), ]
row.names(nki_entrez) <- as.character(probe_to_entrez[!is.na(probe_to_entrez)])

nki_top <- nki_entrez[names(table(row.names(nki_entrez)))[which(table(row.names(nki_entrez)) == 1)], ]
nki_bottom <- nki_entrez[!(row.names(nki_entrez) %in% names(table(row.names(nki_entrez)))[which(table(row.names(nki_entrez)) == 1)]), ]

sapply(X = unique(row.names(nki_bottom)), FUN = function(entrez_i) {
	matrixStats::colMedians(nki_bottom[row.names(nki_bottom) == entrez_i, ], na.rm = TRUE)
}) |> t() -> res


nki_combined <- rbind(nki_top, res)
nki_combined[is.nan(nki_combined)] <- NA

samples_to_keep <- nki$samplename[!is.na(nki$t.rfs) & !is.na(nki$t.os) & nki$age <= 53]

nki_combined_295 <- nki_combined[, samples_to_keep]
nki_clinical <- pData(nki)
nki_clinical_295 <- nki_clinical[samples_to_keep, ]

gene_annotation <- gene_map_human[match(row.names(nki_combined_295), table = gene_map_human$entrez_id), ]
row.names(gene_annotation) <- row.names(nki_combined_295)
human_nki295_entrez_norm <- SummarizedExperiment(assays = nki_combined_295,
												 rowData = gene_annotation,
												 colData = nki_clinical_295)

nki_modules <- calculate_modules(x = nki_combined_295, input_species = "human", include_unpublished = FALSE, include_single_genes = FALSE, include_prognostic = FALSE)
nki_modules_se <- SummarizedExperiment(assays = nki_modules, colData = colData(human_nki295_entrez_norm))

nki_modules_prognostic <- calculate_modules(x = nki_combined_295, input_species = "human", include_unpublished = FALSE, include_single_genes = FALSE, include_prognostic = TRUE)
nki_modules_prognostic_se <- SummarizedExperiment(assays = nki_modules_prognostic, colData = colData(human_nki295_entrez_norm))

saveRDS(object = human_nki295_entrez_norm, file = "./data/preprocessed/nki295/human_nki295_entrez_norm.RDS")
saveRDS(object = nki_modules_se, file = "./data/preprocessed/nki295/human_nki295_modules.RDS")
saveRDS(object = nki_clinical_295, file = "./data/preprocessed/nki295/human_nki295_clinical.RDS")

saveRDS(object = nki_modules_prognostic_se, file = "./data/preprocessed/nki295/human_nki295_modules_prognostic.RDS")