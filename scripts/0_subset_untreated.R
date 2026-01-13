rm(list = ls())

load(file = "./data/preprocessed/mouse/0_load_mouse_rnaseq.RData")

subset_treatment <- function(se, treatment) {
	se <- se[, se$Treatment == treatment]
	se$Treatment <- droplevels(se$Treatment)
	se
}

mouse_untreated_genes_raw <- subset_treatment(mouse_all_genes_raw, "Untreated")
mouse_untreated_genes_norm <- subset_treatment(mouse_all_genes_norm, "Untreated")
mouse_untreated_entrez_raw <- subset_treatment(mouse_all_entrez_raw, "Untreated")
mouse_untreated_entrez_norm <- subset_treatment(mouse_all_entrez_norm, "Untreated")
mouse_untreated_ensembl_raw <- subset_treatment(mouse_all_ensembl_raw, "Untreated")
mouse_untreated_ensembl_norm <- subset_treatment(mouse_all_ensembl_norm, "Untreated")

mouse_median_untreated_genes_norm <- subset_treatment(mouse_median_genes_norm, "Untreated")
mouse_median_untreated_entrez_norm <- subset_treatment(mouse_median_entrez_norm, "Untreated")
mouse_median_untreated_ensembl_norm <- subset_treatment(mouse_median_ensembl_norm, "Untreated")


saveRDS(object = mouse_untreated_genes_raw, file = "./data/preprocessed/mouse/mouse_untreated_genes_raw.RDS")
saveRDS(object = mouse_untreated_genes_norm, file = "./data/preprocessed/mouse/mouse_untreated_genes_norm.RDS")
saveRDS(object = mouse_untreated_entrez_raw, file = "./data/preprocessed/mouse/mouse_untreated_entrez_raw.RDS")
saveRDS(object = mouse_untreated_entrez_norm, file = "./data/preprocessed/mouse/mouse_untreated_entrez_norm.RDS")
saveRDS(object = mouse_untreated_ensembl_raw, file = "./data/preprocessed/mouse/mouse_untreated_ensembl_raw.RDS")
saveRDS(object = mouse_untreated_ensembl_norm, file = "./data/preprocessed/mouse/mouse_untreated_ensembl_norm.RDS")

saveRDS(object = mouse_median_untreated_genes_norm, file = "./data/preprocessed/mouse/mouse_median_untreated_genes_norm.RDS")
saveRDS(object = mouse_median_untreated_entrez_norm, file = "./data/preprocessed/mouse/mouse_median_untreated_entrez_norm.RDS")
saveRDS(object = mouse_median_untreated_ensembl_norm, file = "./data/preprocessed/mouse/mouse_median_untreated_ensembl_norm.RDS")
