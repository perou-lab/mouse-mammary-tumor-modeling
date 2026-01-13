rm(list = ls())

load(file = "./data/preprocessed/mouse/0_load_mouse_rnaseq.RData")

subset_treatment <- function(se, set, set_name) {
	se <- se[, se[[paste0("Set_", set)]] == 1]
	se$Treatment <- droplevels(se$Treatment)
	se$Tumor_Model <- droplevels(se$Tumor_Model)
	
	se[[paste0("Survival_Ratio_", set)]] <- table_median_survival_ratio[match(x = as.character(se$Tumor_Model), table = row.names(table_median_survival_ratio)), set_name]
	se[[paste0("Hazard_Ratio_", set)]] <- table_median_hazard_ratio[match(x = as.character(se$Tumor_Model), table = row.names(table_median_hazard_ratio)), set_name]
	se
}

all_sets <- setNames(object = c("aPD1_aCTLA4", "Carbo_Tax"), nm = c("anti-PD1 + anti-CTLA4", "Carboplatin + Paclitaxel"))

for (i_seq in seq_along(all_sets)) {
	set_i <- all_sets[i_seq]
	set_i_name <- names(all_sets)[i_seq]
	mouse_genes_raw <- subset_treatment(mouse_all_genes_raw, set_i, set_i_name)
	mouse_genes_norm <- subset_treatment(mouse_all_genes_norm, set_i, set_i_name)
	mouse_entrez_raw <- subset_treatment(mouse_all_entrez_raw, set_i, set_i_name)
	mouse_entrez_norm <- subset_treatment(mouse_all_entrez_norm, set_i, set_i_name)
	mouse_ensembl_raw <- subset_treatment(mouse_all_ensembl_raw, set_i, set_i_name)
	mouse_ensembl_norm <- subset_treatment(mouse_all_ensembl_norm, set_i, set_i_name)
	
	saveRDS(object = mouse_genes_raw, file = paste0("./data/preprocessed/mouse/mouse_", set_i, "_genes_raw.RDS"))
	saveRDS(object = mouse_genes_norm, file = paste0("./data/preprocessed/mouse/mouse_", set_i, "_genes_norm.RDS"))
	saveRDS(object = mouse_entrez_raw, file = paste0("./data/preprocessed/mouse/mouse_", set_i, "_entrez_raw.RDS"))
	saveRDS(object = mouse_entrez_norm, file = paste0("./data/preprocessed/mouse/mouse_", set_i, "_entrez_norm.RDS"))
	saveRDS(object = mouse_ensembl_raw, file = paste0("./data/preprocessed/mouse/mouse_", set_i, "_ensembl_raw.RDS"))
	saveRDS(object = mouse_ensembl_norm, file = paste0("./data/preprocessed/mouse/mouse_", set_i, "_ensembl_norm.RDS"))
	
	
	tumor_x_treatment <- expand.grid(
		"Tumor_Model" = levels(colData(mouse_ensembl_norm)$Tumor_Model),
		"Treatment" = levels(colData(mouse_ensembl_norm)$Treatment)
	)
	
	tumor_x_treatment$Time <- NA
	tumor_x_treatment$Time_Ratio <- NA
	for (i in 1:nrow(tumor_x_treatment)) {
		tumor_x_treatment$Time[i] <- table_median_survival_time[as.character(tumor_x_treatment$Tumor_Model[i]), 
																as.character(tumor_x_treatment$Treatment[i])]
		tumor_x_treatment$Time_Ratio[i] <- table_median_survival_ratio[as.character(tumor_x_treatment$Tumor_Model[i]), 
																	   as.character(tumor_x_treatment$Treatment[i])]
	}
	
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
	
	genes_norm_median <- calc_group_medians(assay(mouse_genes_norm), colData(mouse_genes_norm), tumor_x_treatment)
	entrez_norm_median <- calc_group_medians(assay(mouse_entrez_norm), colData(mouse_entrez_norm), tumor_x_treatment)
	ensembl_norm_median <- calc_group_medians(assay(mouse_ensembl_norm), colData(mouse_ensembl_norm), tumor_x_treatment)
	
	genes_norm_median <- SummarizedExperiment(assays = genes_norm_median, 
											  colData = tumor_x_treatment, 
											  rowData = rowData(mouse_genes_norm))
	entrez_norm_median <- SummarizedExperiment(assays = entrez_norm_median, 
											   colData = tumor_x_treatment, 
											   rowData = rowData(mouse_entrez_norm))
	ensembl_norm_median <- SummarizedExperiment(assays = ensembl_norm_median, 
												colData = tumor_x_treatment, 
												rowData = rowData(mouse_ensembl_norm))
	
	saveRDS(object = genes_norm_median, file = paste0("./data/preprocessed/mouse/mouse_median_", set_i, "_genes_norm.RDS"))
	saveRDS(object = entrez_norm_median, file = paste0("./data/preprocessed/mouse/mouse_median_", set_i, "_entrez_norm.RDS"))
	saveRDS(object = ensembl_norm_median, file = paste0("./data/preprocessed/mouse/mouse_median_", set_i, "_ensembl_norm.RDS"))
	
}