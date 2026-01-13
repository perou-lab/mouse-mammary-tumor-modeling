rm(list = ls())

library(SummarizedExperiment)
library(devtools)
load_all(path = "~/lab/Perou-Lab-Modules/")

save_modules <- function(read_file, write_file) {
	ensembl_norm <- readRDS(file = read_file)
	
	modules <- calculate_modules(x = assay(ensembl_norm), input_species = "mouse", include_single_genes = FALSE, include_unpublished = FALSE, include_prognostic = FALSE)
	modules_se <- SummarizedExperiment(assays = modules, colData = colData(ensembl_norm))
	
	saveRDS(object = modules_se, file = write_file)
}

# Untreated
save_modules(read_file = "./data/preprocessed/mouse/mouse_untreated_ensembl_norm.RDS", 
			 write_file = "./data/preprocessed/mouse/mouse_untreated_modules.RDS")

save_modules(read_file = "./data/preprocessed/mouse/mouse_median_untreated_ensembl_norm.RDS", 
			 write_file = "./data/preprocessed/mouse/mouse_median_untreated_modules.RDS")

# anti-PD1 + anti-CTLA4
save_modules(read_file = "./data/preprocessed/mouse/mouse_aPD1_aCTLA4_ensembl_norm.RDS", 
			 write_file = "./data/preprocessed/mouse/mouse_aPD1_aCTLA4_modules.RDS")

save_modules(read_file = "./data/preprocessed/mouse/mouse_median_aPD1_aCTLA4_ensembl_norm.RDS", 
			 write_file = "./data/preprocessed/mouse/mouse_median_aPD1_aCTLA4_modules.RDS")

# Carboplatin + Paclitaxel
save_modules(read_file = "./data/preprocessed/mouse/mouse_Carbo_Tax_ensembl_norm.RDS", 
			 write_file = "./data/preprocessed/mouse/mouse_Carbo_Tax_modules.RDS")

save_modules(read_file = "./data/preprocessed/mouse/mouse_median_Carbo_Tax_ensembl_norm.RDS", 
			 write_file = "./data/preprocessed/mouse/mouse_median_Carbo_Tax_modules.RDS")
