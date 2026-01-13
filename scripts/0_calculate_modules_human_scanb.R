rm(list = ls())

library(SummarizedExperiment)
library(devtools)
load_all(path = "~/lab/Perou-Lab-Modules/")

save_modules <- function(read_file, write_file, include_prognostic) {
	ensembl_norm <- readRDS(file = read_file)
	
	modules <- calculate_modules(x = assay(ensembl_norm), input_species = "human", include_single_genes = FALSE, include_unpublished = FALSE, include_prognostic = include_prognostic)
	modules_se <- SummarizedExperiment(assays = modules, colData = colData(ensembl_norm))
	
	saveRDS(object = modules_se, file = write_file)
}

save_modules(read_file = "./data/preprocessed/scanb/human_scanb_ensembl_norm.RDS", 
			 write_file = "./data/preprocessed/scanb/human_scanb_modules.RDS", 
			 include_prognostic = FALSE)

save_modules(read_file = "./data/preprocessed/scanb/human_scanb_ensembl_norm.RDS", 
			 write_file = "./data/preprocessed/scanb/human_scanb_modules_prognostic.RDS", 
			 include_prognostic = TRUE)
