rm(list = ls())

x_raw <- readRDS(file = "./data/preprocessed/mouse/mouse_aPD1_aCTLA4_entrez_raw.RDS")
x_norm <- readRDS(file = "./data/preprocessed/mouse/mouse_aPD1_aCTLA4_entrez_norm.RDS")

library(DESeq2)


# Differential expression analysis -----

dds <- DESeqDataSetFromMatrix(countData = round(assay(x_raw)), colData = colData(x_raw), design = ~ Treatment + Tumor_Model)
dds <- DESeq(dds, minReplicatesForReplace = Inf)
res_de <- results(dds, name = "Treatment_anti.PD1...anti.CTLA4_vs_Untreated", cooksCutoff = FALSE, independentFiltering = FALSE)
res_de <- res_de[order(res_de$pvalue), ]

# Biomarker analysis -----
x_norm <- x_norm[, x_norm$Treatment == "Untreated"]
x_norm$Tumor_Model <- droplevels(x_norm$Tumor_Model)
x_norm$Treatment <- droplevels(x_norm$Treatment)

res_biomarker <- apply(X = assay(x_norm), MARGIN = 1, FUN = function(gene_i) {
	df <- data.frame(x = gene_i, 
					 y = log(x_norm$Survival_Ratio_aPD1_aCTLA4))
	fit <- lm(formula = y ~ x, data = df)
	fit_summary <- summary(fit)
	return(fit_summary$coefficients)
})


lapply(X = res_biomarker, FUN = function(x_i) {
	if (nrow(x_i) == 2) {
		return(x_i[2, ])
	} else {
		x_i[1, ] <- rep(NA, 4)
		return(x_i[1, ])
	}
}) |> as.data.frame(check.names = FALSE) |> t() |> as.data.frame() -> res_biomarker
res_biomarker$padj <- p.adjust(p = res_biomarker$`Pr(>|t|)`, method = "fdr")

intersect(
	row.names(res_biomarker)[which(res_biomarker$`t value` > 0 & res_biomarker$`Pr(>|t|)` < 0.1)],
	row.names(res_de)[which(res_de$log2FoldChange > 0 & res_de$pvalue < 0.1)]
) |> grep(pattern = "^Gm[0-9]+$", value = TRUE, invert = TRUE) |> grep(pattern = "Rik$", value = TRUE, invert = TRUE)

intersect(
	row.names(res_biomarker)[which(res_biomarker$`t value` > 0 & res_biomarker$`Pr(>|t|)` < 0.01)],
	row.names(res_de)[which(res_de$log2FoldChange > 0 & res_de$pvalue < 0.01)]
) |> grep(pattern = "^Gm[0-9]+$", value = TRUE, invert = TRUE) |> grep(pattern = "Rik$", value = TRUE, invert = TRUE) -> gene_list

save.image(file = "./results/biomarker/io/results_entrez.RData")
