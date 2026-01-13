rm(list = ls())

load(file = "./results/biomarker/io/results_genes.RData")

gene_map_mouse$gene_name[match(x = gene_list, table = as.character(gene_map_mouse$gene_name))] |> sort() -> gene_list_mouse

x_median <- readRDS(file = "./data/preprocessed/mouse/mouse_median_aPD1_aCTLA4_genes_norm.RDS")

signature_score <- apply(X = log2(assay(x_median)[gene_list, ] + 1), MARGIN = 2, FUN = median)
models_above_median <- as.character(x_median$Tumor_Model[x_median$Treatment == "Untreated"][which(signature_score[x_median$Treatment == "Untreated"] > median(signature_score[x_median$Treatment == "Untreated"]))])
models_below_median <- setdiff(levels(x_median$Tumor_Model), models_above_median)

pdf(file = "./plots/4C_biomarker_io_signature_score_mouse.pdf", width = 1.25, height = 2, pointsize = 6)
par(mar = c(3, 3, 3, 1), mgp = c(2, 0.5, 0))
plot(x = NA, y = NA, 
	 xlim = c(1, 2) + c(-1, 1)*0.25, ylim = c(-1, 1)*3, 
	 xlab = "", ylab = "Immune signature score", 
	 axes = FALSE, 
	 xaxs = "i", yaxs = "i")
axis(side = 1, at = c(1, 2), labels = c("Untreated", "anti-PD1\nanti-CTLA4"), lwd = 0.5, padj = c(1, 1))
axis(side = 2, las = 1, lwd = 0.5)
lines(x = c(1, 1) + c(-1, 1)*0.5, 
	  y = c(0, 0), 
	  lwd = 1.5, lty = "dashed")
points(x = as.numeric(x_median$Treatment), 
	   y = signature_score - median(signature_score[x_median$Treatment == "Untreated"]), 
	   pch = 21, 
	   bg = ifelse(x_median$Tumor_Model %in% models_above_median, "#000000", "#ffffff"), 
	   col = ifelse(x_median$Treatment == "Untreated", "#000000", "#D55E00"), 
	   lwd = 0.5)
for (model_i in levels(x_median$Tumor_Model)) {
	lines(x = c(1, 2), 
		  y = c(signature_score[x_median$Tumor_Model == model_i & x_median$Treatment == "Untreated"], 
		  	  signature_score[x_median$Tumor_Model == model_i & x_median$Treatment == "anti-PD1 + anti-CTLA4"]) - median(signature_score[x_median$Treatment == "Untreated"]), 
		  lwd = 0.5)
}
dev.off()