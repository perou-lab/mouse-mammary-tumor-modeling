rm(list = ls())

library(devtools)
library(glmnet)
load_all("~/lab/Perou-Lab-Modules")

bassez <- readRDS(file = "./data/preprocessed/bassez/human_bassez_genes_norm.RDS")

gene_list_human <- read.table(file = "./results/biomarker/io/gene_list_human.txt")[, 1]

pred_bassez <- apply(X = log2(assay(bassez)[intersect(gene_list_human, row.names(bassez)), ] + 1), MARGIN = 2, FUN = median)

plot_roc <- function(roc, file, main) {
	pdf(file = file,  width = 1.5, height = 1.7, pointsize = 6)
	par(mar = c(1.8, 2.75, 1.7, 0.25)+0.1, mgp = c(1.5, 0.5, 0), lwd = 0.5, pty = "s", lheight = 0.75)
	plot(x = NA, y = NA, 
		 xlim = c(1, 0), ylim = c(0, 1), 
		 xlab = "", ylab = "", 
		 main = "", 
		 axes = FALSE)
	box(lwd = 0.5)
	axis(side = 1, tck = -0.025, lwd = 0.5)
	axis(side = 2, tck = -0.025, lwd = 0.5, las = 1)
	par(mgp = c(1.5, 0.5, 0))
	title(xlab = "Specificity")
	par(mgp = c(2, 0.5, 0))
	title(ylab = "Sensitivity")
	par(mgp = c(6, 4, 0))
	title(main = main)
	lines(x = c(1, 0), y = c(0, 1), lwd = 0.5, lty = "dashed")
	lines(x = roc$specificities, 
		  y = roc$sensitivities, 
		  lwd = 1.5)
	text(x = 0, y = 0, paste("AUC =", sprintf(fmt = "%.2f", as.numeric(roc$auc))), adj = c(1, 0))
	dev.off()
	
}

roc_bassez_pre <- pROC::roc(response = factor(bassez$expander[bassez$on_treatment == 0], levels = c("non-expander", "expander")), 
							predictor = pred_bassez[bassez$on_treatment == 0])
plot_roc(roc = roc_bassez_pre, 
		 file = "./plots/4F_biomarker_io_signature_bassez_ROC_pre.pdf", 
		 main = "Bassez et al. (2021)\nPre-treatment pseudobulk\n")

roc_bassez_on <- pROC::roc(response = factor(bassez$expander[bassez$on_treatment == 1], levels = c("non-expander", "expander")), 
						   predictor = pred_bassez[bassez$on_treatment == 1])
plot_roc(roc = roc_bassez_on, 
		 file = "./plots/4G_biomarker_io_signature_bassez_ROC_on.pdf", 
		 main = "Bassez et al. (2021)\nOn-treatment pseudobulk\n")
