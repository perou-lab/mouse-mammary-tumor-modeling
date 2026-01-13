rm(list = ls())

library(devtools)
library(glmnet)
load_all("~/lab/Perou-Lab-Modules")

load(file = "./results/elastic_net/io/untreated/fit_final.RData")

bassez <- readRDS(file = "./data/preprocessed/bassez/human_bassez_modules.RDS")

norm_except_zero <- function(x) {
	if (all(is.na(x))) {
		return (rep(0, length(x)))
	}
	if (all(x == 0)) {
		return(x)
	}
	return(scale(x))
}
full_set_norm <- bassez; assay(full_set_norm, withDimnames = FALSE) <- apply(X = assay(full_set_norm), MARGIN = 1, FUN = norm_except_zero, simplify = FALSE) |> as.data.frame(check.names = FALSE) |> t()
full_set_norm <- SummarizedExperiment(assays = assay(full_set_norm), rowData = rowData(full_set_norm), colData = colData(full_set_norm))
pred_bassez <- predict(object = fit_final, newx = t(assay(full_set_norm)), s = lambdas[best_alpha_lambda[2]])[, 1]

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
		 file = "./plots/elasticnet_prediction_io_untreated_bassez_ROC_pre.pdf", 
		 main = "Bassez et al. (2021)\nPre-treatment pseudobulk\n")

roc_bassez_on <- pROC::roc(response = factor(bassez$expander[bassez$on_treatment == 1], levels = c("non-expander", "expander")), 
						   predictor = pred_bassez[bassez$on_treatment == 1])
plot_roc(roc = roc_bassez_on, 
		 file = "./plots/elasticnet_prediction_io_untreated_bassez_ROC_on.pdf", 
		 main = "Bassez et al. (2021)\nOn-treatment pseudobulk\n")
