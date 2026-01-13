rm(list = ls())

library(devtools)
load_all("~/lab/Perou-Lab-Modules")

load(file = "./results/elastic_net/io/untreated/fit_final.RData")

x_median <- readRDS(file = "./data/preprocessed/mouse/mouse_median_aPD1_aCTLA4_ensembl_norm.RDS")
x_median_modules <- calculate_modules(x = assay(x_median), input_species = "mouse", include_single_genes = FALSE, include_unpublished = FALSE, include_prognostic = FALSE)
x_median_modules_se <- SummarizedExperiment(assays = x_median_modules, colData = colData(x_median))

norm_except_zero <- function(x) {
	if (all(is.na(x))) {
		return (rep(0, length(x)))
	}
	if (all(x == 0)) {
		return(x)
	}
	return(scale(x))
}
full_set_norm <- x_median_modules_se; assay(full_set_norm, withDimnames = FALSE) <- apply(X = assay(full_set_norm), MARGIN = 1, FUN = norm_except_zero, simplify = FALSE) |> as.data.frame(check.names = FALSE) |> t()
full_set_norm <- SummarizedExperiment(assays = assay(full_set_norm), rowData = rowData(full_set_norm), colData = colData(full_set_norm))
pred_median <- predict(object = fit_final, newx = t(assay(full_set_norm)), s = lambdas[best_alpha_lambda[2]])[, 1]

pred_median <- pred_median[colData(full_set_norm)$Treatment == "Untreated"]
full_set_norm <- full_set_norm[, colData(full_set_norm)$Treatment == "Untreated"]


predicted_median_untreated <- sort(setNames(object = pred_median, nm = as.character(colData(full_set_norm)$Tumor_Model)))
predicted_median_untreated <- predicted_median_untreated - median(predicted_median_untreated)
predicted_median_untreated <- scale(predicted_median_untreated, center = FALSE)
predicted_median_untreated <- predicted_median_untreated[, 1]

saveRDS(object = predicted_median_untreated, file = "./results/elastic_net/io/untreated/prediction_untreated.RDS")

pdf(file = "./plots/io_elasticnet_prediction_io_untreated.pdf", width = 2, height = 2.5, pointsize = 6)
par(mar = c(6, 3.1, 1, 0), mgp = c(1.5, 0.6, 0), lheight = 0.75)
plot(x = NA, y = NA, xlim = c(1, length(predicted_median_untreated)) + 0.25*c(1, -1), ylim = max(abs(range(pretty(predicted_median_untreated))))*c(-1, 1), lwd = 0.5,
	 axes = FALSE,
	 xlab = "", 
	 ylab = "Predicted sensitivity", 
	 yaxs = "i")
axis_ticks = axis(1, 1:length(predicted_median_untreated), labels = rep("", length(predicted_median_untreated)), las = 2, lwd = 0.5, tck = -0.015)
for (i in axis_ticks) axis(side = 1, at = i, labels = names(predicted_median_untreated)[i], las = 2, lwd = 0.5, tck = -0.015)
axis(side = 2, las = 1, lwd = 0.5)
abline(h = 0, lty = "dashed", lwd = 0.5)
abline(v = 12.5, lty = "dashed", lwd = 0.5)
points(x = 1:length(predicted_median_untreated), y = predicted_median_untreated, pch = 16)
dev.off()
