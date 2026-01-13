rm(list = ls())

library(devtools)
library(glmnet)
library(survival)
library(survminer)
load_all("~/lab/Perou-Lab-Modules")

load(file = "./results/elastic_net/io/untreated/fit_final.RData")

gide <- readRDS(file = "./data/preprocessed/gide/human_gide_modules.RDS")

norm_except_zero <- function(x) {
	if (all(is.na(x))) {
		return (rep(0, length(x)))
	}
	if (all(x == 0)) {
		return(x)
	}
	return(scale(x))
}
full_set_norm <- gide; assay(full_set_norm, withDimnames = FALSE) <- apply(X = assay(full_set_norm), MARGIN = 1, FUN = norm_except_zero, simplify = FALSE) |> as.data.frame(check.names = FALSE) |> t()
full_set_norm <- SummarizedExperiment(assays = assay(full_set_norm), rowData = rowData(full_set_norm), colData = colData(full_set_norm))
pred_gide <- predict(object = fit_final, newx = t(assay(full_set_norm)), s = lambdas[best_alpha_lambda[2]])[, 1]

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

roc_gide_pre <- pROC::roc(response = factor(gide$RECIST[gide$`PRE/EDT` == "PRE"] %in% c("PR", "CR"), levels = c(FALSE, TRUE)), 
						  predictor = pred_gide[gide$`PRE/EDT` == "PRE"])
plot_roc(roc = roc_gide_pre, 
		 file = "./plots/elasticnet_prediction_io_untreated_gide_ROC_pre.pdf", 
		 main = "Gide et al. (2021)\nPre-treatment\n")

roc_gide_post <- pROC::roc(response = factor(gide$RECIST[gide$`PRE/EDT` == "EDT"] %in% c("PR", "CR"), levels = c(FALSE, TRUE)), 
						   predictor = pred_gide[gide$`PRE/EDT` == "EDT"])
plot_roc(roc = roc_gide_post, 
		 file = "./plots/elasticnet_prediction_io_untreated_gide_ROC_post.pdf", 
		 main = "Gide et al. (2021)\nPost-treatment\n")

# Survival

plot_survival_io <- function(treatment_group, 
							 file, 
							 main) {
	
	median_group <- rowSums(sapply(X = quantile(pred_gide[gide$`PRE/EDT` == treatment_group], 1/2), FUN = function(qi) pred_gide[gide$`PRE/EDT` == treatment_group] > qi))
	median_group[median_group == 0] <- "low"
	median_group[median_group == 1] <- "high"
	median_group <- factor(median_group, levels = c("high", "low"))
	df <- data.frame(pred = pred_gide[gide$`PRE/EDT` == treatment_group], 
					 group = median_group, 
					 time = gide$PFS_Days[gide$`PRE/EDT` == treatment_group] / 365.25, 
					 event = gide$PFS_Event[gide$`PRE/EDT` == treatment_group])
	sfit_low <- do.call(survfit, list(formula = Surv(time, event) ~ 1, data = df[df$group == "low", ]))
	sfit_high <- do.call(survfit, list(formula = Surv(time, event) ~ 1, data = df[df$group == "high", ]))
	sfit_all <- do.call(survfit, list(formula = Surv(time, event) ~ group, data = df))
	
	pdf(file = file, width = 1.7, height = 1.7, pointsize = 6)
	par(mar = c(3.25, 3.25, 2.75, 1) + 0.1, mgp = c(2.25, 0.75, 0), xpd = TRUE)
	plot(x = NA, y = NA, xlim = c(0, 5), ylim = c(0, 1), xlab = "Time (years)", ylab = "Progression-free survival", main = main, 
		 axes = FALSE, xaxs = "i", yaxs = "i")
	axis(side = 1, lwd = 0.5)
	axis(side = 2, las = 1, lwd = 0.5)
	line_lwd <- 1
	lines(x = c(0, sfit_low$time), y = c(1, sfit_low$surv), type = "s", col = "#e74c3c", lwd = line_lwd)
	for (i in seq_along(sfit_low$time)) {
		if (sfit_low$n.censor[i] > 0) {
			lines(x = sfit_low$time[i] * c(1, 1), 
				  y = sfit_low$surv[i] * c(1, 1) + c(-1, 1) * 0.015, 
				  col = "#e74c3c", lwd = line_lwd)
		}
	}
	lines(x = c(0, sfit_high$time), y = c(1, sfit_high$surv), type = "s", col = "#3498db", lwd = line_lwd)
	for (i in seq_along(sfit_high$time)) {
		if (sfit_high$n.censor[i] > 0) {
			lines(x = sfit_high$time[i] * c(1, 1), 
				  y = sfit_high$surv[i] * c(1, 1) + c(-1, 1) * 0.015, 
				  col = "#3498db", lwd = line_lwd)
		}
	}
	legend("topright", legend = c("high", "low"), lwd = 2, col = c("#3498db", "#e74c3c"), bty = "n", seg.len = 1)
	text(x = 5, y = 0.05, paste("p =", round(do.call(surv_pvalue, list(sfit_all))$pval, 3)), adj = c(1, 0))
	dev.off()
	
}

plot_survival_io(treatment_group = "PRE", 
				 file = "./plots/elasticnet_prediction_io_untreated_gide_surv_pre.pdf", 
				 main = "Gide et al. (2021)\nPre-treatment")

plot_survival_io(treatment_group = "EDT", 
				 file = "./plots/elasticnet_prediction_io_untreated_gide_surv_post.pdf", 
				 main = "Gide et al. (2021)\nPost-treatment")
