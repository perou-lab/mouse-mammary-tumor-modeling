rm(list = ls())

load(file = "./results/elastic_net/chemo/untreated/fit_final.RData")

library(glmnet)
library(survival)
library(SummarizedExperiment)
library(devtools)
load_all("~/lab/Perou-Lab-Modules")

x_calgb40603 <- readRDS(file = "./data/preprocessed/calgb40603/human_calgb40603_modules.RDS")
norm_except_zero <- function(x) {
	if (all(is.na(x))) {
		return (rep(0, length(x)))
	}
	if (all(x == 0)) {
		return(x)
	}
	return(scale(x))
}
modules_calgb40603 <- x_calgb40603; assay(modules_calgb40603, withDimnames = FALSE) <- apply(X = assay(modules_calgb40603), MARGIN = 1, FUN = norm_except_zero, simplify = FALSE) |> as.data.frame(check.names = FALSE) |> t()
modules_calgb40603 <- SummarizedExperiment(assays = assay(modules_calgb40603), rowData = rowData(modules_calgb40603), colData = colData(modules_calgb40603))
prediction_calgb40603 <- predict(object = fit_final, newx = t(assay(modules_calgb40603)), s = lambdas[best_alpha_lambda[2]])[, 1]


df_calgb40603 <- data.frame(pred = prediction_calgb40603, 
					   time = modules_calgb40603$efs_time / 365.25, 
					   event = modules_calgb40603$efs_stat)
df_calgb40603$event[df_calgb40603$time > 10] <- 0
df_calgb40603$time[df_calgb40603$time > 10] <- 10


df <- df_calgb40603

cindex_all <- Cindex(pred = df$pred, 
					 y = Surv(time = df$time, 
					 		 event = df$event))

tertile_group <- rowSums(sapply(X = quantile(df$pred, c(1/3, 2/3)), FUN = function(qi) df$pred > qi))
tertile_group[tertile_group == 0] <- "low"
tertile_group[tertile_group == 1] <- "mid"
tertile_group[tertile_group == 2] <- "high"
tertile_group <- factor(tertile_group, levels = c("high", "mid", "low"))
df <- data.frame(pred = df$pred, 
				 group = tertile_group, 
				 time = df$time, 
				 event = df$event)
sfit_low <- survfit(formula = Surv(time, event) ~ 1, data = df[df$group == "low", ])
sfit_mid <- survfit(formula = Surv(time, event) ~ 1, data = df[df$group == "mid", ])
sfit_high <- survfit(formula = Surv(time, event) ~ 1, data = df[df$group == "high", ])

pdf(file = "./plots/chemo_untreated_elasticnet_performance_human_calgb40603.pdf", width = 2, height = 2, pointsize = 6)
par(mar = c(3.25, 3.25, 1.5, 1) + 0.1, mgp = c(2.25, 0.75, 0), xpd = TRUE)
plot(x = NA, y = NA, xlim = c(0, 10), ylim = c(0.475, 1), xlab = "Time (years)", ylab = "Event-free survival", main = paste0("CALGB40603 (n = ", nrow(df), ")"), 
	 axes = FALSE, xaxs = "i", yaxs = "i")
axis(side = 1, lwd = 0.5)
axis(side = 2, at = seq(0.5, 1, by = 0.1), las = 1, lwd = 0.5)
line_lwd <- 2
lines(x = c(0, sfit_low$time), y = c(1, sfit_low$surv), type = "s", col = "#e74c3c", lwd = line_lwd)
lines(x = c(0, sfit_mid$time), y = c(1, sfit_mid$surv), type = "s", col = "#7f7f7f", lwd = line_lwd)
lines(x = c(0, sfit_high$time), y = c(1, sfit_high$surv), type = "s", col = "#3498db", lwd = line_lwd)
legend("bottomleft", legend = c("high", "mid", "low"), lwd = 2, col = c("#3498db", "#7f7f7f", "#e74c3c"), bty = "n", seg.len = 1, title = "Tertile group")
text(x = 10, y = 0.5, paste("c =", round(cindex_all, 3)), adj = c(1, 0))
dev.off()




df$pcr <- modules_calgb40603$pcrax |> factor(levels = c("No", "Yes"))
df <- df[!is.na(df$pcr), ]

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

roc_bassez_pre <- pROC::roc(response = df$pcr, 
							predictor = df$pred)
plot_roc(roc = roc_bassez_pre, 
		 file = "./plots/chemo_untreated_elasticnet_performance_human_calgb40603_roc.pdf", 
		 main = "CALGB40603")