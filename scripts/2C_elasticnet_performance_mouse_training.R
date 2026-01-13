rm(list = ls())

load(file = "./results/elastic_net/untreated/mouse/fit_final.RData")

library(glmnet)
library(survival)
library(SummarizedExperiment)
library(devtools)
load_all("~/lab/Perou-Lab-Modules")

source("./scripts/0_load_survival.R")

x_median <- readRDS(file = "./data/preprocessed/mouse/mouse_median_untreated_modules.RDS")
norm_except_zero <- function(x) {
	if (all(is.na(x))) {
		return (rep(0, length(x)))
	}
	if (all(x == 0)) {
		return(x)
	}
	return(scale(x))
}
full_set_norm <- x_median; assay(full_set_norm, withDimnames = FALSE) <- apply(X = assay(full_set_norm), MARGIN = 1, FUN = norm_except_zero, simplify = FALSE) |> as.data.frame(check.names = FALSE) |> t()
full_set_norm <- SummarizedExperiment(assays = assay(full_set_norm), rowData = rowData(full_set_norm), colData = colData(full_set_norm))
pred_median <- predict(object = fit_final, newx = t(assay(full_set_norm)), s = lambdas[best_alpha_lambda[2]])[, 1]

tertile_group <- rowSums(sapply(X = quantile(pred_median, c(1/3, 2/3)), FUN = function(qi) pred_median > qi))
tertile_group[tertile_group == 0] <- "low"
tertile_group[tertile_group == 1] <- "mid"
tertile_group[tertile_group == 2] <- "high"
tertile_group <- factor(tertile_group, levels = c("high", "mid", "low"))
df <- data.frame(pred = pred_median,
				 group = tertile_group,
				 time = colData(full_set_norm)$Time)
sfit_low <- survfit(formula = Surv(time) ~ 1, data = df[df$group == "low", ])
sfit_mid <- survfit(formula = Surv(time) ~ 1, data = df[df$group == "mid", ])
sfit_high <- survfit(formula = Surv(time) ~ 1, data = df[df$group == "high", ])
cindex_training <- Cindex(pred = -pred_median, 
						  y = Surv(time = colData(full_set_norm)$Time))

pdf(file = "./plots/2C_elasticnet_performance_mouse_training.pdf", width = 2, height = 2, pointsize = 6)
par(mar = c(3.25, 3.25, 1.5, 1) + 0.1, mgp = c(2.25, 0.75, 0), xpd = TRUE)
plot(x = NA, y = NA, xlim = c(0, 50), ylim = c(0, 1), xlab = "Time (days)", ylab = "Endpoint-free survival", main = "full mouse training set", 
	 axes = FALSE, xaxs = "i", yaxs = "i")
axis(side = 1, lwd = 0.5)
axis(side = 2, las = 1, lwd = 0.5)
lines(x = c(0, sfit_low$time), y = c(1, sfit_low$surv), type = "s", col = "#e74c3c", lwd = 2)
lines(x = c(0, sfit_mid$time), y = c(1, sfit_mid$surv), type = "s", col = "#7f7f7f", lwd = 2)
lines(x = c(0, sfit_high$time), y = c(1, sfit_high$surv), type = "s", col = "#3498db", lwd = 2)
legend("topright", legend = c("high", "mid", "low"), lwd = 2, col = c("#3498db", "#7f7f7f", "#e74c3c"), bty = "n", seg.len = 1)
text(x = 50, y = 0.5, paste("c =", round(cindex_training, 3)), adj = c(1, 1))
dev.off()
