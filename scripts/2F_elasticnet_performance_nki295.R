rm(list = ls())

load(file = "./results/elastic_net/untreated/mouse/fit_final.RData")

library(glmnet)
library(survival)
library(SummarizedExperiment)
library(devtools)
load_all("~/lab/Perou-Lab-Modules")

x_nki295 <- readRDS(file = "./data/preprocessed/nki295/human_nki295_modules.RDS")
norm_except_zero <- function(x) {
	if (all(is.na(x))) {
		return (rep(0, length(x)))
	}
	if (all(x == 0)) {
		return(x)
	}
	return(scale(x))
}
modules_nki295 <- x_nki295; assay(modules_nki295, withDimnames = FALSE) <- apply(X = assay(modules_nki295), MARGIN = 1, FUN = norm_except_zero, simplify = FALSE) |> as.data.frame(check.names = FALSE) |> t()
modules_nki295 <- SummarizedExperiment(assays = assay(modules_nki295), rowData = rowData(modules_nki295), colData = colData(modules_nki295))
prediction_nki295 <- predict(object = fit_final, newx = t(assay(modules_nki295)), s = lambdas[best_alpha_lambda[2]])[, 1]


df_nki295 <- data.frame(pred = prediction_nki295, 
						time = modules_nki295$RFS_years, 
						event = modules_nki295$RFS_event)
df_nki295$event[df_nki295$time > 10] <- 0
df_nki295$time[df_nki295$time > 10] <- 10

cindex_all <- Cindex(pred = -prediction_nki295, 
					 y = Surv(time = df_nki295$time, 
					 		 event = df_nki295$event))

df <- df_nki295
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

pdf(file = "./plots/2F_elasticnet_performance_human_nki295.pdf", width = 2, height = 2, pointsize = 6)
par(mar = c(3.25, 3.25, 1.5, 1) + 0.1, mgp = c(2.25, 0.75, 0), xpd = TRUE)
plot(x = NA, y = NA, xlim = c(0, 10), ylim = c(0, 1), xlab = "Time (years)", ylab = "Recurrence-free survival", main = "NKI-295 (n = 295)", 
	 axes = FALSE, xaxs = "i", yaxs = "i")
axis(side = 1, lwd = 0.5)
axis(side = 2, las = 1, lwd = 0.5)
line_lwd <- 2
lines(x = c(0, sfit_low$time), y = c(1, sfit_low$surv), type = "s", col = "#e74c3c", lwd = line_lwd)
lines(x = c(0, sfit_mid$time), y = c(1, sfit_mid$surv), type = "s", col = "#7f7f7f", lwd = line_lwd)
lines(x = c(0, sfit_high$time), y = c(1, sfit_high$surv), type = "s", col = "#3498db", lwd = line_lwd)
legend("bottomleft", legend = c("high", "mid", "low"), lwd = 2, col = c("#3498db", "#7f7f7f", "#e74c3c"), bty = "n", seg.len = 1, title = "Tertile group")
text(x = 10, y = 0.05, paste("c =", round(cindex_all, 3)), adj = c(1, 0))
dev.off()
