rm(list = ls())

load(file = "./results/elastic_net/untreated/mouse/fit_final.RData")

library(glmnet)
library(survival)
library(SummarizedExperiment)
library(devtools)
load_all("~/lab/Perou-Lab-Modules")

x_unc337 <- readRDS(file = "./data/preprocessed/unc337/human_unc337_modules.RDS")
norm_except_zero <- function(x) {
	if (all(is.na(x))) {
		return (rep(0, length(x)))
	}
	if (all(x == 0)) {
		return(x)
	}
	return(scale(x))
}
modules_unc337 <- x_unc337; assay(modules_unc337, withDimnames = FALSE) <- apply(X = assay(modules_unc337), MARGIN = 1, FUN = norm_except_zero, simplify = FALSE) |> as.data.frame(check.names = FALSE) |> t()
modules_unc337 <- SummarizedExperiment(assays = assay(modules_unc337), rowData = rowData(modules_unc337), colData = colData(modules_unc337))
prediction_unc337 <- predict(object = fit_final, newx = t(assay(modules_unc337)), s = lambdas[best_alpha_lambda[2]])[, 1]


df_unc337 <- data.frame(pred = prediction_unc337, 
						time = modules_unc337$RFS_Months / 12, 
						event = modules_unc337$RFS_Event)
df_unc337$event[df_unc337$time > 10] <- 0
df_unc337$time[df_unc337$time > 10] <- 10

cindex_all <- Cindex(pred = -prediction_unc337, 
					 y = Surv(time = df_unc337$time, 
					 		 event = df_unc337$event))

df <- df_unc337
tertile_group <- rowSums(sapply(X = quantile(df$pred, c(1/3, 2/3), ), FUN = function(qi) df$pred > qi))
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

pdf(file = "./plots/2E_elasticnet_performance_human_unc337.pdf", width = 2, height = 2, pointsize = 6)
par(mar = c(3.25, 3.25, 1.5, 1) + 0.1, mgp = c(2.25, 0.75, 0), xpd = TRUE)
plot(x = NA, y = NA, xlim = c(0, 10), ylim = c(0, 1), xlab = "Time (years)", ylab = "Recurrence-free survival", main = "UNC-337 (n = 255)", 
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
