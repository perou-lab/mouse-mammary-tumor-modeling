rm(list = ls())

load(file = "./results/elastic_net/chemo/untreated/fit_final.RData")

library(glmnet)
library(survival)
library(SummarizedExperiment)
library(devtools)
load_all("~/lab/Perou-Lab-Modules")

x_scanb <- readRDS(file = "./data/preprocessed/scanb/human_scanb_modules.RDS")
norm_except_zero <- function(x) {
	if (all(is.na(x))) {
		return (rep(0, length(x)))
	}
	if (all(x == 0)) {
		return(x)
	}
	return(scale(x))
}
modules_scanb <- x_scanb; assay(modules_scanb, withDimnames = FALSE) <- apply(X = assay(modules_scanb), MARGIN = 1, FUN = norm_except_zero, simplify = FALSE) |> as.data.frame(check.names = FALSE) |> t()
modules_scanb <- SummarizedExperiment(assays = assay(modules_scanb), rowData = rowData(modules_scanb), colData = colData(modules_scanb))
prediction_scanb <- predict(object = fit_final, newx = t(assay(modules_scanb)), s = lambdas[best_alpha_lambda[2]])[, 1]


df_scanb <- data.frame(pred = prediction_scanb, 
					   time = modules_scanb$RFi_days / 365.25, 
					   event = modules_scanb$RFi_event)
df_scanb$event[df_scanb$time > 10] <- 0
df_scanb$time[df_scanb$time > 10] <- 10


df <- df_scanb[grep(pattern = "Chemo", x = modules_scanb$TreatGroup), ]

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

pdf(file = "./plots/chemo_untreated_elasticnet_performance_human_scanb.pdf", width = 2, height = 2, pointsize = 6)
par(mar = c(3.25, 3.25, 1.5, 1) + 0.1, mgp = c(2.25, 0.75, 0), xpd = TRUE)
plot(x = NA, y = NA, xlim = c(0, 10), ylim = c(0.475, 1), xlab = "Time (years)", ylab = "Recurrence-free survival", main = paste0("SCAN-B (n = ", nrow(df), ")"), 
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


clinical_group <- modules_scanb$clinical_group == "HR+/Her2-"
c_erpr <- Cindex(pred = -prediction_scanb[clinical_group], 
				 y = Surv(time = modules_scanb$RFi_days[clinical_group], 
				 		 event = modules_scanb$RFi_event[clinical_group]))
clinical_group <- modules_scanb$clinical_group == "Her2+"
c_her2 <- Cindex(pred = -prediction_scanb[clinical_group], 
				 y = Surv(time = modules_scanb$RFi_days[clinical_group], 
				 		 event = modules_scanb$RFi_event[clinical_group]))
clinical_group <- modules_scanb$clinical_group == "TNBC"
c_tnbc <- Cindex(pred = -prediction_scanb[clinical_group], 
				 y = Surv(time = modules_scanb$RFi_days[clinical_group], 
				 		 event = modules_scanb$RFi_event[clinical_group]))

elasticnet_results <- c("all" = cindex_all,
						"HR+/Her2-" = c_erpr, 
						"Her2+" = c_her2, 
						"TNBC" = c_tnbc)
saveRDS(object = elasticnet_results, file = "./results/elastic_net/chemo/untreated/scanb_performance.RDS")
