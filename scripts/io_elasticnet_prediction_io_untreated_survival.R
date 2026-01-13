rm(list = ls())

library(glmnet)
library(survival)
source(file = "./scripts/0_load_survival.R")

x_median <- readRDS(file = "./data/preprocessed/mouse/mouse_median_aPD1_aCTLA4_ensembl_norm.RDS")
x_median <- x_median[, colData(x_median)$Treatment == "Untreated"]

predicted_median_untreated <- readRDS(file = "./results/elastic_net/io/untreated/prediction_untreated.RDS")

models_above_median <- names(predicted_median_untreated)[predicted_median_untreated > 0]
models_below_median <- setdiff(names(predicted_median_untreated), models_above_median)


df_score <- data.frame(time = df_survival$Time[df_survival$Treatment %in% c("Untreated", "anti-PD1 + anti-CTLA4") & df_survival$Tumor_Model %in% names(predicted_median_untreated)],
					   event = df_survival$Event[df_survival$Treatment %in% c("Untreated", "anti-PD1 + anti-CTLA4") & df_survival$Tumor_Model %in% names(predicted_median_untreated)],
					   treatment = df_survival$Treatment[df_survival$Treatment %in% c("Untreated", "anti-PD1 + anti-CTLA4") & df_survival$Tumor_Model %in% names(predicted_median_untreated)],
					   tumor_model = df_survival$Tumor_Model[df_survival$Treatment %in% c("Untreated", "anti-PD1 + anti-CTLA4") & df_survival$Tumor_Model %in% names(predicted_median_untreated)])

df_score$score_group <- ifelse(df_score$tumor_model %in% models_above_median, "above median", "below median") |> factor(levels = c("above median", "below median"))

sfit_untreated_above <- survfit(formula = Surv(time, event) ~ 1, data = df_score[df_score$treatment == "Untreated" & df_score$score_group == "above median", ])
sfit_treated_above <- survfit(formula = Surv(time, event) ~ 1, data = df_score[df_score$treatment == "anti-PD1 + anti-CTLA4" & df_score$score_group == "above median", ])
sfit_untreated_below <- survfit(formula = Surv(time, event) ~ 1, data = df_score[df_score$treatment == "Untreated" & df_score$score_group == "below median", ])
sfit_treated_below <- survfit(formula = Surv(time, event) ~ 1, data = df_score[df_score$treatment == "anti-PD1 + anti-CTLA4" & df_score$score_group == "below median", ])


sfit_untreated <- sfit_untreated_below
sfit_treated <- sfit_treated_below

pdf(file = "./plots/io_elasticnet_prediction_io_untreated_belowmedian.pdf", width = 1.7, height = 1.5, pointsize = 6)
par(mar = c(3, 3, 1, 1), mgp = c(2, 0.5, 0), xpd = TRUE)
plot(x = NA, y = NA, xlim = c(0, range(pretty(df_score$time))[2]), ylim = c(0, 1), xlab = "Time (days)", ylab = "Endpoint-free survival", las = 1, axes = FALSE, xaxs = "i", yaxs = "i", 
	 main = "")
axis(side = 1, tck = -0.025, lwd = 0.5)
axis(side = 2, tck = -0.025, lwd = 0.5, las = 1)
lines(x = c(0, sfit_untreated$time), y = c(1, sfit_untreated$surv), type = "s", col = "#000000", lwd = 1)
for (i in seq_along(sfit_untreated$time)) {
	if (sfit_untreated$n.censor[i] > 0) {
		lines(x = sfit_untreated$time[i] * c(1, 1), 
			  y = sfit_untreated$surv[i] * c(1, 1) + c(-1, 1) * 0.015, 
			  col = "#000000", lwd = 1)
	}
}
lines(x = c(0, sfit_treated$time), y = c(1, sfit_treated$surv), type = "s", col = "#D55E00", lwd = 1)
for (i in seq_along(sfit_treated$time)) {
	if (sfit_treated$n.censor[i] > 0) {
		lines(x = sfit_treated$time[i] * c(1, 1), 
			  y = sfit_treated$surv[i] * c(1, 1) + c(-1, 1) * 0.015, 
			  col = "#D55E00", lwd = 1)
	}
}
legend("topright", legend = c("Untreated", "anti\u00adPD1 + anti\u00adCTLA4"), lwd = 1, col = c("#000000", "#D55E00"), bty = "n", seg.len = 0.5)
dev.off()

sfit_untreated <- sfit_untreated_above
sfit_treated <- sfit_treated_above

pdf(file = "./plots/io_elasticnet_prediction_io_untreated_abovemedian.pdf", width = 1.7, height = 1.5, pointsize = 6)
par(mar = c(3, 3, 1, 1), mgp = c(2, 0.5, 0), xpd = TRUE)
plot(x = NA, y = NA, xlim = c(0, range(pretty(df_score$time))[2]), ylim = c(0, 1), xlab = "Time (days)", ylab = "Endpoint-free survival", las = 1, axes = FALSE, xaxs = "i", yaxs = "i", 
	 main = "")
axis(side = 1, tck = -0.025, lwd = 0.5)
axis(side = 2, tck = -0.025, lwd = 0.5, las = 1)
lines(x = c(0, sfit_untreated$time), y = c(1, sfit_untreated$surv), type = "s", col = "#000000", lwd = 1)
for (i in seq_along(sfit_untreated$time)) {
	if (sfit_untreated$n.censor[i] > 0) {
		lines(x = sfit_untreated$time[i] * c(1, 1), 
			  y = sfit_untreated$surv[i] * c(1, 1) + c(-1, 1) * 0.015, 
			  col = "#000000", lwd = 1)
	}
}
lines(x = c(0, sfit_treated$time), y = c(1, sfit_treated$surv), type = "s", col = "#D55E00", lwd = 1)
for (i in seq_along(sfit_treated$time)) {
	if (sfit_treated$n.censor[i] > 0) {
		lines(x = sfit_treated$time[i] * c(1, 1), 
			  y = sfit_treated$surv[i] * c(1, 1) + c(-1, 1) * 0.015, 
			  col = "#D55E00", lwd = 1)
	}
}
legend("topright", legend = c("Untreated", "anti\u00adPD1 + anti\u00adCTLA4"), lwd = 1, col = c("#000000", "#D55E00"), bty = "n", seg.len = 0.5)
dev.off()

