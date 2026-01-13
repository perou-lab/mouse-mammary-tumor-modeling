rm(list = ls())

library(glmnet)
library(survival)
library(SummarizedExperiment)
library(devtools)
load_all("~/lab/Perou-Lab-Modules")

x_scanb <- readRDS(file = "./data/preprocessed/scanb/human_scanb_modules_prognostic.RDS")
# x_scanb_noprognostic <- readRDS(file = "./data/preprocessed/scanb/human_scanb_modules.RDS")

prognostic_models <- c("Prosigna" = "ROR_P_Model_JCO.2009_PMID.19204204", 
					   "OncotypeDX" = "GHI_RS_Model_NEJM.2004_PMID.15591335", 
					   "Mammaprint" = "Pcorr_NKI70_Good_Correlation_Nature.2002_PMID.11823860")

plot_module_scanb <- function(row.name, module_name, file_name, flip_pred) {
	prediction_scanb <- unlist(assay(x_scanb)[row.name, ])
	
	df_scanb <- data.frame(pred = ifelse(flip_pred, -1, 1) * prediction_scanb, 
						   time = x_scanb$RFi_days / 365.25, 
						   event = x_scanb$RFi_event)
	df_scanb$event[df_scanb$time > 10] <- 0
	df_scanb$time[df_scanb$time > 10] <- 10
	
	cindex_all <- Cindex(pred = -1 * ifelse(flip_pred, -1, 1) * prediction_scanb, 
						 y = Surv(time = df_scanb$time, 
						 		 event = df_scanb$event))
	
	df <- df_scanb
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
	
	pdf(file = file_name, width = 2, height = 2, pointsize = 6)
	par(mar = c(3.25, 3.25, 2.5, 1) + 0.1, mgp = c(2.25, 0.75, 0), xpd = TRUE)
	plot(x = NA, y = NA, xlim = c(0, 10), ylim = c(0.475, 1), xlab = "Time (years)", ylab = "Recurrence-free survival", main = paste0("SCAN-B (n = 6329)\n", module_name), 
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
	
}


plot_module_scanb(row.name = prognostic_models[1], module_name = names(prognostic_models)[1], file_name = "./plots/2G_prognostic_models_scanb_prosigna.pdf", flip_pred = TRUE)
plot_module_scanb(row.name = prognostic_models[2], module_name = names(prognostic_models)[2], file_name = "./plots/2H_prognostic_models_scanb_oncotype.pdf", flip_pred = TRUE)
plot_module_scanb(row.name = prognostic_models[3], module_name = names(prognostic_models)[3], file_name = "./plots/2I_prognostic_models_scanb_mammaprint.pdf", flip_pred = FALSE)
