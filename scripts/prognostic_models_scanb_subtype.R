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

clinical_group_name <- c("HR+/Her2-" = "1_HRposHER2neg", "Her2+" = "2_HER2pos", "TNBC" = "3_TNBC")

plot_module_scanb <- function(row.name, module_name, file_name, flip_pred, clinical_group) {
	prediction_scanb <- unlist(assay(x_scanb)[row.name, ])
	
	df_scanb <- data.frame(pred = ifelse(flip_pred, -1, 1) * prediction_scanb, 
						   clinical_subtype = factor(x_scanb$clinical_group, levels = c("HR+/Her2-", "Her2+", "TNBC")), 
						   time = x_scanb$RFi_days / 365.25, 
						   event = x_scanb$RFi_event)
	df_scanb$event[df_scanb$time > 10] <- 0
	df_scanb$time[df_scanb$time > 10] <- 10
	

	
	df <- df_scanb[df_scanb$clinical_subtype == clinical_group, ]
	cindex_plot <- Cindex(pred = -df$pred, 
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
	
	pdf(file = file_name, width = 1.75, height = 1.75, pointsize = 6)
	par(mar = c(3.25, 3.25, 2.5, 1) + 0.1, mgp = c(2.25, 0.75, 0), xpd = TRUE)
	plot(x = NA, y = NA, xlim = c(0, 10), ylim = c(0.475, 1), xlab = "Time (years)", ylab = "Recurrence-free survival", main = paste0(clinical_group," (n = ", nrow(df), ")\n", module_name), 
		 axes = FALSE, xaxs = "i", yaxs = "i")
	axis(side = 1, lwd = 0.5)
	axis(side = 2, at = seq(0.5, 1, by = 0.1), las = 1, lwd = 0.5)
	line_lwd <- 2
	lines(x = c(0, sfit_low$time), y = c(1, sfit_low$surv), type = "s", col = "#e74c3c", lwd = line_lwd)
	lines(x = c(0, sfit_mid$time), y = c(1, sfit_mid$surv), type = "s", col = "#7f7f7f", lwd = line_lwd)
	lines(x = c(0, sfit_high$time), y = c(1, sfit_high$surv), type = "s", col = "#3498db", lwd = line_lwd)
	legend("bottomleft", legend = c("high", "mid", "low"), lwd = 2, col = c("#3498db", "#7f7f7f", "#e74c3c"), bty = "n", seg.len = 1, title = "Tertile group")
	text(x = 10, y = 0.5, paste("c =", sprintf("%.3f", round(cindex_plot, 3))), adj = c(1, 0))
	dev.off()
	
}


for (i_prognostic_model in 1:3) {
	
	for (i_clinical_group in 1:3) {
		
		plot_module_scanb(row.name = prognostic_models[i_prognostic_model], 
						  module_name = names(prognostic_models)[i_prognostic_model], 
						  file_name = paste0("./plots/prognostic_models_scanb_", 
						  				   names(prognostic_models)[i_prognostic_model], 
						  				   "_", 
						  				   clinical_group_name[i_clinical_group], 
						  				   ".pdf"), 
						  flip_pred = (i_prognostic_model != 3), 
						  clinical_group = names(clinical_group_name)[i_clinical_group])
		
	}
	
}
