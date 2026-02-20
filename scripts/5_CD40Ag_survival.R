rm(list = ls())

library(glmnet)
library(survival)
library(survminer)

source(file = "./scripts/0_load_survival.R")

cmap <- c("Untreated" = "#000000", 
		  "anti-PD1 + anti-CTLA4" = "#E7298A", 
		  "CD40-Ag" = "#2980B9", 
		  "CD40-Ag + anti-PD1" = "#8E44AD")

cmap_labels <- c("Untreated" = "Untreated", 
				 "anti-PD1 + anti-CTLA4" = "anti-PD1 + anti-CTLA4", 
				 "CD40-Ag" = "CD40-Ag", 
				 "CD40-Ag + anti-PD1" = "anti-PD1 + CD40-Ag")

plot_cd40ag_survival <- function(df_survival, tumor_model, filename, xlim, cmap, cmap_labels) {
	df_survival <- df_survival[as.character(df_survival$Tumor_Model) == tumor_model, ]
	df_survival <- df_survival[as.character(df_survival$Treatment) %in% names(cmap), ]
	df_survival$Treatment <- droplevels(df_survival$Treatment)
	df_survival$Treatment <- factor(as.character(df_survival$Treatment), levels = names(cmap)[which(names(cmap) %in% as.character(df_survival$Treatment))])
	
	pdf(file = filename, width = 1.8, height = 1.5, pointsize = 6)
	par(mar = c(3, 3, 1, 1), mgp = c(2, 0.5, 0), xpd = TRUE)
	plot(x = NA, y = NA, xlim = xlim, ylim = c(0, 1), xlab = "Time (days)", ylab = "Endpoint-free survival", las = 1, axes = FALSE, xaxs = "i", yaxs = "i", 
		 main = tumor_model)
	axis(side = 1, tck = -0.025, lwd = 0.5)
	axis(side = 2, tck = -0.025, lwd = 0.5, las = 1)
	for (i_treatment in 1:nlevels(df_survival$Treatment)) {
		
		sfit <- survfit(formula = Surv(Time, Event) ~ 1, data = df_survival[df_survival$Treatment == levels(df_survival$Treatment)[i_treatment], ])
		lines(x = c(0, sfit$time), y = c(1, sfit$surv), type = "s", col = cmap[levels(df_survival$Treatment)[i_treatment]], lwd = 1)
		for (i in seq_along(sfit$time)) {
			if (sfit$n.censor[i] > 0) {
				lines(x = sfit$time[i] * c(1, 1), 
					  y = sfit$surv[i] * c(1, 1) + c(-1, 1) * 0.015, 
					  col = cmap[levels(df_survival$Treatment)[i_treatment]], lwd = 1)
			}
		}
		text(x = xlim[2], 
			 y = 1, 
			 labels = gsub(pattern = "-", replacement = "\u00ad", x = cmap_labels[levels(df_survival$Treatment)[i_treatment]]), 
			 col = cmap[levels(df_survival$Treatment)[i_treatment]], 
			 adj = c(1, (i_treatment) * 1.5))
	}
	
	dev.off()
	
	pvals <- do.call(what = pairwise_survdiff, args = list(formula = Surv(Time, Event) ~ Treatment, data = df_survival))
	return(pvals$p.value)
}

plot_cd40ag_survival(df_survival = df_survival, tumor_model = "KPB25L-UV", filename = "./plots/5A_KPB25L-UV_CD40Ag_survival.pdf", xlim = c(0, 120), cmap = cmap, cmap_labels = cmap_labels)
plot_cd40ag_survival(df_survival = df_survival, tumor_model = "T11-APOBEC", filename = "./plots/5B_T11-APOBEC_CD40Ag_survival.pdf", xlim = c(0, 120), cmap = cmap, cmap_labels = cmap_labels)
plot_cd40ag_survival(df_survival = df_survival, tumor_model = "2224", filename = "./plots/5C_2224_CD40Ag_survival.pdf", xlim = c(0, 40), cmap = cmap, cmap_labels = cmap_labels)
plot_cd40ag_survival(df_survival = df_survival, tumor_model = "2208", filename = "./plots/5D_2208_CD40Ag_survival.pdf", xlim = c(0, 40), cmap = cmap, cmap_labels = cmap_labels)

plot_cd40ag_survival(df_survival = df_survival, tumor_model = "2153", filename = "./plots/5Z_2153_CD40Ag_survival.pdf", xlim = c(0, 40), cmap = cmap, cmap_labels = cmap_labels)
plot_cd40ag_survival(df_survival = df_survival, tumor_model = "2225", filename = "./plots/5Z_2225_CD40Ag_survival.pdf", xlim = c(0, 40), cmap = cmap, cmap_labels = cmap_labels)
plot_cd40ag_survival(df_survival = df_survival, tumor_model = "2336", filename = "./plots/5Z_2336_CD40Ag_survival.pdf", xlim = c(0, 40), cmap = cmap, cmap_labels = cmap_labels)
plot_cd40ag_survival(df_survival = df_survival, tumor_model = "4T1", filename = "./plots/5Z_4T1_CD40Ag_survival.pdf", xlim = c(0, 40), cmap = cmap, cmap_labels = cmap_labels)
plot_cd40ag_survival(df_survival = df_survival, tumor_model = "E0771", filename = "./plots/5Z_E0771_CD40Ag_survival.pdf", xlim = c(0, 40), cmap = cmap, cmap_labels = cmap_labels)
plot_cd40ag_survival(df_survival = df_survival, tumor_model = "KPB1-A", filename = "./plots/5Z_KPB1-A_CD40Ag_survival.pdf", xlim = c(0, 40), cmap = cmap, cmap_labels = cmap_labels)
plot_cd40ag_survival(df_survival = df_survival, tumor_model = "KPB1-B", filename = "./plots/5Z_KPB1-B_CD40Ag_survival.pdf", xlim = c(0, 40), cmap = cmap, cmap_labels = cmap_labels)
plot_cd40ag_survival(df_survival = df_survival, tumor_model = "p53RB-426", filename = "./plots/5Z_p53RB-426_CD40Ag_survival.pdf", xlim = c(0, 40), cmap = cmap, cmap_labels = cmap_labels)
plot_cd40ag_survival(df_survival = df_survival, tumor_model = "p53RB-624", filename = "./plots/5Z_p53RB-624_CD40Ag_survival.pdf", xlim = c(0, 40), cmap = cmap, cmap_labels = cmap_labels)
plot_cd40ag_survival(df_survival = df_survival, tumor_model = "p53RB-626", filename = "./plots/5Z_p53RB-626_CD40Ag_survival.pdf", xlim = c(0, 40), cmap = cmap, cmap_labels = cmap_labels)
