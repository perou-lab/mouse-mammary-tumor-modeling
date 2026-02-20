rm(list = ls())

library(circlize)
library(SummarizedExperiment, quietly = TRUE) |> suppressPackageStartupMessages()
library(devtools)
load_all("~/lab/Perou-Lab-Modules")

source(file = "./scripts/0_load_survival.R")

df_survival <- df_survival[df_survival$Treatment == "Untreated", ]

median_survival_time <- aggregate(Time ~ Tumor_Model, data = df_survival, FUN = median)
median_survival_time <- setNames(median_survival_time$Time, median_survival_time$Tumor_Model)

df_survival$Tumor_Model <- factor(x = as.character(df_survival$Tumor_Model), levels = names(sort(median_survival_time)))

set.seed(0)
tumor_model_color <- list("Tumor_Model" = setNames(rainbow(n = 26), sample(names(sort(median_survival_time)))))


x <- readRDS(file = "./data/preprocessed/mouse/mouse_untreated_modules.RDS")

norm_except_zero <- function(x) {
	if (all(is.na(x))) {
		return (rep(0, length(x)))
	}
	if (all(x == 0)) {
		return(x)
	}
	return(scale(x))
}
assay(x, withDimnames = FALSE) <- apply(X = assay(x), MARGIN = 1, FUN = norm_except_zero, simplify = FALSE) |> as.data.frame(check.names = FALSE) |> t()

plot_1DEFG <- function(plot_signature, y_label, file_name, flip_y = FALSE, col = "#dfdfdf") {
	pdf(file = file_name, width = 3, height = 2.5, pointsize = 6)
	par(mar = c(8, 3, 1, 1) + 0.1, mgp = c(2, 0.8, 0))
	plot(ifelse(flip_y, -1, 1) *assay(x)[plot_signature, ] ~ x$Tumor_Model, las = 2, xlab = "", ylab = y_label, lwd = 0.5, axes = FALSE, col = col)
	box(lwd = 0.5)
	axis(side = 1, at = 1:nlevels(x$Tumor_Model), labels = levels(x$Tumor_Model), las = 2, lwd = 0.5)
	axis(side = 2, las = 1, lwd = 0.5)
	dev.off()
}

# 1D - basal signature
plot_1DEFG(plot_signature = "Scorr_Basal_Correlation_JCO.2009_PMID.19204204", 
		   y_label = "Basal-like centroid correlation",
		   file_name = "./plots/1D_untreated_boxplots_subtypes_basal - color.pdf", 
		   col = tumor_model_color$Tumor_Model[levels(x$Tumor_Model)])

# 1E - luminal A signature
plot_1DEFG(plot_signature = "Scorr_LumA_Correlation_JCO.2009_PMID.19204204", 
		   y_label = "Luminal A centroid correlation",
		   file_name = "./plots/1E_untreated_boxplots_subtypes_lumA - color.pdf", 
		   col = tumor_model_color$Tumor_Model[levels(x$Tumor_Model)])

# 1F - claudin-low signature
plot_1DEFG(plot_signature = "Euclidean_Distance_2_CLOW_Euclidean.Distance_BCR.2010_PMID.20813035", 
		   flip_y = TRUE, 
		   y_label = "Claudin-low score",
		   file_name = "./plots/1F_untreated_boxplots_subtypes_clow - color.pdf", 
		   col = tumor_model_color$Tumor_Model[levels(x$Tumor_Model)])

# 1G - TLS signature
plot_1DEFG(plot_signature = "TLS_New_9Gene_Signature_Nature.2020_PMID.31942071", 
		   y_label = "TLS score",
		   file_name = "./plots/1G_untreated_boxplots_subtypes_tls - color.pdf", 
		   col = tumor_model_color$Tumor_Model[levels(x$Tumor_Model)])
