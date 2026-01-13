rm(list = ls())

library(glmnet)
library(survival)
library(survminer)
library(circlize)
library(SummarizedExperiment, quietly = TRUE) |> suppressPackageStartupMessages()
library(ComplexHeatmap, quietly = TRUE) |> suppressPackageStartupMessages()
library(devtools)
load_all("~/lab/Perou-Lab-Modules")

source("./scripts/0_load_survival.R")

df_survival <- df_survival[df_survival$Treatment == "Untreated", ]

median_survival_time <- aggregate(Time ~ Tumor_Model, data = df_survival, FUN = median)
median_survival_time <- setNames(median_survival_time$Time, median_survival_time$Tumor_Model)

df_survival$Tumor_Model <- factor(x = as.character(df_survival$Tumor_Model), levels = names(sort(median_survival_time)))

x <- readRDS(file = "./data/preprocessed/mouse/mouse_untreated_modules.RDS")

set.seed(0)
tumor_model_color <- list("Tumor_Model" = setNames(rainbow(n = 26), sample(names(sort(median_survival_time)))))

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

hm <- Heatmap(assay(x), show_row_names = FALSE, show_column_names = FALSE, col = colorRamp2(breaks = c(-2, 0, 2), colors = c("#0000ff", "#ffffff", "#ff0000")), name = "rel. expr.", 
			  top_annotation = HeatmapAnnotation(df = colData(x)[, "Tumor_Model", drop = FALSE], col = tumor_model_color, show_annotation_name = FALSE,
			  								   simple_anno_size = unit(0.05, "in"), show_legend = FALSE), 
			  heatmap_legend_param = list(
			  	title = "rel. expr.", 
			  	at = c(-2, -1, 0, 1, 2), 
			  	title_gp = gpar(fontsize = 6), 
			  	labels_gp = gpar(fontsize = 6), 
			  	grid_width = unit(0.25, "cm")
			  ),
			  row_title = "888 gene expression modules", row_title_side = "left", row_title_gp = gpar(fontsize = 6), 
			  column_title = "196 bulk RNA-seq samples", column_title_side = "bottom", column_title_gp = gpar(fontsize = 6), 
			  row_dend_gp = gpar(lwd = 0.5), row_dend_width = unit(1/2, "cm"), 
			  show_heatmap_legend = TRUE, 
			  column_dend_gp = gpar(lwd = 0.5), column_dend_height = unit(1/2, "cm")#,
			  # use_raster = TRUE, raster_quality = 5
)
pdf(file = "./plots/1B_untreated_modules_heatmap.pdf", width = 3, height = 2.5, pointsize = 6)
par(lwd = 0.5)
# pushViewport(viewport(gp = gpar(fontfamily = "ArialMT")))
draw(hm, background = "transparent", newpage = FALSE)
dev.off()
