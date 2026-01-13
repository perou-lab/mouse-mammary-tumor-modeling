rm(list = ls())

load(file = "./results/elastic_net/chemo/chemo/fit_final.RData")

pdf(file = "./plots/chemo_elasticnet_features_barplot_chemo_chemo.pdf", width = 4.5, height = 3, pointsize = 6)
par(mar = c(3, 1, 1, 34), xpd = TRUE, mgp = c(1.8, 0.6, 0))
coef_plot <- coef_final[abs(coef_final) > quantile(x = abs(coef_final), probs = 1-25/length(coef_final))]
coef_plot <- c(coef_plot[1:which(diff(sign(coef_plot)) != 0)], "---" = 0, coef_plot[(which(diff(sign(coef_plot)) != 0)+1):length(coef_plot)])
coef_plot <- coef_plot * 10^2
coef_plot_colors <- ifelse(coef_plot > 0, "#2980b9", ifelse(coef_plot < 0, "#c0392b", "#000000"))
plot(x = NA, y = NA, xlim = max(abs(range(pretty(coef_plot))))*c(-1, 1), ylim = c(0, 1)*length(coef_plot) + c(0.25, -0.25), 
	 xlab = expression(paste("feature weight (\u00d7 10"^"-2", ")")), 
	 ylab = "", axes = FALSE, xaxs = "i", yaxs = "i")
axis(side = 1, lwd = 0.5)
for (i_coef in seq_along(coef_plot)) {
	rect(xleft = 0, 
		 xright = coef_plot[i_coef], 
		 ybottom = i_coef - 0.4, 
		 ytop = i_coef + 0.4, 
		 col = coef_plot_colors[i_coef], 
		 border = NA)
	text(x = max(abs(range(pretty(coef_plot)))), y = i_coef, adj = c(0, 0.5), labels = names(coef_plot)[i_coef], col = coef_plot_colors[i_coef])
}
dev.off()