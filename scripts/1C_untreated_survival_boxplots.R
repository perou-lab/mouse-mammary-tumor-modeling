source(file = "./scripts/0_load_survival.R")

df_survival <- df_survival[df_survival$Treatment == "Untreated", ]

median_survival_time <- aggregate(Time ~ Tumor_Model, data = df_survival, FUN = median)
median_survival_time <- setNames(median_survival_time$Time, median_survival_time$Tumor_Model)

df_survival$Tumor_Model <- factor(x = as.character(df_survival$Tumor_Model), levels = names(sort(median_survival_time)))

set.seed(0)
tumor_model_color <- list("Tumor_Model" = setNames(rainbow(n = 26), sample(names(sort(median_survival_time)))))

pdf(file = "./plots/1C_untreated_survival_boxplots.pdf", width = 3, height = 2.25, pointsize = 6)
par(mar = c(3, 8, 1, 1), mgp = c(2, 0.75, 0), xpd = TRUE)
bp <- boxplot(df_survival$Time ~ df_survival$Tumor_Model, plot = FALSE)
plot(x = NA, y = NA, 
	 xlim = range(pretty(df_survival$Time)), 
	 ylim = c(1, nlevels(df_survival$Tumor_Model)) + c(-1, 1)*0.5, 
	 xlab = "Time (days)", ylab = "", 
	 xaxs = "i", yaxs = "i", 
	 axes = FALSE)
axis(side = 1)
par(mar = c(3, 8, 1, 1), mgp = c(2, 0.5, 0), xpd = TRUE)
axis(side = 2, at = 0:nlevels(df_survival$Tumor_Model) + 0.5, labels = FALSE, tck = -0.015) 
axis_ticks = axis(side = 2, at = 1:nlevels(df_survival$Tumor_Model), labels = rev(levels(df_survival$Tumor_Model)), tick = FALSE, las = 2, lwd = 0.5)
for(i in axis_ticks) axis(side = 2, at = i, labels = rev(levels(df_survival$Tumor_Model))[i], tick = FALSE, las = 2, lwd = 0.5)

for (i in 1:nlevels(df_survival$Tumor_Model)) {
	bp <- boxplot(df_survival$Time[df_survival$Tumor_Model == levels(df_survival$Tumor_Model)[i]], plot = FALSE)
	lines(x = bp$stats[c(1, 5), 1], 
		  y = c(1, 1) * nlevels(df_survival$Tumor_Model) - i + 1, 
		  lwd = 1)
	lines(x = bp$stats[c(1, 1), 1], 
		  y = c(1, 1) * (nlevels(df_survival$Tumor_Model) - i + 1) + c(-0.2, 0.2))
	lines(x = bp$stats[c(5, 5), 1], 
		  y = c(1, 1) * (nlevels(df_survival$Tumor_Model) - i + 1) + c(-0.2, 0.2))
	if (length(bp$out) > 0) {
		points(x = bp$out, 
			   y = rep((nlevels(df_survival$Tumor_Model) - i + 1), length(bp$out)),
			   cex = 0.5, lwd = 0.25)
	}
	rect(xleft = bp$stats[2, 1], 
		 xright = bp$stats[4, 1], 
		 ybottom = nlevels(df_survival$Tumor_Model) - i + 1 - 0.4, 
		 ytop = nlevels(df_survival$Tumor_Model) - i + 1 + 0.4, 
		 col = tumor_model_color$Tumor_Model[levels(df_survival$Tumor_Model)[i]], border = NA)
	lines(x = bp$stats[c(3, 3), 1], 
		  y = c(1, 1) * (nlevels(df_survival$Tumor_Model) - i + 1) + c(-0.4, 0.4), 
		  lwd = 1, lend = "butt")
}
dev.off()