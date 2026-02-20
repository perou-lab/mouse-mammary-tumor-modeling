
rm(list = ls())

source(file = "./scripts/0_load_survival.R")

table_median_survival_ratio[, "Carboplatin + Paclitaxel"] |> sort()

pdf(file = "./plots/timeratio_Carbo_Tax.pdf", width = 2, height = 1.25, pointsize = 6)
par(mar = c(3, 3, 1, 1), mgp = c(2, 0.6, 0), lwd = 0.5, lheight = 0.75)
ht <- hist(x = table_median_survival_ratio[, "Carboplatin + Paclitaxel"], plot = FALSE,
		   breaks = seq(from = 0.05, to = 5-0.05, by = 0.1))
plot(ht, 
	 xlim = c(0, 5), ylim = c(0, 5), 
	 xlab = "Median time ratio (treated time / untreated time)", 
	 ylab = "Number of tumor models",
	 main = "", 
	 xaxs = "i", yaxs = "i", 
	 lwd = 0.5, 
	 axes = FALSE)
axis(side = 1, lwd = 0.5)
axis(side = 2, lwd = 0.5, las = 1)
# abline(v = 1.25, lwd = 1.5, lty = "dashed")
dev.off()
