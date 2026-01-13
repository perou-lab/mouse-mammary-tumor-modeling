rm(list = ls())

gsea_results <- read.csv(file = "./results/biomarker/io/biomarker_elasticnet_io_gene_list_enrichment.tsv", sep = "\t", check.names = FALSE)
gsea_results$hallmark <- substring(text = gsea_results$`Gene Set Name`, first = 10)

pdf(file = "./plots/4B_biomarker_io_gsea_dotplot.pdf", width = 2.75, height = 2, pointsize = 6)
par(mar = c(3, 16, 1, 4), mgp = c(2, 1, 0), xpd = TRUE)
plot(x = -log10(gsea_results$FDR), 
	 y = nrow(gsea_results):1, 
	 xlim = c(0, 60), 
	 ylim = c(0.75, 10.25), 
	 xlab = "-log10(FDR q-value)", 
	 ylab = "",
	 xaxs = "i", #yaxs = "i", 
	 lwd = 0.5, 
	 axes = FALSE, 
	 pch = 16,
	 cex = 8*sqrt(gsea_results$`k/K`))
axis(side = 1, lwd = 0.5)
axis(side = 2, at = nrow(gsea_results):1, las = 1, lwd = 0.5, 
	 labels = gsub(pattern = "HALLMARK_", replacement = "", x = gsea_results$`Gene Set Name`))
axis(side = 2, at = nrow(gsea_results) + 1, labels = "HALLMARK GENE SET", las = 1, tick = FALSE)
points(x = c(1, 1, 1) * 85, y = c(-1, 0, 1) * 1 + 5.5, pch = 16, cex = 8 * sqrt(c(0.05, 0.1, 0.2)))
text(x = 85, y = 7.5, "k/K")
text(x = c(1, 1, 1) * 70, y = c(-1, 0, 1) * 1 + 5.5, c("0.05", "0.10", "0.20"), )
dev.off()