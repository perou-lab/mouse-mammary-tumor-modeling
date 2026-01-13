rm(list = ls())

load(file = "./results/biomarker/io/results_genes.RData")

gene_map_mouse$gene_name[match(x = gene_list, table = as.character(gene_map_mouse$gene_name))] |> sort() -> gene_list_mouse

genes_keep <- intersect(row.names(res_de), row.names(res_biomarker))
df_res <- data.frame(row.names = genes_keep, 
					 foldchange = as.data.frame(res_de)[genes_keep, "log2FoldChange"], 
					 biomarker = res_biomarker[genes_keep, "Estimate"], 
					 gene_list = genes_keep %in% gene_list_mouse)

pdf(file = "./plots/4A_biomarker_io_pointmap.pdf", width = 2.25, height = 2, pointsize = 6)
par(mar = c(3.5, 3.5, 1, 1), mgp = c(2.2, 0.7, 0))
plot(x = NA, y = NA, 
	 xlim = c(-1, 1) * 3, 
	 ylim = c(-1, 1) * 0.6, 
	 xlab = "Log2(treated / untreated)", 
	 ylab = "Biomarker coefficient", 
	 axes = FALSE)
box(lwd = 0.5)
axis(side = 1, lwd = 0.5)
axis(side = 2, las = 1, lwd = 0.5)
abline(h = 0, lty = "dashed")
abline(v = 0, lty = "dashed")
points(x = df_res$foldchange[!df_res$gene_list], 
	   y = df_res$biomarker[!df_res$gene_list], 
	   pch = 16, 
	   cex = 0.5, 
	   col = alpha(colour = "#000000", alpha = 0.2))
points(x = df_res$foldchange[df_res$gene_list], 
	   y = df_res$biomarker[df_res$gene_list], 
	   pch = 16, 
	   cex = 0.5, 
	   col = alpha(colour = "#ff0000", alpha = 1))
dev.off()