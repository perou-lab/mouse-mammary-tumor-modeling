# Table of machine learning results
rm(list = ls())

res_elasticnet <- readRDS(file = "./results/elastic_net/untreated/scanb_performance.RDS")
res_xgboost <- readRDS(file = "./results/xgboost/scanb_performance.RDS")
res_randomforest <- readRDS(file = "./results/randomforest/scanb_performance.RDS")
res_svr <- readRDS(file = "./results/svr/scanb_performance.RDS")

res_table <- cbind("Elastic Net regression" = res_elasticnet,
				   "XGBoost" = res_xgboost, 
				   "Random Forest" = res_randomforest, 
				   "Support Vector regression" = res_svr)
res_table <- data.frame("SCAN-B set" = row.names(res_table), 
						res_table, 
						check.names = FALSE)


write.table(x = res_table, file = "./results/elastic_net/untreated/methods_comparison.txt", quote = FALSE, sep = "\t", row.names = FALSE, col.names = TRUE)

res_table[, 2:5] <- round(res_table[, 2:5], 3)
res_table
