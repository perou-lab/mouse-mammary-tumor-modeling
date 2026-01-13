# Consolidate the parallel analyses
rm(list = ls())

set.seed(0)

library(glmnet)
library(survival)
library(survminer)
library(circlize)
library(SummarizedExperiment, quietly = TRUE) |> suppressPackageStartupMessages()
library(caret)
library(randomForest)
library(ranger) 

x <- readRDS(file = "./data/preprocessed/mouse/mouse_untreated_modules.RDS")

save_folder <- "./results/randomforest/untreated/mouse/bootstrap/"

n_bootstraps <- 100

res <- vector(mode = "list", length = n_bootstraps)

res_001 <- readRDS(file = paste0(save_folder, "001", "/results.RDS"))
res_all <- sapply(X = seq_len(n_bootstraps), FUN = function(i_bootstrap) {
	i_bootstrap_fmt <- sprintf(fmt = "%03d", i_bootstrap)
	
	res_i <- readRDS(file = paste0(save_folder, i_bootstrap_fmt, "/results.RDS"))
	
	res_i$rmse_oob
})
ind_best <- which.min(rowMeans(res_all))
res_001[ind_best, ]

norm_except_zero <- function(x) {
	if (all(is.na(x))) {
		return (rep(0, length(x)))
	}
	if (all(x == 0)) {
		return(x)
	}
	return(scale(x))
}
full_set_norm <- x; assay(full_set_norm, withDimnames = FALSE) <- apply(X = assay(full_set_norm), MARGIN = 1, FUN = norm_except_zero, simplify = FALSE) |> as.data.frame(check.names = FALSE) |> t()

df_train <- t(assay(full_set_norm)) |> as.data.frame(check.names = FALSE)
colnames(df_train) <- make.unique(names = rep("feature", ncol(df_train)), sep = "_")
df_train$logtime <- log(full_set_norm$Time)

fit_final <- ranger(
	logtime ~ .,
	data = df_train,
	importance = "impurity", 
	num.trees = res_001$ntree[ind_best],
	mtry = res_001$mtry[ind_best],
	min.node.size = res_001$min.node.size[ind_best],
	max.depth = res_001$max.depth[ind_best],
	sample.fraction = res_001$sample.fraction[ind_best],
	replace = TRUE,
	verbose = FALSE
)



scanb_modules <- readRDS(file = "./data/preprocessed/scanb/human_scanb_modules.RDS")
scanb_modules_norm <- norm_except_zero(assay(scanb_modules))

df_scanb <- t((scanb_modules_norm)) |> as.data.frame(check.names = FALSE)
colnames(df_scanb) <- make.unique(names = rep("feature", ncol(df_scanb)), sep = "_")
df_scanb$logtime <- scanb_modules$RFi_days/365.25

prediction_scanb <- predict(object = fit_final, 
							data = df_scanb)
prediction_scanb <- prediction_scanb$predictions

c_all <- Cindex(pred = -prediction_scanb, 
				y = Surv(time = scanb_modules$RFi_days, 
						 event = scanb_modules$RFi_event))
clinical_group <- scanb_modules$clinical_group == "HR+/Her2-"
c_erpr <- Cindex(pred = -prediction_scanb[clinical_group], 
				 y = Surv(time = scanb_modules$RFi_days[clinical_group], 
				 		 event = scanb_modules$RFi_event[clinical_group]))
clinical_group <- scanb_modules$clinical_group == "Her2+"
c_her2 <- Cindex(pred = -prediction_scanb[clinical_group], 
				 y = Surv(time = scanb_modules$RFi_days[clinical_group], 
				 		 event = scanb_modules$RFi_event[clinical_group]))
clinical_group <- scanb_modules$clinical_group == "TNBC"
c_tnbc <- Cindex(pred = -prediction_scanb[clinical_group], 
				 y = Surv(time = scanb_modules$RFi_days[clinical_group], 
				 		 event = scanb_modules$RFi_event[clinical_group]))

c("all" = c_all,
  "HR+/Her2-" = c_erpr, 
  "Her2+" = c_her2, 
  "TNBC" = c_tnbc)


randomforest_results <- c("all" = c_all,
						  "HR+/Her2-" = c_erpr, 
						  "Her2+" = c_her2, 
						  "TNBC" = c_tnbc)
saveRDS(object = randomforest_results, file = "./results/randomforest/scanb_performance.RDS")