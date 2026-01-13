# Consolidate the parallel analyses
rm(list = ls())

set.seed(0)

library(glmnet)
library(survival)
library(survminer)
library(circlize)
library(SummarizedExperiment, quietly = TRUE) |> suppressPackageStartupMessages()
library(xgboost)
library(caret)

x <- readRDS(file = "./data/preprocessed/mouse/mouse_untreated_modules.RDS")

save_folder <- "./results/xgboost/untreated/mouse/bootstrap/"

n_bootstraps <- 100

res <- vector(mode = "list", length = n_bootstraps)

for (i_bootstrap in seq_len(n_bootstraps)) {
	i_bootstrap_fmt <- sprintf(fmt = "%03d", i_bootstrap)
	if (length(list.files(path = paste0(save_folder, i_bootstrap_fmt))) == 0) {
		next
	}
	
	res_i <- readRDS(file = paste0(save_folder, i_bootstrap_fmt, "/results.RDS"))
	
	
}

res_all <- sapply(X = seq_len(n_bootstraps), FUN = function(i_bootstrap) {
	i_bootstrap_fmt <- sprintf(fmt = "%03d", i_bootstrap)
	
	res_i <- readRDS(file = paste0(save_folder, i_bootstrap_fmt, "/results.RDS"))
	
	res_i$rmse_oob
})

ind_best <- which.min(rowMeans(res_all))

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

dtrain <- xgb.DMatrix(data = t(assay(full_set_norm)), label = log(x$Time))

fit_final <- xgb.train(
	params = list(
		objective = "reg:squarederror",
		eta = res_i$eta[ind_best],
		max_depth = res_i$max_depth[ind_best],
		gamma = res_i$gamma[ind_best],
		lambda = res_i$lambda[ind_best],
		alpha = res_i$alpha[ind_best],
		subsample = res_i$subsample[ind_best],
		colsample_bytree = res_i$colsample_bytree[ind_best]
	),
	data = dtrain,
	nrounds = 100,
	verbose = 0
)


scanb_modules <- readRDS(file = "./data/preprocessed/scanb/human_scanb_modules.RDS")
scanb_modules_norm <- norm_except_zero(assay(scanb_modules))
prediction_scanb <- predict(object = fit_final, 
							newdata = t(scanb_modules_norm))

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

xgboost_results <- c("all" = c_all,
					 "HR+/Her2-" = c_erpr, 
					 "Her2+" = c_her2, 
					 "TNBC" = c_tnbc)
saveRDS(object = xgboost_results, file = "./results/xgboost/scanb_performance.RDS")
