# Consolidate the parallel analyses
rm(list = ls())

set.seed(0)

library(glmnet)
library(survival)
library(survminer)
library(circlize)
library(SummarizedExperiment, quietly = TRUE) |> suppressPackageStartupMessages()
library(caret)
library(e1071)
library(kernlab)

x <- readRDS(file = "./data/preprocessed/mouse/mouse_untreated_modules.RDS")

save_folder <- "./results/svr/untreated/mouse/bootstrap/"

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

svm_params <- list(
	formula = logtime ~ .,
	data = df_train,
	type = "eps-regression",
	kernel = as.character(res_001$kernel[ind_best]),
	cost = res_001$C[ind_best],
	epsilon = res_001$epsilon[ind_best]
)

# Add kernel-specific parameters
if (res_001$kernel[ind_best] == "radial") {
	svm_params$gamma <- res_001$gamma[ind_best]
} else if (res_001$kernel[ind_best] == "polynomial") {
	svm_params$gamma <- res_001$gamma[ind_best]
	svm_params$degree <- res_001$degree[ind_best]
}
# Linear kernel doesn't use gamma or degree

# Train model with error handling
model <- tryCatch({
	do.call(svm, svm_params)
}, error = function(e) {
	return(NULL)
})



scanb_modules <- readRDS(file = "./data/preprocessed/scanb/human_scanb_modules.RDS")
scanb_modules_norm <- norm_except_zero(assay(scanb_modules))

df_scanb <- t((scanb_modules_norm)) |> as.data.frame(check.names = FALSE)
colnames(df_scanb) <- make.unique(names = rep("feature", ncol(df_scanb)), sep = "_")

prediction_scanb <- predict(model, df_scanb)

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

svr_results <- c("all" = c_all,
					 "HR+/Her2-" = c_erpr, 
					 "Her2+" = c_her2, 
					 "TNBC" = c_tnbc)
saveRDS(object = svr_results, file = "./results/svr/scanb_performance.RDS")
