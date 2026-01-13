# Consolidate the parallel analyses
rm(list = ls())

set.seed(0)

library(glmnet)
library(survival)
library(survminer)
library(circlize)
library(SummarizedExperiment, quietly = TRUE) |> suppressPackageStartupMessages()

saveplots = FALSE

x <- readRDS(file = "./data/preprocessed/mouse/mouse_aPD1_aCTLA4_modules.RDS")
x <- x[, x$Treatment == "Untreated"]

save_folder <- "./results/elastic_net/io/untreated/bootstrap/"

d_alpha <- 0.1
alphas <- seq(from = 0, to = 1, by = d_alpha)

d_lambda <- 0.1
lambdas <- 10^seq(from = -4, to = 4, by = d_lambda)

n_bootstraps <- 100

res <- vector(mode = "list", length = n_bootstraps)

cindex_train <- array(data = NA,
					  dim = c(n_bootstraps,
					  		length(alphas),
					  		length(lambdas)))
cindex_oob <- array(data = NA,
					dim = c(n_bootstraps,
							length(alphas),
							length(lambdas)))
cindex_all <- array(data = NA,
					dim = c(n_bootstraps,
							length(alphas),
							length(lambdas)))

mse_train <- array(data = NA,
				   dim = c(n_bootstraps,
				   		length(alphas),
				   		length(lambdas)))
mse_oob <- array(data = NA,
				 dim = c(n_bootstraps,
				 		length(alphas),
				 		length(lambdas)))
mse_all <- array(data = NA,
				 dim = c(n_bootstraps,
				 		length(alphas),
				 		length(lambdas)))

predictions_all <- array(data = NA,
						 dim = c(n_bootstraps,
						 		length(alphas),
						 		length(lambdas), 
						 		ncol(x)))

n_coef <- array(data = NA,
				dim = c(n_bootstraps,
						length(alphas),
						length(lambdas)))

train_samples <- array(data = NA,
					   dim = c(n_bootstraps,
					   		26))

for (i_bootstrap in seq_len(n_bootstraps)) {
	i_bootstrap_fmt <- sprintf(fmt = "%03d", i_bootstrap)
	if (length(list.files(path = paste0(save_folder, i_bootstrap_fmt))) == 0) {
		next
	}
	
	cindex_train[i_bootstrap, , ] <- readRDS(file = paste0(save_folder, i_bootstrap_fmt, "/cindex_train.RDS"))
	cindex_oob[i_bootstrap, , ] <- readRDS(file = paste0(save_folder, i_bootstrap_fmt, "/cindex_oob.RDS"))
	cindex_all[i_bootstrap, , ] <- readRDS(file = paste0(save_folder, i_bootstrap_fmt, "/cindex_all.RDS"))
	
	mse_train[i_bootstrap, , ] <- readRDS(file = paste0(save_folder, i_bootstrap_fmt, "/mse_train.RDS"))
	mse_oob[i_bootstrap, , ] <- readRDS(file = paste0(save_folder, i_bootstrap_fmt, "/mse_oob.RDS"))
	mse_all[i_bootstrap, , ] <- readRDS(file = paste0(save_folder, i_bootstrap_fmt, "/mse_all.RDS"))
	
	# predictions_all[i_bootstrap, , , ] <- readRDS(file = paste0(save_folder, i_bootstrap_fmt, "/predictions_all.RDS"))
	n_coef[i_bootstrap, , ] <- readRDS(file = paste0(save_folder, i_bootstrap_fmt, "/n_coef.RDS"))
	# train_samples[i_bootstrap, ] <- readRDS(file = paste0(save_folder, i_bootstrap_fmt, "/i_train.RDS"))
}

cindex_train_mean <- apply(X = cindex_train, MARGIN = c(2, 3), FUN = function(i) mean(x = i, na.rm = TRUE))
cindex_oob_mean <- apply(X = cindex_oob, MARGIN = c(2, 3), FUN = function(i) mean(x = i, na.rm = TRUE))
cindex_all_mean <- apply(X = cindex_all, MARGIN = c(2, 3), FUN = function(i) mean(x = i, na.rm = TRUE))

mse_train_mean <- apply(X = mse_train, MARGIN = c(2, 3), FUN = function(i) mean(x = i, na.rm = TRUE))
mse_oob_mean <- apply(X = mse_oob, MARGIN = c(2, 3), FUN = function(i) mean(x = i, na.rm = TRUE))
mse_all_mean <- apply(X = mse_all, MARGIN = c(2, 3), FUN = function(i) mean(x = i, na.rm = TRUE))

n_coef_mean <- apply(X = n_coef, MARGIN = c(2, 3), FUN = function(i) mean(x = i, na.rm = TRUE))

best_alpha_lambda <- which(mse_oob_mean == min(mse_oob_mean[-c(1,  nrow(mse_oob_mean)), ]), arr.ind = TRUE) |> drop()

message( paste("best alpha index = ", best_alpha_lambda[1]) )
message( paste("best lambda index =", best_alpha_lambda[2]) )

message( paste("best alpha = ",  alphas[best_alpha_lambda[1]]) )
message( paste("best log10(lambda) =", log10(lambdas[best_alpha_lambda[2]]) ))

# since there is no "best" alpha/lambda combination, going to test max lambda and min alpha
best_alpha_lambda <- c(2, 1)

# normalize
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
fit_final <- glmnet(x = t(assay(full_set_norm)),
					y = log(full_set_norm$Survival_Ratio_aPD1_aCTLA4),
					alpha = alphas[best_alpha_lambda[1]], 
					lambda = lambdas)

coef_final <- coef(fit_final, s = lambdas[best_alpha_lambda[2]])[, 1]
coef_final <- coef_final[coef_final != 0]
coef_final <- sort(coef_final)
coef_final <- coef_final[names(coef_final) != "(Intercept)"]

pred_train <- predict(object = fit_final, newx = t(assay(full_set_norm)), s = lambdas[best_alpha_lambda[2]])[, 1]

save.image(file = "./results/elastic_net/io/untreated/fit_final.RData")