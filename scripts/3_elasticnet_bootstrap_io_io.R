rm(list = ls())

save_folder <- commandArgs(trailingOnly=TRUE)[1]
i_bootstrap <- commandArgs(trailingOnly=TRUE)[2] |> as.numeric()

if (is.na(i_bootstrap)) {
	i_bootstrap <- 1
}

set.seed(0)

library(glmnet, quietly = TRUE) |> suppressPackageStartupMessages()
library(survival, quietly = TRUE) |> suppressPackageStartupMessages()
library(SummarizedExperiment, quietly = TRUE) |> suppressPackageStartupMessages()

x <- readRDS(file = "./data/preprocessed/mouse/mouse_aPD1_aCTLA4_modules.RDS")
x <- x[, x$Treatment == "anti-PD1 + anti-CTLA4"]

d_alpha <- 0.1
alphas <- seq(from = 0, to = 1, by = d_alpha)

d_lambda <- 0.1
lambdas <- 10^seq(from = -4, to = 4, by = d_lambda)

n_bootstraps <- 100

# Pre-allocate results -----
bootstrap_mat <- replicate(n = n_bootstraps,
						   expr = sample(x = seq_len(nlevels(colData(x)$Tumor_Model)), 
						   			  size = nlevels(colData(x)$Tumor_Model), 
						   			  replace = TRUE), 
						   simplify = TRUE)

mse_train <- array(data = NA,
				   dim = c(length(alphas),
				   		length(lambdas)))
mse_oob <- array(data = NA,
				 dim = c(length(alphas),
				 		length(lambdas)))
mse_all <- array(data = NA,
				 dim = c(length(alphas),
				 		length(lambdas)))


cindex_train <- array(data = NA,
					  dim = c(length(alphas),
					  		length(lambdas)))
cindex_oob <- array(data = NA,
					dim = c(length(alphas),
							length(lambdas)))
cindex_all <- array(data = NA,
					dim = c(length(alphas),
							length(lambdas)))

predictions_all <- array(data = NA, 
						 dim = c(length(alphas), 
						 		length(lambdas), 
						 		ncol(x)))
n_coef <- array(data = NA,
				dim = c(length(alphas),
						length(lambdas)))

fit <- vector(mode = "list", 
			  length = length(alphas))

coef_fit <- vector(mode = "list", 
				   length = length(alphas))


# Split up training and out-of-bag models -----
i_train <- bootstrap_mat[, i_bootstrap]

i_oob <- setdiff(x = seq_len(nlevels(x$Tumor_Model)),
				 y = i_train)

models_train <- levels(colData(x)$Tumor_Model)[i_train]
models_oob <- setdiff(x = levels(colData(x)$Tumor_Model),
					  y = models_train)

samples_train <- unname(unlist(sapply(X = models_train, simplify = FALSE, FUN = function(i) which(colData(x)$Tumor_Model == i))))
samples_oob <- unname(unlist(sapply(X = models_oob, simplify = FALSE, FUN = function(i) which(colData(x)$Tumor_Model == i))))

training_set <- x[, samples_train]
oob_set <- x[, samples_oob]

predictions_train <- array(data = NA, 
						   dim = c(length(alphas), 
						   		length(lambdas), 
						   		ncol(training_set)))
predictions_oob <- array(data = NA, 
						 dim = c(length(alphas), 
						 		length(lambdas), 
						 		ncol(oob_set)))

predictions_all <- array(data = NA, 
						 dim = c(length(alphas), 
						 		length(lambdas), 
						 		ncol(x)))

# normalize
norm_except_zero <- function(x) {
	if (all(x == 0)) {
		return(x)
	}
	return(scale(x))
}
training_set_norm <- training_set; assay(training_set_norm, withDimnames = FALSE) <- apply(X = assay(training_set_norm), MARGIN = 1, FUN = norm_except_zero, simplify = FALSE) |> as.data.frame(check.names = FALSE) |> t()
oob_set_norm <- oob_set; assay(oob_set_norm, withDimnames = FALSE) <- apply(X = assay(oob_set_norm), MARGIN = 1, FUN = norm_except_zero, simplify = FALSE) |> as.data.frame(check.names = FALSE) |> t()
full_set_norm <- x; assay(full_set_norm, withDimnames = FALSE) <- apply(X = assay(full_set_norm), MARGIN = 1, FUN = norm_except_zero, simplify = FALSE) |> as.data.frame(check.names = FALSE) |> t()

# Run elastic net -----
for (i_alpha in seq_along(alphas)) {
	
	fit_i <- glmnet(x = t(assay(training_set_norm)),
					y = log(training_set_norm$Survival_Ratio_aPD1_aCTLA4),
					alpha = alphas[i_alpha], 
					lambda = lambdas)
	
	for (i_lambda in seq_along(lambdas)) {
		prediction_train <- predict(object = fit_i, newx = t(assay(training_set_norm)), s = lambdas[i_lambda])
		prediction_oob <- predict(object = fit_i, newx = t(assay(oob_set_norm)), s = lambdas[i_lambda])
		prediction_all <- predict(object = fit_i, newx = t(assay(full_set_norm)), s = lambdas[i_lambda])
		
		mse_train[i_alpha, i_lambda] <- mean((prediction_train - log(training_set_norm$Time))^2)
		mse_oob[i_alpha, i_lambda] <- mean((prediction_oob - log(oob_set_norm$Time))^2)
		mse_all[i_alpha, i_lambda] <- mean((prediction_all - log(full_set_norm$Time))^2)
		
		cindex_train[i_alpha, i_lambda] <- Cindex(pred = -1 * prediction_train, y = Surv(training_set_norm$Time))
		cindex_oob[i_alpha, i_lambda] <- Cindex(pred = -1 * prediction_oob, y = Surv(oob_set_norm$Time))
		cindex_all[i_alpha, i_lambda] <- Cindex(pred = -1 * prediction_all, y = Surv(full_set_norm$Time))
		
		predictions_train[i_alpha, i_lambda, ] <- prediction_train
		predictions_oob[i_alpha, i_lambda, ] <- prediction_oob
		predictions_all[i_alpha, i_lambda, ] <- prediction_all
		
	}
	
	coef_fit_i <- coef(fit_i) |> as.matrix() |> as.data.frame() |> as.list()
	
	n_coef[i_alpha, ] <- lapply(X = coef_fit_i, FUN = function(i) sum(i != 0)) |> unlist() |> unname()
	
	fit[[i_alpha]] <- fit_i
	
	coef_fit[[i_alpha]] <- coef_fit_i
}

# Save results -----
i_bootstrap_fmt <- sprintf(fmt = "%03d", i_bootstrap)

saveRDS(object = mse_train, file = paste0(save_folder, i_bootstrap_fmt, "/mse_train.RDS"))
saveRDS(object = mse_oob, file = paste0(save_folder, i_bootstrap_fmt, "/mse_oob.RDS"))
saveRDS(object = mse_all, file = paste0(save_folder, i_bootstrap_fmt, "/mse_all.RDS"))
saveRDS(object = cindex_train, file = paste0(save_folder, i_bootstrap_fmt, "/cindex_train.RDS"))
saveRDS(object = cindex_oob, file = paste0(save_folder, i_bootstrap_fmt, "/cindex_oob.RDS"))
saveRDS(object = cindex_all, file = paste0(save_folder, i_bootstrap_fmt, "/cindex_all.RDS"))
saveRDS(object = predictions_train, file = paste0(save_folder, i_bootstrap_fmt, "/predictions_train.RDS"))
saveRDS(object = predictions_oob, file = paste0(save_folder, i_bootstrap_fmt, "/predictions_oob.RDS"))
saveRDS(object = predictions_all, file = paste0(save_folder, i_bootstrap_fmt, "/predictions_all.RDS"))
saveRDS(object = n_coef, file = paste0(save_folder, i_bootstrap_fmt, "/n_coef.RDS"))
saveRDS(object = fit, file = paste0(save_folder, i_bootstrap_fmt, "/fit.RDS"))
saveRDS(object = coef_fit, file = paste0(save_folder, i_bootstrap_fmt, "/coef_fit.RDS"))
saveRDS(object = i_train, file = paste0(save_folder, i_bootstrap_fmt, "/i_train.RDS"))

save.image(file = paste0(save_folder, i_bootstrap_fmt, "/image.RData"))