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
library(xgboost)
library(caret)

x <- readRDS(file = "./data/preprocessed/mouse/mouse_untreated_modules.RDS")

n_bootstraps <- 100

# Pre-allocate results -----
bootstrap_mat <- replicate(n = n_bootstraps,
						   expr = sample(x = seq_len(nlevels(colData(x)$Tumor_Model)), 
						   			  size = nlevels(colData(x)$Tumor_Model), 
						   			  replace = TRUE), 
						   simplify = TRUE)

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

# Define hyperparameter grid
param_grid <- expand.grid(
	eta = 10^seq(-2, -0.5, by = 0.5),                    # learning rate
	max_depth = c(1, 2, 3),                            # tree depth
	gamma = c(0, 0.1, 0.5, 1),                            # min split loss (regularization)
	lambda = 10^(-1:2),                               # L2 regularization
	alpha = 10^(-1:2),                              # L1 regularization
	subsample = c(0.5, 0.8, 1.0),                      # row sampling
	colsample_bytree = c(0.1, 0.2, 0.5)                # column sampling
)

n_samples <- ncol(assay(full_set_norm))

results <- as.data.frame(param_grid)
results$rmse_train <- NA
results$rmse_oob <- NA
results$cindex_train <- NA
results$cindex_oob <- NA

# Create DMatrix
dtrain <- xgb.DMatrix(data = t(assay(training_set_norm)), label = log(training_set_norm$Time))
dval <- xgb.DMatrix(data = t(assay(oob_set_norm)), label = log(oob_set_norm$Time))

for (i in 1:nrow(param_grid)) {
	params <- param_grid[i, ]
	# Train model
	model <- xgb.train(
		params = list(
			objective = "reg:squarederror",
			eta = params$eta,
			max_depth = params$max_depth,
			gamma = params$gamma,
			lambda = params$lambda,
			alpha = params$alpha,
			subsample = params$subsample,
			colsample_bytree = params$colsample_bytree
		),
		data = dtrain,
		nrounds = 100,
		verbose = 0
	)
	
	pred <- predict(model, dtrain)
	results$rmse_train[i] <- sqrt(mean((log(training_set_norm$Time) - pred)^2))
	results$cindex_train[i] <- Cindex(pred = -1 * pred, y = Surv(training_set_norm$Time))
	
	# Evaluate on out-of-bag samples
	pred <- predict(model, dval)
	results$rmse_oob[i] <- sqrt(mean((log(oob_set_norm$Time) - pred)^2))
	results$cindex_oob[i] <- Cindex(pred = -1 * pred, y = Surv(oob_set_norm$Time))
}

# Save results -----
i_bootstrap_fmt <- sprintf(fmt = "%03d", i_bootstrap)

saveRDS(object = results, file = paste0(save_folder, i_bootstrap_fmt, "/results.RDS"))

save.image(file = paste0(save_folder, i_bootstrap_fmt, "/image.RData"))