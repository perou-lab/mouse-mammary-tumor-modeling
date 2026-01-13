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
library(caret)
library(randomForest)
library(ranger) 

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
	ntree = c(500, 1000, 1500),                        # number of trees
	mtry = c(10, 20, 40, 80),                          # features per split (sqrt(800)≈28)
	min.node.size = c(5, 10, 15, 20),                  # minimum samples per leaf
	max.depth = c(5, 10, 15, 20),                      # maximum tree depth
	sample.fraction = c(0.5, 0.632, 0.7)               # row sampling (0.632 is OOB default)
)

n_samples <- ncol(assay(full_set_norm))

results <- as.data.frame(param_grid)
results$rmse_train <- NA
results$rmse_oob <- NA
results$cindex_train <- NA
results$cindex_oob <- NA

df_train <- t(assay(training_set_norm)) |> as.data.frame(check.names = FALSE)
colnames(df_train) <- make.unique(names = rep("feature", ncol(df_train)), sep = "_")
df_train$logtime <- log(training_set_norm$Time)

df_val <- t(assay(oob_set_norm)) |> as.data.frame(check.names = FALSE)
colnames(df_val) <- make.unique(names = rep("feature", ncol(df_val)), sep = "_")
df_val$logtime <- log(oob_set_norm$Time)


for (i in 1:nrow(param_grid)) {
	params <- param_grid[i, ]
	# Train model
	model <- ranger(
		logtime ~ .,
		data = df_train,
		num.trees = params$ntree,
		mtry = params$mtry,
		min.node.size = params$min.node.size,
		max.depth = params$max.depth,
		sample.fraction = params$sample.fraction,
		replace = TRUE,
		verbose = FALSE
	)
	
	pred <- predict(model, df_train)
	results$rmse_train[i] <- sqrt(mean((log(training_set_norm$Time) - pred$predictions)^2))
	results$cindex_train[i] <- Cindex(pred = -1 * pred$predictions, y = Surv(training_set_norm$Time))
	
	# Evaluate on out-of-bag samples
	pred <- predict(model, df_val)
	results$rmse_oob[i] <- sqrt(mean((log(oob_set_norm$Time) - pred$predictions)^2))
	results$cindex_oob[i] <- Cindex(pred = -1 * pred$predictions, y = Surv(oob_set_norm$Time))
}



# Save results -----
i_bootstrap_fmt <- sprintf(fmt = "%03d", i_bootstrap)

saveRDS(object = results, file = paste0(save_folder, i_bootstrap_fmt, "/results.RDS"))

save.image(file = paste0(save_folder, i_bootstrap_fmt, "/image.RData"))