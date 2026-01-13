file_survival <- "./data/mouse_survival_table.txt"
df_survival <- read.delim(file = file_survival)
df_survival$Tumor_Model <- factor(df_survival$Tumor_Model)
df_survival$Treatment <- factor(df_survival$Treatment) |> relevel(ref = "Untreated")

table_median_survival_time <- sapply(X = levels(df_survival$Tumor_Model), FUN = function(tumor_i) {
  sapply(X = levels(df_survival$Treatment), FUN = function(treatment_i) {
    median(df_survival$Time[df_survival$Tumor_Model == tumor_i & df_survival$Treatment == treatment_i])
  })
}) |> t()

table_median_survival_ratio <- apply(X = table_median_survival_time, 
                                     MARGIN = 2, 
                                     FUN = function(x) x / table_median_survival_time[, "Untreated"])

table_median_hazard_ratio <- 1 / table_median_survival_ratio

