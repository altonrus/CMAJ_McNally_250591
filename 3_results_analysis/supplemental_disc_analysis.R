library(tidyverse);library(magrittr);library(flextable)

# results_0  <- readRDS('') %>% as_tibble()
# results_25  <- readRDS('') %>% as_tibble()
# results_50  <- readRDS('') %>% as_tibble()
# results_base <- readRDS('') %>% as_tibble()

SGL_cost <- list((results_0$COST_SGL+results_0$TREATMENT_COST_SGL),(results_base$COST_SGL+results_base$TREATMENT_COST_SGL),(results_25$COST_SGL+results_25$TREATMENT_COST_SGL),(results_50$COST_SGL+results_50$TREATMENT_COST_SGL))
GLP_cost<- list((results_0$COST_GLP+results_0$TREATMENT_COST_GLP),(results_base$COST_GLP+results_base$TREATMENT_COST_GLP),(results_25$COST_GLP+results_25$TREATMENT_COST_GLP),(results_50$COST_GLP+results_50$TREATMENT_COST_GLP))
BTX_cost<- list((results_0$COST_btx),(results_base$TOTALCOST_btx),(results_25$COST_btx),(results_50$COST_btx))

SGL_QALY <- list((results_0$QALY_SGL-results_0$BMI_QALY_SGL),(results_base$QALY_SGL-results_base$BMI_QALY_SGL),(results_25$QALY_SGL-results_25$BMI_QALY_SGL),(results_50$QALY_SGL-results_50$BMI_QALY_SGL))
GLP_QALY<- list((results_0$QALY_GLP-results_0$BMI_QALY_GLP),(results_base$QALY_GLP-results_base$BMI_QALY_GLP),(results_25$QALY_GLP-results_25$BMI_QALY_GLP),(results_50$QALY_GLP-results_50$BMI_QALY_GLP))
BTX_QALY<- list((results_0$QALY_btx-results_0$BMI_QALY_btx),(results_base$QALY_btx-results_base$BMI_QALY_btx),(results_25$QALY_btx-results_25$BMI_QALY_btx),(results_50$QALY_btx-results_50$BMI_QALY_btx))

comp_fun <- function(row_vals, col_vals) {
  # Compute NMBs
  SGL_NMB <- SGL_QALY[[col_vals]] * 100000 - SGL_cost[[col_vals]]
  GLP_NMB <- GLP_QALY[[row_vals]] * 100000 - GLP_cost[[row_vals]]
  Baseline_NMB_col <- BTX_QALY[[col_vals]] * 100000 - BTX_cost[[col_vals]]
  Baseline_NMB_row <- BTX_QALY[[row_vals]] * 100000 - BTX_cost[[row_vals]]
  
  prob_SGL <- mean(SGL_NMB>pmax(Baseline_NMB_col,GLP_NMB))
  prob_GLP <- mean(GLP_NMB>pmax(Baseline_NMB_row,SGL_NMB))
  
  result <- paste0(
    "Probability SGL is preferred: ", round(prob_SGL, 3), "\n",
    "Probability GLP is preferred: ", round(prob_GLP, 3)
    
  )
  return(result)
}

row_levels <- c(1,2,3,4)
col_levels <- c(1,2,3,4)
col_names <- c("SGL 0 ", "SGL Base", "SGL 25", "SGL 50")
row_names <- c("GLP 0 ", "GLP Base", "GLP 25", "GLP 50")

result <- matrix(NA, nrow = length(col_names), ncol = length(row_names),
                 dimnames = list(row_names, col_names))

for (r in 1:4) {      # GLP row index
  for (c in 1:4) {    # SGL col index
    result[r, c] <- comp_fun(r, c)
  }
}

