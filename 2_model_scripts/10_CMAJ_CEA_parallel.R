rm(list=ls())
library(tidyverse);library(readxl);library(data.table);library(doParallel);library(foreach);library(magrittr)

source("../2_scripts/00_coefficient_loader.R")
source("../2_scripts/01_dynamic_factor_functions.R")
source("../2_scripts/02_event_risk_equations.R")
source("../2_scripts/03_mortality_equations.R")
source("../2_scripts/04_risk_factor_initiation.R")
# source("") # Loading in patient data (initial_char)
source("../2_scripts/09_CMAJ_CEA.R")

# resamples <- as.data.frame(readRDS("../1_data/CMAJ_recalib_results.rds")$resample) # Calibrated Posterior Samples
# mod_samples_df <- readRDS(file='../1_data/mod_samples_iter.rds') # Model param
# QALY_samples_df <- readRDS(file='../1_data/QALY_samples_iter.rds') # QALY param
# cost_samples_df <- readRDS(file='../1_data/cost_samples_iter.rds') # Cost param

# n_cores <- Number of cores

cluster <- makeCluster(n_cores)
registerDoParallel(cluster)

resample_results <- foreach(i=1:3000,.packages = c('tidyverse','magrittr','data.table'),.export=ls(globalenv())) %dopar% {
  
  iter_result <- CEA_5_arm(param.input = resamples[i,], # Posterior sample
                           n_T=50, # Time horizon
                           n_P=50, # Number of simulations for each patient
                           n_I=nrow(initial_char), # Number of patients
                           QALY_list=QALY_samples_df[i,], # QALY decrements sample
                           cost_list=cost_samples_df[i,], # Costs sample
                           init=initial_char, # Initial patient profile
                           mod_list=mod_samples_df[i,] # Model sample (discontinuation rates)
  )  
  
  iter_str <- sprintf('%04d',i)
  # saveRDS(iter_result,file=paste0('',iter_str,'.rds'))
}

stopCluster(cl=cluster)