library(readxl);library(tidyverse);library(magrittr)

HbA1c_coefs <- list(0.054349,0.0659615,0.0459386,0.723916,0.141485,0.0807017,1.419227)
names(HbA1c_coefs) <- c('k_female','k_black','k_asian','k_lag_y','k_log_year','k_y_baseline','k_constant')

HDL_coefs <- list(0.042954,0.0506379,0.6034803,0,0.2195102,0.1702364)
names(HDL_coefs) <- c('k_female','k_black','k_lag_y','k_log_year','k_y_baseline','k_constant')

LDL_coefs <- list(0.0646866,-0.0502647,-0.0742648,0.5783309,-0.042305,0.2103175,0.7626524)
names(LDL_coefs) <- c('k_female','k_black','k_asian','k_lag_y','k_log_year','k_y_baseline','k_constant')

SysBP_coefs <- list(0.6844309,-1.393424,0.6688859,0.5695298,0.1177178,29.0068)
names(SysBP_coefs) <- c('k_female','k_asian','k_lag_y','k_log_year','k_y_baseline','k_constant')

BMI_coefs <- list(0.0449977,-0.09438,-0.087438,0.9524883,-0.1645831,0.0344105,0.8298294)
names(BMI_coefs) <- c('k_female','k_black','k_asian','k_lag_y','k_log_year','k_y_baseline','k_constant')

heart_rate_coefs <- list(1.005878,0,0,0.3266623,0.9182514,0.2722153,31.23107)
names(heart_rate_coefs) <- c('k_female','k_lag_Hb1Ac','k_lag_BMI','k_lag_y','k_log_year','k_y_baseline','k_constant')

Haem_coefs <- list(-0.3490886,-0.1853731,0,0,-0.325786,0.6922763,5.039604)
names(Haem_coefs) <- c('k_female','k_black','k_lag_SysBP','k_lag_y','k_log_year','k_y_baseline','k_constant')

WBC_coefs <- list(0.0872232,0.3310017,0,0,0,0.4604834,0.1668945,0.2920528,1.445517)
names(WBC_coefs) <- c('k_female','k_black','k_lag_Hb1Ac','k_lag_BMI','k_lag_SysBP','k_lag_y','k_log_year','k_y_baseline','k_constant')

factor_coefs_list_base <- list(HbA1c_coefs,HDL_coefs,LDL_coefs,SysBP_coefs,BMI_coefs,heart_rate_coefs,Haem_coefs,WBC_coefs)
names(factor_coefs_list_base) <- list('HbA1c','HDL','LDL','SysBP','BMI','heart_rate','Haem','WBC')


HbA1c_Predictor <- function(coef_list,m.F,period){
  
  HbA1c_baseline <- m.F['HbA1C',1]
  n_diag <- m.F['AGE_DIAG',1] + period-1
  prior_value <- m.F['HbA1C',period-1]
  
  new_value <- coef_list$k_constant + (HbA1c_baseline*coef_list$k_y_baseline) + (log(n_diag)*coef_list$k_log_year) + (prior_value*coef_list$k_lag_y)
  
  if (m.F['FEMALE',1]==1){
    new_value = new_value + coef_list$k_female
  }
  if (m.F['AFRO',1]==1){
    new_value = new_value + coef_list$k_black
  }
  if (m.F['INDIAN',1]==1){
    new_value = new_value + coef_list$k_asian
  }
  return(new_value)
}


LDL_Predictor <- function(coef_list,m.F,period){
  
  LDL_baseline <- m.F['LDL',1]
  n_diag <- m.F['AGE_DIAG',1] + period-1
  prior_value <- m.F['LDL',period-1]
  
  new_value <- coef_list$k_constant + (LDL_baseline*coef_list$k_y_baseline) + (log(n_diag)*coef_list$k_log_year) + (prior_value*coef_list$k_lag_y)
  
  if (m.F['FEMALE',1]==1){
    new_value = new_value + coef_list$k_female
  }
  if (m.F['AFRO',1]==1){
    new_value = new_value + coef_list$k_black
  }
  if (m.F['INDIAN',1]==1){
    new_value = new_value + coef_list$k_asian
  }
  return(new_value)
}

#


HDL_Predictor <- function(coef_list,m.F,period){
  
  HDL_baseline <- m.F['HDL',1]
  n_diag <- m.F['AGE_DIAG',1] + period-1
  prior_value <- m.F['HDL',period-1]
  
  new_value <- coef_list$k_constant + (HDL_baseline*coef_list$k_y_baseline) + (log(n_diag)*coef_list$k_log_year) + (prior_value*coef_list$k_lag_y)
  
  if (m.F['FEMALE',1]==1){
    new_value = new_value + coef_list$k_female
  }
  if (m.F['AFRO',1]==1){
    new_value = new_value + coef_list$k_black
  }
  return(new_value)
}

#

SysBP_Predictor <- function(coef_list,m.F,period){
  
  SysBP_baseline <- m.F['SBP',1]
  n_diag <- m.F['AGE_DIAG',1] + period-1
  prior_value <- m.F['SBP',period-1]
  
  new_value <- coef_list$k_constant + (SysBP_baseline*coef_list$k_y_baseline) + (log(n_diag)*coef_list$k_log_year) + (prior_value*coef_list$k_lag_y)
  
  if (m.F['FEMALE',1]==1){
    new_value = new_value + coef_list$k_female
  }
  
  if (m.F['INDIAN',1] ==1){
    new_value = new_value + coef_list$k_asian
  }
  return(new_value)
}

#

BMI_Predictor <- function(coef_list,m.F,period){
  
  BMI_baseline <- m.F['BMI',1]
  n_diag <- m.F['AGE_DIAG',1] + period-1
  prior_value <- m.F['BMI',period-1]
  
  new_value <- coef_list$k_constant + (BMI_baseline*coef_list$k_y_baseline) + (log(n_diag)*coef_list$k_log_year) + (prior_value*coef_list$k_lag_y)
  
  if (m.F['FEMALE',1]==1){
    new_value = new_value + coef_list$k_female
  }
  
  if (m.F['AFRO',1]==1){
    new_value = new_value + coef_list$k_black
  }
  if (m.F['INDIAN',1]==1){
    new_value = new_value + coef_list$k_asian
  }
  return(new_value)
}

#


heart_rate_Predictor <- function(coef_list,m.F,period){
  
  heart_rate_baseline <- m.F['HEART_R',1]
  n_diag <- m.F['AGE_DIAG',1] + period-1
  prior_value <- m.F['HEART_R',period-1]

  new_value <- coef_list$k_constant + (coef_list$k_y_baseline*heart_rate_baseline) + (log(n_diag)*coef_list$k_log_year) + (prior_value*coef_list$k_lag_y)
  
  if (m.F['FEMALE',1]==1){
    new_value = new_value + coef_list$k_female
  }
  return(new_value)
}

#

Haem_Predictor <- function(coef_list,m.F,period){
  
  Haem_baseline <- m.F['HAEM',1]
  n_diag <- m.F['AGE_DIAG',1] + period-1
  prior_value <- m.F['HAEM',period-1]

  
  
  new_value <- coef_list$k_constant + (coef_list$k_y_baseline*Haem_baseline) + (log(n_diag)*coef_list$k_log_year) + (prior_value*coef_list$k_lag_y) 
  
  if (m.F['FEMALE',1]==1){
    new_value = new_value + coef_list$k_female
  }
  
  if (m.F['AFRO',1]==1){
    new_value = new_value + coef_list$k_black
  }
  
  return(new_value)
}

#

WBC_Predictor <- function(coef_list,m.F,period){
  
  WBC_baseline <- m.F['WBC',1]
  n_diag <- m.F['AGE_DIAG',1] + period-1
  prior_value <- m.F['WBC',period-1]

  
  new_value <-  coef_list$k_constant + ( coef_list$k_y_baseline*WBC_baseline) + (log(n_diag)* coef_list$k_log_year) + (prior_value* coef_list$k_lag_y)
  if (m.F['FEMALE',1]==1){
    new_value = new_value +  coef_list$k_female
  }
  
  if (m.F['AFRO',1]==1){
    new_value = new_value +  coef_list$k_black
  }
  
  return(new_value)
}




factor_names <- c('AGE_DIAG','FEMALE','AFRO','INDIAN','ATFIB','BMI','BMI_cat1','BMI_cat3','eGFR','eGFR_super_60','eGFR_sub_60','HAEM','HbA1C','HDL',
                  'HEART_R','LDL','LDL_super_35','MIC_ALB','PVD','SBP','SMOKER','WBC','AMP_HIST','BLIND_HIST','CHF_HIST','IHD_HIST','MI_HIST','STROKE_HIST','ULCER_HIST','RENAL_HIST','AMP','BLIND','CHF','IHD','MI','STROKE','ULCER','DEATH','age','MEDICATION','weight','height')

initiate_factor <- function(factor_coefs_list=factor_coefs_list_base,v.initial_factors,n_t){
  
  n_f <- length(v.initial_factors)
  # creating matrix of factor progression over time for individual i
  m.F <- matrix(nrow = n_f, ncol = n_t,
                dimnames = list(names(v.initial_factors),
                                paste("cycle", 1:n_t, sep =" "))) 
  
  m.F[, 1] <-v.initial_factors
  
  # First input the factors that don't change
  m.F['SMOKER',]   <- m.F['SMOKER',1]
  m.F['FEMALE',]   <- m.F['FEMALE',1]
  m.F['INDIAN',]   <- m.F['INDIAN',1]
  m.F['AFRO',]     <- m.F['AFRO',1]
  m.F['age',]      <- m.F['age',1]:(n_t - 1 + m.F['age',1])
  m.F['AGE_DIAG',] <- m.F['AGE_DIAG',1]
  
  m.F['STROKE_HIST',] <- m.F['STROKE_HIST',1]
  m.F['AMP_HIST',]    <- m.F['AMP_HIST',1]
  m.F['IHD_HIST',]    <- m.F['IHD_HIST',1]
  m.F['MI_HIST',]     <- m.F['MI_HIST',1]
  m.F['RENAL_HIST',]  <- m.F['RENAL_HIST',1]
  m.F['BLIND_HIST',]  <- m.F['BLIND_HIST',1]
  m.F['ULCER_HIST',]  <- m.F['ULCER_HIST',1]
  m.F['CHF_HIST',]    <- m.F['CHF_HIST',1]
  m.F['height',]      <- m.F['height',1]
  
  m.F['AMP',]    <- m.F['AMP',1]
  m.F['BLIND',]  <- m.F['BLIND',1]
  m.F['CHF',]    <- m.F['CHF',1]
  m.F['IHD',]    <- m.F['IHD',1]
  m.F['MI',]     <- m.F['MI',1]
  m.F['STROKE',] <- m.F['STROKE',1]
  m.F['ULCER',]  <- m.F['ULCER',1]
  m.F['RENAL',]  <- m.F['RENAL',1]
  m.F['DEATH',]  <- m.F['DEATH',1]
  
  m.F['prob_AMP_2',] <- 0
  m.F['prob_AMP_1_ULCER',] <- 0
  m.F['prob_AMP_1_NO_ULCER',] <- 0
  
  m.F['prob_BLIND',] <- 0
  m.F['prob_CHF',] <- 0
  m.F['prob_IHD',] <- 0
  
  m.F['prob_MI_2',] <- 0
  m.F['prob_MI_MALE_1',] <- 0
  m.F['prob_MI_FEMALE_1',] <- 0
  
  m.F['prob_STROKE_1',] <- 0
  m.F['prob_STROKE_2',] <- 0
  
  m.F['prob_ULCER',] <- 0
  m.F['prob_RENAL',] <- 0
  m.F['prob_DEATH_background',] <- 0
  m.F['prob_DEATH_event',] <- 0
  m.F['DEAD',] <- 0
  m.F['CV_death',] <- 0
  
  m.F['diag',] <- m.F['age',1]- m.F['AGE_DIAG',1]
  
  m.F['MACE',] <- 0
  m.F['MACE_HIST',] <- 0
  m.F['DEATH_HIST',] <- 0
  m.F['disc',] <- 0
  m.F['QALY',] <- 0
  m.F['COST',] <- 0
  
  m.F['TREATMENT_COST_SGL',] <- 0
  m.F['TREATMENT_COST_GLP',] <- 0
  m.F['TREATMENT_QALY',] <- 0
  m.F['BMI_QALY',] <- 0

  
  m.F['MRF',] <- m.F['MRF',1]
  
  m.F['ASCVD',] <- m.F['ASCVD',1]
  
  m.F['individual',] <- c(rep(m.F['individual',1],n_t))
  
  
  
  
  for (i in 2:(n_t)){
    
  
    m.F['HbA1C',i] <- HbA1c_Predictor(factor_coefs_list_base$HbA1c,m.F,i)
    m.F['HDL',i] <- HDL_Predictor(factor_coefs_list_base$HDL,m.F,i)
    m.F['LDL',i] <- LDL_Predictor(factor_coefs_list_base$LDL,m.F,i)
    m.F['SBP',i] <- SysBP_Predictor(factor_coefs_list_base$SysBP,m.F,i)
    m.F['BMI',i] <- BMI_Predictor(factor_coefs_list_base$BMI,m.F,i)
    m.F['HEART_R',i] <- heart_rate_Predictor(factor_coefs_list_base$heart_rate,m.F,i)
    m.F['HAEM',i] <- Haem_Predictor(factor_coefs_list_base$Haem,m.F,i)
    m.F['WBC',i] <- WBC_Predictor(factor_coefs_list_base$WBC,m.F,i)

    m.F['PVD',i] <- ifelse(prob_PVD(m.F=m.F,period=i)>runif(1),1,m.F['PVD',i-1])
    m.F['PVD_diag',i] <- ifelse(m.F['PVD',i]!=m.F['PVD',i-1],1,0)
    m.F['MIC_ALB',i] <- ifelse(prob_MIC_ALB(m.F=m.F,period=i)>runif(1),1,m.F['MIC_ALB',i-1])
    m.F['ATFIB',i] <- ifelse(prob_ATFIB(m.F=m.F,period=i)>runif(1),1,m.F['ATFIB',i-1])
    
    
    if(m.F['eGFR',i-1]>60){
      m.F['eGFR',i] <- ifelse(prob_eGFR_switch(m.F=m.F,period=i)>runif(1),eGFR_sub_60_Predictor(m.F=m.F,period=i),eGFR_sup_60_Predictor(m.F=m.F,period=i))
      
    }else{
      m.F['eGFR',i] <- eGFR_sub_60_Predictor(m.F=m.F,period=i)
    }
  }
  return(m.F)
}



initiate_factor_with_decrease <- function(factor_coefs_list=factor_coefs_list_base,m.f.input,n_t,HbA1C_decrease,SBP_decrease,weight_decrease){
  
  m.F <- t(as.data.frame(m.f.input))
  
  
  m.F['HbA1C',1] <- m.F['HbA1C',1] +HbA1C_decrease
  m.F['weight',1] <- m.F['weight',1] +weight_decrease
  m.F['BMI',1] <- m.F['weight',1]/((m.F['height',1])^2)
  m.F['SBP',1] <- m.F['SBP',1] +SBP_decrease
  
  
  for (i in 2:(n_t)){
    
    m.F['HbA1C',i] <- HbA1c_Predictor(factor_coefs_list_base$HbA1c,m.F,i)
    m.F['SBP',i] <- SysBP_Predictor(factor_coefs_list_base$SysBP,m.F,i)
    m.F['BMI',i] <- BMI_Predictor(factor_coefs_list_base$BMI,m.F,i)
    
    m.F['PVD',i] <- ifelse(m.F['PVD',i-1]==1,
                           1,
                           ifelse(prob_PVD(m.F=m.F,period=i)>runif(1),1,0))
    
    m.F['MIC_ALB',i] <- ifelse(m.F['MIC_ALB',i-1]==1,
                           1,
                           ifelse(prob_MIC_ALB(m.F=m.F,period=i)>runif(1),1,0))
    
    
    m.F['ATFIB',i] <- ifelse(m.F['ATFIB',i-1]==1,
                           1,
                           ifelse(prob_ATFIB(m.F=m.F,period=i)>runif(1),1,0))
    if(m.F['eGFR',i-1]>60){
      m.F['eGFR',i] <- ifelse(prob_eGFR_switch(m.F=m.F,period=i)>runif(1),eGFR_sub_60_Predictor(m.F=m.F,period=i),eGFR_sup_60_Predictor(m.F=m.F,period=i))

    }else{
      m.F['eGFR',i] <- eGFR_sub_60_Predictor(m.F=m.F,period=i)
    }
  }
  
  return(m.F)
}

