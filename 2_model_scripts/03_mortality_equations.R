# Annual mortality equations
## Equations and description of covariates can be found in Hayes et al. (2013).

stats_can_death <- prob_death_stats_can <- read_excel("../1_data/life_table_mortality.xlsx") #Stats can mortality table

prob_DEATH_event <- function(coef_list_1=death_equation_coefficients$Event_Year_1, # First event mortality 
                             coef_list_2 =death_equation_coefficients$Subsequent, # Subsequent event mortality
                             param_list, # Patient parameters
                             hr_list, # List of hazard ratios
                             period){ # Model cycle
  

  if(param_list$DEATH_HIST==1){
    return(0)
  }

  if(sum(param_list$STROKE,param_list$CHF,param_list$IHD,param_list$MI,param_list$RENAL,param_list$AMP)==0){
    
    return(0)
  }
  
  n_diag <- param_list$AGE_DIAG+ period
  
  if(sum(param_list$STROKE_HIST,param_list$CHF_HIST,param_list$IHD_HIST,param_list$MI_HIST,param_list$RENAL_HIST,param_list$AMP_HIST)==0){
    z <- coef_list_1$Lambda +
      param_list$INDIAN*coef_list_1$INDIAN + 
      n_diag*coef_list_1$YEAR +
      param_list$age*coef_list_1$CURR_AGE+
      (param_list$HEART_R)/10*coef_list_1$HEART_R+
      param_list$PVD*coef_list_1$PVD +
      param_list$SMOKER*coef_list_1$SMOKER +
      as.numeric(param_list$AMP)*coef_list_1$AMP_EVENT +
      as.numeric(param_list$IHD)*coef_list_1$IHD_EVENT +
      as.numeric(param_list$MI)*coef_list_1$MI_EVENT   +
      as.numeric(param_list$RENAL)*coef_list_1$RENAL_EVENT  +
      as.numeric(param_list$STROKE)*coef_list_1$STROKE_EVENT
  }else{
    z <- coef_list_2$Lambda +
      param_list$ATFIB*coef_list_2$ATFIB+
      param_list$HDL*10*coef_list_2$HDL+
      param_list$age*coef_list_2$CURR_AGE+
      param_list$PVD*coef_list_2$PVD +
      param_list$WBC*coef_list_2$WBC+
      as.numeric(param_list$AMP_HIST == 0)*(param_list$AMP)*coef_list_2$AMP_EVENT +
      as.numeric(param_list$AMP_HIST == 1)*(param_list$AMP)*coef_list_2$AMP2_EVENT+
      as.numeric(param_list$IHD)*coef_list_2$IHD_EVENT +
      as.numeric(param_list$MI)*coef_list_2$MI_EVENT   +
      as.numeric(param_list$STROKE)*coef_list_2$STROKE_EVENT+
      as.numeric(param_list$MI_HIST>=1)*coef_list_2$MI_HIST+
      as.numeric(param_list$AMP_HIST>=1)*coef_list_2$AMP_HIST + 
      as.numeric(param_list$IHD_HIST>=1)*coef_list_2$IHD_HIST+
      as.numeric(param_list$RENAL_HIST>=1)*coef_list_2$RENAL_HIST 

  }
  
  
  
  prob_survival_current_year<- exp(-z)/(1+exp(-z))
  
  prob <- 1- exp(log(prob_survival_current_year)*hr_list$DEATH)
  

  if((period+1)>4){ # After year 4, probability of death is taken as maximum of model predicted mortality and life table mortality. 
    prob_btx <- filter(stats_can_death,age==param_list$age)$prob
    prob <- max(prob,prob_btx)
  }

  return(prob)
}


prob_DEATH_background <- function(coef_list_1=death_equation_coefficients$No_Hist_No_Event, # No event this period and no prior event.
                                  coef_list_2 =death_equation_coefficients$Hist_No_Event, # No event this period but prior event.
                                  param_list, # Patient parameters
                                  hr_list, # List of hazard ratios
                                  period){ # Model cycle
  
  if(param_list$DEATH_HIST==1){
    return(0)
  }
  

  if(sum(param_list$STROKE,param_list$CHF,param_list$IHD,param_list$MI,param_list$RENAL,param_list$AMP)>0){
    return(0)
  }
  
  if(sum(param_list$STROKE_HIST,param_list$CHF_HIST,param_list$IHD_HIST,param_list$MI_HIST,param_list$RENAL_HIST,param_list$AMP_HIST)==0){
    z <- coef_list_1$Lambda +
      param_list$FEMALE*coef_list_1$FEMALE+
      param_list$SMOKER*coef_list_1$SMOKER
    
    integrated_hazard_current <- ((coef_list_1$rho)^-1)*exp(z)*(exp(coef_list_1$rho*(param_list$age))-1)*hr_list$DEATH
    integrated_hazard_future <- ((coef_list_1$rho)^-1)*exp(z)*(exp(coef_list_1$rho*(param_list$age+1))-1)*hr_list$DEATH
    prob <- 1 - exp(integrated_hazard_current-integrated_hazard_future)
    
  }else{
    z <- coef_list_2$Lambda +
      as.numeric(param_list$BMI < 18.5)*coef_list_2$BMI_cat1+
      as.numeric(param_list$BMI >= 25)*coef_list_2$BMI_cat3+
      param_list$MIC_ALB*coef_list_2$MIC_ALB+ 
      param_list$SMOKER*coef_list_2$SMOKER +
      param_list$WBC*coef_list_2$WBC+
      as.numeric(param_list$AMP_HIST>=1)*coef_list_2$AMP_HIST+
      as.numeric(param_list$RENAL_HIST>=1)*coef_list_2$RENAL_HIST +
      as.numeric(param_list$CHF_HIST>=1)*coef_list_2$CHF_HIST + 
      as.numeric(param_list$STROKE_HIST>=1)*coef_list_2$STROKE_HIST
    
    integrated_hazard_current <- ((coef_list_2$rho)^-1)*exp(z)*(exp(coef_list_2$rho*(param_list$age))-1)*hr_list$DEATH
    integrated_hazard_future <- ((coef_list_2$rho)^-1)*exp(z)*(exp(coef_list_2$rho*(param_list$age+1))-1)*hr_list$DEATH
    prob <- 1 - exp(integrated_hazard_current-integrated_hazard_future)
    
  }
  
  if((period+1)>4){ # After year 4, probability of death is taken as maximum of model predicted mortality and life table mortality. 
    prob_btx <- filter(stats_can_death,age==param_list$age)$prob
    prob <- max(prob,prob_btx)
  }

  return(prob)
}

