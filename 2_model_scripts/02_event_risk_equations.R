# Probability of event equations
## Used to estimate diabetes related events on annual basis.
## Equations and description of covariates can be found in Hayes et al. (2013).

prob_CHF<- function(coef_list = event_equation_coefficients$CHF, # Equation coefficients
                    hr_list, # List of Hazard Ratios 
                    param_list, # Patient parameters
                    period){ # Model cycle

  if(param_list$DEATH_HIST==1){
    return(0)
  }
  if(param_list$CHF_HIST != 0){
    return(0)
  }
  
  z <- coef_list$Lambda +
    (param_list$diag)*coef_list$AGE_DIAG+
    param_list$ATFIB*coef_list$ATFIB+
    param_list$BMI*coef_list$BMI+
    min(60,param_list$eGFR)/10*coef_list$eGFR_sub_60+
    param_list$LDL*10*coef_list$LDL +
    param_list$MIC_ALB*coef_list$MIC_ALB +
    param_list$PVD*coef_list$PVD+
    as.numeric(param_list$AMP_HIST>=1)*coef_list$AMP_HIST+
    as.numeric(param_list$ULCER_HIST>=1)*coef_list$ULCER_HIST
  
  integrated_hazard_current <- ((param_list$AGE_DIAG+period)^coef_list$rho)*exp(z)*hr_list$CHF
  integrated_hazard_future <- ((param_list$AGE_DIAG+period+1)^coef_list$rho)*exp(z)*hr_list$CHF
  prob <- 1 - exp(integrated_hazard_current-integrated_hazard_future)
  
  return(prob)
}

prob_IHD<- function(coef_list = event_equation_coefficients$IHD,
                    hr_list,
                    param_list,
                    period){
  if(param_list$DEATH_HIST==1){
    return(0)
  }
  if(param_list$IHD_HIST != 0){
    return(0)
  }
  
  z <- coef_list$Lambda +(param_list$diag)*coef_list$AGE_DIAG+
    param_list$FEMALE*coef_list$FEMALE+
    (param_list$eGFR/10)*coef_list$eGFR+
    param_list$HDL*10*coef_list$HDL +
    param_list$LDL*10*coef_list$LDL +
    param_list$PVD*coef_list$PVD+
    (param_list$SBP/10)*coef_list$SBP+
    as.numeric(param_list$AMP_HIST>=1)*coef_list$AMP_HIST+
    as.numeric(param_list$CHF_HIST>=1)*coef_list$CHF_HIST
  
  integrated_hazard_current <- ((param_list$AGE_DIAG+period)^coef_list$rho)*exp(z)*hr_list$IHD
  integrated_hazard_future <- ((param_list$AGE_DIAG+period+1)^coef_list$rho)*exp(z)*hr_list$IHD
  prob <- 1 - exp(integrated_hazard_current-integrated_hazard_future)
  
  return(prob)
}

prob_MI_Female_1 <- function(coef_list = event_equation_coefficients$MI_Female_1,
                             hr_list,
                             param_list,
                             period){
  
  if(param_list$DEATH_HIST==1){
    return(0)
  }
  if(param_list$FEMALE != 1){
    return(0)
  }
  if(param_list$MI_HIST > 0){
    return(0)
  }
  
  z <- coef_list$Lambda +
    param_list$AFRO*coef_list$AFRO+
    (param_list$diag)*coef_list$AGE_DIAG+
    min(60,param_list$eGFR)/10*coef_list$eGFR_sub_60+
    max(param_list$eGFR-60,0)/10*coef_list$eGFR_super_60+
    param_list$HbA1C*coef_list$HbA1C+
    as.numeric(param_list$LDL*10>35)*(param_list$LDL*10-35)*coef_list$LDL_super_35 +
    param_list$MIC_ALB*coef_list$MIC_ALB +
    param_list$PVD*coef_list$PVD+
    (param_list$SBP/10)*coef_list$SBP+
    param_list$SMOKER*coef_list$SMOKER+
    param_list$WBC*coef_list$WBC+
    as.numeric(param_list$CHF_HIST>=1)*coef_list$CHF_HIST+
    as.numeric(param_list$IHD_HIST>=1)*coef_list$IHD_HIST
  
  integrated_hazard_current <- ((param_list$AGE_DIAG+period)^coef_list$rho)*exp(z)*hr_list$MI_Female_1
  integrated_hazard_future <- ((param_list$AGE_DIAG+period+1)^coef_list$rho)*exp(z)*hr_list$MI_Female_1
  prob <- 1 - exp(integrated_hazard_current-integrated_hazard_future)
  
  return(prob)
}

prob_MI_Male_1 <- function(coef_list = event_equation_coefficients$MI_Male_1,
                           hr_list,
                           param_list,
                           period){
  
  if(param_list$DEATH_HIST==1){
    return(0)
  }
  if(param_list$FEMALE != 0){
    return(0)
  }
  if(param_list$MI_HIST > 0){
    return(0)
  }
  
  z <- coef_list$Lambda +
    param_list$ATFIB*coef_list$ATFIB+
    (param_list$diag)*coef_list$AGE_DIAG+
    param_list$INDIAN*coef_list$INDIAN+
    param_list$AFRO*coef_list$AFRO+
    param_list$HbA1C*coef_list$HbA1C +
    param_list$HDL*10*coef_list$HDL +
    param_list$LDL*10*coef_list$LDL+
    param_list$MIC_ALB*coef_list$MIC_ALB+
    param_list$PVD*coef_list$PVD+
    (param_list$SBP/10)*coef_list$SBP+
    param_list$SMOKER*coef_list$SMOKER+
    param_list$WBC*coef_list$WBC+
    as.numeric(param_list$AMP_HIST>=1)*coef_list$AMP_HIST +
    as.numeric(param_list$CHF_HIST>=1)*coef_list$CHF_HIST +
    as.numeric(param_list$IHD_HIST>=1)*coef_list$IHD_HIST +
    as.numeric(param_list$STROKE_HIST>=1)*coef_list$STROKE_HIST
  
  integrated_hazard_current <- (exp(z)*(param_list$AGE_DIAG+period))*hr_list$MI_Male_1
  integrated_hazard_future <- exp(z)*((param_list$AGE_DIAG+period+1))*hr_list$MI_Male_1
  prob <- 1 - exp(integrated_hazard_current-integrated_hazard_future)
  
  return(prob)
}

prob_STROKE_1 <- function(coef_list = event_equation_coefficients$STROKE_1,
                          hr_list,
                          param_list,
                          period){
  
  if(param_list$DEATH_HIST==1){
    return(0)
  }
  
  if ((param_list$STROKE_HIST>=1)){
    return(0)
  }
  
  z <- coef_list$Lambda +
    (param_list$diag)*coef_list$AGE_DIAG+
    param_list$FEMALE*coef_list$FEMALE+
    param_list$ATFIB*coef_list$ATFIB+
    min(60,param_list$eGFR)/10*coef_list$eGFR_sub_60+
    max(param_list$eGFR-60,0)/10*coef_list$eGFR_super_60+
    param_list$HbA1C*coef_list$HbA1C+
    param_list$LDL*10*coef_list$LDL +
    param_list$MIC_ALB*coef_list$MIC_ALB +
    (param_list$SBP/10)*coef_list$SBP+
    param_list$SMOKER*coef_list$SMOKER+
    param_list$WBC*coef_list$WBC+
    as.numeric(param_list$AMP_HIST>=1)*coef_list$AMP_HIST+
    as.numeric(param_list$IHD_HIST>=1)*coef_list$IHD_HIST
  
  integrated_hazard_current <- ((param_list$AGE_DIAG+period)^coef_list$rho)*exp(z)*hr_list$STROKE_1
  integrated_hazard_future <- ((param_list$AGE_DIAG+period+1)^coef_list$rho)*exp(z)*hr_list$STROKE_1
  prob <- 1 - exp(integrated_hazard_current-integrated_hazard_future)
  
  return(prob)
}

prob_STROKE_2 <- function(coef_list = event_equation_coefficients$STROKE_2,
                          hr_list,
                          param_list,
                          period){
  
  if(param_list$DEATH_HIST==1){
    return(0)
  }
  
  if(param_list$STROKE_HIST!=1){
    return(0)
  }
  
  z <- coef_list$Lambda +
    (param_list$diag)*coef_list$AGE_DIAG+
    param_list$MIC_ALB*coef_list$MIC_ALB +
    param_list$SMOKER*coef_list$SMOKER
  
  integrated_hazard_current <- ((param_list$AGE_DIAG+period)^coef_list$rho)*exp(z)*hr_list$STROKE_2
  integrated_hazard_future <- ((param_list$AGE_DIAG+period+1)^coef_list$rho)*exp(z)*hr_list$STROKE_2
  prob <- 1 - exp(integrated_hazard_current-integrated_hazard_future)
  
  return(prob)
}

prob_AMP_1_No_Ulc <- function(coef_list = event_equation_coefficients$AMP_1_No_Ulc,
                              hr_list,
                              param_list,
                              period){
  
  if(param_list$DEATH_HIST==1){
    return(0)
  }
  if(param_list$AMP_HIST !=0){
    return(0)
  } 
  
  if(param_list$ULCER_HIST !=0){
    return(0)
  } 
  
  z <- coef_list$Lambda +
    (param_list$diag)*coef_list$AGE_DIAG+
    param_list$FEMALE*coef_list$FEMALE+
    param_list$ATFIB*coef_list$ATFIB+
    param_list$HbA1C*coef_list$HbA1C+
    param_list$HDL*10*coef_list$HDL +
    (param_list$HEART_R/10)*coef_list$HEART_R+
    param_list$MIC_ALB*coef_list$MIC_ALB +
    param_list$PVD*coef_list$PVD+
    (param_list$SBP/10)*coef_list$SBP+
    param_list$WBC*coef_list$WBC+
    as.numeric(param_list$STROKE_HIST>=1)*coef_list$STROKE_HIST
  
  integrated_hazard_current <- ((param_list$AGE_DIAG+period)^coef_list$rho)*exp(z)*hr_list$AMP_1_No_Ulc
  integrated_hazard_future <- ((param_list$AGE_DIAG+period+1)^coef_list$rho)*exp(z)*hr_list$AMP_1_No_Ulc
  prob <- 1 - exp(integrated_hazard_current-integrated_hazard_future)
  
  return(prob)
}


prob_MI_2 <- function(coef_list = event_equation_coefficients$MI_2,
                      hr_list,
                      param_list,
                      period){

  if(param_list$DEATH_HIST==1){
    return(0)
  }
  if(param_list$MI_HIST!=1){
    return(0)
  }
  
  z <- coef_list$Lambda +
    param_list$LDL*10*coef_list$LDL+
    param_list$MIC_ALB*coef_list$MIC_ALB
  
  integrated_hazard_current <- (exp(z)*(param_list$AGE_DIAG+period))*hr_list$MI_2
  integrated_hazard_future <- exp(z)*((param_list$AGE_DIAG+period+1))*hr_list$MI_2
  prob <- 1 - exp(integrated_hazard_current-integrated_hazard_future)
  
  return(prob)
}

prob_AMP_1_Ulc <- function(coef_list = event_equation_coefficients$AMP_1_Ulc,
                           hr_list,
                           param_list,
                           period){
  
  if(param_list$DEATH_HIST==1){
    return(0)
  }
  if(param_list$AMP_HIST !=0){
    return(0)
  }
  if(param_list$ULCER_HIST ==0){
    return(0)
  } 
  
  z <- coef_list$Lambda +
    (param_list$diag)*coef_list$AGE_DIAG+
    param_list$PVD*coef_list$PVD
  
  integrated_hazard_current <- (exp(z)*(param_list$AGE_DIAG+period))*hr_list$AMP_1_Ulc
  integrated_hazard_future <- exp(z)*((param_list$AGE_DIAG+period+1))*hr_list$AMP_1_Ulc
  prob <- 1 - exp(integrated_hazard_current-integrated_hazard_future)
  
  return(prob)
}


prob_AMP_2 <- function(coef_list = event_equation_coefficients$AMP_2,
                       hr_list,
                       param_list,
                       period){
  
  if(param_list$DEATH_HIST==1){
    return(0)
  }
  if(param_list$AMP_HIST!=1){
    return(0)
  }
  
  z <- coef_list$Lambda +param_list$HbA1C*coef_list$HbA1C
  
  integrated_hazard_current <- (exp(z)*(param_list$AGE_DIAG+period))*hr_list$AMP_2
  integrated_hazard_future <- exp(z)*((param_list$AGE_DIAG+period+1))*hr_list$AMP_2
  prob <- 1 - exp(integrated_hazard_current-integrated_hazard_future)
  
  return(prob)
}

prob_ULCER <- function(coef_list = event_equation_coefficients$ULCER,
                       hr_list,
                       param_list,
                       period){
  
  if(param_list$DEATH_HIST==1){
    return(0)
  }
  if(param_list$ULCER_HIST>=1){
    return(0)
  }
  
  z <- coef_list$Lambda +
    (param_list$diag)*coef_list$AGE_DIAG+
    param_list$FEMALE*coef_list$FEMALE+
    param_list$HbA1C*coef_list$HbA1C+
    param_list$BMI*coef_list$BMI +
    param_list$PVD*coef_list$PVD 
  
  e <- exp(1)
  prob <- 1 - e^(-z)/(1+e^(-z))
  return(prob)
}


prob_BLIND <- function(coef_list = event_equation_coefficients$BLIND,
                       hr_list,
                       param_list,
                       period){

  if(param_list$DEATH_HIST==1){
    return(0)
  }
  if(param_list$BLIND_HIST>=1){
    return(0)
  }
  
  z <- coef_list$Lambda +
    (param_list$diag)*coef_list$AGE_DIAG+
    param_list$HbA1C*coef_list$HbA1C+
    (param_list$HEART_R/10)*coef_list$HEART_R+
    (param_list$SBP/10)*coef_list$SBP+
    param_list$WBC*coef_list$WBC+
    as.numeric(param_list$CHF_HIST>=1)*coef_list$CHF_HIST+
    as.numeric(param_list$IHD_HIST>=1)*coef_list$IHD_HIST
  
  integrated_hazard_current <- (exp(z)*(param_list$AGE_DIAG+period))*hr_list$BLIND
  integrated_hazard_future <- exp(z)*((param_list$AGE_DIAG+period+1))*hr_list$BLIND
  prob <- 1 - exp(integrated_hazard_current-integrated_hazard_future)
  
  return(prob)
  
  
}

prob_RENAL <- function(coef_list = event_equation_coefficients$RENAL,
                       hr_list,
                       param_list,
                       period){
  
  if(param_list$DEATH_HIST==1){
    return(0)
  }
  if(param_list$RENAL_HIST>=1){
    return(0)
  }
  
  z <- coef_list$Lambda +
    (param_list$diag)*coef_list$AGE_DIAG+
    param_list$FEMALE*coef_list$FEMALE+
    param_list$AFRO*coef_list$AFRO+
    param_list$BMI*coef_list$BMI+
    min(60,param_list$eGFR)/10*coef_list$eGFR_sub_60+
    max(param_list$eGFR-60,0)/10*coef_list$eGFR_super_60+
    param_list$HAEM*coef_list$HAEM+
    param_list$LDL*10*coef_list$LDL+
    param_list$MIC_ALB*coef_list$MIC_ALB+
    (param_list$SBP/10)*coef_list$SBP+
    param_list$WBC*coef_list$WBC+
    as.numeric(param_list$AMP_HIST>=1)*coef_list$AMP_HIST+
    as.numeric(param_list$BLIND_HIST>=1)*coef_list$BLIND_HIST
  
  integrated_hazard_current <- (exp(z)*(param_list$AGE_DIAG+period))*hr_list$RENAL
  integrated_hazard_future <- exp(z)*((param_list$AGE_DIAG+period+1))*hr_list$RENAL
  prob <- 1 - exp(integrated_hazard_current-integrated_hazard_future)
  
  return(prob)
}




