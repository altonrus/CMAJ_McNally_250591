# Probabilistic risk factor equation functions
## To estimate Albuminuria, PVD, Atrial fibrillation and eGFR progression

prob_MIC_ALB <- function(coef_list=dynamic_coefficients$MIC_ALB,m.F,period){

  z <- coef_list$constant + 
    coef_list$FEMALE*(m.F["FEMALE",1]) +
    coef_list$AGE_DIAG*(m.F['age',1]-m.F['AGE_DIAG',1]) + 
    coef_list$SMOKER*(m.F['SMOKER',1])+ 
    coef_list$SBP*(m.F['SBP',period-1])/10+
    coef_list$HbA1C*(m.F['HbA1C',period-1])+
    coef_list$BMI*(m.F['BMI',period-1])+
    coef_list$HDL*(m.F['HDL',period-1])*10
  
  integrated_hazard_current <- ((m.F['AGE_DIAG',period]+period-1)^coef_list$rho)*exp(z)
  integrated_hazard_future <- ((m.F['AGE_DIAG',period]+period)^coef_list$rho)*exp(z)
  prob <- 1 - exp(integrated_hazard_current-integrated_hazard_future)
  
  return(prob)
}

prob_PVD <- function(coef_list=dynamic_coefficients$PVD,m.F,period){
  
  z <- coef_list$constant + 
    coef_list$AGE_DIAG*(m.F['age',1]-m.F['AGE_DIAG',1]) + 
    coef_list$SMOKER*(m.F['SMOKER',1])+ 
    coef_list$SBP*(m.F['SBP',period-1])/10+
    coef_list$HbA1C*(m.F['HbA1C',period-1])+
    coef_list$BMI*(m.F['BMI',period-1])+
    coef_list$LDL*(m.F['LDL',period-1])*10
  
  integrated_hazard_current <- ((m.F['AGE_DIAG',period]+period-1)^coef_list$rho)*exp(z)
  integrated_hazard_future <- ((m.F['AGE_DIAG',period]+period)^coef_list$rho)*exp(z)
  prob <- 1 - exp(integrated_hazard_current-integrated_hazard_future)
  
  return(prob)
  
}

prob_ATFIB <- function(coef_list=dynamic_coefficients$ATFIB,m.F,period){

  z <- coef_list$constant +
    coef_list$AGE_DIAG*(m.F['age',1]-m.F['AGE_DIAG',1])+
    coef_list$BMI*(m.F['BMI',period-1])
  
  
  integrated_hazard_current <- (exp(z)*(m.F['AGE_DIAG',period]+period-1))
  integrated_hazard_future <- exp(z)*((m.F['AGE_DIAG',period]+period))
  prob <- 1 - exp(integrated_hazard_current-integrated_hazard_future)
  return(prob)

  
}

prob_eGFR_switch <- function(coef_list=dynamic_coefficients$eGFR_switch,m.F,period){
  
  z <- coef_list$constant + 
    coef_list$FEMALE*(m.F['FEMALE',1]) + 
    coef_list$AFRO*(m.F['AFRO',1])+ 
    coef_list$INDIAN*(m.F['INDIAN',1])+
    coef_list$AGE_DIAG*(m.F['age',1]-m.F['AGE_DIAG',1])+
    coef_list$SBP*(m.F['SBP',period-1])/10+
    coef_list$BMI*(m.F['BMI',period-1])+
    coef_list$HDL*(m.F['HDL',period-1])*10+
    coef_list$LDL*(m.F['LDL',period-1])*10
  
  integrated_hazard_current <- ((m.F['AGE_DIAG',period]+period-1)^coef_list$rho)*exp(z)
  integrated_hazard_future <- ((m.F['AGE_DIAG',period]+period)^coef_list$rho)*exp(z)
  prob <- 1 - exp(integrated_hazard_current-integrated_hazard_future)
  
  return(prob)
  
}

eGFR_sub_60_Predictor <- function(coef_list=dynamic_coefficients$eGFR_sub_60,m.F,period){

  z <- coef_list$constant+
    coef_list$FEMALE*(m.F['FEMALE',1]) + 
    coef_list$AFRO*(m.F['AFRO',1])+ 
    coef_list$INDIAN*(m.F['INDIAN',1])+
    coef_list$eGFR*(m.F['eGFR',period-1])+
    coef_list$eGFR_BASE*(m.F['eGFR',1])+
    coef_list$ln_YEAR*log(m.F['AGE_DIAG',1] + period-1)
  
  cdf_1 <- pnorm((0-z)/coef_list$rho)
  cdf_2 <- pnorm((60-z)/coef_list$rho)
  
  pdf_1 <- dnorm((0-z)/coef_list$rho)
  pdf_2 <- dnorm((60-z)/coef_list$rho)
  ret <- z - coef_list$rho*((pdf_1-pdf_2)/(cdf_1-cdf_2))
  return(ret)
}

eGFR_sup_60_Predictor <- function(coef_list=dynamic_coefficients$eGFR_sup_60,m.F,period){

  z <- coef_list$constant+
    coef_list$FEMALE*(m.F['FEMALE',1]) + 
    coef_list$AFRO*(m.F['AFRO',1])+ 
    coef_list$INDIAN*(m.F['INDIAN',1])+
    coef_list$eGFR*(m.F['eGFR',period-1])+
    coef_list$eGFR_BASE*(m.F['eGFR',1])+
    coef_list$ln_YEAR*log(m.F['AGE_DIAG',1] + period-1)
  cdf_1 <- pnorm((60-z)/coef_list$rho)
  pdf_1 <- dnorm((60-z)/coef_list$rho)
  ret <- z + coef_list$rho*((pdf_1)/(1-cdf_1))
  return(ret)
}



