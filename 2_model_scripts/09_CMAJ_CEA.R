unif_names <- c(
  "AMP_1_ULCER",
  "AMP_1_NO_ULCER",
  "AMP_2",
  "BLIND",
  "CHF",
  "IHD",
  "MI_MALE_1",
  "MI_FEMALE_1",
  "MI_2",
  "STROKE_1",
  "STROKE_2",
  "ULCER",
  "RENAL",
  "DEATH_event",
  "DEATH_background"
)

# State cost estimation
calculate_event_costs <- function(param_cost, # Patient parameters
                                  cost_list){ # Cost parameters
  if(param_cost$DEATH_HIST ==1){
    return(0)
  }
  z <- cost_list$CHF_cost*param_cost$CHF+
    cost_list$AMP_cost*param_cost$AMP+
    cost_list$BLIND_cost*param_cost$BLIND+
    cost_list$RENAL_cost*param_cost$RENAL+
    cost_list$IHD_cost*param_cost$IHD+
    cost_list$ULCER_cost*param_cost$ULCER+
    cost_list$CHF_hist_cost*(param_cost$CHF_HIST>=1)+
    cost_list$MI_hist_cost*(param_cost$MI_HIST>=1)+
    cost_list$STROKE_hist_cost*(param_cost$STROKE_HIST>=1)+
    cost_list$AMP_hist_cost*(param_cost$AMP_HIST>=1)+
    cost_list$BLIND_hist_cost*(param_cost$BLIND_HIST>=1)+
    cost_list$RENAL_hist_cost*(param_cost$RENAL_HIST>=1)+
    cost_list$IHD_hist_cost*(param_cost$IHD_HIST>=1)
  
  # If patient died this period, apply half costs, then apply 
  # fatal event MI and Stroke costs (if appropriate)
  if(param_cost$DEATH==1){
    z <- z/2
    z <- z + cost_list$MI_fatal_cost*param_cost$MI+
      cost_list$STROKE_fatal_cost*param_cost$STROKE
  }else{ # apply non fatal MI and Stroke costs (if appropriate)
    z <- z+ cost_list$MI_cost*param_cost$MI+
      cost_list$STROKE_cost*param_cost$STROKE
  }
  
  return(z)
}

calculate_QALY <- function(param_QALY, # Patient parameters
                           QALY_list){ # QALY parameters
  
  if(param_QALY$DEATH_HIST==1){
    return(0)
  }
  z <- (-QALY_list$baseline)+
    QALY_list$CHF_dec*param_QALY$CHF+
    QALY_list$MI_dec*param_QALY$MI+
    QALY_list$STROKE_dec*param_QALY$STROKE+
    QALY_list$IHD_dec*param_QALY$IHD+
    QALY_list$AMP_dec*param_QALY$AMP+
    QALY_list$BLIND_dec*param_QALY$BLIND+
    QALY_list$RENAL_dec*param_QALY$RENAL+
    QALY_list$ULCER_dec*param_QALY$ULCER+
    QALY_list$CHF_hist_dec*(param_QALY$CHF_HIST>=1)+
    QALY_list$MI_hist_dec*(param_QALY$MI_HIST>=1)+
    QALY_list$STROKE_hist_dec*(param_QALY$STROKE_HIST>=1)+
    QALY_list$AMP_hist_dec*(param_QALY$AMP_HIST>=1)+
    QALY_list$BLIND_hist_dec*(param_QALY$BLIND_HIST>=1)+
    QALY_list$RENAL_hist_dec*(param_QALY$RENAL_HIST>=1)+
    QALY_list$IHD_hist_dec*(param_QALY$IHD_HIST>=1)
  
  if(param_QALY$DEATH==1){#Mid-year death adjustment
    z <- z/2
  }
  
  return(z)
}

CEA_5_arm <- function(param.input, # Calibrated Posterior Sample
                      n_T, # Time horizon
                      n_P, # Number of inner loops 
                      n_I, # Number of simulated patients
                      QALY_list, # QALY param sample
                      cost_list, # Cost param sample
                      mod_list,  # Model param sample
                      init # Initial patient characteristic dt 
                      ){
  
  hr.btx <- as.list(c(rep(1,length(complication_names))))
  names(hr.btx) <- complication_names
  
  # Event risk multipliers to baseline therapy: 
  hr.btx$MI_2 <- hr.btx$MI_Female_1 <- hr.btx$MI_Male_1 <- param.input[[2]]
  hr.btx$STROKE_1 <- hr.btx$STROKE_2 <- param.input[[1]]
  hr.btx$RENAL <- param.input[[3]]
  hr.btx$CHF <- param.input[[4]]
  hr.btx$DEATH <- param.input[[18]]
  
  # initializing risk multipliers for treatment arms
  hr.SGL <- hr.GLP <- hr.con <- hr.opt <- hr.btx
  names(hr.SGL) <-names(hr.opt)<- names(hr.con)<- names(hr.GLP) <- names(hr.btx)
  
  # Applying treatment effect multipliers for SLGT2i
  hr.SGL$MI_2 <- hr.SGL$MI_Female_1 <- hr.SGL$MI_Male_1 <- hr.SGL$MI_2*param.input[[6]]
  hr.SGL$STROKE_1 <- hr.SGL$STROKE_2 <- hr.SGL$STROKE_2*param.input[[5]]
  hr.SGL$RENAL <- hr.SGL$RENAL*param.input[[7]]
  hr.SGL$CHF <- hr.SGL$CHF*param.input[[8]]
  
  # Applying treatment effect multipliers for GLP-1 RAs
  hr.GLP$MI_2 <- hr.GLP$MI_Female_1 <- hr.GLP$MI_Male_1 <- hr.GLP$MI_2*param.input[[10]]
  hr.GLP$STROKE_1 <- hr.GLP$STROKE_2 <- hr.GLP$STROKE_2*param.input[[9]]
  hr.GLP$RENAL <- hr.GLP$RENAL*param.input[[11]]
  
  # Treatment effects to intermediate biomakers
  HbA1C_decrease_GLP <- param.input[[12]]
  SBP_decrease_GLP <- param.input[[13]]
  weight_decrease_GLP <- param.input[[14]]
  
  HbA1C_decrease_SGL <- param.input[[15]]
  SBP_decrease_SGL <- param.input[[16]]
  weight_decrease_SGL <- param.input[[17]]
  
  # Complementary Combination Therapy
  HbA1C_decrease_opt <- param.input[[12]] + param.input[[15]]
  SBP_decrease_opt<- param.input[[13]] + param.input[[16]]
  weight_decrease_opt <- param.input[[14]] + param.input[[17]]
  
  hr.opt$MI_2 <- hr.opt$MI_Female_1 <- hr.opt$MI_Male_1 <- hr.opt$MI_2*param.input[[6]]*param.input[[10]]
  hr.opt$STROKE_1 <- hr.opt$STROKE_2 <- hr.opt$STROKE_2*param.input[[5]]*param.input[[9]]
  hr.opt$RENAL <- hr.opt$RENAL*param.input[[7]]*param.input[[11]]
  hr.opt$CHF <- hr.opt$CHF*param.input[[8]]
  
  # Non-complementary Combination Therapy
  HbA1C_decrease_con <- min(param.input[[12]],param.input[[15]])
  SBP_decrease_con<- min(param.input[[13]],param.input[[16]])
  weight_decrease_con <- min(param.input[[14]],param.input[[17]])
  
  hr.con$MI_2 <- hr.con$MI_Female_1 <- hr.con$MI_Male_1 <- hr.con$MI_2*min(param.input[[6]],param.input[[10]])
  hr.con$STROKE_1 <- hr.con$STROKE_2 <- hr.con$STROKE_2*min(param.input[[5]],param.input[[9]])
  hr.con$RENAL <- hr.con$RENAL*min(param.input[[7]],param.input[[11]])
  hr.con$CHF <- hr.con$CHF*param.input[[8]]
  
  overall_results <-overall_results.opt <- overall_results.con <- overall_results.SGL <- overall_results.GLP <- replicate(n_I,(matrix(0,nrow=n_T,ncol=79)),simplify = FALSE)
  prob_disc.SGL <- mod_list$disc.SGL # Discontinuation probability SGLT2i (varied in scenario analysis)
  prob_disc.GLP <- mod_list$disc.GLP # Discontinuation probability GLP-1 RA (varied in scenario analysis)
  
  for (n_p in 1:n_P){
    loop_result <- loop_result.con <- loop_result.opt <- loop_result.SGL <- loop_result.GLP <- list()
    for (n_i in 1:n_I){
      
      m.f <- as.data.table(t(initiate_factor(v.initial_factors = unlist(initial_char[n_i,]),n_t = n_T)))
      m.f.SGL <- as.data.table(t(initiate_factor_with_decrease(m.f.input=m.f,n_t = n_T,HbA1C_decrease = HbA1C_decrease_SGL,SBP_decrease = SBP_decrease_SGL, weight_decrease= weight_decrease_SGL)))
      m.f.GLP <- as.data.table(t(initiate_factor_with_decrease(m.f.input=m.f,n_t = n_T,HbA1C_decrease = HbA1C_decrease_GLP,SBP_decrease = SBP_decrease_GLP, weight_decrease=weight_decrease_GLP)))
      m.f.opt <- as.data.table(t(initiate_factor_with_decrease(m.f.input=m.f,n_t = n_T,HbA1C_decrease = HbA1C_decrease_opt,SBP_decrease = SBP_decrease_opt, weight_decrease=weight_decrease_opt)))
      m.f.con <- as.data.table(t(initiate_factor_with_decrease(m.f.input=m.f,n_t = n_T,HbA1C_decrease = HbA1C_decrease_con,SBP_decrease = SBP_decrease_con, weight_decrease=weight_decrease_con)))
      
      hr.btx.i <- hr.btx # Setting patient's hazard ratios
      hr.GLP.i <- hr.GLP
      hr.SGL.i <- hr.SGL
      hr.opt.i <- hr.opt
      hr.con.i <- hr.con
      
      for (tracker in 1:n_T){
    
        param <- m.f[tracker]
        param.SGL <- m.f.SGL[tracker]
        param.GLP <- m.f.GLP[tracker]
        param.opt <- m.f.opt[tracker]
        param.con <- m.f.con[tracker]
        
        if(all(c(param$DEATH_HIST,param.SGL$DEATH_HIST,param.GLP$DEATH_HIST,param.opt$DEATH_HIST,param.con$DEATH_HIST))){ 
          break #If all patient has died in all treatment arms, continue to next patient
        }
        
        if(tracker==1){ # Treatment discontinuation
          rv_disc_SGL <- runif(1)
          rv_disc_GLP <- runif(1)
          
          if(rv_disc_SGL < prob_disc.SGL){
            m.f.SGL[2:n_T, names(m.f) := m.f[2:n_T]] # Risk factors switch back to baseline treatment levels
            m.f.SGL$disc <- 1
            m.f.opt[2:n_T, names(m.f.GLP) := m.f.GLP[2:n_T]] # Risk factors switch back to GLP monotherapy
            m.f.con[2:n_T, names(m.f.GLP) := m.f.GLP[2:n_T]] # Risk factors switch back to GLP monotherapy
          }
          
          if(rv_disc_GLP < prob_disc.GLP){
            m.f.GLP[2:n_T, names(m.f) := m.f[2:n_T]] # Risk factors switch back to baseline treatment levels
            m.f.GLP$disc <- 1
            m.f.opt[2:n_T, names(m.f.SGL) := m.f.SGL[2:n_T]] # Risk factors switch back to SGL monotherapy
            m.f.con[2:n_T, names(m.f.SGL) := m.f.SGL[2:n_T]] # Risk factors switch back to SGL monotherapy
          }
          if((rv_disc_GLP<prob_disc.GLP)&(rv_disc_SGL < prob_disc.SGL)){
            m.f.opt[2:n_T, names(m.f) := m.f[2:n_T]] # Risk factors switch back to baseline treatment levels
            m.f.con[2:n_T, names(m.f) := m.f[2:n_T]]# Risk factors switch back to baseline treatment levels
          }
        }
        
      
        # Calculate event probabilities for each treatment arm
        param$prob_AMP_1_ULCER    <- prob_AMP_1_Ulc(hr_list = hr.btx.i, param_list = param, period = tracker-1)
        param$prob_AMP_1_NO_ULCER <- prob_AMP_1_No_Ulc(hr_list = hr.btx.i, param_list = param, period = tracker-1)
        param$prob_AMP_2          <- prob_AMP_2(hr_list = hr.btx.i, param_list = param, period = tracker-1)
        param$prob_BLIND <- prob_BLIND(hr_list = hr.btx.i, param_list = param, period = tracker-1)
        param$prob_CHF   <- prob_CHF(hr_list = hr.btx.i, param_list = param, period = tracker-1)
        param$prob_IHD   <- prob_IHD(hr_list = hr.btx.i, param_list = param, period = tracker-1)
        param$prob_MI_MALE_1   <- prob_MI_Male_1(hr_list = hr.btx.i, param_list = param, period = tracker-1)
        param$prob_MI_FEMALE_1 <- prob_MI_Female_1(hr_list = hr.btx.i, param_list = param, period = tracker-1)
        param$prob_MI_2        <- prob_MI_2(hr_list = hr.btx.i, param_list = param, period = tracker-1)
        param$prob_STROKE_1 <- prob_STROKE_1(hr_list = hr.btx.i, param_list = param, period = tracker-1)
        param$prob_STROKE_2 <- prob_STROKE_2(hr_list = hr.btx.i, param_list = param, period = tracker-1)
        param$prob_ULCER <- prob_ULCER(hr_list = hr.btx.i, param_list = param, period = tracker-1)
        param$prob_RENAL <- prob_RENAL(hr_list = hr.btx.i, param_list = param, period = tracker-1)
        
        # SGL:
        param.SGL$prob_AMP_1_ULCER    <- prob_AMP_1_Ulc(hr_list = hr.SGL.i, param_list = param.SGL, period = tracker-1)
        param.SGL$prob_AMP_1_NO_ULCER <- prob_AMP_1_No_Ulc(hr_list = hr.SGL.i, param_list = param.SGL, period = tracker-1)
        param.SGL$prob_AMP_2          <- prob_AMP_2(hr_list = hr.SGL.i, param_list = param.SGL, period = tracker-1)
        param.SGL$prob_BLIND <- prob_BLIND(hr_list = hr.SGL.i, param_list = param.SGL, period = tracker-1)
        param.SGL$prob_CHF   <- prob_CHF(hr_list = hr.SGL.i, param_list = param.SGL, period = tracker-1)
        param.SGL$prob_IHD   <- prob_IHD(hr_list = hr.SGL.i, param_list = param.SGL, period = tracker-1)
        param.SGL$prob_MI_MALE_1   <- prob_MI_Male_1(hr_list = hr.SGL.i, param_list = param.SGL, period = tracker-1)
        param.SGL$prob_MI_FEMALE_1 <- prob_MI_Female_1(hr_list = hr.SGL.i, param_list = param.SGL, period = tracker-1)
        param.SGL$prob_MI_2        <- prob_MI_2(hr_list = hr.SGL.i, param_list = param.SGL, period = tracker-1)
        param.SGL$prob_STROKE_1 <- prob_STROKE_1(hr_list = hr.SGL.i, param_list = param.SGL, period = tracker-1)
        param.SGL$prob_STROKE_2 <- prob_STROKE_2(hr_list = hr.SGL.i, param_list = param.SGL, period = tracker-1)
        param.SGL$prob_ULCER <- prob_ULCER(hr_list = hr.SGL.i, param_list = param.SGL, period = tracker-1)
        param.SGL$prob_RENAL <- prob_RENAL(hr_list = hr.SGL.i, param_list = param.SGL, period = tracker-1)
        
        # GLP:
        param.GLP$prob_AMP_1_ULCER    <- prob_AMP_1_Ulc(hr_list = hr.GLP.i, param_list = param.GLP, period = tracker-1)
        param.GLP$prob_AMP_1_NO_ULCER <- prob_AMP_1_No_Ulc(hr_list = hr.GLP.i, param_list = param.GLP, period = tracker-1)
        param.GLP$prob_AMP_2          <- prob_AMP_2(hr_list = hr.GLP.i, param_list = param.GLP, period = tracker-1)
        param.GLP$prob_BLIND <- prob_BLIND(hr_list = hr.GLP.i, param_list = param.GLP, period = tracker-1)
        param.GLP$prob_CHF   <- prob_CHF(hr_list = hr.GLP.i, param_list = param.GLP, period = tracker-1)
        param.GLP$prob_IHD   <- prob_IHD(hr_list = hr.GLP.i, param_list = param.GLP, period = tracker-1)
        param.GLP$prob_MI_MALE_1   <- prob_MI_Male_1(hr_list = hr.GLP.i, param_list = param.GLP, period = tracker-1)
        param.GLP$prob_MI_FEMALE_1 <- prob_MI_Female_1(hr_list = hr.GLP.i, param_list = param.GLP, period = tracker-1)
        param.GLP$prob_MI_2        <- prob_MI_2(hr_list = hr.GLP.i, param_list = param.GLP, period = tracker-1)
        param.GLP$prob_STROKE_1 <- prob_STROKE_1(hr_list = hr.GLP.i, param_list = param.GLP, period = tracker-1)
        param.GLP$prob_STROKE_2 <- prob_STROKE_2(hr_list = hr.GLP.i, param_list = param.GLP, period = tracker-1)
        param.GLP$prob_ULCER <- prob_ULCER(hr_list = hr.GLP.i, param_list = param.GLP, period = tracker-1)
        param.GLP$prob_RENAL <- prob_RENAL(hr_list = hr.GLP.i, param_list = param.GLP, period = tracker-1)
        
        # Complementary combined therapy:
        param.opt$prob_AMP_1_ULCER    <- prob_AMP_1_Ulc(hr_list = hr.opt.i, param_list = param.opt, period = tracker-1)
        param.opt$prob_AMP_1_NO_ULCER <- prob_AMP_1_No_Ulc(hr_list = hr.opt.i, param_list = param.opt, period = tracker-1)
        param.opt$prob_AMP_2          <- prob_AMP_2(hr_list = hr.opt.i, param_list = param.opt, period = tracker-1)
        param.opt$prob_BLIND <- prob_BLIND(hr_list = hr.opt.i, param_list = param.opt, period = tracker-1)
        param.opt$prob_CHF   <- prob_CHF(hr_list = hr.opt.i, param_list = param.opt, period = tracker-1)
        param.opt$prob_IHD   <- prob_IHD(hr_list = hr.opt.i, param_list = param.opt, period = tracker-1)
        param.opt$prob_MI_MALE_1   <- prob_MI_Male_1(hr_list = hr.opt.i, param_list = param.opt, period = tracker-1)
        param.opt$prob_MI_FEMALE_1 <- prob_MI_Female_1(hr_list = hr.opt.i, param_list = param.opt, period = tracker-1)
        param.opt$prob_MI_2        <- prob_MI_2(hr_list = hr.opt.i, param_list = param.opt, period = tracker-1)
        param.opt$prob_STROKE_1 <- prob_STROKE_1(hr_list = hr.opt.i, param_list = param.opt, period = tracker-1)
        param.opt$prob_STROKE_2 <- prob_STROKE_2(hr_list = hr.opt.i, param_list = param.opt, period = tracker-1)
        param.opt$prob_ULCER <- prob_ULCER(hr_list = hr.opt.i, param_list = param.opt, period = tracker-1)
        param.opt$prob_RENAL <- prob_RENAL(hr_list = hr.opt.i, param_list = param.opt, period = tracker-1)
        
        # Non-complementary combined therapy:
        param.con$prob_AMP_1_ULCER    <- prob_AMP_1_Ulc(hr_list = hr.con.i, param_list = param.con, period = tracker-1)
        param.con$prob_AMP_1_NO_ULCER <- prob_AMP_1_No_Ulc(hr_list = hr.con.i, param_list = param.con, period = tracker-1)
        param.con$prob_AMP_2          <- prob_AMP_2(hr_list = hr.con.i, param_list = param.con, period = tracker-1)
        param.con$prob_BLIND <- prob_BLIND(hr_list = hr.con.i, param_list = param.con, period = tracker-1)
        param.con$prob_CHF   <- prob_CHF(hr_list = hr.con.i, param_list = param.con, period = tracker-1)
        param.con$prob_IHD   <- prob_IHD(hr_list = hr.con.i, param_list = param.con, period = tracker-1)
        param.con$prob_MI_MALE_1   <- prob_MI_Male_1(hr_list = hr.con.i, param_list = param.con, period = tracker-1)
        param.con$prob_MI_FEMALE_1 <- prob_MI_Female_1(hr_list = hr.con.i, param_list = param.con, period = tracker-1)
        param.con$prob_MI_2        <- prob_MI_2(hr_list = hr.con.i, param_list = param.con, period = tracker-1)
        param.con$prob_STROKE_1 <- prob_STROKE_1(hr_list = hr.con.i, param_list = param.con, period = tracker-1)
        param.con$prob_STROKE_2 <- prob_STROKE_2(hr_list = hr.con.i, param_list = param.con, period = tracker-1)
        param.con$prob_ULCER <- prob_ULCER(hr_list = hr.con.i, param_list = param.con, period = tracker-1)
        param.con$prob_RENAL <- prob_RENAL(hr_list = hr.con.i, param_list = param.con, period = tracker-1)
        
        unifs <- runif(length(unif_names)) # Using common RV across all treatment strategies
        names(unifs) <- unif_names
        
        param$AMP    <- as.numeric(any(param$prob_AMP_1_ULCER>= unifs['AMP_1_ULCER'], param$prob_AMP_1_NO_ULCER>=  unifs['AMP_1_NO_ULCER'], param$prob_AMP_2>= unifs['AMP_2']))
        param$BLIND  <- as.numeric(param$prob_BLIND >= unifs['BLIND'])
        param$CHF    <- as.numeric(param$prob_CHF   >= unifs['CHF'])
        param$IHD    <- as.numeric(param$prob_IHD   >= unifs['IHD'])
        param$MI     <- as.numeric(any( param$prob_MI_MALE_1>=unifs['MI_MALE_1'], param$prob_MI_FEMALE_1>=unifs['MI_FEMALE_1'],param$prob_MI_2>=unifs['MI_2']))
        param$STROKE <- as.numeric(any(param$prob_STROKE_1 >= unifs['STROKE_1'], param$prob_STROKE_2>=unifs['STROKE_2']))
        param$ULCER  <- as.numeric(param$prob_ULCER >= unifs['ULCER'])
        param$RENAL  <- as.numeric(param$prob_RENAL >= unifs['RENAL'])
        
        # SGL:
        param.SGL$AMP    <- as.numeric(any(param.SGL$prob_AMP_1_ULCER>= unifs['AMP_1_ULCER'], param.SGL$prob_AMP_1_NO_ULCER>=  unifs['AMP_1_NO_ULCER'], param.SGL$prob_AMP_2>= unifs['AMP_2']))
        param.SGL$BLIND  <- as.numeric(param.SGL$prob_BLIND >= unifs['BLIND'])
        param.SGL$CHF    <- as.numeric(param.SGL$prob_CHF   >= unifs['CHF'])
        param.SGL$IHD    <- as.numeric(param.SGL$prob_IHD   >= unifs['IHD'])
        param.SGL$MI     <- as.numeric(any( param.SGL$prob_MI_MALE_1>=unifs['MI_MALE_1'], param.SGL$prob_MI_FEMALE_1>=unifs['MI_FEMALE_1'],param.SGL$prob_MI_2>=unifs['MI_2']))
        param.SGL$STROKE <- as.numeric(any(param.SGL$prob_STROKE_1 >= unifs['STROKE_1'], param.SGL$prob_STROKE_2>=unifs['STROKE_2']))
        param.SGL$ULCER  <- as.numeric(param.SGL$prob_ULCER >= unifs['ULCER'])
        param.SGL$RENAL  <- as.numeric(param.SGL$prob_RENAL >= unifs['RENAL'])
        
        # GLP:
        param.GLP$AMP    <- as.numeric(any(param.GLP$prob_AMP_1_ULCER>= unifs['AMP_1_ULCER'], param.GLP$prob_AMP_1_NO_ULCER>=  unifs['AMP_1_NO_ULCER'], param.GLP$prob_AMP_2>= unifs['AMP_2']))
        param.GLP$BLIND  <- as.numeric(param.GLP$prob_BLIND >= unifs['BLIND'])
        param.GLP$CHF    <- as.numeric(param.GLP$prob_CHF   >= unifs['CHF'])
        param.GLP$IHD    <- as.numeric(param.GLP$prob_IHD   >= unifs['IHD'])
        param.GLP$MI     <- as.numeric(any( param.GLP$prob_MI_MALE_1>=unifs['MI_MALE_1'], param.GLP$prob_MI_FEMALE_1>=unifs['MI_FEMALE_1'],param.GLP$prob_MI_2>=unifs['MI_2']))
        param.GLP$STROKE <- as.numeric(any(param.GLP$prob_STROKE_1 >= unifs['STROKE_1'], param.GLP$prob_STROKE_2>=unifs['STROKE_2']))
        param.GLP$ULCER  <- as.numeric(param.GLP$prob_ULCER >= unifs['ULCER'])
        param.GLP$RENAL  <- as.numeric(param.GLP$prob_RENAL >= unifs['RENAL'])
        
        # Complementary combined therapy:
        param.opt$AMP    <- as.numeric(any(param.opt$prob_AMP_1_ULCER>= unifs['AMP_1_ULCER'], param.opt$prob_AMP_1_NO_ULCER>=  unifs['AMP_1_NO_ULCER'], param.opt$prob_AMP_2>= unifs['AMP_2']))
        param.opt$BLIND  <- as.numeric(param.opt$prob_BLIND >= unifs['BLIND'])
        param.opt$CHF    <- as.numeric(param.opt$prob_CHF   >= unifs['CHF'])
        param.opt$IHD    <- as.numeric(param.opt$prob_IHD   >= unifs['IHD'])
        param.opt$MI     <- as.numeric(any( param.opt$prob_MI_MALE_1>=unifs['MI_MALE_1'], param.opt$prob_MI_FEMALE_1>=unifs['MI_FEMALE_1'],param.opt$prob_MI_2>=unifs['MI_2']))
        param.opt$STROKE <- as.numeric(any(param.opt$prob_STROKE_1 >= unifs['STROKE_1'], param.opt$prob_STROKE_2>=unifs['STROKE_2']))
        param.opt$ULCER  <- as.numeric(param.opt$prob_ULCER >= unifs['ULCER'])
        param.opt$RENAL  <- as.numeric(param.opt$prob_RENAL >= unifs['RENAL'])
        
        # Non-complementary combined therapy:
        param.con$AMP    <- as.numeric(any(param.con$prob_AMP_1_ULCER>= unifs['AMP_1_ULCER'], param.con$prob_AMP_1_NO_ULCER>=  unifs['AMP_1_NO_ULCER'], param.con$prob_AMP_2>= unifs['AMP_2']))
        param.con$BLIND  <- as.numeric(param.con$prob_BLIND >= unifs['BLIND'])
        param.con$CHF    <- as.numeric(param.con$prob_CHF   >= unifs['CHF'])
        param.con$IHD    <- as.numeric(param.con$prob_IHD   >= unifs['IHD'])
        param.con$MI     <- as.numeric(any( param.con$prob_MI_MALE_1>=unifs['MI_MALE_1'], param.con$prob_MI_FEMALE_1>=unifs['MI_FEMALE_1'],param.con$prob_MI_2>=unifs['MI_2']))
        param.con$STROKE <- as.numeric(any(param.con$prob_STROKE_1 >= unifs['STROKE_1'], param.con$prob_STROKE_2>=unifs['STROKE_2']))
        param.con$ULCER  <- as.numeric(param.con$prob_ULCER >= unifs['ULCER'])
        param.con$RENAL  <- as.numeric(param.con$prob_RENAL >= unifs['RENAL'])
        
        
        # Baseline therapy mortality
        param$prob_DEATH_event      <- prob_DEATH_event(hr_list = hr.btx.i, param_list = param, period = tracker-1)
        param$prob_DEATH_background <- prob_DEATH_background(hr_list = hr.btx.i, param_list = param,period = tracker-1)
        param$DEATH_event      <- as.numeric(param$prob_DEATH_event      > unifs['DEATH_event'])
        param$DEATH_background <- as.numeric(param$prob_DEATH_background > unifs['DEATH_background'])
        param$DEATH <- max(param$DEATH_event, param$DEATH_background)
        param$CV_death <- param$DEATH * ((param$IHD == 1)|(param$CHF == 1))
        
        
        # SGL mortality
        param.SGL$prob_DEATH_event      <- prob_DEATH_event(hr_list = hr.SGL.i, param_list = param.SGL, period = tracker-1)
        param.SGL$prob_DEATH_background <- prob_DEATH_background(hr_list = hr.SGL.i, param_list = param.SGL,period=tracker-1)
        param.SGL$DEATH_event      <- as.numeric(param.SGL$prob_DEATH_event      > unifs['DEATH_event'])
        param.SGL$DEATH_background <- as.numeric(param.SGL$prob_DEATH_background > unifs['DEATH_background'])
        param.SGL$DEATH <- max(param.SGL$DEATH_event, param.SGL$DEATH_background)
        param.SGL$CV_death <- param.SGL$DEATH * ((param.SGL$IHD == 1)|(param.SGL$CHF == 1))
        
        # GLP mortality
        param.GLP$prob_DEATH_event      <- prob_DEATH_event(hr_list = hr.GLP.i, param_list = param.GLP, period = tracker-1)
        param.GLP$prob_DEATH_background <- prob_DEATH_background(hr_list = hr.GLP.i, param_list = param.GLP,period=tracker-1)
        param.GLP$DEATH_event      <- as.numeric(param.GLP$prob_DEATH_event      > unifs['DEATH_event'])
        param.GLP$DEATH_background <- as.numeric(param.GLP$prob_DEATH_background > unifs['DEATH_background'])
        param.GLP$DEATH <- max(param.GLP$DEATH_event, param.GLP$DEATH_background)
        param.GLP$CV_death <- param.GLP$DEATH * ((param.GLP$IHD == 1)|(param.GLP$CHF == 1))
        
        # Complementary combined therapy mortality
        param.opt$prob_DEATH_event      <- prob_DEATH_event(hr_list = hr.opt.i, param_list = param.opt, period = tracker-1)
        param.opt$prob_DEATH_background <- prob_DEATH_background(hr_list = hr.opt.i, param_list = param.opt,period=tracker-1)
        param.opt$DEATH_event      <- as.numeric(param.opt$prob_DEATH_event      > unifs['DEATH_event'])
        param.opt$DEATH_background <- as.numeric(param.opt$prob_DEATH_background > unifs['DEATH_background'])
        param.opt$DEATH <- max(param.opt$DEATH_event, param.opt$DEATH_background)
        param.opt$CV_death <- param.opt$DEATH * ((param.opt$IHD == 1)|(param.opt$CHF == 1))
        
        # Non-complementary combined therapy mortality
        param.con$prob_DEATH_event      <- prob_DEATH_event(hr_list = hr.con.i, param_list = param.con, period = tracker-1)
        param.con$prob_DEATH_background <- prob_DEATH_background(hr_list = hr.con.i, param_list = param.con,period=tracker-1)
        param.con$DEATH_event      <- as.numeric(param.con$prob_DEATH_event      > unifs['DEATH_event'])
        param.con$DEATH_background <- as.numeric(param.con$prob_DEATH_background > unifs['DEATH_background'])
        param.con$DEATH <- max(param.con$DEATH_event, param.con$DEATH_background)
        param.con$CV_death <- param.con$DEATH * ((param.con$IHD == 1)|(param.con$CHF == 1))
    
        # MACE tracker
        param$MACE <- max(param$STROKE, param$MI,param$CV_death)*(1-param$MACE_HIST)
        param.SGL$MACE <- max(param.SGL$STROKE, param.SGL$MI,param.SGL$CV_death)*(1-param.SGL$MACE_HIST)
        param.GLP$MACE <- max(param.GLP$STROKE, param.GLP$MI,param.GLP$CV_death)*(1-param.GLP$MACE_HIST)
        param.opt$MACE <- max(param.opt$STROKE, param.opt$MI,param.opt$CV_death)*(1-param.opt$MACE_HIST)
        param.con$MACE <- max(param.con$STROKE, param.con$MI,param.con$CV_death)*(1-param.con$MACE_HIST)
        
        # QALY and cost calculation
        param$QALY <- (1-param$DEATH_HIST)*calculate_QALY(param,QALY_list = QALY_list)
        param.SGL$QALY <- (1-param.SGL$DEATH_HIST)*calculate_QALY(param.SGL,QALY_list = QALY_list)
        param.GLP$QALY <- (1-param.GLP$DEATH_HIST)*calculate_QALY(param.GLP,QALY_list = QALY_list)
        param.opt$QALY <- (1-param.opt$DEATH_HIST)*calculate_QALY(param.opt,QALY_list = QALY_list)
        param.con$QALY <- (1-param.con$DEATH_HIST)*calculate_QALY(param.con,QALY_list = QALY_list)
        param$COST <- (1-param$DEATH_HIST)*calculate_event_costs(param,cost_list = cost_list)
        param.SGL$COST <- (1-param.SGL$DEATH_HIST)*calculate_event_costs(param.SGL,cost_list = cost_list)
        param.GLP$COST <- (1-param.GLP$DEATH_HIST)*calculate_event_costs(param.GLP,cost_list = cost_list)
        param.opt$COST <- (1-param.opt$DEATH_HIST)*calculate_event_costs(param.opt,cost_list = cost_list)
        param.con$COST <- (1-param.con$DEATH_HIST)*calculate_event_costs(param.con,cost_list = cost_list)
        
        #Treatment cost calculation
        param.SGL$TREATMENT_COST_SGL <- param.SGL$TREATMENT_COST_SGL + cost_list$SGL_cost * (1 - param.SGL$DEATH_HIST) * (rv_disc_SGL >= prob_disc.SGL)*ifelse(param.SGL$DEATH==1,1/2,1)
        param.opt$TREATMENT_COST_SGL <- param.opt$TREATMENT_COST_SGL + cost_list$SGL_cost * (1 - param.opt$DEATH_HIST) * (rv_disc_SGL >= prob_disc.SGL)*ifelse(param.opt$DEATH==1,1/2,1)
        param.con$TREATMENT_COST_SGL <- param.con$TREATMENT_COST_SGL + cost_list$SGL_cost * (1 - param.con$DEATH_HIST) * (rv_disc_SGL >= prob_disc.SGL)*ifelse(param.con$DEATH==1,1/2,1)
        
        param.GLP$TREATMENT_COST_GLP <- param.GLP$TREATMENT_COST_GLP + cost_list$GLP_cost * (1 - param.GLP$DEATH_HIST) * (rv_disc_GLP >= prob_disc.GLP)*ifelse(param.GLP$DEATH==1,1/2,1)
        param.opt$TREATMENT_COST_GLP <- param.opt$TREATMENT_COST_GLP + cost_list$GLP_cost * (1 - param.opt$DEATH_HIST) * (rv_disc_GLP >= prob_disc.GLP)*ifelse(param.opt$DEATH==1,1/2,1)
        param.con$TREATMENT_COST_GLP <- param.con$TREATMENT_COST_GLP + cost_list$GLP_cost * (1 - param.con$DEATH_HIST) * (rv_disc_GLP >= prob_disc.GLP)*ifelse(param.con$DEATH==1,1/2,1)
        
        #Treatment QALY calculation
        param.GLP$TREATMENT_QALY <- param.GLP$TREATMENT_QALY + QALY_list$INJ_dec * (1 - param.GLP$DEATH_HIST) * (rv_disc_GLP >= prob_disc.GLP)*ifelse(param.GLP$DEATH==1,1/2,1)
        param.opt$TREATMENT_QALY <- param.opt$TREATMENT_QALY + QALY_list$INJ_dec * (1 - param.opt$DEATH_HIST) * (rv_disc_GLP >= prob_disc.GLP)*ifelse(param.opt$DEATH==1,1/2,1)
        param.con$TREATMENT_QALY <- param.con$TREATMENT_QALY + QALY_list$INJ_dec * (1 - param.con$DEATH_HIST) * (rv_disc_GLP >= prob_disc.GLP)*ifelse(param.con$DEATH==1,1/2,1)
        
        # BMI disutility QALY calculation
        param$BMI_QALY <- max(param$BMI - 25, 0) * QALY_list$BMI * (1 - param$DEATH_HIST)*ifelse(param$DEATH==1,1/2,1)
        param.SGL$BMI_QALY <- max(param.SGL$BMI - 25, 0) * QALY_list$BMI * (1 - param.SGL$DEATH_HIST)*ifelse(param.SGL$DEATH==1,1/2,1)
        param.GLP$BMI_QALY <- max(param.GLP$BMI - 25, 0) * QALY_list$BMI * (1 - param.GLP$DEATH_HIST)*ifelse(param.GLP$DEATH==1,1/2,1)
        param.opt$BMI_QALY <- max(param.opt$BMI - 25, 0) * QALY_list$BMI * (1 - param.opt$DEATH_HIST)*ifelse(param.opt$DEATH==1,1/2,1)
        param.con$BMI_QALY <- max(param.con$BMI - 25, 0) * QALY_list$BMI * (1 - param.con$DEATH_HIST)*ifelse(param.con$DEATH==1,1/2,1)
      
        if(tracker==1){ #After discontinuation remove risk multiplier treatment effects, add costs treatment costs
          if(rv_disc_SGL < prob_disc.SGL){
            hr.SGL.i <- hr.btx.i
            hr.con.i <- hr.GLP.i
            hr.opt.i <- hr.GLP.i
            param.SGL$TREATMENT_COST_SGL <- param.SGL$TREATMENT_COST_SGL + cost_list$SGL_cost * (1 - param.SGL$DEATH_HIST)*ifelse(param.SGL$DEATH==1,1/2,1)
            param.opt$TREATMENT_COST_SGL <- param.opt$TREATMENT_COST_SGL + cost_list$SGL_cost * (1 - param.opt$DEATH_HIST)*ifelse(param.opt$DEATH==1,1/2,1)
            param.con$TREATMENT_COST_SGL <- param.con$TREATMENT_COST_SGL + cost_list$SGL_cost * (1 - param.con$DEATH_HIST)*ifelse(param.con$DEATH==1,1/2,1)
            
          }
          
          if(rv_disc_GLP < prob_disc.GLP){
            hr.GLP.i <- hr.btx.i
            hr.con.i <- hr.SGL.i
            hr.opt.i <- hr.SGL.i
            param.GLP$TREATMENT_COST_GLP <- param.GLP$TREATMENT_COST_GLP + cost_list$GLP_cost * (1 - param.GLP$DEATH_HIST)*ifelse(param.GLP$DEATH==1,1/2,1)
            param.GLP$TREATMENT_QALY <- param.GLP$TREATMENT_QALY + QALY_list$INJ_dec * (1 - param.GLP$DEATH_HIST)*ifelse(param.GLP$DEATH==1,1/2,1)
            param.opt$TREATMENT_COST_GLP <- param.opt$TREATMENT_COST_GLP + cost_list$GLP_cost * (1 - param.opt$DEATH_HIST)*ifelse(param.opt$DEATH==1,1/2,1)
            param.con$TREATMENT_COST_GLP <- param.con$TREATMENT_COST_GLP + cost_list$GLP_cost * (1 - param.con$DEATH_HIST)*ifelse(param.con$DEATH==1,1/2,1)
            param.opt$TREATMENT_QALY <- param.opt$TREATMENT_QALY + QALY_list$INJ_dec * (1 - param.opt$DEATH_HIST)*ifelse(param.opt$DEATH==1,1/2,1)
            param.con$TREATMENT_QALY <- param.con$TREATMENT_QALY + QALY_list$INJ_dec * (1 - param.con$DEATH_HIST)*ifelse(param.con$DEATH==1,1/2,1)
            
          }
          if((rv_disc_GLP < prob_disc.GLP)&(rv_disc_SGL < prob_disc.SGL)){
            hr.con.i <- hr.btx.i
            hr.opt.i <- hr.btx.i
          }
        }
        
        row_events <- c(
          AMP    = as.integer(param$AMP),
          BLIND  = as.integer(param$BLIND),
          CHF    = as.integer(param$CHF),
          IHD    = as.integer(param$IHD),
          MI     = as.integer(param$MI),
          STROKE = as.integer(param$STROKE),
          ULCER  = as.integer(param$ULCER),
          RENAL  = as.integer(param$RENAL),
          DEATH  = as.integer(param$DEATH),
          MACE = as.integer(param$MACE)
        )
        
        # Updating patient data.table
        if(tracker < n_T){
          for (ev in names(row_events)[row_events > 0]) {
            set(
              m.f,
              i = (tracker + 1):nrow(m.f),  # all future rows after tracker
              j = paste0(ev, "_HIST"),
              value = m.f[[paste0(ev, "_HIST")]][(tracker + 1):nrow(m.f)] + row_events[ev]
            )
            
          }
        }
        
        set(m.f, i = as.integer(tracker), j = names(param), value = unname(param))
        
        ### SGL
        row_events.SGL <- c(
          AMP    = as.integer(param.SGL$AMP),
          BLIND  = as.integer(param.SGL$BLIND),
          CHF    = as.integer(param.SGL$CHF),
          IHD    = as.integer(param.SGL$IHD),
          MI     = as.integer(param.SGL$MI),
          STROKE = as.integer(param.SGL$STROKE),
          ULCER  = as.integer(param.SGL$ULCER),
          RENAL  = as.integer(param.SGL$RENAL),
          DEATH  = as.integer(param.SGL$DEATH),
          MACE = as.integer(param.SGL$MACE)
        )
        if(tracker < n_T){
          for (ev in names(row_events.SGL)[row_events.SGL > 0]) {
            set(
              m.f.SGL,
              i = (tracker + 1):nrow(m.f.SGL),  # all future rows after tracker
              j = paste0(ev, "_HIST"),
              value = m.f.SGL[[paste0(ev, "_HIST")]][(tracker + 1):nrow(m.f.SGL)] + row_events.SGL[ev]
            )
            
          }
        }
        set(m.f.SGL, i = as.integer(tracker), j = names(param.SGL), value = unname(param.SGL))
        
        ### GLP
        row_events.GLP <- c(
          AMP    = as.integer(param.GLP$AMP),
          BLIND  = as.integer(param.GLP$BLIND),
          CHF    = as.integer(param.GLP$CHF),
          IHD    = as.integer(param.GLP$IHD),
          MI     = as.integer(param.GLP$MI),
          STROKE = as.integer(param.GLP$STROKE),
          ULCER  = as.integer(param.GLP$ULCER),
          RENAL  = as.integer(param.GLP$RENAL),
          DEATH  = as.integer(param.GLP$DEATH),
          MACE = as.integer(param.GLP$MACE)
        )
        if(tracker < n_T){
          for (ev in names(row_events.GLP)[row_events.GLP > 0]) {
            set(
              m.f.GLP,
              i = (tracker + 1):nrow(m.f.GLP),  # all future rows after tracker
              j = paste0(ev, "_HIST"),
              value = m.f.GLP[[paste0(ev, "_HIST")]][(tracker + 1):nrow(m.f.GLP)] + row_events.GLP[ev]
            )
            
          }
        }
        set(m.f.GLP, i = as.integer(tracker), j = names(param.GLP), value = unname(param.GLP))
        
        ### Complementary combined therapy
        row_events.opt <- c(
          AMP    = as.integer(param.opt$AMP),
          BLIND  = as.integer(param.opt$BLIND),
          CHF    = as.integer(param.opt$CHF),
          IHD    = as.integer(param.opt$IHD),
          MI     = as.integer(param.opt$MI),
          STROKE = as.integer(param.opt$STROKE),
          ULCER  = as.integer(param.opt$ULCER),
          RENAL  = as.integer(param.opt$RENAL),
          DEATH  = as.integer(param.opt$DEATH),
          MACE = as.integer(param.opt$MACE)
        )
        if(tracker < n_T){
          for (ev in names(row_events.opt)[row_events.opt > 0]) {
            set(
              m.f.opt,
              i = (tracker + 1):nrow(m.f.opt),  # all future rows after tracker
              j = paste0(ev, "_HIST"),
              value = m.f.opt[[paste0(ev, "_HIST")]][(tracker + 1):nrow(m.f.opt)] + row_events.opt[ev]
            )
            
          }
        }
        set(m.f.opt, i = as.integer(tracker), j = names(param.opt), value = unname(param.opt))
        
        ### Non-complementary combined therapy
        row_events.con <- c(
          AMP    = as.integer(param.con$AMP),
          BLIND  = as.integer(param.con$BLIND),
          CHF    = as.integer(param.con$CHF),
          IHD    = as.integer(param.con$IHD),
          MI     = as.integer(param.con$MI),
          STROKE = as.integer(param.con$STROKE),
          ULCER  = as.integer(param.con$ULCER),
          RENAL  = as.integer(param.con$RENAL),
          DEATH  = as.integer(param.con$DEATH),
          MACE = as.integer(param.con$MACE)
        )
        if(tracker < n_T){
          for (ev in names(row_events.con)[row_events.con > 0]) {
            set(
              m.f.con,
              i = (tracker + 1):nrow(m.f.con),  # all future rows after tracker
              j = paste0(ev, "_HIST"),
              value = m.f.con[[paste0(ev, "_HIST")]][(tracker + 1):nrow(m.f.con)] + row_events.con[ev]
            )
            
          }
        }
        set(m.f.con, i = as.integer(tracker), j = names(param.con), value = unname(param.con))
      }
      loop_result[[n_i]] <- as.matrix(m.f)
      loop_result.GLP[[n_i]]<- as.matrix(m.f.GLP)
      loop_result.SGL[[n_i]]<- as.matrix(m.f.SGL)
      loop_result.opt[[n_i]]<- as.matrix(m.f.opt)
      loop_result.con[[n_i]]<- as.matrix(m.f.con)
    }
    overall_results <- Map('+',overall_results,loop_result)
    overall_results.SGL <- Map('+',overall_results.SGL,loop_result.SGL)
    overall_results.GLP <- Map('+',overall_results.GLP,loop_result.GLP)
    overall_results.opt <- Map('+',overall_results.opt,loop_result.opt)
    overall_results.con <- Map('+',overall_results.con,loop_result.con)
  }
  return(list((overall_results),(overall_results.SGL),(overall_results.GLP),(overall_results.opt),(overall_results.con)))
}


