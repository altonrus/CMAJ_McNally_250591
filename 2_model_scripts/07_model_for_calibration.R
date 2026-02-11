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


mod_for_parallel <- function(param_sample, #Prior sample
                             n_I=n_I, # Number of simluated patients
                             n_P=n_P, # Number of inner loops 
                             n_T=n_T, # Time horizon
                             initial_char=initial_char){ # Initial patient characteristic dt 
  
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

  overall_results <- overall_results.SGL <- overall_results.GLP <- matrix(0,nrow=n_T,ncol=68)
  prob_disc.SGL <- 0.0956 # Discontinuation probability held constant for calibration
  prob_disc.GLP <- 0.1309 # Discontinuation probability held constant for calibration

  
  for (n_p in 1:n_P){
    loop_result <- loop_result.SGL <- loop_result.GLP <- matrix(0,nrow=4,ncol=68)
    
    for (n_i in 1:n_I){
      
      m.f <- as.data.table(t(initiate_factor(v.initial_factors = unlist(initial_char[n_i,]),n_t = n_T)))
      m.f.SGL <- as.data.table(t(initiate_factor_with_decrease(m.f.input=m.f,n_t = n_T,HbA1C_decrease = HbA1C_decrease_SGL,SBP_decrease = SBP_decrease_SGL, weight_decrease= weight_decrease_SGL)))
      m.f.GLP <- as.data.table(t(initiate_factor_with_decrease(m.f.input=m.f,n_t = n_T,HbA1C_decrease = HbA1C_decrease_GLP,SBP_decrease = SBP_decrease_GLP, weight_decrease=weight_decrease_GLP)))

      hr.btx.i <- hr.btx # Setting patient's hazard ratios
      hr.GLP.i <- hr.GLP
      hr.SGL.i <- hr.SGL
      
      for (tracker in 1:n_T){
        
        param <- m.f[tracker]
        param.SGL <- m.f.SGL[tracker]
        param.GLP <- m.f.GLP[tracker]
        
        if(all(c(param$DEATH_HIST,param.SGL$DEATH_HIST,param.GLP$DEATH_HIST))){
          break
        }
        
  
        if(tracker==1){
          rv_disc_SGL <- runif(1)
          rv_disc_GLP <- runif(1)
          
          if(rv_disc_SGL < prob_disc.SGL){
            m.f.SGL[2:n_T, names(m.f) := m.f[2:n_T]]
            m.f.SGL$disc <- 1
          }
          
          if(rv_disc_GLP < prob_disc.GLP){
            m.f.GLP[2:n_T, names(m.f) := m.f[2:n_T]]
            m.f.GLP$disc <- 1
          }
          
        }
        
        # Annual event prediction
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
        
        # SGL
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
        
        # GLP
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
        
        unifs <- runif(length(unif_names)) # Common RV across all strategies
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
        
        # Mortality; Baseline treatment
        param$prob_DEATH_event      <- prob_DEATH_event(hr_list = hr.btx.i, param_list = param, period = tracker-1)
        param$prob_DEATH_background <- prob_DEATH_background(hr_list = hr.btx.i, param_list = param,period=tracker-1)
        param$DEATH_event      <- as.numeric(param$prob_DEATH_event      > unifs['DEATH_event'])
        param$DEATH_background <- as.numeric(param$prob_DEATH_background > unifs['DEATH_background'])
        param$DEATH <- max(param$DEATH_event, param$DEATH_background)
        param$CV_death <- death * ((param$IHD == 1) |(param$CHF == 1))
        
        # SGL 
        param.SGL$prob_DEATH_event      <- prob_DEATH_event(hr_list = hr.SGL.i, param_list = param.SGL, period = tracker-1)
        param.SGL$prob_DEATH_background <- prob_DEATH_background(hr_list = hr.SGL.i, param_list = param.SGL,period=tracker-1)
        param.SGL$DEATH_event      <- as.numeric(param.SGL$prob_DEATH_event      > unifs['DEATH_event'])
        param.SGL$DEATH_background <- as.numeric(param.SGL$prob_DEATH_background > unifs['DEATH_background'])
        param.SGL$DEATH <- max(param.SGL$DEATH_event, param.SGL$DEATH_background)
        param.SGL$CV_death <- death * ((param.SGL$IHD == 1) |(param.SGL$CHF == 1))
        
        # GLP 
        param.GLP$prob_DEATH_event      <- prob_DEATH_event(hr_list = hr.GLP.i, param_list = param.GLP, period = tracker-1)
        param.GLP$prob_DEATH_background <- prob_DEATH_background(hr_list = hr.GLP.i, param_list = param.GLP,period=tracker-1)
        param.GLP$DEATH_event      <- as.numeric(param.GLP$prob_DEATH_event      > unifs['DEATH_event'])
        param.GLP$DEATH_background <- as.numeric(param.GLP$prob_DEATH_background > unifs['DEATH_background'])
        param.GLP$DEATH <- max(param.GLP$DEATH_event, param.GLP$DEATH_background)
        param.GLP$CV_death <- death * ((param.GLP$IHD == 1) |(param.GLP$CHF == 1))
        
        # MACE tracker
        param$MACE <- max(param$STROKE, param$MI,param$CV_death)*(1-param$MACE_HIST)
        # MACE tracker
        param.SGL$MACE <- max(param.SGL$STROKE, param.SGL$MI,param.SGL$CV_death)*(1-param.SGL$MACE_HIST)
        # MACE tracker
        param.GLP$MACE <- max(param.GLP$STROKE, param.GLP$MI,param.GLP$CV_death)*(1-param.GLP$MACE_HIST)
        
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
        

        if(tracker==1){ # Removing treatment effect if discontinuation occurs
          if(rv_disc_SGL < prob_disc.SGL){
            hr.SGL.i <- hr.btx.i
          }
          if(rv_disc_GLP < prob_disc.GLP){
            hr.GLP.i <- hr.btx.i
          }
        }
      }
      loop_result <- loop_result + as.matrix(m.f)
      loop_result.GLP <- loop_result.GLP + as.matrix(m.f.GLP)
      loop_result.SGL <- loop_result.SGL + as.matrix(m.f.SGL)
    }
    overall_results <- overall_results + loop_result
    overall_results.SGL <- overall_results.SGL+ loop_result.SGL
    overall_results.GLP <- overall_results.GLP+ loop_result.GLP
  } 
  
  res <- as.data.frame(overall_results/(n_I*n_P))
  res.SGL <- as.data.frame(overall_results.SGL/(n_I*n_P))
  res.GLP <- as.data.frame(overall_results.GLP/(n_I*n_P))
  
  
  result_list <- c(
    MACE = cumsum(res$MACE)[4],
    # RENAL= cumsum(res$RENAL)[4]*, Weighted to account for at risk patients (since renal failure is terminal state, and certain patients entered model with prior renal failure)
    # CHF= cumsum(res$CHF)[4]*, Weighted to account for at risk patients (since CHF is terminal state, and certain patients entered model with prior CHF)
    DEATH =  cumsum(res$DEATH)[4],
    MACE_SGL=  cumsum(res.SGL$MACE)[4]/cumsum(res$MACE)[4],
    RENAL_SGL=  cumsum(res.SGL$RENAL)[4]/cumsum(res$RENAL)[4],
    CHF_SGL=  cumsum(res.SGL$CHF)[4]/cumsum(res$CHF)[4],
    MACE_GLP=  cumsum(res.GLP$MACE)[4]/cumsum(res$MACE)[4],
    RENAL_GLP=  cumsum(res.GLP$RENAL)[4]/cumsum(res$RENAL)[4]
  )
  result_list
}
