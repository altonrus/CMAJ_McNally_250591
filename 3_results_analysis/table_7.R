rm(list=ls())
library(magrittr)
library(tidyverse)
library(flextable)
library(dampack)
library(scales)
theme_set(theme_bw())

# results <- readRDS("") %>% as_tibble()
# cost_samples_df <- readRDS("")

# For each scenario we want: Incremental NMB, WTP for differences between GLP-1 RA, SGL, and BAU and then Prob dominated for SGL and GLP (5 cols for each scenario)

#Preprocessing
table <- results |>
  mutate(
    COSTgained_SGL = COST_SGL - COST_btx,
    COSTgained_GLP = COST_GLP - COST_btx,
    TREATMENTCOSTgained_SGL = TREATMENT_COST_SGL,
    TREATMENTCOSTgained_GLP = TREATMENT_COST_GLP,
    LYgained_SGL = LY_SGL - LY_btx,
    LYgained_GLP = LY_GLP - LY_btx,
    QALY_btx = QALY_btx - BMI_QALY_btx,
    QALY_GLP = QALY_GLP - BMI_QALY_GLP,
    QALY_SGL = QALY_SGL - BMI_QALY_SGL,
    TOTALCOST_btx = COST_btx,
    TOTALCOST_SGL= (COST_SGL+TREATMENT_COST_SGL),
    TOTALCOST_GLP= (COST_GLP+TREATMENT_COST_GLP),
    
    TOTALCOSTgained_SGL= TOTALCOST_SGL-TOTALCOST_btx,
    TOTALCOSTgained_GLP= TOTALCOST_GLP-TOTALCOST_btx)

WTP <- 50000

#Basecase
tx <- table 
tx <- tx %>% mutate(NMB_SGL=(QALY_SGL*WTP - TOTALCOST_SGL)/1000)
tx <- tx %>% mutate(NMB_GLP=(QALY_GLP*WTP - TOTALCOST_GLP)/1000)
tx <- tx %>% mutate(NMB_btx=(QALY_btx*WTP - TOTALCOST_btx)/1000)

incr_SGL <- (tx$NMB_SGL- tx$NMB_btx)
incr_GLP  <- (tx$NMB_GLP- tx$NMB_btx)
incr_SGL_GLP<- (tx$NMB_GLP-tx$NMB_SGL)


cost <- tibble(tx$TOTALCOST_btx,tx$TOTALCOST_GLP,tx$TOTALCOST_SGL)
eff <- tibble(tx$QALY_btx,tx$QALY_GLP,tx$QALY_SGL)
strategies <- c('BAU','GLP','SGL')
res <- tibble(BAU=NULL,GLP=NULL,SGL=NULL)

for(i in 1:nrow(tx)){ # for each row 
  c <- as.vector(as.numeric(cost[i, ])) # costs 
  e <- as.vector(as.numeric(eff[i, ])) # QALYS
  ICER <- calculate_icers(c,e,strategies) # Calculate ICER for this row
  ret_tib <- tibble(Strategy = ICER$Strategy,Status = ICER$Status)
  ret_tib <- ret_tib %>% mutate(category = factor(Strategy, levels = c("BAU", "SGL", "GLP"))) %>%
    arrange(category) # reordering
  res <- rbind(res,ret_tib$Status) #Saving status
  
}
names(res) <- c("BAU", "SGL", "GLP")
prop_dominated_SGL=1-mean(res$SGL == 'ND')
prop_dominated_GLP=1-mean(res$GLP=='ND')

scenario_1 <- tibble(
  SGL = round(mean(incr_SGL), 1),       # iNMB SGL vs BAU
  SGL_05 = round(quantile(incr_SGL, 0.05), 1),  # lower bound
  SGL_95 = round(quantile(incr_SGL, 0.95), 1),  # upper bound
  GLP = round(mean(incr_GLP), 1),       # iNMB GLP vs BAU
  GLP_05 = round(quantile(incr_GLP, 0.05), 1),  # lower bound
  GLP_95 = round(quantile(incr_GLP, 0.95), 1),  # upper bound
  SGL_GLP = round(mean(incr_SGL_GLP), 1),       # iNMB SGL vs GLP
  SGL_GLP_05 = round(quantile(incr_SGL_GLP, 0.05), 1),  # lower bound
  SGL_GLP_95 = round(quantile(incr_SGL_GLP, 0.95), 1)   # upper bound
)

scenario_1 <- as.data.frame(apply(scenario_1,c(1,2),scales::dollar,accuracy = 0.1))
scenario_1$prop_dominated_SGL<-prop_dominated_SGL %>% scales::percent()
scenario_1$prop_dominated_GLP<-prop_dominated_GLP%>% scales::percent()

#Treatment disutility
t2 <- table 
t2 <- t2 %>% mutate(NMB_SGL=(QALY_SGL*WTP - TOTALCOST_SGL)/1000)
t2 <- t2 %>% mutate(NMB_GLP=((QALY_GLP-TREATMENT_QALY_GLP)*WTP - TOTALCOST_GLP)/1000)
t2 <- t2 %>% mutate(NMB_btx=(QALY_btx*WTP - TOTALCOST_btx)/1000)

incr_SGL <- (t2$NMB_SGL- t2$NMB_btx)
incr_GLP  <- (t2$NMB_GLP- t2$NMB_btx)
incr_SGL_GLP<- (t2$NMB_GLP-t2$NMB_SGL)

cost <- tibble(t2$TOTALCOST_btx,t2$TOTALCOST_GLP,t2$TOTALCOST_SGL)
eff <- tibble(t2$QALY_btx,t2$QALY_GLP-t2$TREATMENT_QALY_GLP,t2$QALY_SGL)
strategies <- c('BAU','GLP','SGL')
res <- tibble(BAU=NULL,GLP=NULL,SGL=NULL)

for(i in 1:nrow(t2)){
  c <- as.vector(as.numeric(cost[i, ]))
  e <- as.vector(as.numeric(eff[i, ]))
  ICER <- calculate_icers(c,e,strategies)
  ret_tib <- tibble(Strategy = ICER$Strategy,Status = ICER$Status)
  ret_tib <- ret_tib %>% mutate(category = factor(Strategy, levels = c("BAU", "SGL", "GLP"))) %>%
    arrange(category) 
  res <- rbind(res,(ret_tib$Status))
  
}
names(res) <- c("BAU", "SGL", "GLP")
prop_dominated_SGL=1-mean(res$SGL == 'ND')
prop_dominated_GLP=1-mean(res$GLP=='ND')

scenario_2<- tibble(
  SGL = mean(incr_SGL),#iNMB SGL vs BAU
  SGL_05=quantile(incr_SGL,0.05), #lower bound
  SGL_95 = quantile(incr_SGL,0.95),#upper bound
  GLP = mean(incr_GLP), #iNMB GLP vs BAU
  GLP_05=quantile(incr_GLP,0.05), #lower bound
  GLP_95 = quantile(incr_GLP,0.95), #upper bound
  SGL_GLP = mean(incr_SGL_GLP), #iNMB SGL vs GLP
  SGL_GLP_05=quantile(incr_SGL_GLP,0.05), #lower bound
  SGL_GLP_95 = quantile(incr_SGL_GLP,0.95) #upper bound
)

scenario_2 <- as.data.frame(apply(scenario_2,c(1,2),scales::dollar,accuracy = 0.1))

scenario_2$prop_dominated_SGL<-prop_dominated_SGL %>% scales::percent()
scenario_2$prop_dominated_GLP<-prop_dominated_GLP%>% scales::percent()

#No BMI disutility
t3 <- table
t3 <- t3 %>% mutate(QALY_SGL= QALY_SGL + BMI_QALY_SGL,
                    QALY_btx= QALY_btx + BMI_QALY_btx,
                    QALY_GLP= QALY_GLP + BMI_QALY_GLP
)

t3 <- t3 %>% mutate(NMB_SGL=(QALY_SGL*WTP - TOTALCOST_SGL)/1000)
t3 <- t3 %>% mutate(NMB_GLP=((QALY_GLP)*WTP - TOTALCOST_GLP)/1000)
t3 <- t3 %>% mutate(NMB_btx=(QALY_btx*WTP - TOTALCOST_btx)/1000)

incr_SGL <- (t3$NMB_SGL- t3$NMB_btx)
incr_GLP  <- (t3$NMB_GLP- t3$NMB_btx)
incr_SGL_GLP<- (t3$NMB_GLP-t3$NMB_SGL)

cost <- tibble(t3$TOTALCOST_btx,t3$TOTALCOST_GLP,t3$TOTALCOST_SGL)
eff <- tibble(t3$QALY_btx,t3$QALY_GLP,t3$QALY_SGL)
strategies <- c('BAU','GLP','SGL')
res <- tibble(BAU=NULL,GLP=NULL,SGL=NULL)

for(i in 1:nrow(t3)){
  c <- as.vector(as.numeric(cost[i, ]))
  e <- as.vector(as.numeric(eff[i, ]))
  ICER <- calculate_icers(c,e,strategies)
  ret_tib <- tibble(Strategy = ICER$Strategy,Status = ICER$Status)
  ret_tib <- ret_tib %>% mutate(category = factor(Strategy, levels = c("BAU", "SGL", "GLP"))) %>%
    arrange(category) 
  res <- rbind(res,(ret_tib$Status))
  
}
names(res) <- c("BAU", "SGL", "GLP")
prop_dominated_SGL=1-mean(res$SGL == 'ND')
prop_dominated_GLP=1-mean(res$GLP=='ND')

scenario_3<- tibble(
  SGL = mean(incr_SGL),#iNMB SGL vs BAU
  SGL_05=quantile(incr_SGL,0.05), #lower bound
  SGL_95 = quantile(incr_SGL,0.95),#upper bound
  GLP = mean(incr_GLP), #iNMB GLP vs BAU
  GLP_05=quantile(incr_GLP,0.05), #lower bound
  GLP_95 = quantile(incr_GLP,0.95), #upper bound
  SGL_GLP = mean(incr_SGL_GLP), #iNMB SGL vs GLP
  SGL_GLP_05=quantile(incr_SGL_GLP,0.05), #lower bound
  SGL_GLP_95 = quantile(incr_SGL_GLP,0.95) #upper bound
)

scenario_3 <- as.data.frame(apply(scenario_3,c(1,2),scales::dollar,accuracy = 0.1))
scenario_3$prop_dominated_SGL<-prop_dominated_SGL %>% scales::percent()
scenario_3$prop_dominated_GLP<-prop_dominated_GLP%>% scales::percent()

# GLP COST -25%

t4 <- table
t4 <- t4 %>% mutate(TOTALCOST_GLP=COST_GLP + 0.75*TREATMENT_COST_GLP,)

t4 <- t4 %>% mutate(NMB_SGL=(QALY_SGL*WTP - TOTALCOST_SGL)/1000)
t4 <- t4 %>% mutate(NMB_GLP=((QALY_GLP)*WTP - TOTALCOST_GLP)/1000)
t4 <- t4 %>% mutate(NMB_btx=(QALY_btx*WTP - TOTALCOST_btx)/1000)

incr_SGL <- (t4$NMB_SGL- t4$NMB_btx)
incr_GLP  <- (t4$NMB_GLP- t4$NMB_btx)
incr_SGL_GLP<- (t4$NMB_GLP-t4$NMB_SGL)

cost <- tibble(t4$TOTALCOST_btx,t4$TOTALCOST_GLP,t4$TOTALCOST_SGL)
eff <- tibble(t4$QALY_btx,t4$QALY_GLP,t4$QALY_SGL)
strategies <- c('BAU','GLP','SGL')
res <- tibble(BAU=NULL,GLP=NULL,SGL=NULL)

for(i in 1:nrow(t4)){
  c <- as.vector(as.numeric(cost[i, ]))
  e <- as.vector(as.numeric(eff[i, ]))
  ICER <- calculate_icers(c,e,strategies)
  ret_tib <- tibble(Strategy = ICER$Strategy,Status = ICER$Status)
  ret_tib <- ret_tib %>% mutate(category = factor(Strategy, levels = c("BAU", "SGL", "GLP"))) %>%
    arrange(category) 
  res <- rbind(res,(ret_tib$Status))
  
}

names(res) <- c("BAU", "SGL", "GLP")
prop_dominated_SGL=1-mean(res$SGL == 'ND')
prop_dominated_GLP=1-mean(res$GLP=='ND')

scenario_4<- tibble(
  SGL = mean(incr_SGL),#iNMB SGL vs BAU
  SGL_05=quantile(incr_SGL,0.05), #lower bound
  SGL_95 = quantile(incr_SGL,0.95),#upper bound
  GLP = mean(incr_GLP), #iNMB GLP vs BAU
  GLP_05=quantile(incr_GLP,0.05), #lower bound
  GLP_95 = quantile(incr_GLP,0.95), #upper bound
  SGL_GLP = mean(incr_SGL_GLP), #iNMB SGL vs GLP
  SGL_GLP_05=quantile(incr_SGL_GLP,0.05), #lower bound
  SGL_GLP_95 = quantile(incr_SGL_GLP,0.95) #upper bound
)

scenario_4 <- as.data.frame(apply(scenario_4,c(1,2),scales::dollar,accuracy = 0.1))

scenario_4$prop_dominated_SGL<-prop_dominated_SGL %>% scales::percent()
scenario_4$prop_dominated_GLP<-prop_dominated_GLP%>% scales::percent()


# GLP COST -75%
t5 <- table
t5 <- t5 %>% mutate(TOTALCOST_GLP=COST_GLP + 0.25*TREATMENT_COST_GLP)

t5 <- t5 %>% mutate(NMB_SGL=(QALY_SGL*WTP - TOTALCOST_SGL)/1000)
t5 <- t5 %>% mutate(NMB_GLP=((QALY_GLP)*WTP - TOTALCOST_GLP)/1000)
t5 <- t5 %>% mutate(NMB_btx=(QALY_btx*WTP - TOTALCOST_btx)/1000)

incr_SGL <- (t5$NMB_SGL- t5$NMB_btx)
incr_GLP  <- (t5$NMB_GLP- t5$NMB_btx)
incr_SGL_GLP<- (t5$NMB_GLP-t5$NMB_SGL)

cost <- tibble(t5$TOTALCOST_btx,t5$TOTALCOST_GLP,t5$TOTALCOST_SGL)
eff <- tibble(t5$QALY_btx,t5$QALY_GLP,t5$QALY_SGL)
strategies <- c('BAU','GLP','SGL')
res <- tibble(BAU=NULL,GLP=NULL,SGL=NULL)

for(i in 1:nrow(t5)){
  c <- as.vector(as.numeric(cost[i, ]))
  e <- as.vector(as.numeric(eff[i, ]))
  ICER <- calculate_icers(c,e,strategies)
  ret_tib <- tibble(Strategy = ICER$Strategy,Status = ICER$Status)
  ret_tib <- ret_tib %>% mutate(category = factor(Strategy, levels = c("BAU", "SGL", "GLP"))) %>%
    arrange(category) 
  res <- rbind(res,(ret_tib$Status))
  
}

names(res) <- c("BAU", "SGL", "GLP")
prop_dominated_SGL=1-mean(res$SGL == 'ND')
prop_dominated_GLP=1-mean(res$GLP=='ND')

scenario_5<- tibble(
  SGL = mean(incr_SGL),#iNMB SGL vs BAU
  SGL_05=quantile(incr_SGL,0.05), #lower bound
  SGL_95 = quantile(incr_SGL,0.95),#upper bound
  GLP = mean(incr_GLP), #iNMB GLP vs BAU
  GLP_05=quantile(incr_GLP,0.05), #lower bound
  GLP_95 = quantile(incr_GLP,0.95), #upper bound
  SGL_GLP = mean(incr_SGL_GLP), #iNMB SGL vs GLP
  SGL_GLP_05=quantile(incr_SGL_GLP,0.05), #lower bound
  SGL_GLP_95 = quantile(incr_SGL_GLP,0.95) #upper bound
)
scenario_5 <- as.data.frame(apply(scenario_5,c(1,2),scales::dollar,accuracy = 0.1))

scenario_5$prop_dominated_SGL<-prop_dominated_SGL %>% scales::percent()
scenario_5$prop_dominated_GLP<-prop_dominated_GLP%>% scales::percent()

# SGLT2i to 996 (price of Invokana and Jardiance (name brands))
t6 <- table
t6 <- t6 %>% mutate(TOTALCOST_SGL =COST_SGL + (996/762)*TREATMENT_COST_SGL,)

t6 <- t6 %>% mutate(NMB_SGL=(QALY_SGL*WTP - TOTALCOST_SGL)/1000)
t6 <- t6 %>% mutate(NMB_GLP=((QALY_GLP)*WTP - TOTALCOST_GLP)/1000)
t6 <- t6 %>% mutate(NMB_btx=(QALY_btx*WTP - TOTALCOST_btx)/1000)

incr_SGL <- (t6$NMB_SGL- t6$NMB_btx)
incr_GLP  <- (t6$NMB_GLP- t6$NMB_btx)
incr_SGL_GLP<- (t6$NMB_GLP-t6$NMB_SGL)

cost <- tibble(t6$TOTALCOST_btx,t6$TOTALCOST_GLP,t6$TOTALCOST_SGL)
eff <- tibble(t6$QALY_btx,t6$QALY_GLP,t6$QALY_SGL)
strategies <- c('BAU','GLP','SGL')
res <- tibble(BAU=NULL,GLP=NULL,SGL=NULL)

for(i in 1:nrow(t6)){
  c <- as.vector(as.numeric(cost[i, ]))
  e <- as.vector(as.numeric(eff[i, ]))
  ICER <- calculate_icers(c,e,strategies)
  ret_tib <- tibble(Strategy = ICER$Strategy,Status = ICER$Status)
  ret_tib <- ret_tib %>% mutate(category = factor(Strategy, levels = c("BAU", "SGL", "GLP"))) %>%
    arrange(category) 
  res <- rbind(res,(ret_tib$Status))
  
}


names(res) <- c("BAU", "SGL", "GLP")
prop_dominated_SGL=1-mean(res$SGL == 'ND')
prop_dominated_GLP=1-mean(res$GLP=='ND')

scenario_6<- tibble(
  SGL = mean(incr_SGL),#iNMB SGL vs BAU
  SGL_05=quantile(incr_SGL,0.05), #lower bound
  SGL_95 = quantile(incr_SGL,0.95),#upper bound
  GLP = mean(incr_GLP), #iNMB GLP vs BAU
  GLP_05=quantile(incr_GLP,0.05), #lower bound
  GLP_95 = quantile(incr_GLP,0.95), #upper bound
  SGL_GLP = mean(incr_SGL_GLP), #iNMB SGL vs GLP
  SGL_GLP_05=quantile(incr_SGL_GLP,0.05), #lower bound
  SGL_GLP_95 = quantile(incr_SGL_GLP,0.95) #upper bound
)

scenario_6 <- as.data.frame(apply(scenario_6,c(1,2),scales::dollar,accuracy = 0.1))

scenario_6$prop_dominated_SGL<-prop_dominated_SGL %>% scales::percent()
scenario_6$prop_dominated_GLP<-prop_dominated_GLP%>% scales::percent()

# SGLT2i at formulary min (generic price of Dapa)
t7 <- table
t7 <- t7 %>% mutate(TOTALCOST_SGL =COST_SGL + (293/762)*TREATMENT_COST_SGL,)

t7 <- t7 %>% mutate(NMB_SGL=(QALY_SGL*WTP - TOTALCOST_SGL)/1000)
t7 <- t7 %>% mutate(NMB_GLP=((QALY_GLP)*WTP - TOTALCOST_GLP)/1000)
t7 <- t7 %>% mutate(NMB_btx=(QALY_btx*WTP - TOTALCOST_btx)/1000)

incr_SGL <- (t7$NMB_SGL- t7$NMB_btx)
incr_GLP  <- (t7$NMB_GLP- t7$NMB_btx)
incr_SGL_GLP<- (t7$NMB_GLP-t7$NMB_SGL)

cost <- tibble(t7$TOTALCOST_btx,t7$TOTALCOST_GLP,t7$TOTALCOST_SGL)
eff <- tibble(t7$QALY_btx,t7$QALY_GLP,t7$QALY_SGL)
strategies <- c('BAU','GLP','SGL')
res <- tibble(BAU=NULL,GLP=NULL,SGL=NULL)

for(i in 1:nrow(t7)){
  c <- as.vector(as.numeric(cost[i, ]))
  e <- as.vector(as.numeric(eff[i, ]))
  ICER <- calculate_icers(c,e,strategies)
  ret_tib <- tibble(Strategy = ICER$Strategy,Status = ICER$Status)
  ret_tib <- ret_tib %>% mutate(category = factor(Strategy, levels = c("BAU", "SGL", "GLP"))) %>%
    arrange(category) 
  res <- rbind(res,ret_tib$Status)
  
}


names(res) <- c("BAU", "SGL", "GLP")
prop_dominated_SGL=1-mean(res$SGL == 'ND')
prop_dominated_GLP=1-mean(res$GLP=='ND')

scenario_7<- tibble(
  SGL = mean(incr_SGL),#iNMB SGL vs BAU
  SGL_05=quantile(incr_SGL,0.05), #lower bound
  SGL_95 = quantile(incr_SGL,0.95),#upper bound
  GLP = mean(incr_GLP), #iNMB GLP vs BAU
  GLP_05=quantile(incr_GLP,0.05), #lower bound
  GLP_95 = quantile(incr_GLP,0.95), #upper bound
  SGL_GLP = mean(incr_SGL_GLP), #iNMB SGL vs GLP
  SGL_GLP_05=quantile(incr_SGL_GLP,0.05), #lower bound
  SGL_GLP_95 = quantile(incr_SGL_GLP,0.95) #upper bound
)

scenario_7 <- as.data.frame(apply(scenario_7,c(1,2),scales::dollar,accuracy = 0.1))
scenario_7$prop_dominated_SGL<-prop_dominated_SGL %>% scales::percent()
scenario_7$prop_dominated_GLP<-prop_dominated_GLP%>% scales::percent()

#Combining
all <- rbind(scenario_1,scenario_2,scenario_3,scenario_4,scenario_5,scenario_6,scenario_7) 
all <-all %>% mutate(SGL_text = paste0(SGL,'\n (',SGL_05,' – ',SGL_95,')'))
all <-all %>% mutate(GLP_text = paste0(GLP,'\n (',GLP_05,' – ',GLP_95,')'))
all <-all %>% mutate(SGL_GLP_text = paste0(SGL_GLP,'\n (',SGL_GLP_05,' – ',SGL_GLP_95,')'))
scenarios <- c('Main Analysis','Added QALY penalty due to regular injections for GLP-1 RA','Removed QALY penalty per unit of  BMI > 25 kg/m^2','Decreased GLP-1 RA annual cost from $2410 to $1807 (-25%)','Decreased GLP-1 RA annual cost from $2410 to $602 (-75%)','Increased SGLT2i annual cost from $762 to $996 (current list price of Canagliflozin and Empagliflozin, including dispensing fees)','Decreased SGLT2i annual cost from $762 to $293 (current list price of generic Dapagliflozin, including dispensing fees)') 
all$Scenario <- scenarios
all <- all %>% select(c('Scenario','SGL_text','GLP_text','SGL_GLP_text','prop_dominated_SGL','prop_dominated_GLP'))
names(all) <- c('Scenario','SGLT2i vs BT','GLP-1 RA vs BT','GLP-1 RA vs SGLT2i','SGLT2i','GLP-1 RA')

ft3 <- all %>% flextable()
ft3 <- add_header_row(
  x = ft3,
  values = c('',"Per-patient incremental net monetary benefit in 1000s of CAD, WTP of $50,000 per QALY (95% CI)",'Probability of being dominated'),  # Only one grouping label
  colwidths = c(1,3,2)         # Spans all 3 columns
)
ft3 <- ft3 %>% theme_box()
ft3 <- width(ft3, width = 2.25) 
ft3 <- width(ft3, j = 5, width = 1) 
ft3 <- width(ft3, j = 6, width = 1) 
ft3 <- align(ft3, align = "center", part = "all")
ft3 <- bg(ft3, bg = "#EAEAEA", part = "header")
saveRDS(ft3,file='../4_output/table_7.rds')

