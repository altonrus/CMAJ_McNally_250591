rm(list=ls())
library(magrittr);library(tidyverse);library(flextable);library(dampack);library(scales)
theme_set(theme_bw())
# results_3 <- readRDS() 
# results_5 <- readRDS() 

t_PSA_output_5 <- results_5 %>%
  mutate(
    COSTgained_SGL = round((COST_SGL - COST_btx) / 1000) * 1000,
    COSTgained_GLP = round((COST_GLP - COST_btx) / 1000) * 1000,
    COSTgained_con = round((COST_con - COST_btx) / 1000) * 1000,
    COSTgained_opt = round((COST_opt - COST_btx) / 1000) * 1000,
    TREATMENTCOSTgained_con = round((TREATMENT_COST_SGL_con+TREATMENT_COST_GLP_con) / 1000) * 1000,
    TREATMENTCOSTgained_opt = round((TREATMENT_COST_SGL_opt+TREATMENT_COST_GLP_opt) / 1000) * 1000,
    QALYgained_SGL = (QALY_SGL - QALY_btx + BMI_QALY_btx - BMI_QALY_SGL),
    QALYgained_GLP = (QALY_GLP - QALY_btx + BMI_QALY_btx - BMI_QALY_GLP),
    QALYgained_con = (QALY_con - QALY_btx + BMI_QALY_btx - BMI_QALY_con),
    QALYgained_opt = (QALY_opt - QALY_btx + BMI_QALY_btx - BMI_QALY_opt),
    TOTALCOST_btx = round(COST_btx / 1000) * 1000,
    TOTALCOST_SGL = round((COST_SGL + TREATMENT_COST_SGL) / 1000) * 1000,
    TOTALCOST_GLP = round((COST_GLP + TREATMENT_COST_GLP) / 1000) * 1000,
    TOTALCOST_opt = round((COST_opt + TREATMENT_COST_SGL_opt+TREATMENT_COST_GLP_opt) / 1000) * 1000,
    TOTALCOST_con = round((COST_con + TREATMENT_COST_SGL_con+TREATMENT_COST_GLP_con) / 1000) * 1000,
    TOTALCOSTgained_SGL = (TOTALCOST_SGL - TOTALCOST_btx) / (1000),
    TOTALCOSTgained_GLP = (TOTALCOST_GLP - TOTALCOST_btx) / (1000),
    TOTALCOSTgained_opt = (TOTALCOST_opt - TOTALCOST_btx) / (1000),
    TOTALCOSTgained_con = (TOTALCOST_con - TOTALCOST_btx) / (1000),
    TOTALCOST_btx = round(COST_btx / (1000)),
    TOTALCOST_SGL = round((COST_SGL + TREATMENT_COST_SGL) / (1000)),
    TOTALCOST_GLP = round((COST_GLP + TREATMENT_COST_GLP) / (1000)),
    TOTALCOST_opt = round((COST_opt + TREATMENT_COST_SGL_opt+TREATMENT_COST_GLP_opt) / (1000)),
    TOTALCOST_con = round((COST_con + TREATMENT_COST_SGL_con+TREATMENT_COST_GLP_con) / (1000))
  )


t_PSA_output_3 <- results_3 %>%
  mutate(
    COSTgained_SGL = round((COST_SGL - COST_btx) / 1000) * 1000,
    COSTgained_GLP = round((COST_GLP - COST_btx) / 1000) * 1000,
    
    QALYgained_SGL = (QALY_SGL - QALY_btx + BMI_QALY_btx - BMI_QALY_SGL) ,
    QALYgained_GLP = (QALY_GLP - QALY_btx + BMI_QALY_btx - BMI_QALY_GLP),
    
    TOTALCOST_btx = round(COST_btx / 1000) * 1000,
    TOTALCOST_SGL = round((COST_SGL + TREATMENT_COST_SGL) / 1000) * 1000,
    TOTALCOST_GLP = round((COST_GLP + TREATMENT_COST_GLP) / 1000) * 1000,
    
    TOTALCOSTgained_SGL = (TOTALCOST_SGL - TOTALCOST_btx) / (1000),
    TOTALCOSTgained_GLP = (TOTALCOST_GLP - TOTALCOST_btx) / (1000),
    
    TOTALCOST_btx = round(COST_btx / (1000)),
    TOTALCOST_SGL = round((COST_SGL + TREATMENT_COST_SGL) / (1000) ),
    TOTALCOST_GLP = round((COST_GLP + TREATMENT_COST_GLP) / (1000) )

  )


table_5 <- t_PSA_output_5 %>% mutate( # Converting event rates to per person year
  MACE_btx = (MI_btx+STROKE_btx+CV_Death_btx)/(LY_btx)*1000,
  MACE_SGL= (MI_SGL+STROKE_SGL+CV_Death_SGL)/(LY_SGL)*1000,
  MACE_GLP= (MI_GLP+STROKE_GLP+CV_Death_GLP)/(LY_GLP)*1000,
  MACE_opt = (MI_opt+STROKE_opt+CV_Death_opt)/(LY_opt)*1000,
  MACE_con = (MI_con+STROKE_con+CV_Death_con)/(LY_con)*1000,
  CHF_btx = CHF_btx/(LY_btx)*1000,
  CHF_SGL= CHF_SGL/(LY_SGL)*1000,
  CHF_GLP= CHF_GLP/(LY_GLP)*1000,
  CHF_opt = CHF_opt/(LY_opt)*1000,
  CHF_con = CHF_con/(LY_con)*1000,
  RENAL_btx = RENAL_btx/(LY_btx)*1000,
  RENAL_SGL= RENAL_SGL/(LY_SGL)*1000,
  RENAL_GLP= RENAL_GLP/(LY_GLP)*1000,
  RENAL_opt = RENAL_opt/(LY_opt)*1000,
  RENAL_con = RENAL_con/(LY_con)*1000,
  QALY_btx = (QALY_btx-BMI_QALY_btx),
  QALY_SGL= (QALY_SGL-BMI_QALY_SGL),
  QALY_GLP= (QALY_GLP-BMI_QALY_GLP),
  QALY_opt = (QALY_opt-BMI_QALY_opt),
  QALY_con = (QALY_con-BMI_QALY_con)
  
)


table_3 <- t_PSA_output_3 %>% mutate(
  MACE_btx = (MI_btx+STROKE_btx+CV_Death_btx)/(LY_btx)*1000,
  MACE_SGL= (MI_SGL+STROKE_SGL+CV_Death_SGL)/(LY_SGL)*1000,
  MACE_GLP= (MI_GLP+STROKE_GLP+CV_Death_GLP)/(LY_GLP)*1000,
  CHF_btx = CHF_btx/(LY_btx)*1000,
  CHF_SGL= CHF_SGL/(LY_SGL)*1000,
  CHF_GLP= CHF_GLP/(LY_GLP)*1000,
  RENAL_btx = RENAL_btx/(LY_btx)*1000,
  RENAL_SGL= RENAL_SGL/(LY_SGL)*1000,
  RENAL_GLP= RENAL_GLP/(LY_GLP)*1000,
  QALY_btx = (QALY_btx-BMI_QALY_btx),
  QALY_SGL= (QALY_SGL-BMI_QALY_SGL),
  QALY_GLP= (QALY_GLP-BMI_QALY_GLP)
)

means_3 <- colMeans(table_3)
means_5 <- colMeans(table_5)

cost_cols_3 <- grep("cost", names(means_3), ignore.case = TRUE)
cost_cols_5 <- grep("cost", names(means_5), ignore.case = TRUE)

means_3[cost_cols_3] <- round(means_3[cost_cols_3], 0) #rounding to 0 decimals
means_5[cost_cols_5] <- round(means_5[cost_cols_5], 0)

col_names_5 <- c(
  "MACE_btx", "MACE_SGL", "MACE_GLP", "MACE_opt", "MACE_con",
  "CHF_btx", "CHF_SGL", "CHF_GLP", "CHF_opt", "CHF_con",
  "RENAL_btx", "RENAL_SGL", "RENAL_GLP", "RENAL_opt", "RENAL_con",
  "QALY_btx", "QALY_SGL", "QALY_GLP", "QALY_opt", "QALY_con",
  "TOTALCOST_btx", "TOTALCOST_SGL", "TOTALCOST_GLP", "TOTALCOST_opt", "TOTALCOST_con",
  "QALYgained_SGL", "QALYgained_GLP", "QALYgained_opt", "QALYgained_con",
  "TOTALCOSTgained_SGL", "TOTALCOSTgained_GLP", "TOTALCOSTgained_opt", "TOTALCOSTgained_con",'LY_btx','LY_SGL','LY_GLP','LY_opt','LY_con'
)

col_names_3 <- c(
  "MACE_btx", "MACE_SGL", "MACE_GLP", "MACE_opt", "MACE_con",
  "CHF_btx", "CHF_SGL", "CHF_GLP", "CHF_opt", "CHF_con",
  "RENAL_btx", "RENAL_SGL", "RENAL_GLP", "RENAL_opt", "RENAL_con",
  "QALY_btx", "QALY_SGL", "QALY_GLP", "QALY_opt", "QALY_con",
  "TOTALCOST_btx", "TOTALCOST_SGL", "TOTALCOST_GLP", "TOTALCOST_opt", "TOTALCOST_con",
  "QALYgained_SGL", "QALYgained_GLP", "QALYgained_opt", "QALYgained_con",
  "TOTALCOSTgained_SGL", "TOTALCOSTgained_GLP", "TOTALCOSTgained_opt", "TOTALCOSTgained_con",'LY_btx','LY_SGL','LY_GLP','LY_opt','LY_con'
)

q95_3 <- apply(table_3, 2, function(x) quantile(x, 0.95))
q05_3 <- apply(table_3, 2, function(x) quantile(x, 0.05))

q95_5 <- apply(table_5, 2, function(x) quantile(x, 0.95))
q05_5 <- apply(table_5, 2, function(x) quantile(x, 0.05))

q95_cols_3 <- grep("cost", names(q95_3), ignore.case = TRUE)
q95_3[q95_cols_3] <- round(q95_3[q95_cols_3], 0) #rounding

q05_cols_3 <- grep("cost", names(q05_3), ignore.case = TRUE)
q05_3[q05_cols_3] <- round(q05_3[q05_cols_3], 0)

q95_cols_5 <- grep("cost", names(q95_5), ignore.case = TRUE)
q95_5[q95_cols_5] <- round(q95_5[q95_cols_5], 0)

q05_cols_5 <- grep("cost", names(q05_5), ignore.case = TRUE)
q05_5[q05_cols_5] <- round(q05_5[q05_cols_5], 0)

sd_3 <- apply(table_3, 2, function(x) sd(x))
sd_5 <- apply(table_5, 2, function(x) sd(x))

sd_cols_3 <- grep("COST", names(sd_3), ignore.case = TRUE)
sd_3[sd_cols_3] <- round(sd_3[sd_cols_3], 0)

sd_cols_5 <- grep("COST", names(sd_5), ignore.case = TRUE)
sd_5[sd_cols_5] <- round(sd_5[sd_cols_5], 0)

# Combining stats together
stats_3 <- cbind(means_3,q95_3,q05_3,sd_3) %>% as_tibble() 
names(stats_3) <- c('means','q95','q05','sd')

stats_5 <- cbind(means_5,q95_5,q05_5,sd_5) %>% as_tibble() 
names(stats_5) <- c('means','q95','q05','sd')

stats_3$var <- names(table_3)
stats_5$var <- names(table_5)

extra_vars <- stats_5 %>%
  filter(!var %in% stats_3$var)

# Combine tib_3 with those extra vars from tib_5
stats <- bind_rows(stats_3, extra_vars)

costs_stats <- filter(stats, grepl("COST",var)| grepl("CER",var))

non_costs_stats <- filter(stats,!grepl("COST",var)&!grepl("CER",var)&!grepl("gained",var)&!grepl("LY",var)) 

LY_QALY_gained_stats <- filter(stats,grepl("QALYgained",var)|grepl("LY",var)) 

costs_stats[,1:4] <- apply(costs_stats[,1:4],c(1,2),scales::dollar) # Setting as dollar
non_costs_stats[, 1:4] <- lapply(non_costs_stats[, 1:4], function(x) number(x, accuracy = 0.1)) # Setting accuracy
LY_QALY_gained_stats[, 1:4] <- lapply(LY_QALY_gained_stats[, 1:4], function(x) number(x, accuracy = 0.01)) # Setting accuracy

stats <- rbind(non_costs_stats,LY_QALY_gained_stats,costs_stats)

stats <- stats %>% filter(var %in% col_names_5) %>% mutate(
  val = paste0(means,' (',q05,'–',q95,')')
)

order <- c('btx','GLP','SGL','con','opt')

reshaped <- stats %>%
  separate(var, into = c("event", "group"), sep = "_")%>%
  select(c('val','event','group')) %>% pivot_wider(values_from ='val',names_from = 'event')

reshaped <- reshaped[match(order, reshaped$group), ]

reshaped <- reshaped %>% mutate(group = ifelse(group=='btx','BAU',group))%>% 
  mutate(group = ifelse(group=='GLP','GLP-1 RA',group)) %>%
  mutate(group = ifelse(group=='SGL','SGLT2i',group)) %>%
  mutate(group = ifelse(group=='con','Non-complementary Dual Therapy',group)) %>%
  mutate(group = ifelse(group=='opt','Complementary Dual Therapy',group))

## Adding CERs
CER_SGL <- round(mean(table_3$TOTALCOSTgained_SGL)/mean(table_3$QALYgained_SGL),0)
CER_GLP<- round(mean(table_3$TOTALCOSTgained_GLP)/mean(table_3$QALYgained_GLP),0)
CER_con<- round(mean(table_5$TOTALCOSTgained_con)/mean(table_5$QALYgained_con),0)
CER_opt<- round(mean(table_5$TOTALCOSTgained_opt)/mean(table_5$QALYgained_opt),0)

reshaped <- reshaped[,c('group','MACE','CHF','RENAL','LY','QALY','QALYgained','TOTALCOST','TOTALCOSTgained')]
reshaped$CER <- c(NA, scales::dollar(CER_GLP), scales::dollar(CER_SGL), scales::dollar(CER_con),scales::dollar(CER_opt))

## Calculating ICERs

# mod_resamples <- readRDS()
# cost_resamples <- readRDS()
# QALY_resamples <- readRDS()

# 3 arm model
cost_res_full <- data.frame(SGL_Cost = t_PSA_output_3$COST_SGL+t_PSA_output_3$TREATMENT_COST_SGL,GLP_Cost = t_PSA_output_3$COST_GLP+t_PSA_output_3$TREATMENT_COST_GLP,BAU_Cost = t_PSA_output_3$COST_btx)
effectiveness_res_full <- data.frame(SGL_EFF = t_PSA_output_3$QALY_SGL-t_PSA_output_3$BMI_QALY_SGL,GLP_EFF = t_PSA_output_3$QALY_GLP-t_PSA_output_3$BMI_QALY_GLP,BAU_EFF = t_PSA_output_3$QALY_btx-t_PSA_output_3$BMI_QALY_btx)

non_calib_resamples <- cbind(mod_resamples,cost_resamples,QALY_resamples)
all_resamples <- cbind(non_calib_resamples)

psa_obj_full <- make_psa_obj(cost = cost_res_full,
                             effectiveness = effectiveness_res_full,
                             parameters = all_resamples,
                             strategies = c('SGL','GLP','btx'),
                             currency = "$")

sum_cdiff <- summary(psa_obj_full)

# calculate icers
icers <- calculate_icers(sum_cdiff$meanCost,
                         sum_cdiff$meanEffect,
                         sum_cdiff$Strategy)
#Take ICERS for SGL and GLP from above

# 5 arm model, Complementary combination therapy
cost_res <- data.frame(SGL_Cost = t_PSA_output_5$COST_SGL[1:750]+t_PSA_output_5$TREATMENT_COST_SGL[1:750],GLP_Cost = t_PSA_output_5$COST_GLP[1:750]+t_PSA_output_5$TREATMENT_COST_GLP[1:750],BAU_Cost = t_PSA_output_5$COST_btx[1:750], Optimistic_Cost = t_PSA_output_5$COST_opt[1:750]+t_PSA_output_5$TREATMENT_COST_SGL_opt[1:750]+t_PSA_output_5$TREATMENT_COST_GLP_opt[1:750])
effectiveness_res <- data.frame(SGL_EFF = t_PSA_output_5$QALY_SGL[1:750]-t_PSA_output_5$BMI_QALY_SGL[1:750],GLP_EFF = t_PSA_output_5$QALY_GLP[1:750]-t_PSA_output_5$BMI_QALY_GLP[1:750],BAU_EFF = t_PSA_output_5$QALY_btx[1:750]-t_PSA_output_5$BMI_QALY_btx[1:750],Optimistic_EFF = t_PSA_output_5$QALY_opt[1:750]-t_PSA_output_5$BMI_QALY_opt[1:750])


psa_obj <- make_psa_obj(cost = cost_res,
                        effectiveness = effectiveness_res,
                        parameters = all_resamples[2251:3000,],
                        strategies = c('SGL','GLP','btx','Optimistic'),
                        currency = "$")

psa_sum <- summary(psa_obj,
                   calc_sds = TRUE)
psa_sum
icers_1 <- calculate_icers(cost = psa_sum$meanCost,
                           effect = psa_sum$meanEffect,
                           strategies = psa_sum$Strategy)

# 5 arm model, Non-complementary combination therapy
cost_res <- data.frame(SGL_Cost = t_PSA_output_5$COST_SGL[1:750]+t_PSA_output_5$TREATMENT_COST_SGL[1:750],GLP_Cost = t_PSA_output_5$COST_GLP[1:750]+t_PSA_output_5$TREATMENT_COST_GLP[1:750],BAU_Cost = t_PSA_output_5$COST_btx[1:750],Pessimistic_Cost =  t_PSA_output_5$COST_con[1:750]+t_PSA_output_5$TREATMENT_COST_SGL_con[1:750]+t_PSA_output_5$TREATMENT_COST_GLP_con[1:750])

effectiveness_res <- data.frame(SGL_EFF = t_PSA_output_5$QALY_SGL[1:750]-t_PSA_output_5$BMI_QALY_SGL[1:750],GLP_EFF = t_PSA_output_5$QALY_GLP[1:750]-t_PSA_output_5$BMI_QALY_GLP[1:750],BAU_EFF = t_PSA_output_5$QALY_btx[1:750]-t_PSA_output_5$BMI_QALY_btx[1:750],Pessimistic_EFF = t_PSA_output_5$QALY_con[1:750]-t_PSA_output_5$BMI_QALY_con[1:750])


psa_obj <- make_psa_obj(cost = cost_res,
                        effectiveness = effectiveness_res,
                        parameters = all_resamples[2251:3000,],
                        strategies = c('SGL','GLP','btx','Pessimistic'),
                        currency = "$")

psa_sum <- summary(psa_obj,
                   calc_sds = TRUE)
psa_sum
icers_2 <- calculate_icers(cost = psa_sum$meanCost,
                           effect = psa_sum$meanEffect,
                           strategies = psa_sum$Strategy)

reshaped$ICER <- c(NA,'Dominated','$21','$461*','$156*') # Icers taken from 3 ICER objects above

reshaped <- reshaped %>% rename(`Renal Failure`=RENAL,
                                Scenario=group,
                                `QALY gained (relative to BT)`=QALYgained,
                                `CER (relative to BT)`=CER,
                                `Cost`=TOTALCOST,
                                `Cost gained (relative to BT)` = TOTALCOSTgained
)

reshaped$Scenario <- c('Baseline Therapy','GLP-1 RA','SGLT2i','Non-complementary Combination Therapy','Complementary Combination Therapy')

# Converting to flextable
ft <- flextable(reshaped)

ft <- add_header_row(
  x = ft,
  values = c('',"Events per 1000 patient-years",'Per patient','Per patient (in 1000s CAD)'),
  colwidths = c(1,3,3,4)         
)
ft <- theme_box(ft)
ft <- align(ft, align = "center", part = "all")
ft <- bg(ft, bg = "#EAEAEA", part = "header")

saveRDS(ft,file='../4_output/table_5.rds')

