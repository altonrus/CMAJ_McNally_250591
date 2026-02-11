rm(list=ls())
library(magrittr)
library(tidyverse)
library(flextable)
library(scales)

theme_set(theme_bw())
# results_3 <- readRDS("") %>% as_tibble()
# results_5 <- readRDS("") %>% as_tibble()
# cost_samples_df <- readRDS('')

table_5 <- results_5 |>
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
    
    QALY_opt = QALY_opt - BMI_QALY_opt,
    QALY_con = QALY_con - BMI_QALY_con,
    
    
    TOTALCOST_btx = COST_btx,
    TOTALCOST_SGL= (COST_SGL+TREATMENT_COST_SGL),
    TOTALCOST_GLP= (COST_GLP+TREATMENT_COST_GLP),
    TOTALCOST_opt= (COST_opt+TREATMENT_COST_SGL_opt+TREATMENT_COST_GLP_opt),
    TOTALCOST_con= (COST_con+TREATMENT_COST_GLP_con+TREATMENT_COST_SGL_con),
    
    TOTALCOSTgained_SGL= TOTALCOST_SGL-TOTALCOST_btx,
    TOTALCOSTgained_GLP= TOTALCOST_GLP-TOTALCOST_btx,
    TOTALCOSTgained_opt= TOTALCOST_opt-TOTALCOST_btx,
    TOTALCOSTgained_con= TOTALCOST_con-TOTALCOST_btx,
    
    
    
  )


table_3 <- results_3 |>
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
    TOTALCOSTgained_GLP= TOTALCOST_GLP-TOTALCOST_btx,
    
    
    
    
    
  )


#WTP = $50,000
table_3$NMB_SGL_50 <- table_3$QALY_SGL*50000-table_3$TOTALCOST_SGL
table_3$NMB_GLP_50 <-  table_3$QALY_GLP*50000-table_3$TOTALCOST_GLP
table_3$NMB_btx_50 <-  table_3$QALY_btx*50000-table_3$TOTALCOST_btx

table_3$btx_pref_50 <- table_3$NMB_btx_50 > table_3$NMB_GLP_50

# When is iNMB = 0
table_3$price_50_btx <- -(table_3$NMB_btx_50-(table_3$QALY_GLP)*50000+table_3$COST_GLP)*2410/table_3$TREATMENT_COST_GLP

hist(table_3$price_50_btx)
mean(table_3$price_50_btx)
quantile(table_3$price_50_btx,c(0.025,0.5,0.975))

table_3$NMB_GLP_50_new <-  table_3$QALY_GLP*50000-table_3$COST_GLP-table_3$TREATMENT_COST_GLP*table_3$price_50_btx/2410


# WTP = $100,000

table_3$NMB_SGL_100 <- table_3$QALY_SGL*100000-table_3$TOTALCOST_SGL
table_3$NMB_GLP_100<-  table_3$QALY_GLP*100000-table_3$TOTALCOST_GLP
table_3$NMB_btx_100 <-  table_3$QALY_btx*100000-table_3$TOTALCOST_btx

table_3$btx_pref_100 <- table_3$NMB_btx_100 > table_3$NMB_GLP_100

# When is iNMB = 0
table_3$price_100_btx <- -(table_3$NMB_btx_100-(table_3$QALY_GLP)*100000+table_3$COST_GLP)*2410/table_3$TREATMENT_COST_GLP

hist(table_3$price_100_btx)
mean(table_3$price_100_btx)
quantile(table_3$price_100_btx,c(0.025,0.5,0.975))

table_3$NMB_GLP_100_new <-  table_3$QALY_GLP*100000-table_3$COST_GLP-table_3$TREATMENT_COST_GLP*table_3$price_100_btx/2410

# WTP = $50,000
table_3$SGL_pref_50 <- table_3$NMB_SGL_50 > table_3$NMB_GLP_50 

# When is iNMB = 0, i.e.

table_3$price_50_SGL <- -(table_3$NMB_SGL_50-(table_3$QALY_GLP)*50000+table_3$COST_GLP)*2410/table_3$TREATMENT_COST_GLP

hist(table_3$price_50_SGL)
mean(table_3$price_50_SGL)
quantile(table_3$price_50_SGL,c(0.025,0.5,0.975))

table_3$NMB_GLP_SGL_50_new <-  table_3$QALY_GLP*50000-table_3$COST_GLP-table_3$TREATMENT_COST_GLP*table_3$price_50_SGL/2410

# WTP = $100,000
table_3$SGL_pref_100 <- table_3$NMB_SGL_100 > table_3$NMB_GLP_100

# When is iNMB = 0, i.e.

table_3$price_100_SGL <- -(table_3$NMB_SGL_100-(table_3$QALY_GLP)*100000+table_3$COST_GLP)*2410/table_3$TREATMENT_COST_GLP

hist(table_3$price_100_SGL)
mean(table_3$price_100_SGL)
quantile(table_3$price_100_SGL,c(0.025,0.5,0.975))


table_3$NMB_GLP_SGL_100_new <-  table_3$QALY_GLP*100000-table_3$COST_GLP-table_3$TREATMENT_COST_GLP*table_3$price_100_SGL/2410

# Complementary combined therapy
# WTP = $50,000
table_5$NMB_SGL_50 <- table_5$QALY_SGL*50000-table_5$TOTALCOST_SGL
table_5$NMB_opt_50<-  table_5$QALY_opt*50000-table_5$TOTALCOST_opt

mean(table_5$NMB_opt_50>table_5$NMB_SGL_50) 

# When is iNMB = 0, i.e.

table_5$price_50_opt <- -(table_5$NMB_SGL_50-(table_5$QALY_opt)*50000+table_5$COST_opt+table_5$TREATMENT_COST_SGL_opt)*2410/table_5$TREATMENT_COST_GLP_opt


hist(table_5$price_50_opt )
mean(table_5$price_50_opt )
quantile(table_5$price_50_opt,c(0.025,0.5,0.975))


table_5$NMB_opt_SGL_50_new <-  table_5$QALY_opt*50000-table_5$COST_opt-table_5$TREATMENT_COST_GLP_opt*table_5$price_50_opt/2410-table_5$TREATMENT_COST_SGL_opt
# WTP = $100,000

table_5$NMB_SGL_100 <- table_5$QALY_SGL*100000-table_5$TOTALCOST_SGL
table_5$NMB_opt_100<-  table_5$QALY_opt*100000-table_5$TOTALCOST_opt


# When is iNMB = 0, i.e.

table_5$price_100_opt <- -(table_5$NMB_SGL_100-(table_5$QALY_opt)*100000+table_5$COST_opt+table_5$TREATMENT_COST_SGL_opt)*2410/table_5$TREATMENT_COST_GLP_opt


hist(table_5$price_100_opt )
mean(table_5$price_100_opt )
quantile(table_5$price_100_opt,c(0.025,0.5,0.975))

table_5$NMB_opt_SGL_100_new <-  table_5$QALY_opt*100000-table_5$COST_opt-table_5$TREATMENT_COST_GLP_opt*table_5$price_100_opt/2410-table_5$TREATMENT_COST_SGL_opt

# Non-complementary combined therapy
# WTP = $50,000
table_5$NMB_SGL_50 <- table_5$QALY_SGL*50000-table_5$TOTALCOST_SGL
table_5$NMB_con_50<-  table_5$QALY_con*50000-table_5$TOTALCOST_con

mean(table_5$NMB_con_50>table_5$NMB_SGL_50) 

# When is iNMB = 0, i.e.

table_5$price_50_con <- -(table_5$NMB_SGL_50-(table_5$QALY_con)*50000+table_5$COST_con+table_5$TREATMENT_COST_SGL_con)*2410/table_5$TREATMENT_COST_GLP_con


hist(table_5$price_50_con )
mean(table_5$price_50_con )
quantile(table_5$price_50_con,c(0.025,0.5,0.975))

table_5$NMB_con_SGL_50_new <-  table_5$QALY_con*50000-table_5$COST_con-table_5$TREATMENT_COST_GLP_con*table_5$price_50_con/2410-table_5$TREATMENT_COST_SGL_con

# WTP = $100,000
table_5$NMB_SGL_100 <- table_5$QALY_SGL*100000-table_5$TOTALCOST_SGL
table_5$NMB_con_100<-  table_5$QALY_con*100000-table_5$TOTALCOST_con

mean(table_5$NMB_con_100>table_5$NMB_SGL_100) 

# When is iNMB = 0, i.e.

table_5$price_100_con <- -(table_5$NMB_SGL_100-(table_5$QALY_con)*100000+table_5$COST_con+table_5$TREATMENT_COST_SGL_con)*2410/table_5$TREATMENT_COST_GLP_con


hist(table_5$price_100_con )
mean(table_5$price_100_con )
quantile(table_5$price_100_con,c(0.025,0.5,0.975))

table_5$NMB_opt_SGL_new <-  table_5$QALY_con*100000-table_5$COST_con-table_5$TREATMENT_COST_GLP_con*table_5$price_100_con/2410-table_5$TREATMENT_COST_SGL_con

table_5$NMB_con_SGL_100_new <-  table_5$QALY_con*100000-table_5$COST_con-table_5$TREATMENT_COST_GLP_con*table_5$price_100_con/2410-table_5$TREATMENT_COST_SGL_con

# Creating Flex table
l1 <- c(
  sprintf("$%s ($%s – $%s)",
          format(round(mean(table_3$price_50_btx, na.rm = TRUE)), big.mark = ","),
          format(round(quantile(table_3$price_50_btx, 0.025, na.rm = TRUE)), big.mark = ","),
          format(round(quantile(table_3$price_50_btx, 0.975, na.rm = TRUE)), big.mark = ",")),
  sprintf("$%s ($%s – $%s)",
          format(round(mean(table_3$price_100_btx, na.rm = TRUE)), big.mark = ","),
          format(round(quantile(table_3$price_100_btx, 0.025, na.rm = TRUE)), big.mark = ","),
          format(round(quantile(table_3$price_100_btx, 0.975, na.rm = TRUE)), big.mark = ","))
)

l2 <- c(
  sprintf("$%s ($%s – $%s)",
          format(round(mean(table_3$price_50_SGL, na.rm = TRUE)), big.mark = ","),
          format(round(quantile(table_3$price_50_SGL, 0.025, na.rm = TRUE)), big.mark = ","),
          format(round(quantile(table_3$price_50_SGL, 0.975, na.rm = TRUE)), big.mark = ",")),
  sprintf("$%s ($%s – $%s)",
          format(round(mean(table_3$price_100_SGL, na.rm = TRUE)), big.mark = ","),
          format(round(quantile(table_3$price_100_SGL, 0.025, na.rm = TRUE)), big.mark = ","),
          format(round(quantile(table_3$price_100_SGL, 0.975, na.rm = TRUE)), big.mark = ","))
)


l3 <- c(
  sprintf("$%s ($%s – $%s)",
          format(round(mean(table_5$price_50_opt, na.rm = TRUE)), big.mark = ","),
          format(round(quantile(table_5$price_50_opt, 0.025, na.rm = TRUE)), big.mark = ","),
          format(round(quantile(table_5$price_50_opt, 0.975, na.rm = TRUE)), big.mark = ",")),
  sprintf("$%s ($%s – $%s)",
          format(round(mean(table_5$price_100_opt, na.rm = TRUE)), big.mark = ","),
          format(round(quantile(table_5$price_100_opt, 0.025, na.rm = TRUE)), big.mark = ","),
          format(round(quantile(table_5$price_100_opt, 0.975, na.rm = TRUE)), big.mark = ","))
)

l4 <- c(
  sprintf("$%s ($%s – $%s)",
          format(round(mean(table_5$price_50_con, na.rm = TRUE)), big.mark = ","),
          format(round(quantile(table_5$price_50_con, 0.025, na.rm = TRUE)), big.mark = ","),
          format(round(quantile(table_5$price_50_con, 0.975, na.rm = TRUE)), big.mark = ",")),
  sprintf("$%s ($%s – $%s)",
          format(round(mean(table_5$price_100_con, na.rm = TRUE)), big.mark = ","),
          format(round(quantile(table_5$price_100_con, 0.025, na.rm = TRUE)), big.mark = ","),
          format(round(quantile(table_5$price_100_con, 0.975, na.rm = TRUE)), big.mark = ","))
)

combined <- data.frame(rbind(l1,l2,l3,l4))
combined$Comparison <- c('GLP-1 RA vs Baseline Treatment','GLP-1 RA vs SGLT2i','Combined Therapy (complementary) vs SGLT2i','Combined Therapy (non-complementary) vs SGLT2i')
combined <- combined[, c('Comparison', setdiff(names(combined), 'Comparison'))]
names(combined) <- c('Comparison','GLP-1 RA price needed for cost-effectiveness for WTP of $50,000','GLP-1 RA price needed for cost-effectiveness for WTP of $100,000')
ft2 <- combined %>% flextable()
ft2 <- ft2 %>% theme_box()
ft2 <- align(ft2, align = "center", part = "all")
ft2 <- bg(ft2, bg = "#EAEAEA", part = "header")
ft2 <- ft2 %>% width(j = 1, width = 2)   
ft2 <- ft2 %>% width(j = 2:3, width = 2)   
saveRDS(ft2,file='../4_output/table_6.rds')
