# Code to take in model run on unique samples from IMIS posterior distribution and return;
# 1) Violin plots (calibration validation)
# 2) Prior-posterior plots

rm(list=ls())
library(magrittr);library(tidyverse);library(data.table);library(readxl);library(ggnewscale)
# calibration_target_results <- readRDS(file=)

# Violin plots; RR targets
RR_targets <- data.frame(RR = c("MACE_S", "RENAL_S","CHF_S",'MACE_G','RENAL_G'), 
                         mean = c(exp(-0.124+0.035^2/2),exp(-0.55+0.072^2/2),exp(-0.373+0.058^2/2),exp(-0.154+0.0466^2/2),exp(-0.477+0.158^2/2)), 
                         lower = c(qlnorm(0.025,meanlog =-0.124,sdlog=0.035),qlnorm(0.025,meanlog =-0.55 ,sdlog=0.072),qlnorm(0.025,meanlog =-0.373,sdlog=0.058),qlnorm(0.025,meanlog =-0.154,sdlog=0.0466),qlnorm(0.025,meanlog =-0.477,sdlog=0.158)), 
                         upper = c(qlnorm(0.975,meanlog = -0.124,sdlog=0.035),qlnorm(0.975,meanlog =-0.55, sdlog=0.072),qlnorm(0.975,meanlog =-0.373,sdlog=0.058),qlnorm(0.975,meanlog = -0.154,sdlog=0.0466),qlnorm(0.975,meanlog = -0.477,sdlog=0.158)),
                         Class = c('SGLT2i','SGLT2i','SGLT2i','GLP-1 RA','GLP-1 RA'))

RR_results <- as.matrix(results %>% select(contains('RR')))
RR_format <- data.frame(MACE_S = RR_results[,3],CHF_S = RR_results[,5],RENAL_S = RR_results[,1],MACE_G = RR_results[,4],RENAL_G = RR_results[,2])

for_graph <- RR_format %>% pivot_longer(cols = everything(), names_to = "Event", values_to = "Value") %>% mutate(Class = ifelse(grepl("_S", Event), "SGLT2i", "GLP-1 RA")) %>% mutate(Event = ifelse(grepl("_S", Event), paste0(gsub("_S", "", Event),' SGLT2i'),Event)) %>% mutate(Event = ifelse(grepl("_G", Event), paste0(gsub("_G", "", Event),' GLP-1 RA'),Event)) 
RR_targets <- RR_targets %>% mutate(Class = ifelse(grepl("_S", RR), "SGLT2i", "GLP-1 RA")) %>% mutate(Event= ifelse(grepl("_S", RR), paste0(gsub("_S", "", RR),' SGLT2i'),RR)) %>% mutate(Event = ifelse(grepl("_G", RR), paste0(gsub("_G", "", RR),' GLP-1 RA'),Event))

g1 <- for_graph %>%
  ggplot(aes(y = Value, x = Event)) +
  geom_jitter(aes(fill=Class,color=Class),alpha=0.325,size=0.75,show.legend = FALSE  ) +
  scale_fill_manual(values=c('GLP-1 RA'="#D9C3A1",'SGLT2i'='skyblue2'))+
  scale_color_manual(values=c('GLP-1 RA'="#D9C3A1",'SGLT2i'='skyblue2'))+
  new_scale_color()+
  geom_violin(aes(color=Class),adjust=1.2,alpha=0,linewidth=1) + 
  scale_color_manual(values =c('GLP-1 RA'="#cca66c",'SGLT2i'='#3689c2'))+
  geom_pointrange(data = RR_targets,
                  aes(x = Event, y = mean, ymin = lower, ymax = upper),
                  fill = "white", shape = 22, alpha = 1) +
  theme_bw(base_family= "Latin Modern Sans")+
  labs(x='Calibrated event',y='Risk ratio')+
  theme_bw()+
  theme(axis.title.x = element_text(family = "Latin Modern Sans",size=10),
        axis.title.y = element_text(family = "Latin Modern Sans",size=10),
        axis.text.y = element_text(family = "Latin Modern Sans",size=9),
        axis.text.x = element_text(family = "Latin Modern Sans",size=9),
        legend.position = "bottom",
        legend.text = element_text(size = 10,family="Latin Modern Sans"),axis.text = element_text(size = 9,family="Latin Modern Sans"))

ggsave("../4_output/supplemental_figure_3.svg",
       width=6,  height=5.5, unit="in")

# Violin plots; Baseline event targets
baseline_event_results <- results %>% select(contains('btx'))
names(baseline_event_results ) <- c('MACE','Renal Failure','CHF','Death')
event_targets <- data.frame(Events = c("MACE", "CHF", "Renal Failure","Death"), 
                            mean = c((1150.557/8578),(405.62)/(8578),(272.25)/(8578),(726.8)/(8578)), 
                            lower = c(qbeta(0.025,shape1=287.6,shape2=1856.9),qbeta(0.025,shape1=101.4,shape2=2043.1),qbeta(0.025,shape1=68.06,shape2=2076.4),qbeta(0.025,shape1=145.35,shape2=1570.25)), 
                            upper = c(qbeta(0.975,shape1=287.6,shape2=1856.9),qbeta(0.975,shape1=101.4,shape2=2043.1),qbeta(0.975,shape1=68.06,shape2=2076.4),qbeta(0.975,shape1=145.35,shape2=1570.25)))
for_graph <-event_results %>% pivot_longer(cols = everything(), names_to = "Event", values_to = "Value")

g2 <- ggplot(data = for_graph, aes(y = Value, x = Event)) + 
  geom_jitter(colour="#e84343",size=0.75,alpha=0.15)+
  geom_violin(color='#d93030',alpha=0,adjust=1,linewidth=1) +
  geom_pointrange(data = event_targets, aes(x = Events, y = mean, ymin = lower, ymax = upper),fill='white', shape=22) + labs(x='Calibrated event',y='Proportion of patients with event',width = 125)+
  theme_bw(base_family="Latin Modern Sans")+
  theme(
    axis.title.x = element_text(family = "Latin Modern Sans",size=10),
    axis.title.y = element_text(family = "Latin Modern Sans",size=10),
    axis.text.x = element_text(family = "Latin Modern Sans",size=9),
    axis.text.y = element_text(family = "Latin Modern Sans",size=9),
    legend.position = 'none'
  )

ggsave("../4_output/supplemental_figure_4.svg",
       width=6,  height=5.5, unit="in")

# posterior_samples <- readRDS("")$resample # From IMIS object

posterior_samples <- as.data.frame(posterior_samples) %>% select(-contains("drop"))
names(posterior_samples) <- c('RM Stroke BT','RM MI BT','RM Renal Failure BT','RM CHF BT','RM Stroke SGLT2i','RM MI SGLT2i','RM Renal Failure SGLT2i','RM CHF SGLT2i','RM Stroke GLP-1 RA','RM MI GLP-1 RA','RM Renal Failure GLP-1 RA','RM Death BT')
parameters <- read_excel("../1_data/CMAJ_parameters.xlsx",sheet = "CALIBRATION") %>% filter(Category=='Prior') 

sample_params<- function(dist, Shape1,Shape2,sd){
  if(dist == "Log-normal"& !is.na(dist)){
    return(rlnorm(3000, meanlog = Shape1, sdlog = Shape2))
  }else if(dist  == "Normal" & !is.na(dist)){
    return(rnorm(3000, mean = Shape1, sd = Shape2))
  }
}

empty_df <- data.frame(matrix(ncol = 18, nrow = 3000))
names(empty_df) <-  parameters$rname

for (i in (1:18)){
  p <- Parameters[i,]
  r <- sample_params(dist=p$dist,Shape1=p$Shape1,Shape2=p$Shape2)
  empty_df[,i] <- r
}

empty_df <- empty_df %>% select(-contains("decrease")) %>% rename(h_DEATH_btx=d_DEATH_btx)
names(empty_df) <- c('RM MI GLP-1 RA','RM Renal Failure GLP-1 RA','RM Stroke GLP-1 RA','RM CHF BT','RM Death BT','RM MI BT','RM Renal Failure BT','RM Stroke BT','RM CHF SGLT2i','RM MI SGLT2i','RM Renal Failure SGLT2i','RM Stroke SGLT2i')

df_long <- empty_df %>%
  pivot_longer(cols = everything(), names_to = "variable", values_to = "value") 

df_long$Distribution <- 'Prior'

df_long.1 <- resamples.df %>%
  pivot_longer(cols = everything(), names_to = "variable", values_to = "value") 

df_long.1$Distribution <- 'Posterior'

for_graph <- rbind(df_long.1,df_long)
for_graph$variable <- factor(for_graph$variable,levels = c('RM MI BT','RM MI GLP-1 RA','RM MI SGLT2i','RM Renal Failure BT','RM Renal Failure GLP-1 RA','RM Renal Failure SGLT2i','RM Stroke BT','RM Stroke GLP-1 RA','RM Stroke SGLT2i','RM CHF BT','RM Death BT','RM CHF SGLT2i'))
t <- ggplot(for_graph, aes(x = value,fill=Distribution,colour=Distribution)) +
  geom_density(alpha = 0.55,adjust=1.3,trim = TRUE,color=NA) + 
  
  facet_wrap(~ variable, scales = "free",nrow = 4) +
  labs(x='Direct risk multiplier',y='Density')+
  scale_fill_manual(values = c("Posterior" = "#f62517", "Prior" = "steelblue1"))+theme_bw(base_family="Latin Modern Sans")+
  theme(plot.title = element_text(hjust = 0.5,vjust=2,size=16),
        axis.title.x = element_text(size=11),
        axis.title.y = element_text(vjust=-1,size=11),
        legend.position = "bottom",legend.text = element_text(size = 10))+ theme(
          axis.title.x = element_text(size = 12),
          axis.title.y = element_text(size = 12),
          axis.text = element_text(size = 9),
          strip.text = element_text(size = 10),
          legend.title = element_blank(),
          legend.text = element_text(size = 12),
          legend.position = "bottom",
          axis.line = element_line(color = "black"),
          axis.ticks = element_line(color = "black")
        )+ theme(strip.background = element_rect(fill = "white", color = NA))+theme(legend.box.margin = margin(0, 0, -10, 0))+theme(panel.spacing = unit(0.8, "lines"))+theme(strip.text = element_text(
          size = 9,             
          color = "black"       
        ))

ggsave("../4_output/supplemental_figure_5.svg",
       width=8,  height=5, unit="in")
