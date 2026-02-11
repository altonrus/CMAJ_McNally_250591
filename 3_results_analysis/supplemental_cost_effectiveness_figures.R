# Code to produce main text and supplmental cost-effectiveness figures.

rm(list=ls())
library(dampack)
library(tidyverse)
library(magrittr)
library(ggsci)
library(patchwork)

theme_set(theme_bw())
# results_3_arm <- readRDS("") %>% as_tibble()
# results_5_arm <- readRDS("") %>% as_tibble()


t_PSA_output_3 <- results_3_arm %>%
  mutate(
    COSTgained_SGL = COST_SGL - COST_btx,
    COSTgained_GLP = COST_GLP - COST_btx,
    TREATMENTCOSTgained_SGL = TREATMENT_COST_SGL,
    TREATMENTCOSTgained_GLP = TREATMENT_COST_GLP,
    QALYgained_SGL = QALY_SGL - QALY_btx + BMI_QALY_btx - BMI_QALY_SGL,
    QALYgained_GLP = QALY_GLP - QALY_btx+ BMI_QALY_btx - BMI_QALY_GLP,
    CER_SGL= (COSTgained_SGL + TREATMENT_COST_SGL)/QALYgained_SGL,
    CER_GLP=(COSTgained_GLP + TREATMENT_COST_GLP)/QALYgained_GLP
  )

t_PSA_output_5 <- results_5_arm |>
  mutate(
    COSTgained_SGL = COST_SGL - COST_btx,
    COSTgained_GLP = COST_GLP - COST_btx,
    COSTgained_opt = COST_opt - COST_btx,
    COSTgained_con = COST_con - COST_btx,
    
    TREATMENTCOSTgained_SGL = TREATMENT_COST_SGL,
    TREATMENTCOSTgained_GLP = TREATMENT_COST_GLP,
    
    TREATMENTCOSTgained_opt = TREATMENT_COST_SGL_opt+TREATMENT_COST_GLP_opt,
    TREATMENTCOSTgained_con = TREATMENT_COST_GLP_con+TREATMENT_COST_SGL_con,
    
    QALYgained_SGL = QALY_SGL - QALY_btx + BMI_QALY_btx - BMI_QALY_SGL,
    QALYgained_GLP = QALY_GLP - QALY_btx+ BMI_QALY_btx - BMI_QALY_GLP,
    
    QALYgained_opt = QALY_opt - QALY_btx + BMI_QALY_btx - BMI_QALY_opt,
    QALYgained_con = QALY_con - QALY_btx+ BMI_QALY_btx - BMI_QALY_con,
    
    
    CER_SGL= (COSTgained_SGL + TREATMENT_COST_SGL)/QALYgained_SGL,
    CER_GLP=(COSTgained_GLP + TREATMENT_COST_GLP)/QALYgained_GLP,
    CER_opt= (COSTgained_opt + TREATMENT_COST_GLP_opt+ TREATMENT_COST_SGL_opt)/QALYgained_opt,
    CER_con=(COSTgained_con+ TREATMENT_COST_GLP_con+ TREATMENT_COST_SGL_con)/QALYgained_con
  ) 



# CE plan, completementary combination therapy
cost_res <- data.frame(SGL_Cost = t_PSA_output_5$COST_SGL+t_PSA_output_5$TREATMENT_COST_SGL,GLP_Cost = t_PSA_output_5$COST_GLP+t_PSA_output_5$TREATMENT_COST_GLP,BAU_Cost = t_PSA_output_5$COST_btx, Optimistic_Cost = t_PSA_output_5$COST_opt+t_PSA_output_5$TREATMENT_COST_SGL_opt+t_PSA_output_5$TREATMENT_COST_GLP_opt)
effectiveness_res <- data.frame(SGL_EFF = t_PSA_output_5$QALY_SGL-t_PSA_output_5$BMI_QALY_SGL,GLP_EFF = t_PSA_output_5$QALY_GLP-t_PSA_output_5$BMI_QALY_GLP,BAU_EFF = t_PSA_output_5$QALY_btx-t_PSA_output_5$BMI_QALY_btx,Optimistic_EFF = t_PSA_output_5$QALY_opt-t_PSA_output_5$BMI_QALY_opt)

# mod_resamples <- readRDS("")
# cost_resamples <- readRDS("") %>% select(-iter)
# QALY_resamples <- readRDS("") %>% select(-iter)
# calib_resamples <- readRDS("") 

non_calib_resamples <- cbind(mod_resamples,cost_resamples,QALY_resamples)
calib_resamples <- as.data.frame(calib_resamples$resample)
all_resamples <- cbind(non_calib_resamples,calib_resamples)
parameters_res <- all_resamples[2251:3000,] # Only 750 PSA runs for 5 arm model


psa_obj <- make_psa_obj(cost = cost_res,
                        effectiveness = effectiveness_res,
                        parameters = parameters_res,
                        strategies = c('SGL','GLP','btx','Complementary'),
                        currency = "$")
psa_sum <- summary(psa_obj,
                   calc_sds = TRUE)
psa_sum$Strategy <- c('SGLT2i','GLP-1 RA','Baseline Therapy','Complementary Combination Therapy')
icers <- calculate_icers(cost = psa_sum$meanCost,
                         effect = psa_sum$meanEffect,
                         strategies = psa_sum$Strategy)

p <- plot(icers,label='all')+ theme(
  text = element_text(face = "plain")
)
saveRDS(p,file='../4_output/supplemental_figure_7.rds')

ceac_obj_1 <- ceac(wtp = seq(0, 2e5, by = 10e3),
                   psa = psa_obj)


# CE plan, non-complementary combination therapy
cost_res <- data.frame(SGL_Cost = t_PSA_output_5$COST_SGL+t_PSA_output_5$TREATMENT_COST_SGL,GLP_Cost = t_PSA_output_5$COST_GLP+t_PSA_output_5$TREATMENT_COST_GLP,BAU_Cost = t_PSA_output_5$COST_btx, pessimistic_Cost = t_PSA_output_5$COST_con+t_PSA_output_5$TREATMENT_COST_SGL_con+t_PSA_output_5$TREATMENT_COST_GLP_con)
effectiveness_res <- data.frame(SGL_EFF = t_PSA_output_5$QALY_SGL-t_PSA_output_5$BMI_QALY_SGL,GLP_EFF = t_PSA_output_5$QALY_GLP-t_PSA_output_5$BMI_QALY_GLP,BAU_EFF = t_PSA_output_5$QALY_btx-t_PSA_output_5$BMI_QALY_btx,pessimistic_EFF = t_PSA_output_5$QALY_con-t_PSA_output_5$BMI_QALY_con)

psa_obj <- make_psa_obj(cost = cost_res,
                        effectiveness = effectiveness_res,
                        parameters = parameters_res,
                        strategies = c('SGL','GLP','btx','Non-Complementary'),
                        currency = "$")

psa_sum <- summary(psa_obj,
                   calc_sds = TRUE)
psa_sum$Strategy <- c('SGLT2i','GLP-1 RA','Baseline Therapy','Non-Complementary Combination Therapy')
icers <- calculate_icers(cost = psa_sum$meanCost,
                         effect = psa_sum$meanEffect,
                         strategies = psa_sum$Strategy)

p <- plot(icers,label='all')+theme(
  text = element_text(face = "plain")
)
saveRDS(p,file='../4_output/supplemental_figure_6.rds')
ceac_obj_2 <- ceac(wtp = seq(0, 2e5, by = 10e3),
                   psa = psa_obj)

## Complemetary CEAC, plot code adapted from dampack code 
# https://github.com/DARTH-git/dampack

pal <- c('#F0AB00FF','#00B2A9','#C50084FF','#7D5CC6FF','#8a8a8a') 
colors_list <- list(SGL=pal[1],GLP=pal[2],OPT=pal[3],CON=pal[4],BTX=pal[5])
linetype_list <- list(SGL='twodash',GLP='dashed',OPT='dotted',CON='dotdash',BTX='solid')

frontier = TRUE
points = FALSE
currency = "$"
min_prob = 0
txtsize = 12
n_x_ticks = 10
n_y_ticks = 8
xbreaks = NULL
ybreaks = NULL
ylim = NULL
xlim = c(0, NA)
col = 'full'

x <- ceac_obj_1

x$Strategy<- factor(x$Strategy, levels = c(
  "SGL",
  "Complementary",
  "GLP",
  "btx"
))
wtp_name <- "WTP"
prop_name <- "Proportion"
strat_name <- "Strategy"
x$WTP_thou <- x[, wtp_name] / 1000

Strategy <- Proportion <- maxpr <- On_Frontier <- WTP_thou <- NULL
# removing strategies with probabilities always below `min_prob`
# get group-wise max probability
if (min_prob > 0) {
  max_prob <- x %>%
    group_by(Strategy) %>%
    summarize(maxpr = max(Proportion)) %>%
    filter(maxpr >= min_prob)
  strat_to_keep <- max_prob$Strategy
  if (length(strat_to_keep) == 0) {
    stop(
      paste("no strategies remaining. you may want to lower your min_prob value (currently ",
            min_prob, ")", sep = "")
    )
  }
  # report filtered out strategies
  old_strat <- unique(x$Strategy)
  diff_strat <- setdiff(old_strat, strat_to_keep)
  n_diff_strat <- length(diff_strat)
  if (n_diff_strat > 0) {
    # report strategies filtered out
    cat("filtered out ", n_diff_strat, " strategies with max prob below ", min_prob, ":\n",
        paste(diff_strat, collapse = ","), "\n", sep = "")
    
    # report if any filtered strategies are on the frontier
    df_filt <- filter(x, Strategy %in% diff_strat & On_Frontier)
    if (nrow(df_filt) > 0) {
      cat(paste0("WARNING - some strategies that were filtered out are on the frontier:\n",
                 paste(unique(df_filt$Strategy), collapse = ","), "\n"))
    }
  }
  
  # filter dataframe
  x <- filter(x, Strategy %in% strat_to_keep)
}

# Drop unused strategy names
x$Strategy <- droplevels(x$Strategy)

p <- ggplot(data = x, aes(x = WTP_thou,
                          y = !!sym(prop_name),
                          color = !!sym(strat_name))) +
  xlab(paste("Willingness to Pay (Thousand ", currency, " / QALY)", sep = "")) +
  ylab("Pr Cost-Effective")

if (points) {
  p <- p + geom_point(aes(color = !!sym(strat_name)))
}

if (frontier) {
  front <- x[x$On_Frontier, ]
  p <- p + geom_point(data = front, aes(x = WTP_thou,
                                        y = !!sym(prop_name),
                                        shape = On_Frontier),
                      size = 3, stroke = 1, color = "black") +
    scale_shape_manual(name = NULL, values = 0, labels = "Frontier") +
    guides(color = guide_legend(order = 1),
           shape = guide_legend(order = 2))
}


p <- p +
  theme_bw() +
  theme(legend.title = element_text(size = txtsize),
        legend.text = element_text(size = txtsize),
        title = element_text(face = "bold", size = (txtsize + 2)),
        axis.title.x = element_text(face = "bold", size = txtsize),
        axis.title.y = element_text(size = txtsize),
        axis.text.y = element_text(size = txtsize),
        axis.text.x = element_text(size = txtsize),
        strip.text.x = element_text(size = NULL),
        strip.text.y = element_text(size = NULL))

col_aes <- 'color'
scale_name = waiver()
lval = 50

if (col == "full") {
  if ("color" %in% col_aes) {
    p <- p +
      scale_color_discrete(name = scale_name, l = lval,
                           aesthetics = "color",
                           drop = FALSE)
  }
}


xtrans = "identity"
ytrans = "identity"
xexpand = waiver()
yexpand = waiver()

if (TRUE) {
  if (!is.null(xbreaks)) {
    xb <- xbreaks
  } else {
    xb <- number_ticks(n_x_ticks)
  }
  p <- p +
    scale_x_continuous(breaks = xb,
                       labels = labfun,
                       limits = xlim,
                       trans = xtrans,
                       expand = xexpand)
}
if (TRUE) {
  if (!is.null(ybreaks)) {
    yb <- ybreaks
  } else {
    yb <- number_ticks(n_y_ticks)
  }
  p <- p +
    scale_y_continuous(breaks = yb,
                       labels = labfun,
                       limits = ylim,
                       trans = ytrans,
                       expand = yexpand)
}

p <- p + 
  geom_line(data = x[x$Strategy == "btx", ], color = colors_list$BTX,linewidth=1)+ 
  geom_line(data = x[x$Strategy == "SGL", ], color = colors_list$SGL,linewidth=1)+ 
  geom_line(data = x[x$Strategy == "GLP", ], color = colors_list$GLP,linewidth=1) +
  geom_line(data = x[x$Strategy == "Complementary", ], color=colors_list$OPT,linewidth=1) + 
  labs(y=expression(atop(bold("Probability Most Cost-effective"), scriptstyle("(Complementary combined therapy scenario)")))) + 
  xlab(NULL) + theme(legend.position='none')

opt_plot <-p

## Non-complemetary CEAC, plot code adapted from dampack code 
# https://github.com/DARTH-git/dampack

x <- ceac_obj_2

x$Strategy<- factor(x$Strategy, levels = c(
  "SGL",
  "Non.Complementary",
  "GLP",
  "btx"
))

wtp_name <- "WTP"
prop_name <- "Proportion"
strat_name <- "Strategy"
x$WTP_thou <- x[, wtp_name] / 1000

Strategy <- Proportion <- maxpr <- On_Frontier <- WTP_thou <- NULL
if (min_prob > 0) {
  max_prob <- x %>%
    group_by(Strategy) %>%
    summarize(maxpr = max(Proportion)) %>%
    filter(maxpr >= min_prob)
  strat_to_keep <- max_prob$Strategy
  if (length(strat_to_keep) == 0) {
    stop(
      paste("no strategies remaining. you may want to lower your min_prob value (currently ",
            min_prob, ")", sep = "")
    )
  }
  # report filtered out strategies
  old_strat <- unique(x$Strategy)
  diff_strat <- setdiff(old_strat, strat_to_keep)
  n_diff_strat <- length(diff_strat)
  if (n_diff_strat > 0) {
    # report strategies filtered out
    cat("filtered out ", n_diff_strat, " strategies with max prob below ", min_prob, ":\n",
        paste(diff_strat, collapse = ","), "\n", sep = "")
    
    # report if any filtered strategies are on the frontier
    df_filt <- filter(x, Strategy %in% diff_strat & On_Frontier)
    if (nrow(df_filt) > 0) {
      cat(paste0("WARNING - some strategies that were filtered out are on the frontier:\n",
                 paste(unique(df_filt$Strategy), collapse = ","), "\n"))
    }
  }
  
  # filter dataframe
  x <- filter(x, Strategy %in% strat_to_keep)
}

# Drop unused strategy names
x$Strategy <- droplevels(x$Strategy)

p <- ggplot(data = x, aes(x = WTP_thou,
                          y = !!sym(prop_name),
                          color = !!sym(strat_name))) +
  xlab(paste("Willingness to Pay (Thousand ", currency, " / QALY)", sep = "")) +
  ylab("Pr Cost-Effective")

if (points) {
  p <- p + geom_point(aes(color = !!sym(strat_name)))
}

if (frontier) {
  front <- x[x$On_Frontier, ]
  p <- p + geom_point(data = front, aes(x = WTP_thou,
                                        y = !!sym(prop_name),
                                        shape = On_Frontier),
                      size = 3, stroke = 1, color = "black") +
    scale_shape_manual(name = NULL, values = 0, labels = "Frontier") +
    guides(color = guide_legend(order = 1),
           shape = guide_legend(order = 2))
}

p <- p +
  theme_bw() +
  theme(legend.title = element_text(size = txtsize),
        legend.text = element_text(size = txtsize),
        title = element_text(face = "bold", size = (txtsize + 2)),
        axis.title.x = element_text(face = "bold", size = txtsize),
        axis.title.y = element_text( size = txtsize),
        axis.text.y = element_text(size = txtsize),
        axis.text.x = element_text(size = txtsize),
        strip.text.x = element_text(size = NULL),
        strip.text.y = element_text(size = NULL))

col_aes <- 'color'
scale_name = waiver()
lval = 50

if (col == "full") {
  if ("color" %in% col_aes) {
    p <- p +
      scale_color_discrete(name = scale_name, l = lval,
                           aesthetics = "color",
                           drop = FALSE)
  }
}


xtrans = "identity"
ytrans = "identity"
xexpand = waiver()
yexpand = waiver()

if (!is.null(xbreaks)) {
  xb <- xbreaks
} else {
  xb <- number_ticks(n_x_ticks)
}
p <- p +
  scale_x_continuous(breaks = xb,
                     labels = labfun,
                     limits = xlim,
                     trans = xtrans,
                     expand = xexpand)

if (!is.null(ybreaks)) {
  yb <- ybreaks
} else {
  yb <- number_ticks(n_y_ticks)
}
p <- p +
  scale_y_continuous(breaks = yb,
                     labels = labfun,
                     limits = ylim,
                     trans = ytrans,
                     expand = yexpand)


p <- p + 
  geom_line(data = x[x$Strategy == "btx", ], color = colors_list$BTX,linewidth=1)+ 
  geom_line(data = x[x$Strategy == "SGL", ], color = colors_list$SGL,linewidth=1)+ 
  geom_line(data = x[x$Strategy == "GLP", ], color = colors_list$GLP,linewidth=1) +
  geom_line(data = x[x$Strategy == "Non.Complementary", ], color=colors_list$CON,linewidth=1) + 
  labs(y=expression(atop(bold("Probability Most Cost-effective"), scriptstyle("(Non-complementary combined therapy scenario)"))))+ theme(legend.position='none')

con_plot <- p


## Probability most CE graph ##
vec_GLP_ICER <- t_PSA_output_5$CER_GLP
vec_SGL_ICER <-  t_PSA_output_5$CER_SGL
vec_con_ICER <- t_PSA_output_5$CER_con
vec_opt_ICER <- t_PSA_output_5$CER_opt
vec_wtp <- seq(from=0,to=200000,length.out=500)
vec_prob_CE.GLP <- rep(0,length(vec_wtp))
vec_prob_CE.SGL <- rep(0,length(vec_wtp))
vec_prob_CE.opt <- rep(0,length(vec_wtp))
vec_prob_CE.con <- rep(0,length(vec_wtp))

for (i in 1:length(vec_wtp)){
  vec_prob_CE.SGL[i] <-(sum(vec_SGL_ICER<vec_wtp[i]))/length(vec_SGL_ICER)
  vec_prob_CE.GLP[i]<- (sum(vec_GLP_ICER<vec_wtp[i]))/length(vec_GLP_ICER)
  vec_prob_CE.opt[i]<- (sum(vec_opt_ICER<vec_wtp[i]))/length(vec_opt_ICER)
  vec_prob_CE.con[i]<- (sum(vec_con_ICER<vec_wtp[i]))/length(vec_con_ICER)
  
}

data_CEAC <- tibble("Willingness_to_pay"=vec_wtp,'Prob_cost_effective_SGL'=vec_prob_CE.SGL,'Prob_cost_effective_GLP'=vec_prob_CE.GLP,'Prob_cost_effective_con'=vec_prob_CE.con,'Prob_cost_effective_opt'=vec_prob_CE.opt)
names(data_CEAC) <- c('Willingness_to_pay','SGLT2i','GLP-1 RA','Combined therapy (Non-complementary)','Combined therapy (Complementary)')
data_CEAC <- pivot_longer(data_CEAC,names_to='Arm',cols=c(SGLT2i,`GLP-1 RA`,`Combined therapy (Complementary)`,`Combined therapy (Non-complementary)`))
data_CEAC <- data_CEAC %>% mutate(Willingness_to_pay = Willingness_to_pay/1000)

data_CEAC$Strategy <- factor(data_CEAC$Arm, levels = c(
  "SGLT2i",
  "Combined therapy (Complementary)",
  "Combined therapy (Non-complementary)",
  "GLP-1 RA",
  "Baseline Treatment"
))

frontier = TRUE
points = TRUE
currency = "$"
min_prob = 0
txtsize = 12
n_x_ticks = 10
n_y_ticks = 8
xbreaks = NULL
ybreaks = NULL
ylim = NULL
xlim = c(0, NA)
col = 'full'

p <- ggplot(data = data_CEAC, aes(x = Willingness_to_pay,
                          y = value,
                          color = Strategy)) +geom_line(size = 1)+
  xlab(paste("Willingness to Pay (Thousand ", currency, " / QALY)", sep = "")) +
  ylab(expression(atop(bold("Probability Cost-effective"), scriptstyle("(Relative to baseline treatment)"))))

p <- p +
  theme_bw() +
  theme(legend.title = element_text(size = txtsize,family = "Arial"),
        legend.text = element_text(size = txtsize-2.5,family = "Arial"),
        legend.position = "right",
        title = element_text(face = "bold", size = (txtsize + 2)),
        axis.title.x = element_text(face = "bold", size = txtsize),
        axis.title.y = element_text(size = txtsize),
        axis.text.y = element_text(size = txtsize),
        axis.text.x = element_text(size = txtsize),
        strip.text.x = element_text(size = NULL),
        strip.text.y = element_text(size = NULL))

col_aes <- 'color'
scale_name = waiver()
lval = 50
if (col == "full") {
  if ("color" %in% col_aes) {
    p <- p +
      scale_color_discrete(name = scale_name, l = lval,
                           aesthetics = "color",
                           drop = FALSE)
  }
}
xtrans = "identity"
ytrans = "identity"
xexpand = waiver()
yexpand = waiver()


if (!is.null(xbreaks)) {
  xb <- xbreaks
} else {
  xb <- number_ticks(n_x_ticks)
}
p <- p +
  scale_x_continuous(breaks = xb,
                     labels = labfun,
                     limits = xlim,
                     trans = xtrans,
                     expand = xexpand)

if (!is.null(ybreaks)) {
  yb <- ybreaks
} else {
  yb <- number_ticks(n_y_ticks)
}
p <- p +
  scale_y_continuous(breaks = yb,
                     labels = labfun,
                     limits = ylim,
                     trans = ytrans,
                     expand = yexpand)

p <- p+scale_color_manual(values = c(
  "Combined therapy (Non-complementary)" = colors_list$CON,
  "SGLT2i" = colors_list$SGL,
  "GLP-1 RA" = colors_list$GLP,
  "Combined therapy (Complementary)" = colors_list$OPT,
  "Baseline Treatment" = colors_list$BTX
),labels = c(
  "Combined therapy (Non-complementary)" = "Combined\n therapy\n (Non-complementary)",
  "SGLT2i" = "SGLT2i",
  "GLP-1 RA" = "GLP-1 RA",
  "Combined therapy (Complementary)" = "Combined\n therapy\n (Complementary)",
  "Baseline Treatment" = "Baseline\n Treatment"
)) + xlab(NULL)+
  guides(color = guide_legend(override.aes = list(size = 13))) + theme(legend.key.height = unit(1.5, 'cm'))

combined_plot <- (p/opt_plot/con_plot)+plot_annotation(tag_levels = "A") + plot_layout(guides = "collect") &
  theme(legend.position = "bottom")+  theme(
    axis.text.y = element_text(size = 13),      
    axis.title.y = element_text(size = 13)       
  ) + theme(plot.tag.position = c(1, 1),plot.tag = element_text(hjust = -0.045))

svg("fig_2.svg", width = 10.5, height = 10) 
print(t)
dev.off()



