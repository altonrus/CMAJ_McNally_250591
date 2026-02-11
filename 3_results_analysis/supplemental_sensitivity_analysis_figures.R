# Script to produce figures for sensitivity analysis
## Creates 4 tornado plots of QALY/cost gained for SGL2i/GLP-1 RA monotherapy compared to baseline treatment using GAMs fit on PSA results.
## Creates two tornado plots of iNMB (one for each of WTP = $50,000 and $100,000), varying sets of likely correlated parameters (joint sensitivity analysis).

rm(list=ls())
library(magrittr)
library(tidyverse)
library(flextable)
library(scales)
library(mgcv)
library(ggalt)
theme_set(theme_bw())
# results <- readRDS()
# mod_resamples <- readRDS()
# cost_resamples <- readRDS() 
# QALY_resamples <- readRDS() 
# calib_resamples <- readRDS()  # From IMIS object

t_PSA_output <- results %>%
  mutate(
    COSTgained_SGL = COST_SGL - COST_btx,
    COSTgained_GLP = COST_GLP - COST_btx,
    TREATMENTCOSTgained_SGL = TREATMENT_COST_SGL,
    TREATMENTCOSTgained_GLP = TREATMENT_COST_GLP,
    QALY_btx = QALY_btx - BMI_QALY_btx,
    QALY_GLP = QALY_GLP - BMI_QALY_GLP,
    QALY_SGL = QALY_SGL - BMI_QALY_SGL,
    TOTALQALYgained_GLP = QALY_GLP - QALY_btx,
    TOTALQALYgained_SGL = QALY_SGL - QALY_btx,
    TOTALCOST_btx = COST_btx,
    TOTALCOST_SGL= (COST_SGL+TREATMENT_COST_SGL),
    TOTALCOST_GLP= (COST_GLP+TREATMENT_COST_GLP),
    TOTALCOSTgained_SGL= TOTALCOST_SGL-TOTALCOST_btx,
    TOTALCOSTgained_GLP= TOTALCOST_GLP-TOTALCOST_btx,
    iNMB_SGL=TOTALQALYgained_SGL*50000-TOTALCOSTgained_SGL,
    iNMB_GLP=TOTALQALYgained_GLP*50000-TOTALCOSTgained_GLP,
    NMB_btx=QALY_btx*50000-COST_btx
  )


QALY_resamples <- abs(QALY_resamples)

calib_resamples <- calib_resamples$resample %>%
  as_tibble()

calib_resamples <- abs(calib_resamples)

t_psa_params <- cbind(mod_resamples,
                      cost_resamples,
                      QALY_resamples,
                      calib_resamples) %>% tibble()

t_psa_params <- filter(t_psa_params,iter %in% results$iter)

params_not_varied <- c("AGE_DIAG", "WHITE_RACE", "OTHER_RACE", "FEMALE", 
                       "DURATION", "INJ_dec", "SMOKER", "GLP_cost",
                       "SGL_cost", "d_rate",'iter')

t_psa_params <- t_psa_params %>%
  select(!params_not_varied)

param_names <- c(
  "disc.SGL", "disc.GLP", "MI_cost", "MI_fatal_cost", "MI_hist_cost",
  "IHD_cost", "IHD_hist_cost", "CHF_cost", "CHF_hist_cost", "STROKE_cost",
  "STROKE_fatal_cost", "STROKE_hist_cost", "RENAL_cost", "RENAL_hist_cost",
  "AMP_cost", "AMP_hist_cost", "ULCER_cost", "BLIND_cost", "BLIND_hist_cost",
  "MI_dec", "MI_hist_dec", "STROKE_dec", "STROKE_hist_dec", "IHD_dec",
  "IHD_hist_dec", "AMP_dec", "AMP_hist_dec", "CHF_dec", "CHF_hist_dec",
  "BLIND_dec", "BLIND_hist_dec", "RENAL_dec", "RENAL_hist_dec", "ULCER_dec",
  "baseline", "BMI", "h_STROKE_btx", "h_MI_btx", 
  "h_RENAL_btx", "h_CHF_btx","h_STROKE_SGL", "h_MI_SGL","h_RENAL_SGL", "h_CHF_SGL",
  "h_STROKE_GLP","h_MI_GLP", "h_RENAL_GLP", "drop_HbA1C_GLP", "drop_SBL_GLP", "drop_weight_GLP",
  "drop_HbA1C_SGL", "drop_SBL_SGL", "drop_weight_SGL", "h_DEATH_btx"
)

clean_param_names <- c(
  'Discontinuation Rate SGLT2i',
  'Discontinuation Rate GLP-1 RA',
  'MI Cost',
  'MI Cost (fatal)',
  'History of MI Cost',
  'IHD Cost',
  'History of IHD Cost',
  'CHF Cost',
  'History of CHF Cost',
  'Stroke Cost',
  'Stroke Cost (fatal)',
  'History of Stroke Cost',
  'Renal Failure Cost',
  'History of Renal Failure Cost',
  'Amputation Cost',
  'History of Amputation Cost',
  'Ulcer Cost',
  'Blindness Cost',
  'History of Blindness Cost',
  'MI QALY Loss',
  'History of MI QALY Loss',
  'Stroke QALY Loss',
  'History of Stroke QALY Loss',
  'IHD QALY Loss',
  'History of IHD QALY Loss',
  'Amputation QALY Loss',
  'History of Amputation QALY Loss',
  'CHF QALY Loss',
  'History of CHF QALY Loss',
  'Blindness QALY Loss',
  'History of Blindness QALY Loss',
  'Renal Failure QALY Loss',
  'History of Renal Failure QALY Loss',
  'Ulcer QALY Loss',
  'Baseline QALY',
  'High BMI QALY Loss',
  "RM on Stroke - Baseline Treatment",
  "RM on MI - Baseline Treatment",
  "RM on Renal Failure - Baseline Treatment",
  "RM on CHF - Baseline Treatment",
  "RM on Stroke - SGLT2i",
  "RM on MI - SGLT2i",
  "RM on Renal Failure - SGLT2i",
  "RM on CHF - SGLT2i",
  "RM on Stroke GLP-1 RA",
  "RM on MI - GLP-1 RA",
  "RM on Renal Failure - GLP-1 RA",
  "Treatment Effect HbA1c - GLP-1 RA",
  "Treatment Effect SBP GLP-1 RA",
  "Treatment Effect Weight GLP-1 RA",
  "Treatment Effect HbA1c - SGLT2i",
  "Treatment Effect SBP - SGLT2i",
  "Treatment Effect Weight - SGLT2i",
  "RM on Death - Baseline Treatment"
)

name_dict <- setNames(clean_param_names, param_names)

t_psa_params_quantile <- t_psa_params %>%
  mutate(across(everything(), ~ (. - mean(.)) / sqrt(var(.))))

# Metamod for cost gained SGL
t_inputsScaled_SGL_cost <- cbind(
  t_psa_params_quantile,
  t_PSA_output %>% select(TOTALCOSTgained_SGL)
)

t_inputsScaled_SGL_cost$TOTALCOSTgained_SGL <- t_inputsScaled_SGL_cost$TOTALCOSTgained_SGL / 1000

dep <- "TOTALCOSTgained_SGL"
fbeg <- paste0(dep, " ~ ")

params <- names(t_inputsScaled_SGL_cost)[names(t_inputsScaled_SGL_cost) != dep]
k <- 5 
params_k <- paste0("s(", params,  ", k=", k, ")")
f_s <- paste(params_k, collapse = " + ")
k_ti <- ifelse(k == -1, NA, k)
f <- as.formula(paste0(fbeg, f_s))

metamod_1 <- gam(f, data = t_inputsScaled_SGL_cost,family='gaussian')


# Metamod for QALY gained SGL
t_inputsScaled_SGL_QALY <- cbind(
  t_psa_params_quantile,
  t_PSA_output %>% select(TOTALQALYgained_SGL)
)

dep <- "TOTALQALYgained_SGL"
fbeg <- paste0(dep, " ~ ")
params <- names(t_inputsScaled_SGL_QALY)[names(t_inputsScaled_SGL_QALY) != dep]
k <- 5 
params_k <- paste0("s(", params,  ", k=", k, ")")
f_s <- paste(params_k, collapse = " + ")
k_ti <- ifelse(k == -1, NA, k)
f <- as.formula(paste0(fbeg, f_s))

metamod_2<- gam(f, data = t_inputsScaled_SGL_QALY,family='gaussian')


# Metamod for cost gained GLP
t_inputsScaled_GLP_cost <- cbind(
  t_psa_params_quantile,
  t_PSA_output %>% select(TOTALCOSTgained_GLP)
)
t_inputsScaled_GLP_cost$TOTALCOSTgained_GLP <- t_inputsScaled_GLP_cost$TOTALCOSTgained_GLP / 1000

dep <- "TOTALCOSTgained_GLP"
fbeg <- paste0(dep, " ~ ")
params <- names(t_inputsScaled_GLP_cost)[names(t_inputsScaled_GLP_cost) != dep]
k <- 5 
params_k <- paste0("s(", params,  ", k=", k, ")")
f_s <- paste(params_k, collapse = " + ")
k_ti <- ifelse(k == -1, NA, k)
f <- as.formula(paste0(fbeg, f_s))

metamod_3 <- gam(f, data = t_inputsScaled_GLP_cost,family='gaussian')

# Metamod for QALY gained GLP
t_inputsScaled_GLP_QALY <- cbind(
  t_psa_params_quantile,
  t_PSA_output |> select(TOTALQALYgained_GLP)
)
dep <- "TOTALQALYgained_GLP"
fbeg <- paste0(dep, " ~ ")
params <- names(t_inputsScaled_GLP_QALY)[names(t_inputsScaled_GLP_QALY) != dep]
k <- 5
params_k <- paste0("s(", params,  ", k=", k, ")")
f_s <- paste(params_k, collapse = " + ")
k_ti <- ifelse(k == -1, NA, k)
f <- as.formula(paste0(fbeg, f_s))

metamod_4<- gam(f, data = t_inputsScaled_GLP_QALY,family='gaussian')


# Predictions from Metamods
OWSA_vals <- seq(from=-1.96, to=1.96, length.out = 21) #Varying each parameter, one at a time
t_OWSA_result_null <- expand.grid(
  param_value_normalized = OWSA_vals,
  parameter = colnames(t_psa_params)) |>
  tibble()
t_p <-  as_tibble(matrix(0, nrow = 21, ncol = length(t_psa_params_quantile)))
names(t_p) <- names(t_psa_params_quantile)
total_p <- t_p
for (i in 1:ncol(t_p)){
  temp_t <- t_p
  temp_t[,i] <- OWSA_vals
  total_p <- rbind(total_p,temp_t)
}
total_p <- total_p[22:nrow(total_p),]

predictions <- total_p %>% # Estimating output from GAMs based on OWSA inputs
  rowwise() %>%
  mutate(predicted_QALY_gained_SGL = predict(metamod_2, newdata = cur_data())[[1]],
         predicted_QALY_gained_GLP = predict(metamod_4, newdata = cur_data())[[1]],
         predicted_cost_gained_SGL = predict(metamod_1, newdata = cur_data())[[1]],
         predicted_cost_gained_GLP = predict(metamod_3, newdata = cur_data())[[1]])

predictions <- predictions %>% mutate(
  iNMB_SGL = 50000*predicted_QALY_gained_SGL-predicted_cost_gained_SGL*1000,
  iNMB_GLP = 50000*predicted_QALY_gained_GLP-predicted_cost_gained_GLP*1000,
)

# Predicted QALY gained SGL
new_predictions <- predictions %>% select(-c("predicted_QALY_gained_GLP","predicted_cost_gained_SGL", "predicted_cost_gained_GLP",'iNMB_GLP','iNMB_SGL'))
names(new_predictions)[1:54] <- clean_param_names
df_long <- new_predictions %>%
  pivot_longer(cols = -55, names_to = "var", values_to = "result") %>% filter(result!=0)

s <- summary(metamod_2)
coef_table <- s$s.table # Extract coefficients table
sig_params <- rownames(coef_table)[coef_table[, "p-value"] < 0.05] # Select parameter names with p-value < 0.05
sig_params <- gsub("^[a-z]+\\((.*)\\)$", "\\1", sig_params)

df_long <- filter(df_long,var%in%sig_params)
max_vals <- df_long %>%
  group_by(var) %>%
  filter(predicted_QALY_gained_SGL == max(predicted_QALY_gained_SGL)) %>%
  mutate(type1 = "max_QALY")

min_vals <- df_long %>%
  group_by(var) %>%
  filter(predicted_QALY_gained_SGL == min(predicted_QALY_gained_SGL)) %>%
  mutate(type1 = "min_QALY")

pos_1_96 <- df_long %>%
  filter(abs(result - 1.96) < 0.01) %>%
  mutate(type1 = "result_1.96")

neg_1_96 <- df_long %>%
  filter(abs(result + 1.96) < 0.01) %>%
  mutate(type1 = "result_-1.96")

extremes <- bind_rows(max_vals, min_vals, pos_1_96, neg_1_96) %>%
  arrange(var, type1)

summary_lines <- extremes %>%
  filter(type1 %in% c("min_QALY", "max_QALY")) %>%
  select(var, type1, predicted_QALY_gained_SGL) %>%
  pivot_wider(names_from = type1, values_from = predicted_QALY_gained_SGL)

summary_points <- extremes %>%
  filter(type1 %in% c("result_-1.96", "result_1.96")) %>%
  select(var, type1, predicted_QALY_gained_SGL) %>%
  pivot_wider(names_from = type1, values_from = predicted_QALY_gained_SGL)

plot_data <- left_join(summary_lines, summary_points, by = "var") %>%
  mutate(line_length = abs(max_QALY - min_QALY))

plot_data$var <-  unname(name_dict[plot_data$var])
var_order <- plot_data %>%
  arrange(desc(-line_length)) %>%
  pull(var)

plot_data$var <- factor(plot_data$var, levels = var_order)

plot_data_long <- plot_data %>%
  pivot_longer(cols = c("result_-1.96", "result_1.96"),
               names_to = "point_type",
               values_to = "predicted_QALY_gained_SGL")

plot_data_long <- mutate(plot_data_long,point_type=ifelse(point_type=='result_1.96','1.96 SD above mean','1.96 SD below mean'))

p1 <- ggplot(plot_data, aes(y = var)) +
  geom_segment(aes(x = min_QALY, xend = max_QALY, yend = var), color = "grey49") +
  geom_point(data = plot_data_long,
             aes(x = predicted_QALY_gained_SGL, color = point_type),
             size = 2) +
  labs(
    x = "Estimated QALY Gained per patient (SGLT2i vs baseline therapy)",
    y = "Parameter Varied",
    color = "Parameter Change"
  ) +
  theme_bw() +
  theme(legend.position = "right") + geom_vline(xintercept = new_predictions$predicted_QALY_gained_SGL[11],linetype = "dashed")

saveRDS(p1,file='../4_output/supplemental_figure_11.rds')


# Metamod QALY gained SGL
new_predictions <- predictions %>% select(-c("predicted_QALY_gained_GLP","predicted_QALY_gained_SGL", "predicted_cost_gained_GLP",'iNMB_SGL','iNMB_GLP'))
names(new_predictions)[1:54] <- clean_param_names
df_long <- new_predictions %>%
  pivot_longer(cols = -55, names_to = "var", values_to = "result") %>% filter(result!=0)

s <- summary(metamod_1)
coef_table <- s$s.table
sig_params <- rownames(coef_table)[coef_table[, "p-value"] < 0.05]
sig_params <- gsub("^[a-z]+\\((.*)\\)$", "\\1", sig_params)


df_long <- filter(df_long,var%in%sig_params)
max_vals <- df_long %>%
  group_by(var) %>%
  filter(predicted_cost_gained_SGL == max(predicted_cost_gained_SGL)) %>%
  mutate(type1 = "max_cost")
min_vals <- df_long %>%
  group_by(var) %>%
  filter(predicted_cost_gained_SGL == min(predicted_cost_gained_SGL)) %>%
  mutate(type1 = "min_cost")
pos_1_96 <- df_long %>%
  filter(abs(result - 1.96) < 0.01) %>%
  mutate(type1 = "result_1.96")
neg_1_96 <- df_long %>%
  filter(abs(result + 1.96) < 0.01) %>%
  mutate(type1 = "result_-1.96")
extremes <- bind_rows(max_vals, min_vals, pos_1_96, neg_1_96) %>%
  arrange(var, type1)
summary_lines <- extremes %>%
  filter(type1 %in% c("min_cost", "max_cost")) %>%
  select(var, type1, predicted_cost_gained_SGL) %>%
  pivot_wider(names_from = type1, values_from = predicted_cost_gained_SGL)
summary_points <- extremes %>%
  filter(type1 %in% c("result_-1.96", "result_1.96")) %>%
  select(var, type1, predicted_cost_gained_SGL) %>%
  pivot_wider(names_from = type1, values_from = predicted_cost_gained_SGL)
plot_data <- left_join(summary_lines, summary_points, by = "var") %>%
  mutate(line_length = abs(max_cost - min_cost))
plot_data$var <-  unname(name_dict[plot_data$var])
var_order <- plot_data %>%
  arrange(desc(-line_length)) %>%
  pull(var)
plot_data$var <- factor(plot_data$var, levels = var_order)
plot_data_long <- plot_data %>%
  pivot_longer(cols = c("result_-1.96", "result_1.96"),
               names_to = "point_type",
               values_to = "predicted_cost_gained_SGL")
plot_data_long <- mutate(plot_data_long,point_type=ifelse(point_type=='result_1.96','1.96 SD above mean','1.96 SD below mean'))

p2 <- ggplot(plot_data, aes(y = var)) +
  geom_segment(aes(x = min_cost, xend = max_cost, yend = var), color = "grey49") +
  geom_point(data = plot_data_long,
             aes(x = predicted_cost_gained_SGL, color = point_type),
             size = 2) +
  labs(
    x = "Estimated cost gained per patient (SGLT2i vs baseline therapy)",
    y = "Parameter Varied",
    color = "Parameter Change"
  ) +
  theme_bw() +
  theme(legend.position = "right") + geom_vline(xintercept = new_predictions$predicted_cost_gained_SGL[11],linetype = "dashed")

saveRDS(p2,file='../4_output/supplemental_figure_10.rds')


# Metamod GLP-1 RA cost gained
new_predictions <- readRDS(file='meta_model_predictions_CMAJ_PVD.rds') %>% select(-c("predicted_QALY_gained_GLP","predicted_QALY_gained_SGL", "predicted_cost_gained_SGL",'iNMB_SGL','iNMB_GLP'))
names(new_predictions)[1:54] <- clean_param_names

df_long <- new_predictions %>%
  pivot_longer(cols = -55, names_to = "var", values_to = "result") %>% filter(result!=0)

s <- summary(metamod_3)
coef_table <- s$s.table # Extract coefficients table
sig_params <- rownames(coef_table)[coef_table[, "p-value"] < 0.05]# Select parameter names with p-value < 0.05
sig_params <- gsub("^[a-z]+\\((.*)\\)$", "\\1", sig_params)

df_long <- filter(df_long,var%in%sig_params)

max_vals <- df_long %>%
  group_by(var) %>%
  filter(predicted_cost_gained_GLP == max(predicted_cost_gained_GLP)) %>%
  mutate(type1 = "max_cost")

min_vals <- df_long %>%
  group_by(var) %>%
  filter(predicted_cost_gained_GLP == min(predicted_cost_gained_GLP)) %>%
  mutate(type1 = "min_cost")

pos_1_96 <- df_long %>%
  filter(abs(result - 1.96) < 0.01) %>%
  mutate(type1 = "result_1.96")

neg_1_96 <- df_long %>%
  filter(abs(result + 1.96) < 0.01) %>%
  mutate(type1 = "result_-1.96")


extremes <- bind_rows(max_vals, min_vals, pos_1_96, neg_1_96) %>% # Combine all rows (can keep duplicates if one row satisfies multiple conditions)
  arrange(var, type1)

summary_lines <- extremes %>%
  filter(type1 %in% c("min_cost", "max_cost")) %>%
  select(var, type1, predicted_cost_gained_GLP) %>%
  pivot_wider(names_from = type1, values_from = predicted_cost_gained_GLP)

summary_points <- extremes %>%
  filter(type1 %in% c("result_-1.96", "result_1.96")) %>%
  select(var, type1, predicted_cost_gained_GLP) %>%
  pivot_wider(names_from = type1, values_from = predicted_cost_gained_GLP)

plot_data <- left_join(summary_lines, summary_points, by = "var") %>%
  mutate(line_length = abs(max_cost - min_cost))

plot_data$var <-  unname(name_dict[plot_data$var])
var_order <- plot_data %>%
  arrange(desc(-line_length)) %>%
  pull(var)

plot_data$var <- factor(plot_data$var, levels = var_order)
plot_data_long <- plot_data %>%
  pivot_longer(cols = c("result_-1.96", "result_1.96"),
               names_to = "point_type",
               values_to = "predicted_cost_gained_GLP")

plot_data_long <- mutate(plot_data_long,point_type=ifelse(point_type=='result_1.96','1.96 SD above mean','1.96 SD below mean'))

p3 <- ggplot(plot_data, aes(y = var)) +
  geom_segment(aes(x = min_cost, xend = max_cost, yend = var), color = "grey49") +
  geom_point(data = plot_data_long,
             aes(x = predicted_cost_gained_GLP, color = point_type),
             size = 2) +
  labs(
    x = "Estimated cost gained per patient (GLP-1 RA vs baseline therapy)",
    y = "Parameter Varied",
    color = "Parameter Change"
  ) +
  theme_bw() +
  theme(legend.position = "right") + geom_vline(xintercept = new_predictions$predicted_cost_gained_GLP[11],linetype = "dashed")

saveRDS(p3,file='../4_output/supplemental_figure_8.rds')

# Metamod GLP-1 RA QALY gained
new_predictions <- predictions %>% select(-c("predicted_QALY_gained_SGL","predicted_cost_gained_SGL", "predicted_cost_gained_GLP",'iNMB_SGL','iNMB_GLP'))
names(new_predictions)[1:54] <- clean_param_names
df_long <- new_predictions %>%
  pivot_longer(cols = -55, names_to = "var", values_to = "result") %>% filter(result!=0)

s <- summary(metamod_4) # Extract coefficients table
coef_table <- s$s.table
sig_params <- rownames(coef_table)[coef_table[, "p-value"] < 0.05] # Select parameter names with p-value < 0.05
sig_params <- gsub("^[a-z]+\\((.*)\\)$", "\\1", sig_params)

df_long <- filter(df_long,var%in%sig_params)

max_vals <- df_long %>%
  group_by(var) %>%
  filter(predicted_QALY_gained_GLP == max(predicted_QALY_gained_GLP)) %>%
  mutate(type1 = "max_QALY")

min_vals <- df_long %>%
  group_by(var) %>%
  filter(predicted_QALY_gained_GLP == min(predicted_QALY_gained_GLP)) %>%
  mutate(type1 = "min_QALY")

pos_1_96 <- df_long %>%
  filter(abs(result - 1.96) < 0.01) %>%
  mutate(type1 = "result_1.96")

neg_1_96 <- df_long %>%
  filter(abs(result + 1.96) < 0.01) %>%
  mutate(type1 = "result_-1.96")

extremes <- bind_rows(max_vals, min_vals, pos_1_96, neg_1_96) %>% # Combine all rows (can keep duplicates if one row satisfies multiple conditions)
  arrange(var, type1)

summary_lines <- extremes %>%
  filter(type1 %in% c("min_QALY", "max_QALY")) %>%
  select(var, type1, predicted_QALY_gained_GLP) %>%
  pivot_wider(names_from = type1, values_from = predicted_QALY_gained_GLP)

summary_points <- extremes %>%
  filter(type1 %in% c("result_-1.96", "result_1.96")) %>%
  select(var, type1, predicted_QALY_gained_GLP) %>%
  pivot_wider(names_from = type1, values_from = predicted_QALY_gained_GLP)

plot_data <- left_join(summary_lines, summary_points, by = "var") %>%
  mutate(line_length = abs(max_QALY - min_QALY))

plot_data$var <-  unname(name_dict[plot_data$var])
var_order <- plot_data %>%
  arrange(desc(-line_length)) %>%
  pull(var)

plot_data$var <- factor(plot_data$var, levels = var_order)

plot_data_long <- plot_data %>%
  pivot_longer(cols = c("result_-1.96", "result_1.96"),
               names_to = "point_type",
               values_to = "predicted_QALY_gained_GLP")

plot_data_long <- mutate(plot_data_long,point_type=ifelse(point_type=='result_1.96','1.96 SD above mean','1.96 SD below mean'))

p4 <- ggplot(plot_data, aes(y = var)) +
  geom_segment(aes(x = min_QALY, xend = max_QALY, yend = var), color = "grey49") +
  geom_point(data = plot_data_long,
             aes(x = predicted_QALY_gained_GLP, color = point_type),
             size = 2) +
  labs(
    x = "Estimated QALY gained per patient (GLP-1 RA vs baseline therapy)",
    y = "Parameter Varied",
    color = "Parameter Change"
  ) +
  theme_bw() +
  theme(legend.position = "right") + geom_vline(xintercept=new_predictions$predicted_QALY_gained_GLP[11],linetype='dashed')


saveRDS(p4,file='../4_output/supplemental_figure_9.rds')



# iNMB meta modelling; WTP=$50,000
OWSA_vals <- seq(from=-1.96, to=1.96, length.out = 21)

t_p <-  as_tibble(matrix(0, nrow = 21, ncol = length(t_psa_params_quantile)))
names(t_p) <- names(t_psa_params_quantile)
total_p <- t_p

for (i in 1:ncol(t_p)){
  temp_t <- t_p
  temp_t[,i] <- OWSA_vals
  total_p <- rbind(total_p,temp_t)
}
total_p <- total_p[22:nrow(total_p),] # Varying each variable over OWSA values, one at a time

joint_SA_vals <- as_tibble(matrix(0, nrow = 11, ncol = length(params))) # Varying groups of variables over OWSA, one group at a time
names(joint_SA_vals) <- names(total_p)

cost_cols <- names(joint_SA_vals)[str_detect(names(joint_SA_vals), "cost")] # Cost variables
joint_SA_vals[1,] <- joint_SA_vals[1,]%>%
  mutate(across(all_of(cost_cols), ~ 1.96))
joint_SA_vals[2,] <- joint_SA_vals[2,]%>%
  mutate(across(all_of(cost_cols), ~ -1.96)) # Replace their values with -1.96

QALY_cols <- names(joint_SA_vals)[str_detect(names(joint_SA_vals), "dec")] # QALY decrement variables
joint_SA_vals[3,] <- joint_SA_vals[3,]%>%
  mutate(across(all_of(QALY_cols), ~ 1.96))
joint_SA_vals[4,] <- joint_SA_vals[4,]%>%
  mutate(across(all_of(QALY_cols), ~ -1.96))

btx_cols <- names(joint_SA_vals)[str_detect(names(joint_SA_vals), "btx")] # Baseline risk multipliers
joint_SA_vals[5,] <- joint_SA_vals[5,]%>%
  mutate(across(all_of(btx_cols), ~ 1.96))
joint_SA_vals[6,] <- joint_SA_vals[6,]%>%
  mutate(across(all_of(btx_cols), ~ -1.96))

GLP_h_cols <- names(joint_SA_vals)[str_detect(names(joint_SA_vals), "(?=.*GLP)(?=.*h_)")] # GLP risk multipliers
joint_SA_vals[7,] <- joint_SA_vals[7,]%>%
  mutate(across(all_of(GLP_h_cols), ~ -1.96))
joint_SA_vals[8,] <- joint_SA_vals[8,]%>%
  mutate(across(all_of(GLP_h_cols), ~ 1.96))

GLP_drop_cols <- names(joint_SA_vals)[str_detect(names(joint_SA_vals), "(?=.*GLP)(?=.*drop)")] # GLP risk factor treatment effects
joint_SA_vals[7,] <- joint_SA_vals[7,]%>%
  mutate(across(all_of(GLP_drop_cols), ~ 1.96))
joint_SA_vals[8,] <- joint_SA_vals[8,]%>%
  mutate(across(all_of(GLP_drop_cols), ~ -1.96))

SGL_h_cols <- names(joint_SA_vals)[str_detect(names(joint_SA_vals), "(?=.*SGL)(?=.*h_)")] # SGL risk multipliers
joint_SA_vals[9,] <- joint_SA_vals[9,]%>%
  mutate(across(all_of(SGL_h_cols), ~ -1.96)) # Lower value -> more treatment
joint_SA_vals[10,] <- joint_SA_vals[10,]%>%
  mutate(across(all_of(SGL_h_cols), ~ 1.96))

SGL_drop_cols <- names(joint_SA_vals)[str_detect(names(joint_SA_vals), "(?=.*SGL)(?=.*drop)")] # SGL risk factor treatment effects
joint_SA_vals[9,] <- joint_SA_vals[9,]%>%
  mutate(across(all_of(SGL_drop_cols), ~ 1.96)) # Higher value -> more treatment
joint_SA_vals[10,] <- joint_SA_vals[10,]%>%
  mutate(across(all_of(SGL_drop_cols), ~ -1.96))

predictions <- joint_SA_vals  %>% # Over all joint sets, predicting inmb
  rowwise() %>%
  mutate(predicted_QALY_gained_SGL = predict(metamod_2, newdata = cur_data())[[1]],
         predicted_QALY_gained_GLP = predict(metamod_4, newdata = cur_data())[[1]],
         predicted_cost_gained_SGL = predict(metamod_1, newdata = cur_data())[[1]],
         predicted_cost_gained_GLP = predict(metamod_3, newdata = cur_data())[[1]])

predictions <- predictions %>% mutate(
  iNMB_SGL = 50000*predicted_QALY_gained_SGL-predicted_cost_gained_SGL*1000,
  iNMB_GLP = 50000*predicted_QALY_gained_GLP-predicted_cost_gained_GLP*1000,
)

joint_SA_results <- data.frame(parameter=c('Cost of diabetes \n complications','Cost of diabetes \n complications','QALY loss from \n diabetes complications','QALY loss from \n diabetes complications','Baseline risk multiplier','Baseline risk multiplier','GLP-1 RA treatment \n benefit','GLP-1 RA treatment \n benefit','SGLT2i treatment \n benefit','SGLT2i treatment \n benefit'))

joint_SA_results$iNMB_SGL <- predictions[1:10,]$iNMB_SGL
joint_SA_results$iNMB_GLP <- predictions[1:10,]$iNMB_GLP
joint_SA_results$level <- rep(c('One unit higher','One unit lower'),5)

joint_SA_results_long <- pivot_longer(joint_SA_results,cols=c('iNMB_SGL','iNMB_GLP'),names_to = 'Group')

joint_SA_results_long <- joint_SA_results_long %>%
  mutate(xmin = ifelse(Group == 'iNMB_SGL',
                       pmin(value, predictions[11,]$iNMB_SGL),
                       pmin(value, predictions[11,]$iNMB_GLP)))

joint_SA_results_long <- joint_SA_results_long %>%
  mutate(xmax = ifelse(Group == 'iNMB_SGL',
                       pmax(value, predictions[11,]$iNMB_SGL),
                       pmax(value, predictions[11,]$iNMB_GLP)))


joint_SA_results_long <- joint_SA_results_long %>%
  mutate(
    y_pos = as.numeric(factor(parameter, levels = rev(unique(parameter))))/4
    
  )

joint_SA_results_long <- joint_SA_results_long %>%
  mutate(fill_group = paste(Group, level, sep = "_"))

joint_SA_results_long <- mutate(joint_SA_results_long,fill_group = ifelse(fill_group=='iNMB_SGL_One unit higher','1.96 SD above mean',fill_group))
joint_SA_results_long <- mutate(joint_SA_results_long,fill_group = ifelse(fill_group=='iNMB_GLP_One unit higher','1.96 SD above mean',fill_group))
joint_SA_results_long <- mutate(joint_SA_results_long,fill_group = ifelse(fill_group=='iNMB_SGL_One unit lower','1.96 SD below mean',fill_group))
joint_SA_results_long <- mutate(joint_SA_results_long,fill_group = ifelse(fill_group=='iNMB_GLP_One unit lower','1.96 SD below mean',fill_group))

fill_colors <- c(
  '1.96 SD above mean' = "navy",
  '1.96 SD below mean'  = "white"
)

iNMB_SGL_val <- predictions[11, "iNMB_SGL"]
iNMB_GLP_val <- predictions[11, "iNMB_GLP"]

custom_breaks <- sort(unique(c(
  0,-25000,-10000,10000,25000,  
  6970,  # Custom breaks for mean iNMB
  -15520 # Custom breaks for mean iNMB
)))

custom_labels <- ifelse(
  custom_breaks == 6970,
  paste0("\n \n SGLT2i mean iNMB: \n $", format(round(6970, 0), big.mark = ",")),
  ifelse(
    custom_breaks == -15520,
    paste0("\n \n GLP-1 RA mean iNMB: \n $", format(round(-15520, 0), big.mark = ",")),
    paste0("$", format(round(custom_breaks, 0), big.mark = ","))
  )
)
custom_labels[4] <- '$0'
y_min <- min(joint_SA_results_long$y_pos) - 0.33
y_max <- max(joint_SA_results_long$y_pos) + 0.1

ref_lines <- data.frame(
  x = c(6970, -15520, 0, -25000, -10000, 10000),
  col = c("black", "black", "black", "grey90", "grey90", "grey90"),
  lt  = c("solid", "solid", "longdash", "solid", "solid", "solid")
)


inb_plot_50 <- ggplot(as.data.frame(joint_SA_results_long), aes(
  xmin = pmin(xmin, xmax),
  xmax = pmax(xmin, xmax),
  ymin = y_pos - 0.1,
  ymax = y_pos + 0.1,
  fill = fill_group
)) +
  scale_y_continuous(
    breaks = joint_SA_results_long$y_pos,
    labels = joint_SA_results_long$parameter,
    expand = expansion(mult = c(0.02, 0.08)) 
  ) +
  scale_x_continuous(
    breaks = custom_breaks,
    labels = custom_labels
  ) +
  scale_fill_manual(values = fill_colors, name = "Parameter change") +
  labs(
    x = "Incremental net monetary benefit (iNMB), CAD",
    y = "Parameter set varied"
  ) +
  theme_bw(base_size = 11) +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 13,
      hjust = 0.5,
      margin = margin(b = 10, t = 5)
    ),
    axis.title.x = element_text(face = "bold", size = 11, margin = margin(t = 10)),
    axis.title.y = element_text(face = "bold", size = 11, margin = margin(r = 8)),
    axis.text.x = element_text(face = "plain"),
    axis.text.y = element_text(face = "plain"),
    panel.grid.minor.x = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.grid.minor.y = element_blank(),
    legend.position = "bottom"
  ) +
  annotate("text", x = -15520, 
           y = 1.45,
           label = "GLP-1 RA", size = 4) +
  
  annotate("text", x = 6970, 
           y = 1.45,
           label = "SGLT2i", size = 4) + geom_segment(
             data = ref_lines,
             aes(x = x, xend = x, y = y_min, yend = y_max, color = col, linetype = lt),
             inherit.aes = FALSE,
             linewidth = 0.4
           ) +
  scale_color_identity(guide = "none") +
  scale_linetype_identity(guide = "none") +  geom_rect(colour = "navy", linewidth = 0.4)


saveRDS(inb_plot_50,file='../4_output/supplemental_figure_12.rds')


# iNMB meta modelling; WTP=$100,000
predictions <- predictions %>% mutate(
  iNMB_SGL = 100000*predicted_QALY_gained_SGL-predicted_cost_gained_SGL*1000,
  iNMB_GLP = 100000*predicted_QALY_gained_GLP-predicted_cost_gained_GLP*1000,
)
joint_SA_results <- data.frame(parameter=c('Cost of diabetes \n complications','Cost of diabetes \n complications','QALY loss from \n diabetes complications','QALY loss from \n diabetes complications','Baseline risk','Baseline risk','GLP-1 RA treatment \n benefit','GLP-1 RA treatment \n benefit','SGLT2i treatment \n benefit','SGLT2i treatment \n benefit'))
joint_SA_results$iNMB_SGL <- predictions[1:10,]$iNMB_SGL
joint_SA_results$iNMB_GLP <- predictions[1:10,]$iNMB_GLP
joint_SA_results$level <- rep(c('One unit higher','One unit lower'),5)
joint_SA_results_long <- pivot_longer(joint_SA_results,cols=c('iNMB_SGL','iNMB_GLP'),names_to = 'Group')
joint_SA_results_long <- joint_SA_results_long %>%
  mutate(xmin = ifelse(Group == 'iNMB_SGL',
                       pmin(value, predictions[11,]$iNMB_SGL),
                       pmin(value, predictions[11,]$iNMB_GLP)))
joint_SA_results_long <- joint_SA_results_long %>%
  mutate(xmax = ifelse(Group == 'iNMB_SGL',
                       pmax(value, predictions[11,]$iNMB_SGL),
                       pmax(value, predictions[11,]$iNMB_GLP)))
joint_SA_results_long <- joint_SA_results_long %>%
  mutate(
    y_pos = as.numeric(factor(parameter, levels = rev(unique(parameter))))/4
    
  )
joint_SA_results_long <- joint_SA_results_long %>%
  mutate(fill_group = paste(Group, level, sep = "_"))

joint_SA_results_long <- mutate(joint_SA_results_long,fill_group = ifelse(fill_group=='iNMB_SGL_One unit higher','1.96 SD above mean',fill_group))
joint_SA_results_long <- mutate(joint_SA_results_long,fill_group = ifelse(fill_group=='iNMB_GLP_One unit higher','1.96 SD above mean',fill_group))
joint_SA_results_long <- mutate(joint_SA_results_long,fill_group = ifelse(fill_group=='iNMB_SGL_One unit lower','1.96 SD below mean',fill_group))
joint_SA_results_long <- mutate(joint_SA_results_long,fill_group = ifelse(fill_group=='iNMB_GLP_One unit lower','1.96 SD below mean',fill_group))

fill_colors <- c(
  '1.96 SD above mean' = "navy",  
  '1.96 SD below mean'  = "white"
)

iNMB_SGL_val <- predictions[11, "iNMB_SGL"]
iNMB_GLP_val <- predictions[11, "iNMB_GLP"]

custom_breaks <- sort(unique(c(
  0,-25000,-10000,10000,25000,  
  19198,  # Custom breaks for mean iNMB
  -4166 # Custom breaks for mean iNMB
)))

custom_labels <- ifelse(
  custom_breaks == 19198,
  paste0("\n \n SGLT2i mean iNMB: \n $", format(round(19198, 0), big.mark = ",")),
  ifelse(
    custom_breaks == -4166,
    paste0("\n \n GLP-1 RA mean iNMB: \n $", format(round(-4166, 0), big.mark = ",")),
    paste0("$", format(round(custom_breaks, 0), big.mark = ","))
  )
)

custom_labels[4] <- '$0'

ref_lines <- data.frame(
  x = c(-4166, 19198, 0, -25000, -10000, 10000, 25000),
  col = c("black", "black", "black", "grey90", "grey90", "grey90", "grey90"),
  lt  = c("solid", "solid", "longdash", "solid", "solid", "solid", "solid")
)

y_min <- min(joint_SA_results_long$y_pos) - 0.33
y_max <- max(joint_SA_results_long$y_pos) + 0.1
y_lab <- y_max + 0.1   

inb_plot_100 <- ggplot(joint_SA_results_long, aes(
  xmin = pmin(xmin, xmax),
  xmax = pmax(xmin, xmax),
  ymin = y_pos - 0.1,
  ymax = y_pos + 0.1,
  fill = fill_group
)) +
  geom_segment(
    data = ref_lines,
    aes(x = x, xend = x, y = y_min, yend = y_max, color = col, linetype = lt),
    inherit.aes = FALSE,
    linewidth = 0.4
  ) +
  scale_color_identity(guide = "none") +
  scale_linetype_identity(guide = "none") +
  geom_rect(colour = "navy", linewidth = 0.4) +
  scale_fill_manual(values = fill_colors, name = "Parameter change") +
  scale_y_continuous(
    breaks = joint_SA_results_long$y_pos,
    labels = joint_SA_results_long$parameter,
    expand = expansion(mult = c(0.02, 0.08))
  ) +
  scale_x_continuous(
    breaks = custom_breaks,
    labels = custom_labels
  ) +
  labs(
    x = "Incremental net monetary benefit (iNMB), CAD",
    y = "Parameter set varied"
  ) +
  theme_bw(base_size = 11) +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 13,
      hjust = 0.5,
      margin = margin(b = 10, t = 5)
    ),
    axis.title.x = element_text(face = "bold", size = 11, margin = margin(t = 10)),
    axis.title.y = element_text(face = "bold", size = 11, margin = margin(r = 8)),
    axis.text.x = element_text(face = "plain"),
    axis.text.y = element_text(face = "plain"),
    panel.grid.minor.x = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.grid.minor.y = element_blank(),
    legend.position = "bottom"
  ) +
  annotate("text", x = -4166,  y = y_lab, label = "GLP-1 RA", size = 4) +
  annotate("text", x = 19198, y = y_lab, label = "SGLT2i",  size = 4)


saveRDS(inb_plot_100 ,file='../4_output/supplemental_figure_13.rds')


