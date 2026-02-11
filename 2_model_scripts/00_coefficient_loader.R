# Loading in the risk equation parameters for annual event, mortality and risk factor prediction.
## Parameters and definitions can be found in Leal et al. (2021) and Hayes et al.(2013)

library(readxl)

source = file.path('../1_data/risk_parameters.xlsx')
combined_coefs <- read_xlsx(source)
complication_names <- names(combined_coefs[-c(1,15)])
event_equation_coefficients <- as.list(rep(NA,length(complication_names)))
names(event_equation_coefficients) <- complication_names

for (i in 1:length(event_equation_coefficients)){
  c <- as.list(combined_coefs[[i+1]])
  names(c) <- combined_coefs[['var']]
  event_equation_coefficients[[i]] <- c
}

source = file.path('../1_data/dynamic_risk_factors_parameters.xlsx')
dynamic_combined_coefs <- read_xlsx(source)
dynamic_complication_names <- names(dynamic_combined_coefs[c(2:7)])
dynamic_coefficients <- as.list(rep(NA,length(dynamic_complication_names)))
names(dynamic_coefficients) <- dynamic_complication_names

for (i in 1:length(dynamic_coefficients)){
  c <- as.list(dynamic_combined_coefs[[i+1]])
  names(c) <- dynamic_combined_coefs[['vars']]
  dynamic_coefficients[[i]] <- c
}


source <- file.path('../1_data/death_parameters.xlsx')
combined_death_coefs <- read_xlsx(source)
death_names <- names(combined_death_coefs[-c(1,6)])
death_equation_coefficients <- as.list(rep(NA,length(death_names)))
names(death_equation_coefficients) <- death_names

for (i in 1:length(death_equation_coefficients)){
  c <- as.list(combined_death_coefs[[i+1]])
  names(c) <- combined_death_coefs[['var']]
  death_equation_coefficients[[i]] <- c
}
