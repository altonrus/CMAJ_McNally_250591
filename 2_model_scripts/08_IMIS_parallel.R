# Model calibration using IMIS
## IMIS functions were modified from this repository: https://rdrr.io/cran/IMIS/man/IMIS.html

rm(list=ls())
library(lhs);library(mvtnorm);library(Hmisc);library(tidyverse);library(data.table);library(readxl)
library(data.table);library(doParallel);library(foreach);library(meta);library(excel.link)

source("2_model_scripts/00_coefficient_loader.R")
source("2_model_scripts/01_dynamic_factor_functions.R")
source("2_model_scripts/02_event_risk_equations.R")
source("2_model_scripts/03_mortality_equations.R")
source("2_model_scripts/04_risk_factor_initiation.R")
source("2_model_scripts/07_model_for_calibration.R")


IMIS_parallel_CMAJ <- function(B=10, B.re=3000, number_k=100, D=0,n_I=nrow(initial_char),n_T=4,n_P=100,n_cores=detectCores()%/%2){
  B0 = B*30
  X_all = X_k = sample_prior(B0)                # Draw initial samples from the prior distribution
  if (is.vector(X_all)) Sig2_global = var(X_all)    # the prior covariance
  if (is.matrix(X_all)) Sig2_global = cov(X_all)    # the prior covariance
  stat_all = matrix(NA, 6, number_k)                # 6 diagnostic statistics at each iteration
  center_all = prior_all = like_all = NULL          # centers of Gaussian components, prior densities, and likelihoods
  sigma_all = list()                        # covariance matrices of Gaussian components
  if (D>=1) option.opt = 1                  # use optimizer
  if (D==0){    option.opt = 0; D=1 }           # NOT use optimizer
  
  for (k in 1:number_k ){
    ptm.like = proc.time()
    prior_all = c(prior_all, prior(X_k))    
 
    cluster <- makeCluster(n_cores) # calculate the results in parallel using foreach
    registerDoParallel(cluster) 
    results <- foreach(i=1:nrow(X_k),.packages = c('tidyverse','magrittr','data.table'),.export=ls(globalenv())) %dopar% {
      mod_for_parallel(X_k[i,],n_T=n_T,n_P=n_P,n_I=n_I,initial_char=initial_char)
    }
    stopCluster(cl=cluster)
    like_all <- c(like_all,likelihood_for_parallel(results))  # Calculate a the likelihood from model runs

    ptm.use = (proc.time() - ptm.like)[3]
    if (k==1)   print(paste(B0, "likelihoods are evaluated in", round(ptm.use/60,2), "minutes"))
    
    if (k==1)   envelop_all = prior_all         # envelop stores the sampling densities
    if (k>1)    envelop_all = apply( rbind(prior_all*B0/B, gaussian_all), 2, sum) / (B0/B+D+(k-2))
    Weights = prior_all*like_all / envelop_all  # importance weight is determined by the posterior density divided by the sampling density
    stat_all[1,k] = log(mean(Weights))          # the raw marginal likelihood
    Weights = Weights / sum(Weights)            
    stat_all[2,k] = sum(1-(1-Weights)^B.re)     # the expected number of unique points
    stat_all[3,k] = max(Weights)                # the maximum weight
    stat_all[4,k] = 1/sum(Weights^2)            # the effictive sample size
    stat_all[5,k] = -sum(Weights*log(Weights), na.rm = TRUE) / log(length(Weights)) # the entropy relative to uniform
    stat_all[6,k] = var(Weights/mean(Weights))  # the variance of scaled weights
    if (k==1)   print("Stage   MargLike   UniquePoint   MaxWeight   ESS")
    print(c(k, round(stat_all[1:4,k], 3)))
    if (k>1 | option.opt==0){
      important = which(Weights == max(Weights))
      if (length(important)>1)  important = important[1]
      if (is.matrix(X_all)) X_imp = X_all[important,]               # X_imp is the maximum weight input
      if (is.vector(X_all)) X_imp = X_all[important]
      if (is.matrix(X_all)) center_all = rbind(center_all, X_imp)
      if (is.vector(X_all)) center_all = c(center_all, X_imp)
      if (is.matrix(X_all)) distance_all = mahalanobis(X_all, X_imp, diag(diag(Sig2_global)) )
      if (is.vector(X_all)) distance_all = abs(X_all-X_imp)         # Calculate the distances to X_imp
      label_nr = sort(distance_all, decreasing = FALSE, index=TRUE)     # Sort the distances
      which_var = label_nr$ix[1:B]                              # Pick B inputs for covariance calculation
      if (is.matrix(X_all)) Sig2 = cov.wt(X_all[which_var,], wt = Weights[which_var]+1/length(Weights), cor = FALSE, center = X_imp, method = "unbias")$cov
      if (is.vector(X_all)){
        Weights_var = Weights[which_var]+1/length(X_all)
        Weights_var = Weights_var/sum(Weights_var)
        Sig2 = (X_all[which_var]-X_imp)^2 %*% Weights_var
      }
      sigma_all[[D+k-1]] = Sig2
      if (is.matrix(X_all)) X_k = rmvnorm(B, X_imp, Sig2)               # Draw new samples
      if (is.vector(X_all)) X_k = rnorm(B, X_imp, sqrt(Sig2))           # Draw new samples
      if (is.matrix(X_all)) X_all = rbind(X_all, X_k)
      if (is.vector(X_all)) X_all = c(X_all, X_k)
    }
    
    if (k==1){
      gaussian_all = matrix(NA, D, B0+D*B)
      for (i in 1:D){
        if (is.matrix(X_all))   gaussian_all[i,] = dmvnorm(X_all, center_all[i,], sigma_all[[i]])
        if (is.vector(X_all))   gaussian_all[i,] = dnorm(X_all, center_all[i], sqrt(sigma_all[[i]]))
      }
    }
    if (k>1){
      if (is.vector(X_all)) gaussian_new = matrix(0, D+k-1, length(X_all) )
      if (is.matrix(X_all)) gaussian_new = matrix(0, D+k-1, dim(X_all)[1] )
      if (is.matrix(X_all)){
        gaussian_new[1:(D+k-2), 1:(dim(X_all)[1]-B)] = gaussian_all
        gaussian_new[D+k-1, ] = dmvnorm(X_all, X_imp, sigma_all[[D+k-1]])
        for (j in 1:(D+k-2))    gaussian_new[j, (dim(X_all)[1]-B+1):dim(X_all)[1] ] = dmvnorm(X_k, center_all[j,], sigma_all[[j]])
      }
      if (is.vector(X_all)){
        gaussian_new[1:(D+k-2), 1:(length(X_all)-B)] = gaussian_all
        gaussian_new[D+k-1, ] = dnorm(X_all, X_imp, sqrt(sigma_all[[D+k-1]]))
        for (j in 1:(D+k-2))    gaussian_new[j, (length(X_all)-B+1):length(X_all) ] = dnorm(X_k, center_all[j], sqrt(sigma_all[[j]]))
      }
      gaussian_all = gaussian_new
    }
    if (stat_all[2,k] > (1-exp(-1))*B.re)   break
    print('not stopped')
  } # end of k
  nonzero = which(Weights>0)
  which_X = sample(nonzero, B.re, replace = TRUE, prob = Weights[nonzero])
  if (is.matrix(X_all)) resample_X = X_all[which_X,]
  if (is.vector(X_all)) resample_X = X_all[which_X]
  return(list(stat=t(stat_all), resample=resample_X, center=center_all))
} # end of IMIS


sample_prior <- function(n) {
  
  draws0 <- randomLHS(n=n,k=18)
  draws  <- data.frame( h_STROKE_btx  = qlnorm(draws0[,1],meanlog=-0.385,sdlog=0.192), 
                        h_MI_btx    = qlnorm(draws0[,2],meanlog=-0.385,sdlog=0.192), 
                        h_RENAL_btx  = qlnorm(draws0[,3],meanlog=-0.1035,sdlog=0.299),  
                        h_CHF_btx  = qlnorm(draws0[,4],meanlog=0.452,sdlog=0.243), 
                        h_STROKE_SGL  = qlnorm(draws0[,5],meanlog=-0.124,sdlog=0.07),
                        h_MI_SGL     = qlnorm(draws0[,6],meanlog=-0.124,sdlog=0.07),
                        h_RENAL_SGL  = qlnorm(draws0[,7],meanlog=-0.55,sdlog=0.144),
                        h_CHF_SGL  = qlnorm(draws0[,8],meanlog=-0.373,sdlog=0.116),
                        h_STROKE_GLP  = qlnorm(draws0[,9],meanlog=-0.154,sdlog=0.0932),
                        h_MI_GLP    = qlnorm(draws0[,10],meanlog=-0.154,sdlog=0.0932),
                        h_RENAL_GLP  = qlnorm(draws0[,11],meanlog=-0.477,sdlog=0.316),
                        drop_HbA1C_GLP = qnorm(draws0[,12],mean=-0.851,sd=0.04),
                        drop_SBL_GLP = qnorm(draws0[,13],mean=-2.824,sd=0.45),
                        drop_weight_GLP = qnorm(draws0[,14],mean=-2.772,sd=0.19),
                        drop_HbA1C_SGL =qnorm(draws0[,15],mean=-0.530,sd=0.02),
                        drop_SBL_SGL =qnorm(draws0[,16],mean=-3.504,sd=0.16),
                        drop_weight_SGL = qnorm(draws0[,17],mean=-1.804,sd=0.07),
                        h_DEATH_btx = qlnorm(draws0[,18],meanlog=-1.356,sdlog=0.249)
  )
  return(as.matrix(draws))
}


l_prior <- function(par_vector) {
  if(is.null(dim(par_vector))) par_vector <- t(par_vector)
  l_prior <- rep(0,nrow(par_vector))
  par_vector <- unname(par_vector)
  
  l_prior <- l_prior+ dlnorm(par_vector[,1],meanlog=-0.385,sdlog=0.192,log=TRUE) 
  l_prior <- l_prior+(dlnorm(par_vector[,2],meanlog=-0.385,sdlog=0.192,log=TRUE))
  l_prior <- l_prior+(dlnorm(par_vector[,3],meanlog=-0.1035,sdlog=0.299,log=TRUE))
  l_prior <- l_prior+(dlnorm(par_vector[,4],meanlog=0.452,sdlog=0.243,log=TRUE)) 
  l_prior <- l_prior+(dlnorm(par_vector[,5],meanlog=-0.124,sdlog=0.07,log=TRUE)) 
  l_prior <- l_prior+(dlnorm(par_vector[,6],meanlog=-0.124,sdlog=0.07,log=TRUE))
  l_prior <- l_prior+(dlnorm(par_vector[,7],meanlog=-0.55,sdlog=0.144,log=TRUE))
  l_prior <- l_prior+(dlnorm(par_vector[,8],meanlog=-0.373,sdlog=0.116,log=TRUE))
  l_prior <- l_prior+(dlnorm(par_vector[,9],meanlog=-0.154,sdlog=0.0932,log=TRUE)) 
  l_prior <- l_prior+(dlnorm(par_vector[,10],meanlog=-0.154,sdlog=0.0932,log=TRUE))
  l_prior <- l_prior+(dlnorm(par_vector[,11],meanlog=-0.477,sdlog=0.316,log=TRUE))
  l_prior <- l_prior+log(dnorm(par_vector[,12],mean=-0.851,sd=0.04))
  l_prior <- l_prior+log(dnorm(par_vector[,13],mean=-2.824,sd=0.45))
  l_prior <- l_prior+log(dnorm(par_vector[,14],mean=-2.77,sd=0.19))
  l_prior <- l_prior+log(dnorm(par_vector[,15],mean=-0.530,sd=0.02))
  l_prior <- l_prior+log(dnorm(par_vector[,16],mean=-3.504,sd=0.16))
  l_prior <- l_prior+log(dnorm(par_vector[,17],mean=-1.804,sd=0.07))
  l_prior <- l_prior+(dlnorm(par_vector[,18],meanlog=-1.356,sdlog=0.249,log=TRUE))
  return(l_prior)
}



l_likelihood_for_parallel <- function(res_list) {
  llik <- rep(0,length(res_list))
  
  for(j in 1:length(res_list)) {
    jj <- tryCatch( {
      res_j <-res_list[[j]]
      
      llik[j] <- llik[j]+dbeta(res_j[[2]],shape1=68.06,shape2=2076.44,log=TRUE) #Renal failure; baseline therapy
      llik[j] <- llik[j]+dbeta(res_j[[1]],shape1=287.64,shape2=1856.86,log=TRUE) #MACE; baseline therapy
      llik[j] <- llik[j]+dbeta(res_j[[3]],shape1=101.4,shape2=2043.1,log=TRUE) #CHF; baseline therapy
      llik[j] <- llik[j]+dbeta(res_j[[4]],shape1=145.3,shape2=1570.2,log=TRUE) #Death; baseline therapy
      llik[j] <- llik[j]+dlnorm(res_j[[6]],meanlog=-0.55,sdlog=0.072,log=TRUE) # Renal failure RR; SGLT2i
      llik[j] <- llik[j]+dlnorm(res_j[[5]],meanlog=-0.124,sdlog=0.035,log=TRUE) # MACE RR; SGLT2i
      llik[j] <- llik[j]+dlnorm(res_j[[7]],meanlog=-0.373,sdlog=0.058,log=TRUE) # CHF RR; SGLT2i
      llik[j] <- llik[j]+dlnorm(res_j[[9]],meanlog=-0.477,sdlog=0.158,log=TRUE) # Renal failure RR; GLP-1 RA
      llik[j] <- llik[j]+dlnorm(res_j[[8]],meanlog=-0.154,sdlog=0.0466,log=TRUE) # MACE RR; GLP-1 RA
    }, error = function(e) NA)
    if(is.na(jj)) { llik[j] <- -Inf } 
  }
  return(llik)
}

prior <- function(par_vector){
  return_vect <- exp(l_prior(par_vector))
  return(return_vect)
}

likelihood_for_parallel<- function(par_vector,n_I){
  return(exp(l_likelihood_for_parallel(par_vector)))
}
