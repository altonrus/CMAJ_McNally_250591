library(meta);library(magrittr)

# SGLT2i; MACE
events_treat_MACE <- c(456, 490, 756,217)
n_treat_MACE      <- c(5795, 4687,8582,2202)
events_ctrl_MACE  <- c(398,282,803,269)
n_ctrl_MACE       <- c(4347,2333,8578,2199)

m1 <- metabin(event.e = events_treat_MACE ,
              n.e = n_treat_MACE ,
              event.c = events_ctrl_MACE ,
              n.c = n_ctrl_MACE ,
              sm = "RR",  
              common = TRUE, 
              random = TRUE,
              studlab = paste("Study", 1:4))

# SGLT2i; CHF
events_treat_CHF <- c(107, 126, 212,89)
n_treat_CHF      <- c(5795, 4687,8582,2202)
events_ctrl_CHF  <- c(120,95,286,141)
n_ctrl_CHF       <- c(4347,2333,8578,2199)

m2 <- metabin(event.e = events_treat_CHF ,
              n.e = n_treat_CHF ,
              event.c = events_ctrl_CHF ,
              n.c = n_ctrl_CHF ,
              sm = "RR",      
              common = TRUE, 
              random = TRUE,
              studlab = paste("Study", 1:4))


# GLP-1 RA; MACE
events_treat_MACE <- c(108, 594, 212)
n_treat_MACE      <- c(1648, 4949,1767)
events_ctrl_MACE  <- c(146,663,254)
n_ctrl_MACE       <- c(1649,4952,1766)

m3 <- metabin(event.e = events_treat_MACE ,
              n.e = n_treat_MACE ,
              event.c = events_ctrl_MACE ,
              n.c = n_ctrl_MACE ,
              sm = "RR",       
              common = TRUE, 
              random = TRUE,
              studlab = paste("Study", 1:3))

# GLP-1 RA; Renal Failure
# Only considering Marso et al. trial for renal RR for GLP-1 RA: 
events_treat_RENAL <- c(62)
n_treat_RENAL      <- c(1648)
events_ctrl_RENAL  <- c(100)
n_ctrl_RENAL       <- c(1649)

m4 <- metabin(event.e = events_treat_RENAL ,
              n.e = n_treat_RENAL ,
              event.c = events_ctrl_RENAL ,
              n.c = n_ctrl_RENAL ,
              sm = "RR",       
              common = TRUE, 
              random = TRUE,
              studlab = paste("Study", 1))





