library(data.table);library(tidyverse);library(magrittr);library(flextable);library(scales)
dt.CALIBRATION <- data.table(read_excel("../1_data/CMAJ_parameters.xlsx", sheet = "CALIBRATION"))

dt.ts1 <- rbind(dt.CALIBRATION)

dt.ts1[ , basecase_formatted := round(`Base`,3)]

dt.ts1[,Low:= ifelse(dist=='Normal',qnorm(0.025,mean=Shape1,sd=Shape2),(ifelse(dist=='Beta',qbeta(0.025, Shape1,Shape2),(ifelse(dist=='Log-normal',qlnorm(0.025,meanlog=Shape1,sdlog=Shape2),signif(Base,3))))))]

dt.ts1$Low <- signif(dt.ts1$Low,3)

dt.ts1[,High:= ifelse(dist=='Normal',qnorm(0.975,mean=Shape1,sd=Shape2),(ifelse(dist=='Beta',qbeta(0.975,Shape1,Shape2),(ifelse(dist=='Log-normal',qlnorm(0.975,meanlog=Shape1,sdlog=Shape2),signif(Base,3))))))]

dt.ts1$High <- signif(dt.ts1$High,3)

dt.ts1[ , Value := ifelse(is.na(Low), Base, paste0(basecase_formatted, " (", Low, " – ", High, ")"))]

dt.ts1[ , Distn := ifelse(dist=='Log-normal',paste0(dist," (",'meanlog =',round(Shape1,3),", sdlog = ",round(Shape2,3),")"),ifelse(dist=='Normal',paste0(dist," (",'mean =',round(Shape1,3),", sd = ",round(Shape2,3),")"),ifelse(dist=='Beta',paste0(dist," (","α",' = ',Shape1,", β =",Shape2,")"),dist)))]

dt.like <-  dt.ts1[dt.ts1$Category == 'Target', ]

dt.like <- dt.like[ , c('Strategy','Description', "Distn","Value",'Source')]

t_like<- dt.like %>% arrange(Strategy) %>% as_grouped_data(groups = c("Strategy")) %>% as_flextable() 

t_like <- theme_box(t_like)

t_like <- set_header_labels(t_like, Description = "Calibration Target")


t_like <- align(t_like, align = "left", part = "all")

t_like <- set_header_labels(t_like, values = list(Value = "Implied mean and 95% confidence interval",Distn='Distribution'))

t_like<- bg(t_like, i = c(1,6,9), bg = "#DDDDDD", part = "body")
t_like<- bold(t_like, i=c(1,6,9), part="body")
t_like<- bg(t_like, bg = "#EAEAEA", part = "header")

t_like <- font(t_like, fontname = "Times", part = "all")
t_like <- fontsize(t_like, size = 9, part = "all")

t_like<- width(t_like, 1, 2)
t_like <- width(t_like, 2, 1.75)
t_like <- width(t_like, 3, 1.25)
t_like <- width(t_like, 4, 1)

saveRDS(t_like,file='../4_output/table_1.rds')

dt.CALIBRATION <- data.table(read_excel("../1_data/CMAJ_parameters.xlsx", sheet = "CALIBRATION"))

dt.ts1 <- rbind(dt.CALIBRATION)

dt.ts1[ , basecase_formatted := Base]

dt.ts1[,Low:= ifelse(dist=='Normal',qnorm(0.025,mean=Shape1,sd=Shape2),(ifelse(dist=='Beta',qbeta(0.025, Shape1,Shape2),(ifelse(dist=='Log-normal',qlnorm(0.025,meanlog=Shape1,sdlog=Shape2),signif(Base,3))))))]

dt.ts1$Low <- signif(dt.ts1$Low,3)

dt.ts1[,High:= ifelse(dist=='Normal',qnorm(0.975,mean=Shape1,sd=Shape2),(ifelse(dist=='Beta',qbeta(0.975,Shape1,Shape2),(ifelse(dist=='Log-normal',qlnorm(0.975,meanlog=Shape1,sdlog=Shape2),signif(Base,3))))))]

dt.ts1$High <- signif(dt.ts1$High,3)

dt.ts1[ , Value := ifelse(is.na(Low), Base, paste0(number(basecase_formatted,accuracy=0.01), " (", number(Low,accuracy=0.01), " – ", number(High,accuracy=0.01), ")"))]

dt.ts1[ , Distn := ifelse(dist=='Log-normal',paste0(dist," (",'meanlog =',number(Shape1,accuracy=0.01),", sdlog = ",number(Shape2,accuracy=0.01),")"),ifelse(dist=='Normal',paste0(dist," (",'mean =',number(Shape1,accuracy=0.01),", sd = ",number(Shape2,accuracy=0.01),")"),ifelse(dist=='Beta',paste0(dist," (","α",' = ',number(Shape1,accuracy=0.01),", β =",number(Shape2,accuracy=0.01),")"),dist)))]

dt.prior <-  dt.ts1[dt.ts1$Category == 'Prior', ]

dt.prior <- dt.prior[ , c('Strategy','Description', "Distn","Value",'Source')]

t_prior<- dt.prior %>% arrange(Strategy) %>% as_grouped_data(groups = c("Strategy")) %>% as_flextable() 


t_prior <- theme_box(t_prior)

t_prior <- align(t_prior, align = "left", part = "all")
t_prior <- bg(t_prior, i = c(1,7,14), bg = "#DDDDDD", part = "body")
t_prior<- bold(t_prior, i=c(1,7,14), part="body")
t_prior<- bg(t_prior, bg = "#EAEAEA", part = "header")

t_prior <- set_header_labels(t_prior, values = list(Value = "Implied mean and 95% confidence interval",Distn='Distribution'))
t_prior<- width(t_prior, 1, 1.25)
t_prior <- width(t_prior, 2, 1.5)
t_prior <- width(t_prior, 3, 1.25)
t_prior <- width(t_prior, 4, 1.25)


t_prior <- font(t_prior, fontname = "Times", part = "all")
t_prior <- fontsize(t_prior, size = 8.5, part = "all")

saveRDS(t_prior,file='../4_output/table_2.rds')

dt.cost <- data.table(read_excel("../1_data/CMAJ_parameters.xlsx", sheet = "COST"))

#COST PARAMS
dt.cost$Base_dollar <- dollar(dt.cost$Base, largest_with_cents = 1e2)

dt.cost <- rbind(dt.cost)

dt.cost[ , Low := ifelse(Distn== "Gamma",  dollar(qgamma(0.025,shape = as.numeric(Shape1),scale=as.numeric(Shape2)), largest_with_cents = 1e2),'')]

dt.cost[ , High := ifelse(Distn== "Gamma",  dollar(qgamma(0.975,shape = as.numeric(Shape1),scale=as.numeric(Shape2)), largest_with_cents = 1e2),'')]

dt.cost[ , Value := ifelse(is.na(Low),Base_dollar, paste0(Base_dollar, " (", Low, "–", High, ")"))]

dt.cost[ , Value_dist := ifelse(is.na(Distn), Value, paste0(Value, "; ", Distn))]


dt.cost <- dt.cost[ , c('Category',"Parameter", "Value_dist", "Source")]
t_microcost <- dt.cost %>% arrange(Category) %>% as_grouped_data(groups = c("Category")) %>% as_flextable() 

t_microcost <- set_header_labels(t_microcost, Description = "Cost parameters")
t_microcost <- align(t_microcost, align = "left", part = "all")
t_microcost <- set_header_labels(t_microcost, values = list(Value_dist = "Value (range); distribution"))
t_microcost <- theme_box(t_microcost)
t_microcost <- width(t_microcost, 1, 2)
t_microcost <- width(t_microcost, 2, 2.5)
t_microcost <- width(t_microcost, 3, 1)

t_microcost <- fontsize(t_microcost, size = 10, part = "all")
t_microcost <- font(t_microcost, fontname = "Times", part = "all")

t_microcost <- bg(t_microcost, i = c(1,4,13,16), bg = "#DDDDDD", part = "body")
t_microcost<- bold(t_microcost, i=c(1,4,13,16), part="body")
t_microcost<- bg(t_microcost, bg = "#EAEAEA", part = "header")

saveRDS(t_microcost,file='../4_output/table_3.rds')

dt.QALY <- data.table(read_excel("../1_data/CMAJ_parameters.xlsx", sheet = "QALY"))

dt.QALY <- rbind(dt.QALY)

dt.QALY[ , basecase_formatted := number(Base,accuracy=0.0001)]

dt.QALY[,Low:= ifelse(Distn=='Beta',qbeta(0.025,shape1=Shape1,shape2=Shape2),Base)]

dt.QALY$Low <- signif(dt.QALY$Low,3)

dt.QALY[,High:= ifelse(Distn=='Beta',qbeta(0.975,shape1=Shape1,shape2=Shape2),Base)]

dt.QALY$High <- signif(dt.QALY$High,3)

dt.QALY[ , Value := ifelse(Distn=='Constant', basecase_formatted, paste0(basecase_formatted, " (", number(-Low,accuracy=0.0001), " , ", number(-High,accuracy=0.0001), ")"))]

dt.QALY[ , Distn := ifelse(Distn=='Beta',paste0(Distn," (",'α =',number(Shape1,accuracy = 0.01),", β= ",number(Shape2,accuracy=0.01),")"),Distn)]

dt.QALY <- dt.QALY %>% mutate(Value = ifelse(Parameter=='Baseline','0.792 (0.751 , 0.830)',Value))

dt.QALY <- dt.QALY %>% mutate(Parameter = ifelse(Parameter=='BMI','BMI \n (per unit above 25 kg/m^2)',Parameter))

dt.QALY <- dt.QALY %>% mutate(Parameter = ifelse(Parameter=='Injection','Injection Penalty \n (for injectable GLP-1 RA)',Parameter))


dt.QALY <- dt.QALY[ , c('Category','Parameter', "Distn","Value",'Source')]

t_QALY<- dt.QALY %>% arrange(Category) %>% as_grouped_data(groups = c("Category")) %>% as_flextable() 


t_QALY <- align(t_QALY, align = "left", part = "all")


t_QALY <- set_header_labels(t_QALY, values = list(Value = "Implied mean and 95% confidence interval",Distn='Distribution',Parameter = 'Decrement'))


t_QALY <- bg(t_QALY, i = c(1,3,5,14,22), bg = "#DDDDDD", part = "body")
t_QALY<- bold(t_QALY, i=c(1,3,5,14,22), part="body")
t_QALY<- bg(t_QALY, bg = "#EAEAEA", part = "header")

t_QALY <- font(t_QALY, fontname = "Times", part = "all")
t_QALY <- fontsize(t_QALY, size = 9, part = "all")

t_QALY <- theme_box(t_QALY)
t_QALY<- width(t_QALY, 1, 1)
t_QALY <- width(t_QALY, 2, 2.25)
t_QALY <- width(t_QALY, 3, 1.75)
t_QALY <- width(t_QALY, 4, 1)

saveRDS(t_QALY,file='../4_output/table_4.rds')
