rm(list = ls())

source("C:/ecmwflightningproductevaluation/R/srtm.R")
source("C:/ecmwflightningproductevaluation/R/utils.R")
library("ggplot2")
library("scales")
library("svglite")
library("ggpubr")
library("gtable")
library("tidyverse")
library("mgcv")
library("splines")
library("lubridate")

library("parallel") # for cluster
library("Metrics") # rmse auc
library("DescTools") # brier score

library("boot") # cv glm
Sys.setenv("TZ" = "UTC")


# Functions ---------------------------------------------------------------



save_stat <- function(plt, ptp, bg = "#FFFFFF", width = 7, height = 5) {
  # svg
  svglite(ptp, bg = bg, width = width, height = height)
  print(plt)
  dev.off()
  
  # pdf
  ptp <- paste(substr(ptp, 1, nchar(ptp)-3), "pdf", sep = "")
  pdf(ptp, bg = bg, width = width, height = height)
  print(plt)
  dev.off()
  
  # png
  png(paste(substr(ptp, 1, nchar(ptp)-3), "png", sep = ""), bg = bg, 
      width = width, height = height, units = "in", res = 150)
  print(plt)
  dev.off()
}


CSI_calc <- function(df, logi) {
  leadtimes <- c(6, 12, 18, 24)
  days <- c(0, 1, 2)
  
  CSI <- matrix(data= NA, nrow = length(leadtimes), ncol = length(days))
  colnames(CSI) <- c("+0 day", "+1 day", "+2 day")
  rownames(CSI) <- leadtimes
  
  for (leadtime in leadtimes) {
    #leadtime <- 18
    for (day in days) {
      #day <- 2
      # yes observed, yes forecasted
      a <- sum((df[[leadtime]]$aldis_bin[logi]==1 & df[[leadtime]][[sprintf("litota_bin_%02d", leadtime+24*day)]][logi]==1))
      # no observed, yes forecasted
      b <- sum((df[[leadtime]]$aldis_bin[logi]==0 & df[[leadtime]][[sprintf("litota_bin_%02d", leadtime+24*day)]][logi]==1))
      # yes observed, no forecasted
      c <- sum((df[[leadtime]]$aldis_bin[logi]==1 & df[[leadtime]][[sprintf("litota_bin_%02d", leadtime+24*day)]][logi]==0))
      
      CSI[leadtime/6, (day+1)]  <- a / (a + b + c)
      
      rm(a, b, c)
    }
  }
  
  return(CSI)
}



TS_calc <- function(measurement, forecast, logi = TRUE) {
  
  # yes observed, yes forecasted
  a <- sum((measurement[logi]==1 & forecast[logi]==1))
  # no observed, yes forecasted
  b <- sum((measurement[logi]==0 & forecast[logi]==1))
  # yes observed, no forecasted
  c <- sum((measurement[logi]==1 & forecast[logi]==0))
  
  TS <- a / (a + b + c)
  
  rm(a, b, c)
  return(TS)
}


stats <- function(modelstats, k, measurments, predictions_bin, predictions) {
  
  modelstats <- rbind(modelstats, data.frame(
    k = k,
    TS = TS_calc(measurments, predictions_bin),
    MEAN = mean(predictions),
    RMSE = rmse(measurments, predictions), 
    AUC = auc(measurments, predictions), 
    BS = BrierScore(measurments, predictions)))
  
  return(modelstats)
}



timer <- function(funk) {
  start.time <- Sys.time()
  
  funk
  #sqoute(funk)
  
  end.time <- Sys.time()
  time_save <- end.time - start.time
  
  #cat(print(time_save), "\n")
  return(time_save)
}

# Init --------------------------------------------------------------------




ptd <- file.path("C:", "Data", "Uni", "Masterarbeit", "data")
ptp <- file.path("C:", "Data", "Uni", "Masterarbeit", "plots")


# Read in all merge_data.R files
leadtimes <- c(6, 12, 18, 24)

df <- list()

for (leadtime in leadtimes) {
  #leadtim <- 6
  fp <- file.path(ptd, "MERGED",
                  sprintf("EC_ALD_%02dh_to_%02dh.rds", (leadtime -6), leadtime))
  df[[leadtime]] <- readRDS(fp)
}

days <- seq(0,2)



# Simple forecast models --------------------------------------------------

indexa <- min(which(max(df[[6]]$time)==df[[6]]$time))
indexb <- length(df[[6]]$time)

# persistence
df[[6]]$aldis_bin_pers <- c(rep(0, 89*49), df[[6]]$aldis_bin[-c(indexa:indexb)])
df[[12]]$aldis_bin_pers <- c(rep(0, 89*49), df[[12]]$aldis_bin[-c(indexa:indexb)])
df[[18]]$aldis_bin_pers <- c(rep(0, 89*49), df[[18]]$aldis_bin[-c(indexa:indexb)])
df[[24]]$aldis_bin_pers <- c(rep(0, 89*49), df[[24]]$aldis_bin[-c(indexa:indexb)])

TS_pers <- c(
  TS_calc(df[[6]]$aldis_bin, df[[6]]$aldis_bin_pers),
  TS_calc(df[[12]]$aldis_bin, df[[12]]$aldis_bin_pers),
  TS_calc(df[[18]]$aldis_bin, df[[18]]$aldis_bin_pers),
  TS_calc(df[[24]]$aldis_bin, df[[24]]$aldis_bin_pers)
)

# persistence 2
df[[6]]$aldis_bin_pers2 <- c(rep(0, 2*89*49), df[[6]]$aldis_bin[-c((indexa-89*49):indexb)])
df[[12]]$aldis_bin_pers2 <- c(rep(0, 2*89*49), df[[12]]$aldis_bin[-c((indexa-89*49):indexb)])
df[[18]]$aldis_bin_pers2 <- c(rep(0, 2*89*49), df[[18]]$aldis_bin[-c((indexa-89*49):indexb)])
df[[24]]$aldis_bin_pers2 <- c(rep(0, 2*89*49), df[[24]]$aldis_bin[-c((indexa-89*49):indexb)])

TS_pers2 <- c(
  TS_calc(df[[6]]$aldis_bin, df[[6]]$aldis_bin_pers2),
  TS_calc(df[[12]]$aldis_bin, df[[12]]$aldis_bin_pers2),
  TS_calc(df[[18]]$aldis_bin, df[[18]]$aldis_bin_pers2),
  TS_calc(df[[24]]$aldis_bin, df[[24]]$aldis_bin_pers2)
)


# simple GAM


library("parallel")
nc <- detectCores()/2
nc <- 8
cl <- makeCluster(nc)


# GAM

# bam
#, discrete = TRUE, nthreads = 8
# 3.9 seconds
# 2.3 seconds prediction

#, cluster = cl nc <- 8
# 13 seconds
# 7.8 seconds prediction
# 8.5 seconds with no cluster prediction

# gam
# 40 seconds
# 34 seconds prediction
# 


# binomial model

# with cluster = cl
# 1.05 mins

for (i in leadtimes) {
  # i <- 6
  df[[i]]$yday <- as.POSIXlt(df[[i]]$time)$yday
}

lenge <- length(df[[i]]$aldis_bin)
#cv_vector <- sample(lenge)
#cv_vector_



#mydf <- data.frame("samples"=mydf[sample(1:nrow(20)),])
#mydf <- mydf %>% separate(samples,into = c("Root","Repeat"),
#                          remove = FALSE, sep = "_")

#Roots <- unique(mydf$Root)
#group1_number <- ceiling(0.9 * length(Roots)) 

#for(i in 1:10) {
#  Group1 <- sample(Roots, group1_number)
#  ColName <- paste0("FOLD",i)
#  mydf[[ColName]] <- ifelse(mydf$Root %in% Group1, "Train","Test")
#}

  
  
library("Metrics") # rmse auc
library("DescTools") # brier score

BAM <- list()
BAMstats <- data.frame()
#days <- 0

for (j in days) {
  for (i in leadtimes) {
    cat(i, i+24*j,"\n")
  }
}

gc()
# First leadtimes then days so stats dataframe is in the right order
for (j in days) {
  for (i in leadtimes) {
    # i <- 6
    # j <- 0
    
    pred_BAM <- list()
    
    #formel <- as.formula(sprintf("aldis_bin ~ s(height, k = 5, bs = 'cr') +
    #s(yday, k = 12, bs = 'cc') + litota_bin_%02d + s(longitude, bs = 'cr') +
    #                             s(latitude, bs = 'cr')", i+24*j))
    formel <- as.formula(sprintf("aldis_bin ~ s(height, by = litota_bin_%02d, k = 5, bs = 'cr') +
    s(yday, by = litota_bin_%02d, k = 12, bs = 'cc') + litota_bin_%02d +
    s(longitude, by = litota_bin_%02d, bs = 'cr') + s(latitude, by = litota_bin_%02d, bs = 'cr')",
                                 i+24*j, i+24*j, i+24*j, i+24*j, i+24*j))
    print(formel)
    
    t <- timer(
      #BAM[[i+24*j]] <- gam(formel, data = df[[i]], family = binomial) # bam(formel, data = df[[i]], cluster = cl, family = binomial) # , nthreads = 8)#method="fREML", cluster = cl)
      BAM[[i+24*j]] <- bam(formel, data = df[[i]], cluster = cl, family = binomial)
      )
    print(t)
    
    t <- timer(
      pred_BAM[[i+24*j]] <- predict(BAM[[i+24*j]], type = "response")#, type = "response") # , df[[6]] type = "response"
    )
    print(t)
    
    # rm(pred_BAM)
    # pred_BAM <- predict(BAM[[i+24*j]], type = "response")
    
    df[[i]][[sprintf("pred_BAM%02d_num_bin", i+24*j)]] <- pred_BAM[[i+24*j]] #bin_pred_BAMxx
    
    rm(pred_BAM)
    gc()
    
    
    # New binary approach with quantile
    a <- quantile(df[[i]][[sprintf("pred_BAM%02d_num_bin", i+24*j)]],
                  (lenge - sum(df[[i]]$aldis_bin))/lenge,
                  names = FALSE, type = 5)
    
    #sum(df[[i]][[sprintf("pred_BAM%02d_bin", i)]]>a)
    df[[i]][[sprintf("pred_BAM%02d_bin", i+24*j)]] <- NA#[1:lenge]
    df[[i]][[sprintf("pred_BAM%02d_bin", i+24*j)]][df[[i]][[sprintf("pred_BAM%02d_num_bin", i+24*j)]]>a] <- 1
    df[[i]][[sprintf("pred_BAM%02d_bin", i+24*j)]][df[[i]][[sprintf("pred_BAM%02d_num_bin", i+24*j)]]<=a] <- 0
    
    cat("",sum(df[[i]]$aldis_bin), "\n", sum(df[[i]][[sprintf("pred_BAM%02d_bin", i+24*j)]]), "\n")
    #cat(abs(sum(df[[i]]$aldis_bin)-sum(df[[i]][[sprintf("pred_BAM%02d_bin", i+24*j)]])))
    
    if(abs(sum(df[[i]]$aldis_bin)-sum(df[[i]][[sprintf("pred_BAM%02d_bin", i+24*j)]]))>10) {
      stop(sprintf("Sums of aldis and model have a difference above 10 on timestep %02d", i))}
    
    gc()
    
    BAMstats <- rbind(BAMstats, data.frame(
      leadtime <- i+24*j,
      TS = TS_calc(df[[i]]$aldis_bin, df[[i]][[sprintf("pred_BAM%02d_bin", i+24*j)]]),
      MEAN = mean(df[[i]][[sprintf("pred_BAM%02d_num_bin", i+24*j)]]),
      RMSE = rmse(df[[i]]$aldis_bin, df[[i]][[sprintf("pred_BAM%02d_num_bin", i+24*j)]]), 
      AUC = auc(df[[i]]$aldis_bin, df[[i]][[sprintf("pred_BAM%02d_num_bin", i+24*j)]]), 
      BS = BrierScore(BAM[[i+24*j]])))
    
    
    
    gc()
  }
  gc()
}

row.names(BAMstats) <- BAMstats$leadtime
#BAMstats <- round(BAMstats, 3)
gc()






#which(df[[i]][[sprintf("pred_BAM%02d_num_bin", i)]]==a)






CairoPNG(file = paste0(datapath, 'GAM_out/', savename, '.png'),
         width = 3000, height = 2000, res = 150)
par(mfrow=c(4,3))
plot(BAM[[6]], rug = TRUE, pages = 1)
dev.off()







gc()

#summary(df[[18]]$litota_bin_18)

for (i in leadtimes) {
  i <- 6
  #plot(BAM[[i]])
  plot.gam(BAM[[i]], all.terms = TRUE)#, all.terms = TRUE)
}

dev.off()


for (i in leadtimes) {
  print(summary(df[[i]][[sprintf("pred_BAM%02d_num_bin", i)]]))
}

# no type
#       Min.    1st Qu.     Median       Mean    3rd Qu.       Max. 
#-4.887e-03  5.159e-05  3.264e-03  7.635e-03  8.553e-03  2.328e-01 
#Min.    1st Qu.     Median       Mean    3rd Qu.       Max. 
#-0.0066927  0.0005487  0.0043843  0.0095823  0.0107408  0.1684540 
#Min.    1st Qu.     Median       Mean    3rd Qu.       Max. 
#-0.0146403  0.0005417  0.0111173  0.0336672  0.0412090  0.3464390 
#Min.    1st Qu.     Median       Mean    3rd Qu.       Max. 
#-0.0113655  0.0003583  0.0075318  0.0215283  0.0301833  0.3800044 


# type = response
#       Min.    1st Qu.     Median       Mean    3rd Qu.       Max. 
#-4.887e-03  5.159e-05  3.264e-03  7.635e-03  8.553e-03  2.328e-01 
#Min.    1st Qu.     Median       Mean    3rd Qu.       Max. 
#-0.0066927  0.0005487  0.0043843  0.0095823  0.0107408  0.1684540 
#Min.    1st Qu.     Median       Mean    3rd Qu.       Max. 
#-0.0146403  0.0005417  0.0111173  0.0336672  0.0412090  0.3464390 
#Min.    1st Qu.     Median       Mean    3rd Qu.       Max. 
#-0.0113655  0.0003583  0.0075318  0.0215283  0.0301833  0.3800044 



#sum(df[[24]][[sprintf("pred_BAM%02d_num_bin", 24)]]<0)/6371421
#[1] 0.234559




# BAMstats
#> round(BAMstats, 3)
#leadtime....i...24...j    TS  MEAN  RMSE   AUC    BS
#6                       6 0.136 0.008 0.084 0.871 0.007
#12                     12 0.100 0.010 0.094 0.865 0.009
#18                     18 0.208 0.034 0.166 0.888 0.027
#24                     24 0.187 0.022 0.137 0.873 0.019
#30                     30 0.130 0.008 0.084 0.866 0.007
#36                     36 0.098 0.010 0.095 0.861 0.009
#42                     42 0.198 0.034 0.167 0.882 0.028
#48                     48 0.164 0.022 0.138 0.868 0.019
#54                     54 0.124 0.008 0.084 0.863 0.007
#60                     60 0.093 0.010 0.095 0.859 0.009
#66                     66 0.187 0.034 0.168 0.878 0.028
#72                     72 0.158 0.022 0.138 0.867 0.019



#library("gamclass") # CVgam

#gamcv <- list()

#for (i in leadtimes) {
#  t <- timer(
#    gamcv[[i]] <- CVgam(formel, df[[i]], nfold = 5)
#  )
#  print(t) # 2.9 mins with nfold = 5
  
#}



#for (i in leadtimes) {
#  cat(i, gamcv[[i]]$cvscale, gamcv[[i]]$scale.gam, "\n",
#      summary(gamcv[[i]]$fitted), "\n")
#  
#}


#6 0.006966484 0.0069664 
#-0.004989948 5.262752e-05 0.00326403 0.00763464 0.008557166 0.2334395 
#12 0.008855168 0.008855072 
#-0.006795573 0.0005476833 0.004382784 0.009582311 0.01074156 0.1690282 
#18 0.02739652 0.02739621 
#-0.01483049 0.0005374376 0.01111563 0.03366696 0.04121671 0.3470096 
#24 0.01861003 0.01860978 
#-0.01180505 0.0003570108 0.007540363 0.02152851 0.03019908 0.3808091 







#glm() binomial
# 19 seconds
# 0.16 prediction

# Make a simple GLM model
# empty lists for model and prediction to calculate iterative

gc()

for (i in leadtimes) {
  # i <- 6
  df[[i]]$yday <- as.POSIXlt(df[[i]]$time)$yday
}



#library("boot")

#GLM <- list()
#glmcv <- list()
#GLMstats <- list()

library("mgcv")
library("parallel")
#library("doParallel")


gc()
rm(Model_alldata, asdf, nc, cl)
gc()


#set.seed(1)
df <- data.frame(measurements = ifelse(rnorm(6000000, mean = 0.5), 1, 0),
                 predictor1 = ifelse(rnorm(6000000, mean = 0.49)>=0.5,0 ,1),
                 predictor2 = ifelse(rnorm(6000000, mean = 0.51)>=0.5,0 ,1),
                 predictor3 = ifelse(rnorm(6000000, mean = 0.56)>=0.5,0 ,1),
                 predictor4 = ifelse(rnorm(6000000, mean = 0.45)>=0.5,0 ,1),
                 height = 1:6000000,
                 yday = rep(1:300, 20000)
                 )


#nc <- detectCores()/2
#nc <- 8
#cl <- makeCluster(nc)
gc()
rm(Model_alldata, asdf, nc, cl, df2, formel)
gc()




df2 <- df[[6]]
gc()

i <- 6
j <- 0
formel <- as.formula(sprintf("aldis_bin ~ s(height, by = litota_bin_%02d, k = 5, bs = 'cr') +
    s(yday, by = litota_bin_%02d, k = 12, bs = 'cc') + litota_bin_%02d +
    s(longitude, by = litota_bin_%02d, bs = 'cr') + s(latitude, by = litota_bin_%02d, bs = 'cr')",
                             i+24*j, i+24*j, i+24*j, i+24*j, i+24*j))
nc <- 8
cl <- makeCluster(nc)
timer(
# measurements ~
#predictor1 + predictor2 + predictor3 + predictor4 +
#  height + yday
Model_alldata <- bam(formel,
                     data = df2, cluster = cl, family = binomial) # cluster = cl
)


model_run2 <- function(df, nc) {
  
  i <- 6
  j <- 0
  formel <- as.formula(sprintf("aldis_bin ~ s(height, by = litota_bin_%02d, k = 5, bs = 'cr') +
    s(yday, by = litota_bin_%02d, k = 12, bs = 'cc') + litota_bin_%02d +
    s(longitude, by = litota_bin_%02d, bs = 'cr') + s(latitude, by = litota_bin_%02d, bs = 'cr')",
                               i+24*j, i+24*j, i+24*j, i+24*j, i+24*j))
  
  #nc <- 8
  cl <- makeCluster(nc)
  #registerDoParallel(cl)
  #timer(
  # measurements ~
  #predictor1 + predictor2 + predictor3 + predictor4 +
  #  height + yday
  Model_alldata <- bam(formel,
                       data = df, cluster = cl, family = binomial) # cluster = cl
  #)
  
  #stopCluster(cl)
  #timer(
  #Model_alldata <- gam(formel,
  #                     data = df2, family = binomial)
  #)
  
  return(Model_alldata)
}

timer(
asdf <- model_run2(df2, 8)
)

#system.time()

for (i in c(1:12)) {
  nc <- i
  cl <- makeCluster(nc)
  
  t <- timer(
    Model_alldata <- bam(formel,
                       data = df2, cluster = cl, family = binomial)
    
    #asdf <- model_run2(df2, i)
  )
  cat(i, "\n")
  print(t)
  rm(asdf, t)
}




# modell data not as list
# without function 6.6 to 10.5 GB and 46% CPU
# print(object.size(Model_alldata), standard = "legacy", units = "GB")
# 0.5 Gb
# within function 6.6 to 14 GB and 27% CPU
# print(object.size(asdf), standard = "legacy", units = "GB")
# 0.5 Gb
# within function time to compute about 2 times as long

# if 4 cores used then still 30% cpu and a bit less RAM

# Real data df[[6]] and formula
# Gam within function from 13 GB to 23 GB 16% CPU
# Many minutes more than 5
# Gam without function from 11.6 GB to 24 GB 17% CPU
# Many minutes more than 4
# BAM within function from 11.9 GB to 13.6 and 16% CPU cluster 1
# 2.78 minutes
# BAM within function from 11.9 GB to 19 and 31% CPU cluster 2
# 2.28 minutes
# BAM within function from 11.9 GB to 19 and 46% to 26 CPU cluster 3
# 2.11 minutes
# BAM without function from 12.3 GB to 13.9 GB and 15%  CPU cluster 1
# 2.87 minutes
# BAM without function from  GB to 17.2 GB and 33%  CPU cluster 2
# 2.13 minutes
# BAM without function from  GB to 18.5 GB and 43%  CPU cluster 3
# 1.57 minutes
# BAM without function from  GB to 18.5 GB and 50%  CPU cluster 4
# 1.34 minutes
# BAM without function from  GB to  GB and 67%  CPU cluster 5
# 1.14 minutes
# BAM without function from  GB to 20.5 GB and 80%  CPU cluster 6
# 1.07 minutes


#outside of function
# nc <- 1 1.48 mins
# nc <- 2 2.02 mins 2.28
# nc <- 3 1.53 mins 1.64
# nc <- 4 1.35 mins 1.33
# nc <- 5 1.17 mins 1.18
# nc <- 6 1.15 mins 1.14
# nc <- 7 1.33 mins 1.31
# nc <- 8 1.28 mins 1.18
# nc <- 9 1.18 mins
# nc <- 10 1.22 mins 1.18
# nc <- 11 1.53 mins
# nc <- 12 1.61 mins
# 
# inside of function
# 1 
#Time difference of 1.287169 mins about half of 2
#2 
#Time difference of 2.709782 mins 25%
#3 
#Time difference of 2.304626 mins 29%
#4 
#Time difference of 2.31147 mins  
#5 
#Time difference of 2.463837 mins
#6 
#Time difference of 2.673208 mins
#7 
#Time difference of 2.622607 mins
#8 
#Time difference of 2.617375 mins
#9 
#Time difference of 2.809055 mins
#10 
#Time difference of 2.985618 mins
#11 
#Time difference of 3.245157 mins
#12 
#Time difference of 3.494721 mins

# gam instead of bam
# without function from 6.3 to 10.8 GB and 13% CPU
# within function from 6.2 to 10 GB and 14% CPU
# similar time to compute



# model data as list
# without function 6.4 to 10.4 GB and 45% CPU
# print(object.size(Model_alldata), standard = "legacy", units = "GB")
# 0.5 Gb
# within function  6.5 to 13.2  GB and 27% CPU
# print(object.size(Model_alldata), standard = "legacy", units = "GB")
# 0.5 Gb






model_run <- function(df, K, FUN, cluster = cl, save = FALSE) { # , FUN, cluster = cl, save = FALSE)
  starttime <- Sys.time()
  
  fun_name <- deparse(substitute(FUN))
  n <- 0
  # K <- 7
  # fun_name <- "glm"
  # fun_name <- "bam"
  # save <- FALSE
  
  #if (fun_name == "glm") {cat("true glm", "\n")}
  
  if (fun_name == "bam") {GAMstats_alldata <- data.frame()}
  if (fun_name == "glm") {GLMstats_alldata <- data.frame()}
  Modelstats <- list()
  t <- list()
  
  for (i in leadtimes) {
    # i <- 6
    if (fun_name == "glm") {
      df[[i]]$ydaysin <- sin(2*pi*df[[i]]$yday/365)
      df[[i]]$ydaycos <- cos(2*pi*df[[i]]$yday/365)
      
      df[[i]]$ydaysin2 <- sin(2*2*pi*df[[i]]$yday/365)
      df[[i]]$ydaycos2 <- cos(2*2*pi*df[[i]]$yday/365)
    }
    
    
    for (j in days) {
      n <- n + 1
      # j <- 0
      # add emtpy data.frame
      Model_alldata <- list()
      #pred_Model <- list()
      
      # Make model with all data
      # Add new predictors of yday
      
      if (fun_name == "bam") {
        formel <- as.formula(sprintf("aldis_bin ~ s(height, by = litota_bin_%02d, k = 5, bs = 'cr') +
        s(yday, by = litota_bin_%02d, k = 12, bs = 'cc') + litota_bin_%02d +
        s(longitude, by = litota_bin_%02d, bs = 'cr') + s(latitude, by = litota_bin_%02d, bs = 'cr')",
                                     i+24*j, i+24*j, i+24*j, i+24*j, i+24*j))
        
        print(formel)
        
        cat("Modeling bam", "\n")
        # Make model with all data
        #Model_alldata[[i+24*j]] <- bam(formel, data = df[[i]], cluster = cl, family = binomial)
        t[["Model all data"]] <- timer(
          Model_alldata[[i+24*j]] <- bam(formel, data = df[[i]], cluster = cl, family = binomial) # cluster = cl,
          #BAM[[i+24*j]] <- bam(formel, data = df[[i]], cluster = cl, family = binomial)
        )
        print(t[["Model all data"]])
        
        Model_name <- "BAM"
        
      }
      
      if (fun_name == "glm") {
        #df[[i]]$ydaysin <- sin(2*pi*df[[i]]$yday/365)
        #df[[i]]$ydaycos <- cos(2*pi*df[[i]]$yday/365)
        
        #df[[i]]$ydaysin2 <- sin(2*2*pi*df[[i]]$yday/365)
        #df[[i]]$ydaycos2 <- cos(2*2*pi*df[[i]]$yday/365)
        
        formel <- as.formula(sprintf("aldis_bin ~ height + ydaysin + ydaycos + ydaysin2 + ydaycos2 +
                      litota_bin_%02d + longitude + latitude", i+24*j))
        print(formel)
        
        #formel <- 
        cat("Modeling", "\n")
        # Make model with all data
        t[["Model all data"]] <- timer(
          Model_alldata[[i+24*j]] <- glm(formel, data = df[[i]], family = binomial) # aldis_bin ~ height + ydaysin + ydaycos + ydaysin2 + ydaycos2 +
          #litota_bin_06 + longitude + latitude
        )
        print(t[["Model all data"]])
        
        Model_name <- "GLM"
      }
      
      cat("Predicting", "\n")
      t[["Pred all data"]] <- timer(
        pred_Model <- predict(Model_alldata[[i+24*j]], type = "response")#, type = "response") # , df[[6]] type = "response"
      )
      print(t[["Pred all data"]])
      
      df[[i]][[sprintf("pred_%s%02d_num_bin", Model_name, i+24*j)]] <- pred_Model
      
      cat("Making binary dataset", "\n")
      # New binary approach with quantile
      a <- quantile(pred_Model,
                    (lenge - sum(df[[i]]$aldis_bin))/lenge,
                    names = FALSE, type = 5)

      
      #sum(df[[i]][[sprintf("pred_BAM%02d_bin", i)]]>a)
      df[[i]][[sprintf("pred_%s%02d_bin", Model_name, i+24*j)]] <- NA #[1:lenge]
      df[[i]][[sprintf("pred_%s%02d_bin", Model_name, i+24*j)]] <- ifelse(pred_Model>a, 1, 0)
      
      cat("",sum(df[[i]]$aldis_bin), "\n", sum(df[[i]][[sprintf("pred_%s%02d_bin", Model_name, i+24*j)]]), "\n")
      #cat(abs(sum(df[[i]]$aldis_bin)-sum(df[[i]][[sprintf("pred_BAM%02d_bin", i+24*j)]])))
      
      #if(abs(sum(df[[i]]$aldis_bin)-sum(df[[i]][[sprintf("pred_%s%02d_bin", Model_name, i+24*j)]]))>10) {
      #  warning(sprintf("Sums of aldis and model have a difference above 10 on timestep %02d", i))}
      
      # function(modelstats, k, measurments, predictions_bin, predictions, model)
      cat("Calculating statistics", "\n")
      if (fun_name == "bam") {
        GAMstats_alldata <- stats(GAMstats_alldata, i+24*j, df[[i]]$aldis_bin, df[[i]][[sprintf("pred_%s%02d_bin", Model_name, i+24*j)]], pred_Model)}
      if (fun_name == "glm") {
        GLMstats_alldata <- stats(GLMstats_alldata, i+24*j, df[[i]]$aldis_bin, df[[i]][[sprintf("pred_%s%02d_bin", Model_name, i+24*j)]], pred_Model)}

      
      # Save model as .rds file
      if (save == TRUE) {
        cat("Saving: ", file.path(ptd, sprintf("Model_%s_leadtime_%02d.rds", Model_name, i+24*j)))
        t[["Save all data"]] <- timer(
        saveRDS(Model_alldata[[i+24*j]], file.path(ptd, sprintf("Model_%s_leadtime_%02d.rds", Model_name, i+24*j)))
        )
        print(t[["Save all data"]])
      }

      rm(a, pred_Model, Model_alldata)
      gc()
    
      
      
      Modelstats[[i+24*j]] <- data.frame()
      
      cat("Starting cross validation", "\n")
      for (k in 1:K) {
        #k <- 1
        
        Model <- list()
        pred_Model <- list()
        
        # shuffle data and make vector for K-fold seperation
        set.seed(1)
        cv_vector <- sample(lenge)
        fold_length <- lenge/K
        indices <- c((fold_length*(k-1)+1):(fold_length*(k)))
        train <- cv_vector[-indices]
        test <- cv_vector[indices]
        #cat("Indices", indices, "\n",
        #    "Train", train, "\n",
        #    "Test", test, "\n")
        
        # Make model with train data
        
        # Make prediction with test data
        
        # Calculate stats
        
        # Save model as .rds file
        
        # Remove model and clear cache for RAM usage
        
        if (fun_name == "bam") {
          cat("Modeling", "\n")
          # Make model with all data
          t[["Model"]] <- timer(
            Model[[i+24*j]] <- bam(formel, data = df[[i]][train,], cluster = cl, family = binomial) # cluster = cl,
            # bam(formel, data = df[[i]][train,], cluster = cl, family = binomial)
            # gam(formel, data = df[[i]][train,], family = binomial)
          )
          print(t[["Model"]])
          
          Model_name <- "BAM"
          
        }
        
        if (fun_name == "glm") {
          cat("Modeling", "\n")
          # Make model with all data
          t[["Model"]] <- timer(
            Model[[i+24*j]] <- glm(formel, data = df[[i]][train,], family = binomial)
          )
          print(t[["Model"]])
          
          Model_name <- "GLM"
        }
        
        cat("Predicting", "\n")
        t[["Pred"]] <- timer(
          pred_Model <- predict(Model[[i+24*j]], df[[i]][test,], type = "response")#, type = "response") # , df[[6]] type = "response"
        )
        print(t[["Pred"]])
        
        df[[i]][[sprintf("pred_%s%02d_num_bin", Model_name, i+24*j)]] <- pred_Model
        
        cat("Making binary dataset", "\n")
        # New binary approach with quantile
        a <- quantile(pred_Model,
                      (lenge - sum(df[[i]]$aldis_bin[test]))/lenge,
                      names = FALSE, type = 5)
        
        #sum(df[[i]][[sprintf("pred_BAM%02d_bin", i)]]>a)
        pred_Model_bin <- NA[1:length(test)]
        pred_Model_bin <- ifelse(pred_Model>a, 1, 0)
        #pred_Model_bin[pred_Model>a] <- 1
        #pred_Model_bin[pred_Model<=a] <- 0
        
        cat("",sum(df[[i]]$aldis_bin[test]), "\n", sum(pred_Model_bin), "\n")
        #cat(abs(sum(df[[i]]$aldis_bin)-sum(df[[i]][[sprintf("pred_BAM%02d_bin", i+24*j)]])))
        
        #if(abs(sum(df[[i]]$aldis_bin[test])-sum(pred_Model_bin))>10) {
        #  stop(sprintf("Sums of aldis and model have a difference above 10 on timestep %02d", i))}
        
        cat("Calculating statistics", "\n")
        Modelstats[[i+24*j]] <- stats(Modelstats[[i+24*j]], k, df[[i]]$aldis_bin[test], pred_Model_bin, pred_Model)
        
        rm(a, pred_Model_bin, pred_Model, Model)
        gc()
        
        n <- n + 1 
        #n <- (which(j == days)*which(i == leadtimes)+which(j == days)*which(i == leadtimes)*k)
        ratio <- n/(length(days)*length(leadtimes)+length(days)*length(leadtimes)*K)
        
        # as.numeric makes minutes and seconds to the same so estimation is wrong
        # when there are minutes
        endtime2 <- starttime +
          length(days)*length(leadtimes)*(
            as.numeric(t[["Model all data"]])+
              as.numeric(t[["Pred all data"]])+
              ifelse(save, as.numeric(t[["Save all data"]]), as.numeric(0))) +
          length(days)*length(leadtimes)*K*(
            as.numeric(t[["Model"]])+as.numeric(t[["Pred"]])+ as.numeric(2.7))
        
        endtime <- Sys.time() + (1-ratio) * (
          length(days)*length(leadtimes)*(
            as.numeric(t[["Model all data"]])+
              as.numeric(t[["Pred all data"]])+
              ifelse(save, as.numeric(t[["Save all data"]]), as.numeric(0))) +
            length(days)*length(leadtimes)*K*(
              as.numeric(t[["Model"]])+as.numeric(t[["Pred"]]))+ as.numeric(2.7))
        
        
        cat("###########################################################", "\n")
        cat(which(i == leadtimes), "out of", length(leadtimes), "leadtimes","\n")
        cat(which(j == days), "out of", length(days), "days", "\n")
        cat(k, "out of", K, "Kfolds", "\n")
        cat(round(ratio*100), "% done", "\n")
        cat("###########################################################", "\n")
        cat(" Estimated time of completion:","\n")
        attr(endtime, "tzone") <- "Europe/Paris"
        attr(endtime2, "tzone") <- "Europe/Paris"
        print(endtime2)
        print(endtime)
      }
      row.names(Modelstats[[i+24*j]]) <- Modelstats[[i+24*j]]$k
    }
  }
  
  if (fun_name == "bam") {
    row.names(GAMstats_alldata) <- GAMstats_alldata$k}
  if (fun_name == "glm") {
    row.names(GLMstats_alldata) <- GLMstats_alldata$k}
  
  #GAMallstats <- list(GAMstats_alldata = GAMstats_alldata, Modelstats = Modelstats)
  
  if (fun_name == "bam") {
    return(list(GAMstats_alldata = GAMstats_alldata, Modelstats = Modelstats))}
  if (fun_name == "glm") {
    return(list(GLMstats_alldata = GLMstats_alldata, Modelstats = Modelstats))}
  
  
}







K <- 7

gc()
# GAMallstats <- model_run(df, K, save = FALSE)

allstatsGAM <- model_run(df, K, bam, cluster = cl, save = FALSE)
saveRDS(allstatsGAMallstats, file.path(ptd, "allstatsGAM.rds"))

gc()
allstatsGLMallstats <- model_run(df, K, glm, save = FALSE)
saveRDS(allstatsGLM, file.path(ptd, "allstatsGSM.rds"))

#allstatsGLM <- readRDS(file.path(ptd, "GSMallstats.rds"))
#allstatsGLM <- list(GLMstats_alldata = GLMallstats[[1]], Modelstats = GLMallstats[[2]])

GLMMittel <- data.frame()
GAMMittel <- data.frame()
rownames <- c()
for (j in days) {
  for (i in leadtimes) {
    cat(i+24*j, "\n")
    rownames <- c(rownames, i+24*j)
    GLMMittel <- rbind(GLMMittel, data.frame(as.list(colMeans(GLMallstats[["Modelstats"]][[i+24*j]]))))
    GAMMittel <- rbind(GAMMittel, data.frame(as.list(colMeans(GAMallstats[["Modelstats"]][[i+24*j]]))))
    
    #Mittel[[i+24*j]] <- colMeans(GLMallstats[["Modelstats"]][[i+24*j]])
    
  }
}
row.names(GLMMittel) <- rownames
row.names(GAMMittel) <- rownames





#lenge <- 9
#K <- 3

for (j in days) {
  for (i in leadtimes) {
    # add emtpy data.frame
    
    # Add new predictors of yday
    
    # Make model with all data
    
    # Save model as .rds file
    
    for (k in 1:K) {
      #k <- 1
      #k <- K
      
      # shuffle data and make vector for K-fold seperation
      set.seed(1)
      cv_vector <- sample(lenge)
      fold_length <- lenge/K
      indices <- c((fold_length*(k-1)+1):(fold_length*(k)))
      train <- cv_vector[-indices]
      test <- cv_vector[indices]
      cat("Indices", indices, "\n",
          "Train", train, "\n",
          "Test", test, "\n")
      
      # Make model with train data
      
      # Make prediction with test data
      
      # Calculate stats
      
      # Save model as .rds file
      
      # Remove model and clear cache for RAM usage
      
    }
    
    
  }
}



for (j in days) {
  for (i in leadtimes) {
    # i <- 6
    GLMstats[[i+24*j]] <- data.frame()
    pred_GLM <- list()
    
    df[[i]]$ydaysin <- sin(2*pi*df[[i]]$yday/365)
    df[[i]]$ydaycos <- cos(2*pi*df[[i]]$yday/365)
    
    df[[i]]$ydaysin2 <- sin(2*2*pi*df[[i]]$yday/365)
    df[[i]]$ydaycos2 <- cos(2*2*pi*df[[i]]$yday/365)
    
    formel <- as.formula(sprintf("aldis_bin ~ height + ydaysin + ydaycos + ydaysin2 + ydaycos2 +
                      litota_bin_%02d + longitude + latitude", i+24*j))
    print(formel)
    
    t <- timer(
      GLM[[i+24*j]] <- glm(formel, data = df[[i]], family = binomial)
    )
    print(t) # 24 seconds
    t <- timer(
      pred_GLM[[i+24*j]] <- predict(GLM[[i+24*j]], type = "response")
    )
    print(t) # 0 seconds
    #pred_GLM06[pred_GLM06<0] <- 0
    df[[i]][[sprintf("pred_GLM%02d_num_bin", i+24*j)]] <- pred_GLM[[i+24*j]]
    
    t <- timer(
      glmcv[[i+24*j]] <- cv.glm(df[[i]], GLM[[i+24*j]], K = 10)
    )
    print(t) # 3.7 mins K = 10
    
    rm(pred_GLM)
    gc()
    
    # Make actual binary data for TS
    a <- quantile(df[[i]][[sprintf("pred_GLM%02d_num_bin", i+24*j)]],
                  (lenge - sum(df[[i]]$aldis_bin))/lenge,
                  names = FALSE, type = 5)
    
    #sum(df[[i]][[sprintf("pred_GLM%02d_bin", i)]]>a)
    df[[i]][[sprintf("pred_GLM%02d_bin", i+24*j)]] <- NA#[1:lenge]
    df[[i]][[sprintf("pred_GLM%02d_bin", i+24*j)]][df[[i]][[sprintf("pred_GLM%02d_num_bin", i+24*j)]]>a] <- 1
    df[[i]][[sprintf("pred_GLM%02d_bin", i+24*j)]][df[[i]][[sprintf("pred_GLM%02d_num_bin", i+24*j)]]<=a] <- 0
    
    
    cat("",sum(df[[i]]$aldis_bin), "\n", sum(df[[i]][[sprintf("pred_GLM%02d_bin", i+24*j)]]), "\n")
    #cat(abs(sum(df[[i]]$aldis_bin)-sum(df[[i]][[sprintf("pred_GLM%02d_bin", i+24*j)]])))
    
    if(abs(sum(df[[i]]$aldis_bin)-sum(df[[i]][[sprintf("pred_GLM%02d_bin", i+24*j)]]))>10) {
      stop(sprintf("Sums of aldis and model have a difference above 10 on timestep %02d", i+24*j))}
    
    GLMstats[[i+24*j]] <- stats(modelstats, k, measurments, predictions, model)
    
    
    
  }
  gc()
}

row.names(GLMstats) <- GLMstats$k
#GLMstats <- round(GLMstats, 3)
gc()

# With no pagefile stopped at leadtime 54. last glmcv took 5.17 mins
# Same when with RAM at 6000 and such
# print(object.size(GLM), units = "MB", standard = "SI") # 48 GB
# print(object.size(df), units = "MB", standard = "SI")
# 5657.8 MB
# print(object.size(glmcv), units = "KB", standard = "SI")
# 39.7 kB

#> GLMstats
#rmse   auc    bs
#1 0.084 0.865 0.007
#2 0.094 0.859 0.009
#3 0.166 0.885 0.028
#4 0.137 0.871 0.019

# round(GLMstats, 3)
#leadtime    TS  MEAN  RMSE   AUC    BS
#1         6 0.129 0.008 0.084 0.865 0.007
#2         6 0.129 0.008 0.084 0.865 0.007
#3        12 0.095 0.010 0.094 0.859 0.009
#4        18 0.203 0.034 0.166 0.885 0.028
#5        24 0.185 0.022 0.137 0.871 0.019
#6        30 0.128 0.008 0.084 0.860 0.007
#7        36 0.096 0.010 0.095 0.855 0.009
#8        42 0.194 0.034 0.167 0.880 0.028
#9        48 0.162 0.022 0.138 0.866 0.019
#10       54 0.121 0.008 0.084 0.857 0.007
#11       60 0.089 0.010 0.095 0.851 0.009
#12       66 0.184 0.034 0.168 0.875 0.028
#13       72 0.155 0.022 0.138 0.865 0.019


for (i in leadtimes) {
  print(summary(df[[i]][[sprintf("pred_GLM%02d_bin", i)]]))
}




for (i in leadtimes) {
  cat(i, glmcv[[i]]$delta, "\n")
}

#[1] 0.007014694 0.007014684
#[1] 0.008893848 0.008893842
#[1] 0.02751487 0.02751485
#[1] 0.01868196 0.01868196

#glmcv <- cv.glm(df[[18]], GLM[[18]], K = 10) # K = 5

# für 24
# glmcv
#$call
#cv.glm(data = df[[24]], glmfit = GLM[[24]], K = 10)

#$K
#[1] 10

#$delta
#[1] 0.01868203 0.01868202





# Binary plot maps with models --------------------------------------------

# Aggregate ALDIS and ECMWF
summariser <- function(x) {
  #x <- df[[6]]
  # I think excluding longitude latitude is needed because one group by lon lat
  collogi <- colnames(x)[-which(colnames(x)=="longitude" | colnames(x)=="latitude")]
  # collogi[excl]
  # collogi[predic]
  # collogi[predic & !excl]
  # collogi[!predic & !excl]
  predic_abs <- grepl("abs", collogi, fixed = TRUE)# & !grepl("bin", collogi, fixed = TRUE)
  predic_bin <- grepl("bin", collogi, fixed = TRUE)
  #asdf <- x[,predic1]
  #predic2 <- grepl("abs", collogi, fixed = TRUE) & !grepl("bin", collogi, fixed = TRUE)
  #collogi[]
  excl <- collogi %in% c("time", "year", "season", "month", "day", "hour",
                         "longitude", "latitude", "area", "height", "yday",
                         "ydaysin","ydaycos","ydaysin2","ydaycos2")
  
  dat1 <- x %>%
    group_by(longitude, latitude) %>%
    summarise_if(.predicate =  (!predic_abs & !predic_bin) & !excl, .funs = mean)
  
  dat2 <- x %>%
    group_by(longitude, latitude) %>%
    summarise_if(.predicate =  (predic_abs | predic_bin) & !excl, .funs = sum)
  
  dat <- inner_join(dat1, dat2, by = c("longitude", "latitude"))
  dat <- dat[, c("longitude", "latitude", collogi[!excl])]
  dat <- arrange(dat, longitude, latitude)
  rm(dat1, dat2)
  return(dat)
}

dat <- list()

for (i in leadtimes) {
  # dat[[6]] <- summariser(df[[6]])
  dat[[i]] <- summariser(df[[i]])
}

# SRTM load
r <- srtm_map(ptd)


set_relief <- list(
  geom_shadow(data = r,
              aes(x = x, y = y, z = layer), sun.angle = 60, alpha = 0.3, range = c(0, 1))
)

timesteps <- 4*365+1

for (i in leadtimes) {
  #i <- 6
# x <- dat[[6]]
x <- dat[[i]]

# Read in polygon shape of countries for better orientation
eu <- file.path(ptd, "shp_files", "CNTR_RG_01M_2020_4326_no_FR",
                "CNTR_RG_01M_2020_4326-polygon.shp")
eu <- st_read(eu, quiet = TRUE)
eu <- st_geometry(eu)
sf_use_s2(FALSE)
#st_crs(eu) <- 4326


# Title of the legend
legend_title <- quote("flashes "*"(10 km)"^-2*" day"^-1)

# Several settings for the plots
#sep <- 0 # Thickness of gridline #0.03 #.03
rnd_sum <- 0
text_size <- 17 #15 17
color_bg <- "#FFFFFF" #"transparent" # #  "#FFFFFF" # "gray50"
#color_grid <- NA # Gridline color #"gray50" # The lower the number the darker
color_border <- "black"#"gray70"
color_border_diff <- "gray30"
color_na_value <- "orange"
color_grid_breaks <- "gray30"
color_grid_breaks_diff <- "gray70"
height_legend <- 15/(length(6)-1)*7 # original used to be just 15 but then changed quants to just length 7 instead of 8
width_border <- .5
plot_margin_top <- 2
plot_margin_right <- 4.5
raster_hjust = 1/2 # d_long <- 0.05
raster_vjust = 1/2 # d_lat <- -0.05
#set_axis_title <- 0.77
set_delta_x <- +0.9
set_delta_y <- +.05
set_yy <- c(49.75, 50.3) + set_delta_y
set_sum_xxyy <- c(15.7, 15.7, set_yy) # xmin, xmax, ymin, ymax
set_sum_unit <- quote("day"^-1)
set_leadtime_xxyy1 <- c(10.3 + set_delta_x, 11.3 + set_delta_x, set_yy)
set_leadtime_xxyy1_diff <- c(10.6 + set_delta_x, 11.6 + set_delta_x, set_yy)
scale_breaks_x <- c(min(x$longitude), seq(9,16,1), max(x$longitude))
scale_breaks_y <- c(min(x$latitude), seq(46,49,1), max(x$latitude))
scale_limits_x <- c(min(x$longitude) - .05, max(x$longitude) + .05)
scale_limits_y <- c(min(x$latitude) - .05 - 10^-12, max(x$latitude) + .05 + 10^-12) # - 10^-12

eu <- st_crop(eu, c(xmin = scale_limits_x[1], xmax = scale_limits_x[2],
                    ymin = scale_limits_y[1], ymax = scale_limits_y[2]))


#col <- c("#FFFFFF", sequential_hcl(5, palette = "Purples 2", power = 0.6, rev = TRUE)[2:5])

col <- diverging_hcl(n = 9, h = c(245, 125), c = c(30, 80), l = c(30, 100), power = c(1.3, 1.3))
col <- col[c(5:1, 7, 9)] # technically here would only need col[c(5:1, 7)] when quants is 7 long
#show_col(col)


breaks <- c(0, 10^-6, quantile(c(x$aldis_bin),
                                 #x[[sprintf("litota_bin_%02d", i)]],
                                 #x[[sprintf("pred_BAM%02d_num_bin", i)]]),
                          probs = c(0.25, 0.5, 0.75, 1), names = FALSE, type = 5))

breaks <- c(breaks, breaks[length(breaks)] + breaks[length(breaks)]-breaks[length(breaks)-1])
breaks <- breaks/timesteps

# Presets for plots


set_bin_sf <- list(binned_scale(aesthetics = "fill", scale_name = "stepsn",
                                palette = function(x) col, name = "%",
                                breaks = breaks[-c(1,length(breaks))],
                                limits = c(breaks[1], breaks[length(breaks)]),
                                show.limits = TRUE, guide = "colorsteps",
                                # labels function gets called two times because of show.limits = TRUE
                                labels = ~decimal.align(format(round(.x*100, 1), nsmall = 1), ndec = 1),# ~ lab(.x, quants, breaks),
                                na.value = color_na_value),
                   geom_sf(data = eu, fill = NA, color = color_border,
                           linewidth = width_border))

set_scale <- list(scale_x_continuous(labels = ~ format(round(.x, 1)),
                                     name = "",
                                     breaks = scale_breaks_x,
                                     limits = scale_limits_x, expand = c(0, 0)),
                  scale_y_continuous(labels = ~ format(round(.x, 1)),
                                     name = "",
                                     breaks = scale_breaks_y,
                                     limits = scale_limits_y, expand = c(0, 0)))

set <- list(theme(legend.position = "right",
                  plot.margin = grid::unit(c(0, 0, 0, 0), "mm"),
                  text = element_text(size = text_size, color = "black"),
                  panel.background = element_rect(fill = "transparent",
                                                  color = NA_character_),
                  panel.ontop = TRUE,
                  
                  panel.grid.major = element_line(color = color_grid_breaks),
                  panel.border = element_rect(colour = color_grid_breaks,
                                              fill = NA, linewidth = 0.5),
                  #panel.border = element_rect(fill = "transparent",
                  #                            colour = NA_character_),
                  
                  panel.grid.minor = element_blank(), # get rid of minor grid
                  axis.text = element_text(color = "black"),
                  #axis.title.x = element_text(hjust = set_axis_title)
                  plot.background = element_rect(fill = "transparent",
                                                 colour = NA_character_), # necessary to avoid drawing plot outline
                  legend.background = element_rect(fill = "transparent",
                                                   colour = NA_character_),
                  legend.box.background = element_rect(fill = "transparent",
                                                       colour = NA_character_)
))



# plots
A <- ggplot(data = x) +
  geom_raster(aes(x = longitude, y = latitude, fill = aldis_bin/timesteps),
              hjust = raster_hjust, vjust = raster_vjust) +
  #geom_tile(aes(x = longitude, y = latitude, fill = aldis_quant), colour = NA) + #height = 1.01, width = 1.01 linewidth = 0
  set_relief +
  #geom_shadow(data = r,
  #            aes(x = x, y = y, z = layer), sun.angle = 60, alpha = 0.3, range = c(0, 1)) +
  set_bin_sf +
  set +
  set_scale# +
  #set_sum_plots_A

#A
# 
E <- ggplot(data = x) +
  geom_raster(aes(x = longitude, y = latitude, fill = x[[sprintf("litota_bin_%02d", i)]]/timesteps),
              hjust = raster_hjust, vjust = raster_vjust) +
  #geom_tile(aes(x = longitude, y = latitude, fill = aldis_quant), colour = NA) + #height = 1.01, width = 1.01 linewidth = 0
  set_relief +
  set_bin_sf +
  set +
  set_scale

G <- ggplot(data = x) +
  geom_raster(aes(x = longitude, y = latitude, fill = x[[sprintf("pred_BAM%02d_num_bin", i)]]/timesteps),
              hjust = raster_hjust, vjust = raster_vjust) +
  #geom_tile(aes(x = longitude, y = latitude, fill = aldis_quant), colour = NA) + #height = 1.01, width = 1.01 linewidth = 0
  set_relief +
  set_bin_sf +
  set +
  list(
    scale_x_continuous(labels = ~ format(round(.x, 1)),
                       name = "Longitude (°E)",
                       breaks = scale_breaks_x,
                       limits = scale_limits_x, expand = c(0, 0)),
    scale_y_continuous(labels = ~ format(round(.x, 1)),
                       name = "Latitude (°N)",
                       breaks = scale_breaks_y,
                       limits = scale_limits_y, expand = c(0, 0))
  )

GL <- ggplot(data = x) +
  geom_raster(aes(x = longitude, y = latitude, fill = x[[sprintf("pred_GLM%02d_num_bin", i)]]/timesteps),
              hjust = raster_hjust, vjust = raster_vjust) +
  #geom_tile(aes(x = longitude, y = latitude, fill = aldis_quant), colour = NA) + #height = 1.01, width = 1.01 linewidth = 0
  set_relief +
  set_bin_sf +
  set +
  set_scale

empty_plot <- as_ggplot(gtable(unit(1,"mm"), unit(1,"mm")))


leg <- as_ggplot(get_legend(A))
leg <- ggarrange(empty_plot, leg,
                 nrow = 1, ncol = 2,
                 widths = c(0.15, 1))


plot_heights <- c(0.080, 1, 1)
plot_width <- 7#3.7 #4.9 3.4
label_x_indent <- c(rep(c(0,0,0),3)) #0.11 0.035 0.022
label_y_indent <- 1.02

AE <- ggarrange(empty_plot, empty_plot, empty_plot, empty_plot,
                A, leg, E, empty_plot, # as_ggplot(leg_pdf_plot), pdf_plot # empty_plot, empty_plot
                G, empty_plot, GL, empty_plot,
                labels = c("", "", "", "",
                           "ALDIS", "", "ECMWF +0 day", "",
                           "GAM +0 day", "", "GLM +0 day", ""),
                font.label = list(size = text_size, color = "black",
                                  face = "bold", family = NULL),
                nrow = 3, ncol = 4,
                heights = plot_heights,
                widths = c(plot_width, 1, plot_width, 0.2), legend = "none",
                label.x = label_x_indent, label.y = label_y_indent,
                hjust = 0, vjust = 0#, font.label = list(size = text_size)
) #+
#theme(plot.margin = margin(0,0,0,0, "mm"))


# Add title to figure
AE <- annotate_figure(AE, top = text_grob(sprintf("Average probability of at least one lightning per IFS grid cell from %02dh to %02dh", i - 6, i), color = "black",
                                          face = "bold", size = text_size))


# Save the plot
save_stat(AE, file.path(ptp, sprintf("Bin_A_E_G_G_Le_num_bin_2019_2022_%02dh_to_%02dh.svg", i-6, i)), width = 12, height = 9.5, bg = color_bg)

}

gc()


# CSI in 3 height categories 0 500 1200 -----------------------------------




# CSI TS critical success index threat score

CSI <- CSI_calc(df, TRUE)

CSI_percent_rounded <- round(CSI*100)

# Average each day
mean(CSI[,1])
mean(CSI[,2])
mean(CSI[,3])

# Average each time of day
mean(CSI[1,])
mean(CSI[2,])
mean(CSI[3,])
mean(CSI[4,])

logical_500 <- df[[6]]$height<=500
logical_500_1200 <- df[[6]]$height>500 & df[[6]]$height<=1200
logical_1200 <- df[[6]]$height>1200

# CSI for <500 m

CSI_500 <- CSI_calc(df, logical_500)

CSI_500_rounded <- round(CSI_500*100)


# CSI for 500 to 1200 m

CSI_500_1200 <- CSI_calc(df, logical_500_1200)

CSI_500_1200_rounded <- round(CSI_500_1200*100)


# CSI for >1200 m

CSI_1200 <- CSI_calc(df, logical_1200)

CSI_1200_rounded <- round(CSI_1200*100)



round(CSI_500/CSI*100)
round(CSI_500_1200/CSI*100)
round(CSI_1200/CSI*100)


CSI_500_rel <- CSI_500/CSI*100
CSI_500_1200_rel <- CSI_500_1200/CSI*100
CSI_1200_rel <- CSI_1200/CSI*100



lw <- 0.7
al <- 1
colr <- hue_pal()(4)
text_size <- 17


CSI_df <- data.frame(
  expand.grid(leadtimes = leadtimes,
              days = c("+0 day", "+1 day", "+2 day", "persistence +0 day", "persistence +1 day", "BAM +0 day")),#, "GLM +0 day")),
  CSI = c(CSI, TS_pers, TS_pers2, BAMstats$TS))#, GLMstats$TS))#, TS_BAM[[6]], TS_BAM[[12]], TS_BAM[[18]], TS_BAM[[24]]))  # leadtimes = rep(leadtimes, 3), days = rep(c("Day 0", "Day 1", "Day 2"), 4)

CSI_plot <- ggplot(data = CSI_df, aes(x = leadtimes, y = CSI, color = days)) +
  geom_line(linewidth = lw, alpha = al) +
  scale_color_manual(name = "",
                     #breaks = c("ya", "y1", "y2", "y3"),
                     values = c("+0 day" = colr[2],
                                "+1 day" = colr[3],
                                "+2 day" = colr[4],
                                "persistence +0 day" = colr[1],
                                "persistence +1 day" = "pink",
                                "BAM +0 day" = "darkgreen"#,
                                #"GLM +0 day" = "green"
                                )) +
  scale_x_continuous(name = "Time of day (UTC)",
                     breaks = c(6, 12, 18, 24),
                     labels = ~ sprintf("%02d to %02d", .x - 6, .x),
                     limits = c(6, 24),
                     expand = c(0, 0) ) +
  scale_y_continuous(name = "Threat score",
                     position = "left",
                     breaks = seq(0, max(CSI)+0.02, 0.04),
                     minor_breaks = c(0.26), #seq(0, max(CSI)+0.02, 0.02),
                     limits = c(0, max(seq(0, max(CSI)+0.02, 0.02))), # max(CSI)
                     expand = c(0, 0) ) +
  labs(title = "Threat score for all 12 leadtimes") +
  theme(legend.position = "right",
        plot.margin = grid::unit(c(0, 0, 0, 0), "mm"),
        text = element_text(size = text_size, color = "black"),
        #plot.background = element_rect(fill = "transparent",
        #                               colour = NA_character_),
        panel.background = element_rect(fill = "transparent",
                                        colour = NA_character_),
        axis.text = element_text(color = "black"),
        #panel.border = element_rect(colour = NA_character_,
        #                            fill = NA, linewidth = 0.5),
        panel.grid.major = element_line(linewidth = 0.5, color = "gray90"),
        panel.grid.minor.y = element_line(linewidth = 0.5, color = "gray90"),
        panel.grid.minor.x = element_line(color = NA_character_)
  )

#CSI_plot

save_stat(CSI_plot, file.path(ptp, "TS_quantile_binary_with_Le.svg"), width = 7)



CSI_rel_max <- max(c(CSI_500_rel, CSI_500_1200_rel, CSI_1200_rel))
CSI_rel_min <- min(c(CSI_500_rel, CSI_500_1200_rel, CSI_1200_rel))

CSI_plot_rel <- ggplot(data = NULL, aes(x = leadtimes)) +
  geom_line(aes(y = CSI_500_rel[,1],
                color = "500 m +0 day"), linewidth = lw, alpha = al) +
  geom_line(aes(y = CSI_500_rel[,2],
                color = "500 m +1 day"), linewidth = lw, alpha = al) +
  geom_line(aes(y = CSI_500_rel[,3],
                color = "500 m +2 day"), linewidth = lw, alpha = al) +
  geom_line(aes(y = CSI_500_1200_rel[,1],
                color = "500 m to 1200 m +0 day"), linewidth = lw, alpha = al, linetype = "dotted") +
  geom_line(aes(y = CSI_500_1200_rel[,2],
                color = "500 m to 1200 m +1 day"), linewidth = lw, alpha = al, linetype = "dotted") +
  geom_line(aes(y = CSI_500_1200_rel[,3],
                color = "500 m to 1200 m +2 day"), linewidth = lw, alpha = al, linetype = "dotted") +
  geom_line(aes(y = CSI_1200_rel[,1],
                color = "1200 m +0 day"), linewidth = lw, alpha = al, linetype = "dashed") +
  geom_line(aes(y = CSI_1200_rel[,2],
                color = "1200 m +1 day"), linewidth = lw, alpha = al, linetype = "dashed") +
  geom_line(aes(y = CSI_1200_rel[,3],
                color = "1200 m +2 day"), linewidth = lw, alpha = al, linetype = "dashed") +
  scale_color_manual(name = "",
                     breaks = c("500 m +0 day",
                                "500 m +1 day",
                                "500 m +2 day",
                                "500 m to 1200 m +0 day",
                                "500 m to 1200 m +1 day",
                                "500 m to 1200 m +2 day",
                                "1200 m +0 day",
                                "1200 m +1 day",
                                "1200 m +2 day"),
                     values = c("500 m +0 day" = colr[2],
                                "500 m +1 day" = colr[3],
                                "500 m +2 day" = colr[4],
                                "500 m to 1200 m +0 day" = colr[2],
                                "500 m to 1200 m +1 day" = colr[3],
                                "500 m to 1200 m +2 day" = colr[4],
                                "1200 m +0 day" = colr[2],
                                "1200 m +1 day" = colr[3],
                                "1200 m +2 day" = colr[4])) +
  scale_x_continuous(name = "Time of day (h)",
                     breaks = c(6, 12, 18, 24),
                     limits = c(6, 24),
                     expand = c(0, 0) ) +
  scale_y_continuous(name = "TS of layer / TS (%)",
                     position = "left",
                     breaks = seq(0, CSI_rel_max+5, 10),
                     minor_breaks = seq(0, CSI_rel_max+5, 5),
                     limits = c(floor((CSI_rel_min-2)/5)*5, ceiling((CSI_rel_max+2)/5)*5),
                     expand = c(0, 0) ) +
  theme(legend.position = "right",
        plot.margin = grid::unit(c(3, 0, 0, 0), "mm"),
        text = element_text(size = text_size, color = "black"),
        #plot.background = element_rect(fill = "transparent",
        #                               colour = NA_character_),
        panel.background = element_rect(fill = "transparent",
                                        colour = NA_character_),
        axis.text = element_text(color = "black"),
        panel.border = element_rect(colour = NA_character_,
                                    fill = NA, linewidth = 0.5),
        panel.grid.major = element_line(linewidth = 0.5, color = "gray90"),
        panel.grid.minor.y = element_line(linewidth = 0.5, color = "gray90")
  )

#CSI_plot_rel

save_stat(CSI_plot_rel, file.path(ptp, "TS_rel.svg"), width = 8)




# CSI in layers 100 -------------------------------------------------------


logical_list <- cut(df[[6]]$height,
                    seq(0, ceiling(max(df[[6]]$height)/100)*100, 100),
                    seq(100, ceiling(max(df[[6]]$height)/100)*100, 100),
                    include.lowest = TRUE, right = TRUE)

#CSI_100 <- CSI_calc(df, logical_list == 100)

CSI_layers <- list()
layers <- seq(100, ceiling(max(df[[6]]$height)/100)*100, 100)

for (layer in layers) {
  CSI_layers[[layer]] <- CSI_calc(df, logical_list == layer)
}


TS_pers_layers <- list()
emptyvector <- c()


for (layer in layers) {
  TS_pers_layers[[6]] <- list()
  TS_pers_layers[[6]][[layer]] <- TS_calc(df[[6]]$aldis_bin, df[[6]]$aldis_bin_pers, logi = logical_list == layer)
  TS_pers_layers[[12]] <- list()
  TS_pers_layers[[12]][[layer]] <- TS_calc(df[[12]]$aldis_bin, df[[12]]$aldis_bin_pers, logi = logical_list == layer)
  TS_pers_layers[[18]] <- list()
  TS_pers_layers[[18]][[layer]] <- TS_calc(df[[18]]$aldis_bin, df[[18]]$aldis_bin_pers, logi = logical_list == layer)
  TS_pers_layers[[24]] <- list()
  TS_pers_layers[[24]][[layer]] <- TS_calc(df[[24]]$aldis_bin, df[[24]]$aldis_bin_pers, logi = logical_list == layer)
}



# Layer percent plot
layer_percent <- c()
for (i in seq(1, length(layers), 1)) {
  layer_percent <- append(layer_percent, sum(layers[i]==logical_list)/length(logical_list)*100)
}

# number of cells
layer_percent*1461*89*49/100/1461




CSI_calc_df_empty <- data.frame(expand.grid(days = c("+0 day", "+1 day", "+2 day"), layers = layers, CSI = NA))

CSI_calc_list <- list()



for (leadtime in leadtimes) {
  #leadtime <- 6
  CSI_calc_list[[leadtime]] <- CSI_calc_df_empty
  for (day in days) {
    #day <- 0
    #CSI_layers_vec <- c()
    for (layer in layers) {
      #layer <- 100
      index <- which(CSI_calc_df_empty$days == sprintf("+%d day", day) & CSI_calc_df_empty$layers == layer)
      #CSI_calc_df$CSI[index] <- CSI_layers[[layer]][leadtime/6, day+1]
      
      CSI_calc_list[[leadtime]]$CSI[index] <-  CSI_layers[[layer]][leadtime/6, day+1]
      
    }
    
  }
}



CSI_max <- max(c(CSI_calc_list[[6]]$CSI, CSI_calc_list[[12]]$CSI, CSI_calc_list[[18]]$CSI, CSI_calc_list[[24]]$CSI))


lw <- 0.7
al <- 1
colr <- hue_pal()(4)
text_size <- 17

CSI_calc_plot <- list()

for (leadtime in leadtimes) {
  CSI_calc_plot[[leadtime]] <- ggplot(data = CSI_calc_list[[leadtime]], aes(x = layers, y = CSI, color = days)) +
    #geom_line(linewidth = lw, alpha = al) +
    geom_point(alpha = al) +
    scale_color_manual(name = "",
                       #breaks = c("ya", "y1", "y2", "y3"),
                       values = c("+0 day" = colr[2],
                                  "+1 day" = colr[3],
                                  "+2 day" = colr[4])) +
    {if (leadtime==24) {
      list(scale_x_continuous(name = "Layer (m MSL)",
                              breaks = c(seq(0, 2900, 500), 2900),
                              #minor_breaks = layers,
                              limits = c(0, layers[length(layers)]),
                              expand = c(0, 0) ),
           scale_y_continuous(name = "Threat score",
                              position = "left",
                              breaks = seq(0, CSI_max+0.02, 0.04),
                              #minor_breaks = seq(0, CSI_max+0.02, 0.02),
                              limits = c(0, max(seq(0, CSI_max+0.02, 0.02))),
                              expand = c(0, 0) ))
    }
      else {
        list(scale_x_continuous(name = "",
                                breaks = c(seq(0, 2900, 500), 2900),
                                #minor_breaks = layers,
                                limits = c(0, layers[length(layers)]),
                                expand = c(0, 0) ),
             scale_y_continuous(name = "",
                                position = "left",
                                breaks = seq(0, CSI_max+0.02, 0.04),
                                #minor_breaks = seq(0, CSI_max+0.02, 0.02),
                                limits = c(0, max(seq(0, CSI_max+0.02, 0.02))),
                                expand = c(0, 0) ))
      }} +
    theme(legend.position = "right",
          plot.margin = grid::unit(c(0, 0, 0, 0), "mm"),
          text = element_text(size = text_size, color = "black"),
          #plot.background = element_rect(fill = "transparent",
          #                               colour = NA_character_),
          panel.background = element_rect(fill = "transparent",
                                          colour = NA_character_),
          axis.text = element_text(color = "black"),
          #panel.border = element_rect(colour = NA_character_,
          #                            fill = NA, linewidth = 0.5),
          panel.grid.major = element_line(linewidth = 0.5, color = "gray90"),
          #panel.grid.minor.y = element_line(linewidth = 0.5, color = "gray90"),
          #panel.grid.minor.x = element_line(linewidth = 0.5, color = "gray90")
    )
}


empty_plot <- as_ggplot(gtable(unit(1,"mm"), unit(1,"mm")))

leg <- get_legend(CSI_calc_plot[[6]])
#leg <- ggarrange(empty_plot, leg,
#                 nrow = 1, ncol = 2,
#                 widths = c(0.15, 1))
empty_height <- 0.05

CSI_calc_plot_combined <- ggarrange(empty_plot, empty_plot,
                                    empty_plot, empty_plot,
                                    CSI_calc_plot[[6]], empty_plot,
                                    empty_plot, empty_plot,
                                    CSI_calc_plot[[12]], as_ggplot(leg),
                                    empty_plot, empty_plot,
                                    CSI_calc_plot[[18]], empty_plot,
                                    empty_plot, empty_plot,
                                    CSI_calc_plot[[24]], empty_plot,
                labels = c("", "",
                           "", "",
                           "00 to 06 UTC", "",
                           "", "",
                           "06 to 12 UTC", "",
                           "", "",
                           "12 to 18 UTC", "",
                           "", "",
                           "18 to 24 UTC", ""),
                font.label = list(size = text_size, color = "black",
                                  face = "bold", family = NULL),
                nrow = 9, ncol = 2,
                heights = c(0.04, rep(c(empty_height, 1), 4)),
                widths = c(5.8, 1),
                legend = "none",
                label.x = 0.1,
                label.y = 1.03,
                hjust = 0, vjust = 0#, font.label = list(size = text_size)
) 

# Add title to figure
CSI_calc_plot_combined <-
  annotate_figure(CSI_calc_plot_combined, top = text_grob(
    "Threat scores for 100 m layers",
    color = "black", face = "bold", size = text_size))

#CSI_calc_plot_combined

save_stat(CSI_calc_plot_combined, file.path(ptp, "TS_in_layers.svg"), bg = "white", width = 8, height = 15)








# Normalised Sum of Lightning per Layer -----------------------------------

grid_points_layer <- layer_percent*1461*89*49/100/1461


calc_sum <- function(df, logi, leadtime) {
  #print(leadtime)
  asum <- sum(df$aldis_bin[logi])
  esum <- sum(df[[sprintf("litota_bin_%02d", leadtime)]][logi])
  
  sum <- data.frame(aldis = asum, ecmwf = esum)
  
  return(sum)
}





plot_data <- function(df, layers, leadtimes) {
  

  sum_layers_df_empty <- data.frame(layers = layers, ALDIS = rep(NA, length(layers)), ECMWF = rep(NA, length(layers)))
  
  sum_layers_leadtimes <- list()
  
  
  
  
  for (leadtime in leadtimes) {
    sum_layers_df <- sum_layers_df_empty
    
    for (layer in layers) {
      easum <- calc_sum(df[[leadtime]], logical_list == layer, leadtime)
      #print(easum)
      index <- which(sum_layers_df$layers==layer)
      #print(index)
      
      sum_layers_df[index, "ALDIS"] <- easum$aldis/grid_points_layer[index]
      sum_layers_df[index, "ECMWF"] <- easum$ecmwf/grid_points_layer[index]
      #print(easum$ecmwf/grid_points_layer[index])
    }
    
    sum_layers_leadtimes[[leadtime]] <- sum_layers_df
    #print(sum_layers_df)
    rm(sum_layers_df)
  }
  
  
  
  sum_layers_max <- max(c(
    sum_layers_leadtimes[[6]][,2], sum_layers_leadtimes[[6]][,3],
    sum_layers_leadtimes[[12]][,2], sum_layers_leadtimes[[12]][,3],
    sum_layers_leadtimes[[18]][,2], sum_layers_leadtimes[[18]][,3],
    sum_layers_leadtimes[[24]][,2], sum_layers_leadtimes[[24]][,3]
  ))
  
  
  
  
  # Reformat data so it fits ggplot
  sum_layers_leadtimes_exp <- data.frame(expand.grid(models = c("ALDIS", "ECMWF"), layers = layers, values = NA))
  
  sum_layers_leadtimes_exp_list <- list()
  
  for (leadtime in leadtimes) {
    #leadtime <- 6
    sum_layers_leadtimes_exp_list[[leadtime]] <- sum_layers_leadtimes_exp
    #day <- 0
    for (model in c("ALDIS", "ECMWF")){
      
      for (layer in layers) {
        #layer <- 100
        index <- which(sum_layers_leadtimes_exp$models == model & sum_layers_leadtimes_exp$layers == layer)
        #print(index)
        #print(sum_layers_leadtimes[[leadtime]][which(sum_layers_leadtimes[[leadtime]]==layer), model])
        sum_layers_leadtimes_exp_list[[leadtime]]$values[index] <-  sum_layers_leadtimes[[leadtime]][which(sum_layers_leadtimes[[leadtime]]==layer), model]
        
      }
    }
  }
  
  
  
  return(list(sum_layers_leadtimes_exp_list, sum_layers_max))
  
  
}


plot_data_bin <- plot_data(df, layers, leadtimes)

calc_sum <- function(df, logi, leadtime) {
  
  asum <- sum(df$aldis_abs[logi])
  esum <- sum(df[[sprintf("litota_abs_%02d", leadtime)]][logi])
  
  sum <- data.frame(aldis = asum, ecmwf = esum)
  
  return(sum)
}

plot_data_total <- plot_data(df, layers, leadtimes)



xmin <- 1400
xmax <- 1600
ymin <- 1510
ymax <- 1610

sum_layers_plot_total <- list()

for (leadtime in leadtimes) {
  sum_layers_plot_total[[leadtime]] <- ggplot(data = plot_data_total[[1]][[leadtime]], aes(x = layers, y = values, color = models)) +
    #geom_line(linewidth = lw, alpha = al) +
    geom_point(alpha = al) +
    scale_color_manual(name = "",
                       #labels = c("ALDIS",
                       #           "ECMWF")
                       #breaks = c("ya", "y1", "y2", "y3"),
                       values = c("ALDIS" = colr[1],
                                  "ECMWF" = colr[2])
    ) +
    {if (leadtime == 6) {list(annotation_custom(
      grob = text_grob("Total on ECMWF grid", size = text_size, color = "black", face = "bold"),
      ymin = ymin , ymax = ymax,
      xmin = xmin, xmax = xmax))}} +
    {if (leadtime == 24) {
      list(scale_x_continuous(name = "",  #"Layer (m MSL)",
                              breaks = c(seq(0, 2900, 1000), 2900),
                              #minor_breaks = layers,
                              limits = c(0, layers[length(layers)]),
                              expand = c(0, 0) ),
           scale_y_continuous(name = "Sum of flashes per grid cell",
                              position = "left",
                              breaks = seq(0, plot_data_total[[2]]+100, 200),
                              #minor_breaks = seq(0, CSI_max+0.02, 0.02),
                              limits = c(0, max(seq(0, plot_data_total[[2]]+100, 100))),
                              expand = c(0, 0) ))
    }
      else {
        list(scale_x_continuous(name = "",
                                breaks = c(seq(0, 2900, 1000), 2900),
                                #minor_breaks = layers,
                                limits = c(0, layers[length(layers)]),
                                expand = c(0, 0) ),
             scale_y_continuous(name = "",
                                position = "left",
                                breaks = seq(0, plot_data_total[[2]]+100, 200),
                                #minor_breaks = seq(0, CSI_max+0.02, 0.02),
                                limits = c(0, max(seq(0, plot_data_total[[2]]+100, 100))),
                                expand = c(0, 0) ))
      }} +
    #annotate("text", x=1,y=1402, label = "Scatterplot Display") +
    theme(legend.position = "right",
          plot.margin = grid::unit(c(0, 0, 0, 0), "mm"),
          text = element_text(size = text_size, color = "black"),
          plot.background = element_rect(fill = "transparent",
                                         colour = NA_character_),
          panel.background = element_rect(fill = "transparent",
                                          colour = NA_character_),
          axis.text = element_text(color = "black"),
          #panel.border = element_rect(colour = NA_character_,
          #                            fill = NA, linewidth = 0.5),
          panel.grid.major = element_line(linewidth = 0.5, color = "gray90"),
          #panel.grid.minor.y = element_line(linewidth = 0.5, color = "gray90"),
          #panel.grid.minor.x = element_line(linewidth = 0.5, color = "gray90")
          
    )  +
    coord_cartesian(clip = 'off')
}





sum_layers_plot_bin <- list()

for (leadtime in leadtimes) {
  sum_layers_plot_bin[[leadtime]] <- ggplot(data = plot_data_bin[[1]][[leadtime]], aes(x = layers, y = values, color = models)) +
    #geom_line(linewidth = lw, alpha = al) +
    geom_point(alpha = al) +
    scale_color_manual(name = "",
                       #labels = c("ALDIS",
                       #           "ECMWF")
                       #breaks = c("ya", "y1", "y2", "y3"),
                       values = c("ALDIS" = colr[1],
                                  "ECMWF" = colr[2])
    ) +
    {if (leadtime == 6) {list(annotation_custom(
      grob = text_grob("Binary", size = text_size, color = "black", face = "bold"),
      ymin = ymin/1400*110 , ymax = ymax/1400*110,
      xmin = xmin, xmax = xmax))}} +
    {if (leadtime == 24) {
      list(scale_x_continuous(name = "", #"Layer (m MSL)",
                              breaks = c(seq(0, 2900, 1000), 2900),
                              #minor_breaks = layers,
                              limits = c(0, layers[length(layers)]),
                              expand = c(0, 0) ),
           scale_y_continuous(name = "Sum of at least one flash per grid cell",
                              position = "left",
                              breaks = seq(0, plot_data_bin[[2]]+10, 10),
                              #minor_breaks = seq(0, CSI_max+0.02, 0.02),
                              limits = c(0, max(seq(0, plot_data_bin[[2]]+10, 10))),
                              expand = c(0, 0) ))
    }
      else {
        list(scale_x_continuous(name = "",
                                breaks = c(seq(0, 2900, 1000), 2900),
                                #minor_breaks = layers,
                                limits = c(0, layers[length(layers)]),
                                expand = c(0, 0) ),
             scale_y_continuous(name = "",
                                position = "left",
                                breaks = seq(0, plot_data_bin[[2]]+10, 10),
                                #minor_breaks = seq(0, CSI_max+0.02, 0.02),
                                limits = c(0, max(seq(0, plot_data_bin[[2]]+10, 10))),
                                expand = c(0, 0) ))
      }} +
    theme(legend.position = "right",
          plot.margin = grid::unit(c(0, 0, 0, 0), "mm"),
          text = element_text(size = text_size, color = "black"),
          plot.background = element_rect(fill = "transparent",
                                         colour = NA_character_),
          panel.background = element_rect(fill = "transparent",
                                          colour = NA_character_),
          axis.text = element_text(color = "black"),
          #panel.border = element_rect(colour = NA_character_,
          #                            fill = NA, linewidth = 0.5),
          panel.grid.major = element_line(linewidth = 0.5, color = "gray90"),
          #panel.grid.minor.y = element_line(linewidth = 0.5, color = "gray90"),
          #panel.grid.minor.x = element_line(linewidth = 0.5, color = "gray90")
          legend.background = element_rect(fill = "transparent",
                                           colour = NA_character_),
          legend.box.background = element_rect(fill = "transparent",
                                               colour = NA_character_)
    )  +
    coord_cartesian(clip = 'off')
  
}





empty_plot <- as_ggplot(gtable(unit(1,"mm"), unit(1,"mm")))

leg <- get_legend(sum_layers_plot_bin[[6]])#+
#theme(plot.background = element_rect(fill = "transparent", colour = NA_character_))
leg <- as_ggplot(leg)
leg <- ggarrange(empty_plot, leg,
                 nrow = 1, ncol = 2,
                 widths = c(0.5, 1)) # 0.8

empty_height <- 0.05

sum_layers_plot_combined <- ggarrange(empty_plot, empty_plot, empty_plot, empty_plot,
                                      empty_plot, empty_plot, empty_plot, empty_plot,
                                      sum_layers_plot_total[[6]], empty_plot, sum_layers_plot_bin[[6]], empty_plot,
                                      empty_plot, empty_plot, empty_plot, empty_plot,
                                      sum_layers_plot_total[[12]], leg, sum_layers_plot_bin[[12]], empty_plot,
                                      empty_plot, empty_plot, empty_plot, empty_plot,
                                      sum_layers_plot_total[[18]], empty_plot, sum_layers_plot_bin[[18]], empty_plot,
                                      empty_plot, empty_plot, empty_plot, empty_plot,
                                      sum_layers_plot_total[[24]], empty_plot, sum_layers_plot_bin[[24]], empty_plot,
                                      labels = c("", "", "", "",
                                                 "", "", "", "",
                                                 "00 to 06 UTC", "", "00 to 06 UTC", "",
                                                 "", "", "", "",
                                                 "06 to 12 UTC", "", "06 to 12 UTC", "",
                                                 "", "", "", "",
                                                 "12 to 18 UTC", "",  "12 to 18 UTC", "",
                                                 "", "", "", "",
                                                 "18 to 24 UTC", "", "18 to 24 UTC", ""),
                                      font.label = list(size = text_size, color = "black",
                                                        face = "bold", family = NULL),
                                      nrow = 9, ncol = 4,
                                      heights = c(0.08, rep(c(empty_height, 1), 4)),
                                      widths = c(5.8, 1, 5.8, 0.23),
                                      legend = "none",
                                      label.x = rep(c(0.14, 0, 0.12, 0), 9),
                                      label.y = 1.03,
                                      hjust = 0, vjust = 0#, font.label = list(size = text_size)
) 

# Add title to figure
sum_layers_plot_combined <-
  annotate_figure(sum_layers_plot_combined, top = text_grob(
    "4 year sum of flashes",
    color = "black", face = "bold", size = text_size))

#sum_layers_plot_combined

save_stat(sum_layers_plot_combined, file.path(ptp, "sum_layers_plot_all_leadtimes.svg"), bg = "white", width = 12, height = 18) # 12 18 # 14 21




# Sum of flashes of ALDIS per SRTM layers ---------------------------------



h <- file.path(ptd, "ALDIS", list.files(path = file.path(ptd, "ALDIS"), pattern = "aldis_ic")) %>% 
  map(readRDS) %>% 
  data.table::rbindlist()

h2 <- h[which(h$year >= 2019 & h$year <= 2022)]

lonlat <- sf::st_coordinates(h2$geometry)
h2$longitude <- lonlat[,1]
h2$latitude <- lonlat[,2]

h2 <- h2[h2$longitude> 8.05 & h2$longitude< 16.95 & h2$latitude>45.05 & h2$latitude<49.95] # 1.000018


h2$layer[is.na(h2$layer)] <- 0
h2$layer[h2$layer<0] <- 0


# SRTM load
r <- srtm_data(ptd)



layers <- seq(100, ceiling(max(r$layer)/100)*100, 100)

h2$logical_list <- cut(h2$layer,
                       c(0, layers),
                       layers,
                       include.lowest = TRUE, right = TRUE)

h2$leadtime <- cut(h2$hour,
                   c(0, leadtimes),
                   leadtimes,
                   include.lowest = TRUE, right = TRUE)



r$logical_list <- cut(r$layer,
                      c(0, layers),
                      layers,
                      include.lowest = TRUE, right = TRUE)


#r$layer[which.max(r$layer)]
#r$x[which.max(r$layer)]
#r$y[which.max(r$layer)]

#h2$layer[which.max(h2$layer)]
#h2$longitude[which.max(h2$layer)]
#h2$latitude[which.max(h2$layer)]




layer_percent_aldis <- c()
layer_sum_srtm <- c()

for (i in seq(1, length(layers), 1)) {
  layer_percent_aldis <- append(layer_percent_aldis, sum(layers[i]==h2$logical_list)/length(h2$logical_list)*100)
  layer_sum_srtm <- append(layer_sum_srtm, sum(layers[i]==r$logical_list))
}

# Questionable?! Why in aldis data lightning if these heights dont exist in srtm?
#layer_sum_srtm[layer_sum_srtm == 0] <- 1


layer_sum_aldis <- list()
layer_sum_aldis_norm <- list()

for (leadtime in leadtimes) {
  layer_sum_aldis_vec <- c()
  
  for (i in seq(1, length(layers), 1)) {
    layer_sum_aldis_vec <- append(layer_sum_aldis_vec, sum(layers[i]==h2$logical_list & leadtime == h2$leadtime))
  }
  
  layer_sum_aldis[[leadtime]] <- layer_sum_aldis_vec
  layer_sum_aldis_norm[[leadtime]] <- layer_sum_aldis_vec/layer_sum_srtm
}


lw <- 0.7
al <- 1
colr <- hue_pal()(4)
text_size <- 17



sum(layer_sum_srtm)/sum(grid_points_layer) # 14113


maxi <- max(c(layer_sum_aldis_norm[[6]], layer_sum_aldis_norm[[12]], layer_sum_aldis_norm[[18]], layer_sum_aldis_norm[[24]]))


xbreaks <- c(seq(0, 3900, 1000), 4200)
#xlimits <- c(0, layers[length(layers)])
xlimits <- c(xbreaks[1], xbreaks[length(xbreaks)]) 
ybreaks <- seq(0, maxi+.02, .02)
#ylimits <- c(0, max(seq(0, maxi+.02), .02)) # das passt nicht
ylimits <- c(ybreaks[1], ybreaks[length(ybreaks)])

aldis_srtm_total <- list()

for (leadtime in leadtimes) {
  dat <- data.frame(x = layers, y = layer_sum_aldis_norm[[leadtime]])
  aldis_srtm_total[[leadtime]] <- ggplot(data = dat, aes(x = x, y = y)) +
    #geom_line(linewidth = lw, alpha = al) +
    geom_point(colour = colr[1]) +
    {if (leadtime == 6) {list(annotation_custom(
      grob = text_grob("Total on SRTM grid", size = text_size, color = "black", face = "bold"),
      ymin = ymin/1400*0.18 , ymax = ymax/1400*0.18,
      xmin = xmin, xmax = xmax))}} +
    {if (leadtime == 24) {
      list(scale_x_continuous(name = "Layer (m MSL)",
                              breaks = xbreaks,
                              #minor_breaks = layers,
                              limits = xlimits,
                              expand = c(0, 0) ),
           scale_y_continuous(name = "Sum of flashes per grid cell",
                              position = "left",
                              breaks = ybreaks,
                              #minor_breaks = seq(0, CSI_max+0.02, 0.02),
                              limits = ylimits,
                              expand = c(0, 0) ))
    }
      else {
        list(scale_x_continuous(name = "",
                                breaks = xbreaks,
                                #minor_breaks = layers,
                                limits = xlimits,
                                expand = c(0, 0) ),
             scale_y_continuous(name = "",
                                position = "left",
                                breaks = ybreaks,
                                #minor_breaks = seq(0, CSI_max+0.02, 0.02),
                                limits = ylimits,
                                expand = c(0, 0) ))
      }} +
    #annotate("text", x=1,y=1402, label = "Scatterplot Display") +
    theme(legend.position = "right",
          plot.margin = grid::unit(c(0, 0, 0, 0), "mm"),
          text = element_text(size = text_size, color = "black"),
          plot.background = element_rect(fill = "transparent",
                                         colour = NA_character_),
          panel.background = element_rect(fill = "transparent",
                                          colour = NA_character_),
          axis.text = element_text(color = "black"),
          #panel.border = element_rect(colour = NA_character_,
          #                            fill = NA, linewidth = 0.5),
          panel.grid.major = element_line(linewidth = 0.5, color = "gray90")
          #panel.grid.minor.y = element_line(linewidth = 0.5, color = "gray90"),
          #panel.grid.minor.x = element_line(linewidth = 0.5, color = "gray90")
          
    )  +
    coord_cartesian(clip = 'off')
}

#aldis_srtm_total[[6]]
#aldis_srtm_total[[12]]
#aldis_srtm_total[[18]]
#aldis_srtm_total[[24]]


empty_plot <- as_ggplot(gtable(unit(1,"mm"), unit(1,"mm")))



#leg <- get_legend(sum_layers_plot_bin[[6]])#+
#theme(plot.background = element_rect(fill = "transparent", colour = NA_character_))
#leg <- as_ggplot(leg)
#leg <- ggarrange(empty_plot, leg,
#                 nrow = 1, ncol = 2,
#                 widths = c(0.5, 1)) # 0.8

empty_height <- 0.05

sum_layers_plot_combined <- ggarrange(#empty_plot,empty_plot,
                                      empty_plot,empty_plot,
                                      aldis_srtm_total[[6]], empty_plot,
                                      empty_plot,empty_plot,
                                      aldis_srtm_total[[12]], empty_plot,
                                      empty_plot,empty_plot,
                                      aldis_srtm_total[[18]], empty_plot,
                                      empty_plot,empty_plot,
                                      aldis_srtm_total[[24]], empty_plot,
                                      labels = c(#"", "",
                                                 "", "",
                                                 "00 to 06 UTC", "",
                                                 "", "",
                                                 "06 to 12 UTC", "",
                                                 "", "",
                                                 "12 to 18 UTC", "",
                                                 "", "",
                                                 "18 to 24 UTC", ""),
                                      font.label = list(size = text_size, color = "black",
                                                        face = "bold", family = NULL),
                                      nrow = 8, ncol = 2,
                                      heights = c(0.08, 1, rep(c(empty_height, 1), 3)),
                                      widths = c(5.8, 0.23),
                                      legend = "none",
                                      label.x = 0.12,
                                      label.y = 1.03,
                                      hjust = 0, vjust = 0#, font.label = list(size = text_size)
) 

# Add title to figure
sum_layers_plot_combined <-
  annotate_figure(sum_layers_plot_combined, top = text_grob(
    "4 year sum of flashes on SRTM grid",
    color = "black", face = "bold", size = text_size))

#sum_layers_plot_combined

save_stat(sum_layers_plot_combined, file.path(ptp, "sum_layers_plot_all_leadtimes_aldis_srtm.svg"), bg = "white", width = 6, height = 18) # 12 18 # 14 21











sum_layers_plot_combined2 <- ggarrange(empty_plot, empty_plot, empty_plot, empty_plot, empty_plot,
                                       empty_plot, empty_plot, empty_plot, empty_plot, empty_plot,
                                      aldis_srtm_total[[6]], sum_layers_plot_total[[6]], empty_plot, sum_layers_plot_bin[[6]], empty_plot,
                                      empty_plot, empty_plot, empty_plot, empty_plot, empty_plot,
                                      aldis_srtm_total[[12]], sum_layers_plot_total[[12]], leg, sum_layers_plot_bin[[12]], empty_plot,
                                      empty_plot, empty_plot, empty_plot, empty_plot, empty_plot,
                                      aldis_srtm_total[[18]], sum_layers_plot_total[[18]], empty_plot, sum_layers_plot_bin[[18]], empty_plot,
                                      empty_plot, empty_plot, empty_plot, empty_plot, empty_plot,
                                      aldis_srtm_total[[24]], sum_layers_plot_total[[24]], empty_plot, sum_layers_plot_bin[[24]], empty_plot,
                                      labels = c("", "", "", "", "",
                                                 "", "", "", "", "",
                                                 "00 to 06 UTC", "", "", "", "",
                                                 "", "", "", "", "",
                                                 "06 to 12 UTC", "", "", "", "",
                                                 "", "", "", "", "",
                                                 "12 to 18 UTC", "", "", "", "",
                                                 "", "", "", "", "",
                                                 "18 to 24 UTC", "", "", "", ""),
                                      font.label = list(size = text_size, color = "black",
                                                        face = "bold", family = NULL),
                                      nrow = 9, ncol = 5,
                                      heights = c(0.08, rep(c(empty_height, 1), 4)),
                                      widths = c(5.8/2900*3900, 5.8, 1.2, 5.6, 0.42),
                                      legend = "none",
                                      label.x = 0.16, # rep(c(0.14, 0, 0.12, 0), 9),
                                      label.y = 1.02,
                                      hjust = 0, vjust = 0#, font.label = list(size = text_size)
) 

# Add title to figure
sum_layers_plot_combined2 <-
  annotate_figure(sum_layers_plot_combined2, top = text_grob(
    "4 year sum of flashes",
    color = "black", face = "bold", size = text_size))

#sum_layers_plot_combined

save_stat(sum_layers_plot_combined2, file.path(ptp, "sum_layers_plot_all_leadtimes2.svg"), bg = "white", width = 12, height = 18) # 12 18 # 14 21













# Layer percent ECMWF and ALDIS -------------------------------------------

layers_aldis <- seq(100, 4200, 100)
layers_ecmwf <- seq(100, 2900, 100)

dat <- data.frame(x = c(layers_aldis, layers_ecmwf), y = c(layer_sum_srtm/length(r$layer)*100, layer_percent), models = c(rep("SRTM", length(layer_sum_srtm)), rep("ECMWF", length(layer_percent))))

#dat <- expand.grid(x = seq(100, 4200, 100), y = NA, models = c("ALDIS", "ECMWF"))

#for (ilayer in seq(1, 42)) {
#  for (model in c("ALDIS", "ECMWF")) {
#    
#  }
#}

#dat$y[1:42] <- 

maxi <- max(dat$y)

Layer_percent_plot <- ggplot(data = dat, aes(x = x, y = y, color = models)) +
  #geom_line(linewidth = lw, alpha = al) +
  geom_point(alpha = al) +
  scale_color_manual(name = "",
                     #labels = c("ALDIS",
                     #           "ECMWF")
                     values = c("SRTM" = colr[1],
                                "ECMWF" = colr[2]),
                     breaks = c("SRTM",
                                "ECMWF")
                     
  ) +
  scale_x_continuous(name = "Layer (m MSL)",
                            breaks = c(seq(0, 3900, 500), 4200),
                            #minor_breaks = layers,
                            limits = c(0, 4200),
                            expand = c(0, 0) ) + 
  scale_y_continuous(name = "Percentage of grid cells per layer",
                            position = "left",
                            breaks = seq(0, maxi+2, 2),
                            #minor_breaks = seq(0, CSI_max+0.02, 0.02),
                            limits = c(0, 18),
                            expand = c(0, 0) ) +

  theme(legend.position = "right",
        plot.margin = grid::unit(c(3, 0, 0, 0), "mm"),
        text = element_text(size = text_size, color = "black"),
        plot.background = element_rect(fill = "transparent",
                                       colour = NA_character_),
        panel.background = element_rect(fill = "transparent",
                                        colour = NA_character_),
        axis.text = element_text(color = "black"),
        #panel.border = element_rect(colour = NA_character_,
        #                            fill = NA, linewidth = 0.5),
        panel.grid.major = element_line(linewidth = 0.5, color = "gray90"),
        #panel.grid.minor.y = element_line(linewidth = 0.5, color = "gray90"),
        #panel.grid.minor.x = element_line(linewidth = 0.5, color = "gray90")
        legend.background = element_rect(fill = "transparent",
                                         colour = NA_character_),
        legend.box.background = element_rect(fill = "transparent",
                                             colour = NA_character_)
  )  +
  coord_cartesian(clip = 'off') #+
  #labs(title = "Percentage of grid cells per layer")


save_stat(Layer_percent_plot, file.path(ptp, "Layers_percent.svg"))




# Sum of flashes ALDIS and ECMWF ------------------------------------------


lw <- 0.7
al <- 1
colr <- hue_pal()(4)
text_size <- 17


dat_sum_flashes <- data.frame(expand.grid(leadtimes = leadtimes, days = c("ALDIS", "+0 day", "+1 day", "+2 day")), sum_flashes = c(
  sum(df[[6]]$aldis_abs),
  sum(df[[12]]$aldis_abs),
  sum(df[[18]]$aldis_abs),
  sum(df[[24]]$aldis_abs),
  
  sum(df[[6]]$litota_abs_06),
  sum(df[[12]]$litota_abs_12),
  sum(df[[18]]$litota_abs_18),
  sum(df[[24]]$litota_abs_24),
  
  sum(df[[6]]$litota_abs_30),
  sum(df[[12]]$litota_abs_36),
  sum(df[[18]]$litota_abs_42),
  sum(df[[24]]$litota_abs_48),
  
  sum(df[[6]]$litota_abs_54),
  sum(df[[12]]$litota_abs_60),
  sum(df[[18]]$litota_abs_66),
  sum(df[[24]]$litota_abs_72)
  
))  # leadtimes = rep(leadtimes, 3), days = rep(c("Day 0", "Day 1", "Day 2"), 4)

dat_sum_flashes$sum_flashes <- dat_sum_flashes$sum_flashes/(10^6)

maxi <- max(dat_sum_flashes$sum_flashes)

Sum_flashes <- ggplot(data = dat_sum_flashes, aes(x = leadtimes, y = sum_flashes, color = days)) +
  geom_line(linewidth = lw, alpha = al) +
  scale_color_manual(name = "",
                     #breaks = c("ya", "y1", "y2", "y3"),
                     values = c("ALDIS" = colr[1],
                                "+0 day" = colr[2],
                                "+1 day" = colr[3],
                                "+2 day" = colr[4])) +
  scale_x_continuous(name = "Time of day (UTC)",
                     breaks = c(6, 12, 18, 24),
                     labels = ~ sprintf("%02d to %02d", .x - 6, .x),
                     limits = c(6, 24),
                     expand = c(0, 0) ) +
  scale_y_continuous(name = expression(paste("Sum (", 10^bold("6"), ")")), #parse(text = sub("e[+]?", " %*% 10^", scientific_format()(10^6))), #expression(Sum (10^6)),
                     position = "left",
                     breaks = seq(0, 4, 0.5),
                     #minor_breaks = seq(0, max(CSI)+0.02, 0.02),
                     limits = c(0, 4), # max(CSI)
                     expand = c(0, 0)) +
  labs(title = "Flashes for ALDIS and all 12 leadtimes") +
  theme(legend.position = "right",
        plot.margin = grid::unit(c(0, 0, 0, 0), "mm"),
        text = element_text(size = text_size, color = "black"),
        #plot.background = element_rect(fill = "transparent",
        #                               colour = NA_character_),
        panel.background = element_rect(fill = "transparent",
                                        colour = NA_character_),
        axis.text = element_text(color = "black"),
        #panel.border = element_rect(colour = NA_character_,
        #                            fill = NA, linewidth = 0.5),
        panel.grid.major = element_line(linewidth = 0.5, color = "gray90"),
        #panel.grid.minor.y = element_line(linewidth = 0.5, color = "gray90"),
        panel.grid.minor.x = element_line(color = NA_character_)
  )

Sum_flashes

save_stat(Sum_flashes, file.path(ptp, "Sum_flashes.svg"), width = 7)




# Station temperatures ----------------------------------------------------
rm(list = ls())
library("lubridate")
library("tidyverse")

ptd <- file.path("C:", "Data", "Uni", "Masterarbeit", "data")

df <- read.csv(file.path(ptd, "Messstationen Stundendaten v2 Datensatz_20190101T0000_20230101T0000rHp.csv"))

df$time <- as.POSIXct(df$time, format = "%Y-%m-%dT%H:%M")

df$month <- month(df$time)
df$hour <- hour(df$time)

df <- df %>%
  mutate(leadtime = case_when(hour <= 6 & hour >= 1 ~ 6L,
                              hour > 6 & hour <= 12 ~ 12L,
                              hour > 12 & hour <= 18 ~ 18L,
                              hour > 18 & hour <= 24 | hour == 0 ~ 24L))

df <- df %>%
  mutate(season = case_when(month <=2 | month == 12 ~ 1L,
                            month >2 & month <= 5 ~ 2L,
                            month >5 & month <= 8 ~ 3L,
                            month >8 & month <= 11 ~ 4L))

sum(is.na(df$tl))
sum(is.na(df$tl_flag))
sum(is.na(df$tl) == is.na(df$tl_flag))


Rw <- 461.5
Lv <- 2.5*10^6
df$r <- df$rf/100
df$T_dew <- 1/ (1/(df$tl+273.15) - Rw/Lv*log(df$r)) - 273.15

df$na <- is.na(df$tl)

agg_station <- aggregate(cbind(tl) ~ station + leadtime + season, data = df, mean)
agg_na_station <- aggregate(cbind(na) ~ station + leadtime + season, data = df, sum)


agg <- aggregate(cbind(tl) ~ leadtime + season, data = df, mean)
agg$tl <- round(agg$tl, 1)
agg_mat <- spread(agg, season, tl)


agg_dew <- aggregate(cbind(T_dew) ~ leadtime + season, data = df, mean)
agg_dew$T_dew <- round(agg_dew$T_dew, 1)
agg_mat_dew <- spread(agg_dew, season, T_dew)
