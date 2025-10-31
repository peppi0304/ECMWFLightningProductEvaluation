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

library("ggeffects") # GLM model effects

library("boot") # cv glm
Sys.setenv("TZ" = "UTC")
Sys.setlocale("LC_ALL", "English")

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
days <- seq(0,2)


df <- list()

for (i in leadtimes) {
  #leadtim <- 6
  fp <- file.path(ptd, "MERGED",
                  sprintf("EC_ALD_%02dh_to_%02dh.rds", (i -6), i))
  df[[i]] <- readRDS(fp)
}



gc()

# Simple forecast models --------------------------------------------------

indexa <- min(which(max(df[[6]]$time)==df[[6]]$time))
indexb <- length(df[[6]]$time)
lengelonlat <- 89*49

for (j in days) {
  for (i in leadtimes) {
    cat(i+24*j,"\n")
    
    df[[i]][[sprintf("aldis_bin_pers_%02d", i+24*j)]] <-
      c(rep(0, (j+1)*lengelonlat), df[[i]]$aldis_bin[-c((indexa-j*lengelonlat):indexb)])
  }
}

gc()



# Testplots for leadtime 54 -----------------------------------------------


save_stat2 <- function(plt, ptp, bg = "#FFFFFF", width = 7, height = 5) {
  # png
  png(paste(substr(ptp, 1, nchar(ptp)-3), "png", sep = ""), bg = bg, 
      width = width, height = height, units = "in", res = 150)
  print(plt)
  dev.off()
}

datevec <- as.POSIXct(seq(as.Date("2019-01-01"), to = as.Date("2022-12-31"), by = "day"))

datevec <- as.POSIXct(seq(strptime("2019-01-01 06:00:00", format = "%Y-%m-%d %H:%M:%S", tz = "UTC"),
                          to = strptime("2022-12-31 06:00:00", format = "%Y-%m-%d %H:%M:%S", tz = "UTC"),
                          by = "day"))
#dateseq <- seq(5, 95) # 365
#datevec <- datevec[c(dateseq, dateseq+365+1, dateseq+2*365+1, dateseq+3*365+1)]


#365+3*365
#max(c(dateseq, dateseq+365+1, dateseq+2*365+1, dateseq+3*365+1))



for (t in 1:length(datevec)) {
  # t <- 50
  
  df_plot <- df[[6]][df[[6]]$time==datevec[t],]
  
  x <- df_plot
  #i <- 54
  
  raster_hjust = 1/2 # d_long <- 0.05
  raster_vjust = 1/2
  A <- ggplot(data = x) +
    geom_raster(aes(x = longitude, y = latitude, fill = .data[["aldis_bin"]]),
                hjust = raster_hjust, vjust = raster_vjust)
  
  E0 <- ggplot(data = x) +
    geom_raster(aes(x = longitude, y = latitude, fill = .data[[sprintf("litota_bin_%02d", 6)]]),
                hjust = raster_hjust, vjust = raster_vjust)
  
  E1 <- ggplot(data = x) +
    geom_raster(aes(x = longitude, y = latitude, fill = .data[[sprintf("litota_bin_%02d", 30)]]),
                hjust = raster_hjust, vjust = raster_vjust)
  
  E2 <- ggplot(data = x) +
    geom_raster(aes(x = longitude, y = latitude, fill = .data[[sprintf("litota_bin_%02d", 54)]]),
                hjust = raster_hjust, vjust = raster_vjust)
  #E
  #as.Date(datevec[t])
  
  E <- ggarrange(A, E0, E1, E2, nrow = 1)
  
  save_stat2(E, file.path(ptp, sprintf("Daily binary Aldis and EC 3 days %s.svg", as.Date(datevec[t]))), width = 20)
}




# Load in data frame with previous model ----------------------------------





ptd <- file.path("C:", "Data", "Uni", "Masterarbeit", "data")
ptp <- file.path("C:", "Data", "Uni", "Masterarbeit", "plots")


# Read in all merge_data.R files
leadtimes <- c(6, 12, 18, 24)

df <- list()

for (i in leadtimes) {
  #leadtim <- 6
  fp <- file.path(ptd, "MERGED",
                  sprintf("EC_ALD_MOD_%02d.rds", i))
  df[[i]] <- readRDS(fp)
}

days <- seq(0,2)

gc()


#for (i in leadtimes) {
#  df[[i]]$aldis_bin_pers <- NULL
#  df[[i]]$aldis_bin_pers2 <- NULL
#}



# Model run function ------------------------------------------------------



K <- 7
save <- FALSE
# fun_name <- "glm"
fun_name <- "bam"
nc <- 8

gc()


model_run <- function(df, K, FUN, nc = 1, save = TRUE) { # , FUN, cluster = cl, save = FALSE)
  fun_name <- deparse(substitute(FUN))
  
  
  starttime <- Sys.time()
  n <- 0
  # K <- 7
  # fun_name <- "glm"
  # fun_name <- "bam"
  # save <- FALSE
  
  
  #if (fun_name == "glm") {cat("true glm", "\n")}
  Modelstats_alldata <- data.frame()
  #if (fun_name == "bam") {GAMstats_alldata <- data.frame()}
  #if (fun_name == "glm") {GLMstats_alldata <- data.frame()}
  Modelstats <- list()
  t <- list()
  
  for (i in leadtimes) {
    # i <- 18
    lenge <- length(df[[i]]$aldis_bin)
    df[[i]]$yday <- as.POSIXlt(df[[i]]$time)$yday
    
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
        
        df[[i]][[sprintf("litota_fac_%02d", i+24*j)]] <- as.factor(df[[i]][[sprintf("litota_bin_%02d", i+24*j)]])
        
        # df[[6]][["litota_fac_54"]] <- as.factor(df[[i]][[sprintf("litota_bin_%02d", 30)]])
        # 
        #formel <- as.formula(sprintf("aldis_bin ~ s(height, by = litota_bin_%02d, k = 5, bs = 'cr') +
        #s(yday, by = litota_bin_%02d, k = 12, bs = 'cc') + litota_bin_%02d +
        #s(longitude, by = litota_bin_%02d, bs = 'cr') + s(latitude, by = litota_bin_%02d, bs = 'cr')",
        #                             i+24*j, i+24*j, i+24*j, i+24*j, i+24*j))
        
        formel <- as.formula(sprintf("aldis_bin ~ s(height, by = litota_fac_%02d, k = 5, bs = 'cr') +
        s(yday, by = litota_fac_%02d, k = 12, bs = 'cc') + litota_fac_%02d  +
        s(longitude, by = litota_fac_%02d, bs = 'cr') + s(latitude, by = litota_fac_%02d, bs = 'cr')",
                                     i+24*j, i+24*j, i+24*j, i+24*j, i+24*j))
        
        print(formel)
        
        cat("Modeling bam", "\n")
        # Make model with all data
        cl <- makeCluster(nc)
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
      Modelstats_alldata <- stats(Modelstats_alldata, i+24*j, df[[i]]$aldis_bin, df[[i]][[sprintf("pred_%s%02d_bin", Model_name, i+24*j)]], pred_Model)
      
      
      # Save model as .rds file
      if (save == TRUE) {
        cat("Saving: ", file.path(ptd, sprintf("Model_%s_leadtime_%02d.rds", Model_name, i+24*j)), "\n")
        t[["Save all data"]] <- timer(
        saveRDS(Model_alldata[[i+24*j]], file.path(ptd, sprintf("Model_%s_leadtime_%02d.rds", Model_name, i+24*j)))
        )
        print(t[["Save all data"]])
      }
      
      saveRDS(df[[i]], file.path(ptd, "MERGED", sprintf("EC_ALD_MOD_%02d.rds", i)))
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
        
        # Make model with train data
        
        # Make prediction with test data
        
        # Calculate stats
        
        # Save model as .rds file
        
        # Remove model and clear cache for RAM usage
        
        if (fun_name == "bam") {
          cat("Modeling", "\n")
          # Make model with all data
          cl <- makeCluster(nc)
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
        
        # This line leads to wrong data because it subsets the prediction with
        # all data with the prediction of the last K fold data
        #df[[i]][[sprintf("pred_%s%02d_num_bin", Model_name, i+24*j)]] <- pred_Model
        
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
            as.numeric(t[["Model all data"]], unit = "secs")+
              as.numeric(t[["Pred all data"]], unit = "secs")+
              ifelse(save, as.numeric(t[["Save all data"]], unit = "secs"), as.numeric(0))) +
          length(days)*length(leadtimes)*K*(
            as.numeric(t[["Model"]], unit = "secs")+as.numeric(t[["Pred"]], unit = "secs")+ as.numeric(2.7))
        
        endtime <- Sys.time() + (1-ratio) * (
          length(days)*length(leadtimes)*(
            as.numeric(t[["Model all data"]], unit = "secs")+
              as.numeric(t[["Pred all data"]], unit = "secs")+
              ifelse(save, as.numeric(t[["Save all data"]], unit = "secs"), as.numeric(0))) +
            length(days)*length(leadtimes)*K*(
              as.numeric(t[["Model"]], unit = "secs")+as.numeric(t[["Pred"]], unit = "secs"))+ as.numeric(2.7))
        
        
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
    
    df[[i]] <- NA
    gc()
  }
  
  
  
  row.names(Modelstats_alldata) <- Modelstats_alldata$k
  
  #if (fun_name == "bam") {
  #  row.names(GAMstats_alldata) <- GAMstats_alldata$k}
  #if (fun_name == "glm") {
  #  row.names(GLMstats_alldata) <- GLMstats_alldata$k}
  
  #allstatsGAM <- list(GAMstats_alldata = GAMstats_alldata, Modelstats = Modelstats)
  
  
  if (fun_name == "bam") {
    saveRDS(list(GAMstats_alldata = Modelstats_alldata, Modelstats = Modelstats), file.path(ptd, "allstatsGAM.rds"))
    return(list(GAMstats_alldata = Modelstats_alldata, Modelstats = Modelstats, df = df))}
  if (fun_name == "glm") {
    saveRDS(list(GLMstats_alldata = Modelstats_alldata, Modelstats = Modelstats), file.path(ptd, "allstatsGLM.rds"))
    return(list(GLMstats_alldata = Modelstats_alldata, Modelstats = Modelstats, df = df))}
  
  
}



# Add predictions to data frame manually ----------------------------------




i <- 18
j <- 0

BAM <- readRDS(file.path(ptd, sprintf("Model_%s_leadtime_%02d.rds", "BAM", i+24*j)))
predBAMnew <- predict.gam(BAM, type = "response")
df[[i]][[sprintf("pred_%s%02d_num_bin_new", "BAM", i+24*j)]] <- predBAMnew

predBAMnew2 <- predict(BAM, type = "response")
df[[i]][[sprintf("pred_%s%02d_num_bin_new2", "BAM", i+24*j)]] <- predBAMnew2

summary(df[[i]][[sprintf("pred_%s%02d_num_bin", "BAM", i+24*j)]])
summary(df[[i]][[sprintf("pred_%s%02d_num_bin_new", "BAM", i+24*j)]])
summary(df[[i]][[sprintf("pred_%s%02d_num_bin_new2", "BAM", i+24*j)]])
sum(df[[i]][[sprintf("pred_%s%02d_num_bin", "BAM", i+24*j)]] - df[[i]][[sprintf("pred_%s%02d_num_bin_new2", "BAM", i+24*j)]])
sum(df[[i]][[sprintf("pred_%s%02d_num_bin", "BAM", i+24*j)]])
sum(df[[i]][[sprintf("pred_%s%02d_num_bin", "BAM", i+24*j)]] - df[[i]][[sprintf("pred_%s%02d_num_bin_new", "BAM", i+24*j)]])


# add predictions of BAM and GLM
addbam <- TRUE
addglm <- TRUE
gc()
for (i in leadtimes) {
  for (j in days) {
    cat(i,j,"\n")
    
    lenge <- length(df[[i]]$aldis_bin)
    
    # BAM
    if (addbam == TRUE) {
      BAM <- readRDS(file.path(ptd, sprintf("Model_%s_leadtime_%02d.rds", "BAM", i+24*j)))
      predBAM <- predict(BAM, type = "response")
      df[[i]][[sprintf("pred_%s%02d_num_bin", "BAM", i+24*j)]] <- predBAM
      
      a <- quantile(predBAM,
                    (lenge - sum(df[[i]]$aldis_bin))/lenge,
                    names = FALSE, type = 5)
      df[[i]][[sprintf("pred_%s%02d_bin", "BAM", i+24*j)]] <- NA #[1:lenge]
      df[[i]][[sprintf("pred_%s%02d_bin", "BAM", i+24*j)]] <- ifelse(predBAM>a, 1, 0)
      
      rm(BAM, predBAM, a)
    }
    
    # GLM
    if (addglm == TRUE) {
      GLM <- readRDS(file.path(ptd, sprintf("Model_%s_leadtime_%02d.rds", "GLM", i+24*j)))
      predGLM <- predict(GLM, type = "response")
      df[[i]][[sprintf("pred_%s%02d_num_bin", "GLM", i+24*j)]] <- predGLM
      
      a <- quantile(predGLM,
                    (lenge - sum(df[[i]]$aldis_bin))/lenge,
                    names = FALSE, type = 5)
      df[[i]][[sprintf("pred_%s%02d_bin", "GLM", i+24*j)]] <- NA #[1:lenge]
      df[[i]][[sprintf("pred_%s%02d_bin", "GLM", i+24*j)]] <- ifelse(predGLM>a, 1, 0)
      
      rm(GLM, predGLM, a)
    }
    
    gc()
  }
  saveRDS(df[[i]], file.path(ptd, "MERGED", sprintf("EC_ALD_MOD_%02d.rds", i)))
  df[[i]] <- NA
  gc()
}




# Add predictions to data frame via the model_run function ----------------


K <- 7

gc()
#nc <- detectCores()/2
nc <- 8

gc()
GAM <- model_run(df, K, bam, nc = nc, save = TRUE)
allstatsGAM <- GAM[c("GAMstats_alldata", "Modelstats")]
df <- GAM["df"]

gc()
GLM <- model_run(df, K, glm, save = TRUE)
allstatsGLM <- GLM[c("GLMstats_alldata", "Modelstats")]
df <- GLM["df"]



# Read in finished data frame with models ---------------------------------

ptd <- file.path("C:", "Data", "Uni", "Masterarbeit", "data")
ptp <- file.path("C:", "Data", "Uni", "Masterarbeit", "plots")


# Read in all merge_data.R files
leadtimes <- c(6, 12, 18, 24)
days <- c(0, 1, 2)

gc()
df <- list()
for (i in leadtimes) {
  df[[i]] <- readRDS(file.path(ptd, "MERGED", sprintf("EC_ALD_MOD_%02d.rds", i)))
}
allstatsGAM <- readRDS(file.path(ptd, "allstatsGAM.rds"))
allstatsGLM <- readRDS(file.path(ptd, "allstatsGLM.rds"))

EC <- readRDS(file.path(ptd, "ECstats.rds"))
pers <- saveRDS(file.path(ptd, "persstats.rds"))

# Recalculate Modelstats for alldata model
#Model_name <- "GLM"
#Modelstats_alldata <- data.frame()
#for (i in leadtimes) {
#  for (j in days) {
#    
#    #i <- 6
#    #j <- 0
#    
#    Modelstats_alldata <- stats(Modelstats_alldata, i+24*j, df[[i]]$aldis_bin, df[[i]][[sprintf("pred_%s%02d_bin", Model_name, i+24*j)]], df[[i]][[sprintf("pred_%s%02d_num_bin", Model_name, i+24*j)]])
#    
#  }
#}


# RMSE, AUC, BS plots -----------------------------------------------------


#allstatsGLM <- readRDS(file.path(ptd, "GSMallstats.rds"))
#allstatsGLM <- list(GLMstats_alldata = GLMallstats[[1]], Modelstats = GLMallstats[[2]])

GAMMittel <- data.frame()
GLMMittel <- data.frame()

rownames <- c()
for (j in days) {
  for (i in leadtimes) {
    cat(i+24*j, "\n")
    rownames <- c(rownames, i+24*j)
    GAMMittel <- rbind(GAMMittel, data.frame(as.list(colMeans(allstatsGAM[["Modelstats"]][[i+24*j]])),
                       SDRMSE = sd(allstatsGAM[["Modelstats"]][[i+24*j]][["RMSE"]]),
                       SDAUC = sd(allstatsGAM[["Modelstats"]][[i+24*j]][["AUC"]]),
                       SDBS = sd(allstatsGAM[["Modelstats"]][[i+24*j]][["BS"]])
                       ))
    GLMMittel <- rbind(GLMMittel, data.frame(as.list(colMeans(allstatsGLM[["Modelstats"]][[i+24*j]])),
                      SDRMSE = sd(allstatsGAM[["Modelstats"]][[i+24*j]][["RMSE"]]),
                      SDAUC = sd(allstatsGAM[["Modelstats"]][[i+24*j]][["AUC"]]),
                      SDBS = sd(allstatsGAM[["Modelstats"]][[i+24*j]][["BS"]])
                      ))
    
    
  }
}
row.names(GAMMittel) <- rownames
row.names(GLMMittel) <- rownames


EC <- data.frame()
pers <- data.frame()

for (j in days) {
  for (i in leadtimes) {
    #i <- 6
    #j <- 0
    
    EC <- stats(EC, i+24*j, df[[i]]$aldis_bin, df[[i]][[sprintf("litota_bin_%02d", i+24*j)]], df[[i]][[sprintf("litota_bin_%02d", i+24*j)]] )
    pers <- stats(pers, i+24*j, df[[i]]$aldis_bin, df[[i]][[sprintf("aldis_bin_pers_%02d", i+24*j)]], df[[i]][[sprintf("aldis_bin_pers_%02d", i+24*j)]] )
  }
}

saveRDS(EC, file.path(ptd, "ECstats.rds"))
saveRDS(pers, file.path(ptd, "persstats.rds"))

#saveRDS(GLM_coefficients, file.path(ptd, "GLM_coefficients.rds"))

lw <- 0.7
al <- 1
colr <- hue_pal()(4)
text_size <- 17

#library("ggrepel")
#library("ggpp")

for (s in c("BS", "AUC")) { # "RMSE", 
  #score <- s
  sdname <- sprintf("SD%s", s)
  stitel <- ifelse(s=="BS", "Brier score", s)
  
  stats_df <- data.frame(
    expand.grid(leadtimes = seq(6, 72, 6),
                model = c("ECMWF", "GAM", "GLM", "Persistence")),
    score = c(EC[[s]], GAMMittel[[s]], GLMMittel[[s]], pers[[s]]),
    sd = c(NA[1:12], GAMMittel[[sdname]], GLMMittel[[sdname]], NA[1:12])
    )
  maxscore <- max(stats_df$score)
  #if (s == "AUC") {
  #  maxscore <- 0.98
  #}
  nhalfsteps <- 14
  halfstep <- maxscore/nhalfsteps
  minorbreaks <- ggpubr::get_breaks(n = nhalfsteps+1, halfstep)(c(0, maxscore))
  delta <- 0
  while (max(minorbreaks) <= maxscore) {
    delta <- delta + 1/1000
    minorbreaks <- ggpubr::get_breaks(n = nhalfsteps+1, halfstep)(c(0, maxscore+delta*halfstep))
    cat(maxscore+delta*halfstep,"\n")
  }
  breaks <- minorbreaks[seq(1, length(minorbreaks), 2)]
  if (s == "AUC") {
    minorbreaks <- seq(0, 1, 0.1)
    breaks <- c(0,0.2,0.4,0.5,0.6,0.8,1)
  }
  #cat(minorbreaks, "\n")
  #cat(breaks, "\n")
  #cat(length(minorbreaks), "\n")
  
  
  Model_stats_plot <- ggplot(data = stats_df, aes(x = leadtimes, y = score, color = model)) +
    geom_line(linewidth = lw, alpha = al) +
    {if (s == "AUC") { list(geom_hline(yintercept = 0.5, color = "grey50", linewidth = 0.5)) }} +
    geom_errorbar(aes(ymin = score - sd, ymax = score + sd,  group = model), width = 2, #color = "red",
                  #position = position_nudge(x = 1)
                  #position = position_nudge_center()
                  position = position_dodge(width = 2)
                  #position = "jitter"
                  ) +
    scale_color_manual(name = "Models",
                       #breaks = c("ya", "y1", "y2", "y3"),
                       values = c("ECMWF" = colr[2],
                                  "GAM" = colr[3],
                                  "GLM" = colr[4],
                                  "Persistence" = colr[1]
                                  #"persistence +1 day" = "pink",
                                  #"BAM +0 day" = "darkgreen"#,
                                  #"GLM +0 day" = "green"
                       )) +
    scale_x_continuous(name = "Lead time (hours)",
                       breaks = seq(6, 72, 6),
                       labels = ~ sprintf("%d", .x),
                       limits = c(6, 72),
                       expand = c(0, 0) ) +
    scale_y_continuous(name = stitel,
                       position = "left",
                       breaks = breaks, #ggplot_breaks(limits = c(0, maxscore), N = 7, max_breaks = 10, include_bounds = FALSE), #get_breaks(n = 7, by = step, from = 0),
                       minor_breaks = minorbreaks, #ggplot_breaks(limits = c(0, maxscore), N = 14, max_breaks = 20, include_bounds = FALSE),# get_breaks(n = 14, by = halfstep, from = 0), #seq(0, max(CSI)+0.02, 0.02),
                       limits = c(0, max(minorbreaks)), # max(CSI)
                       expand = c(0, 0) ) +
    labs(title = sprintf("%s for all 12 lead times", stitel)) +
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
  
  save_stat(Model_stats_plot, file.path(ptp, sprintf("Models_%s.svg", s)), width = 7)
  
}





# GAM Model effects -------------------------------------------------------




#df <- list()
#i <- 6

#fp <- file.path(ptd, "MERGED",
#                sprintf("EC_ALD_%02dh_to_%02dh.rds", (i -6), i))
#df[[i]] <- readRDS(fp)


#EC_ALD_MOD_06 <- readRDS("C:/Data/Uni/Masterarbeit/data/MERGED/EC_ALD_MOD_06.rds")
#EC_ALD_MOD_06 <- readRDS("C:/Data/Uni/Masterarbeit/data/MERGED/EC_ALD_MOD_06.rds")

#sum(is.na(EC_ALD_MOD_06$litota_bin_54)) # 0

#plot()

#sum(EC_ALD_MOD_06$litota_bin_54<10^(-3) & EC_ALD_MOD_06$litota_bin_54!=0)


#sum(EC_ALD_MOD_06$litota_bin_54==0) + sum(EC_ALD_MOD_06$litota_bin_54==1)
#sum(EC_ALD_MOD_06$litota_bin_54==1)
#length(EC_ALD_MOD_06$litota_bin_54)
#length(EC_ALD_MOD_06$litota_bin_06)

#summary

#which(df[[i]][[sprintf("pred_BAM%02d_num_bin", i)]]==a)
gc()
#library("Cairo")
library("mgcv")


for (j in days) {
  for (i in leadtimes) {
    # j <- 2
    # i <- 24
    #Model_alldata <- list()
    #Model_alldata[[i+24*j]] <- readRDS(file.path(ptd, sprintf("Model_%s_test_leadtime_%02d.rds", "BAM", i+24*j)))
    
    Model_alldata <- readRDS(file.path(ptd, sprintf("Model_%s_leadtime_%02d.rds", "BAM", i+24*j)))
    cat("Lead time", i+24*j, "\n")
    
    #Model_alldatanew <- readRDS(file.path(ptd, sprintf("Modelnew_%s_leadtime_%02d.rds", "BAM", i+24*j)))
    
    #Model_alldatanewreplaced30 <- readRDS(file.path(ptd, sprintf("Modelnewreplaced30_%s_leadtime_%02d.rds", Model_name, i+24*j)))
    
    #Model_alldatanew2 <- readRDS(file.path(ptd, sprintf("Modelnew2_%s_leadtime_%02d.rds", Model_name, i+24*j)))
    
    # save plot
    #png(filename = file.path(ptp, sprintf("BAM_effect_%02d.png", i+24*j)), width = 1000, height = 2000)
    #par(mfrow=c(4,2))
    # plot effects
    ##plot.gam()
    #plot(Model_alldata, rug = TRUE, pages = 1) # , all.terms = TRUE
    #dev.off()
    
    #sum(Model_alldata$coefficients - Model_alldatanew$coefficients)
    #sum(Model_alldata$wt - Model_alldatanew$wt)
    #sum(Model_alldata$y - Model_alldatanew$y)
    #sum(Model_alldata$prior.weights - Model_alldatanew$prior.weights)
    
    
    #sum(Model_alldata$coefficients - Model_alldatanewreplaced30$coefficients)
    #sum(Model_alldata$wt - Model_alldatanewreplaced30$wt)
    #sum(Model_alldata$y - Model_alldatanewreplaced30$y)
    #sum(Model_alldata$prior.weights - Model_alldatanewreplaced30$prior.weights)
    #plot(Model_alldata, residuals = TRUE)
    #dev.off()
    
    # partial_effects <- predict.gam(Model_alldata, type = "terms")
    
    #, terms = "s(x1)"
    #par(ask=F)
    #devAskNewPage(ask = FALSE)
    #
    #dev.off()
    a <- plot.gam(Model_alldata, select = 0) #, all.terms = TRUE)#, rug = TRUE)#, pages = 1, residuals = TRUE)
    
    #a <- plot.gam(Model_alldatanewreplaced30)#, rug = TRUE)#, pages = 1, residuals = TRUE)
    
    #save_stat(a[[1]], file.path(ptp, sprintf("BAM_effect_%02d.png", i+24*j)))

    
    #asdf <- effects(Model_alldata)
    
    xnames <- data.frame(model = c("height", "yday", "longitude", "latitude"),
                         xname = c("Height (m MSL)", "Day of the year", "Longitude (°E)", "Latitude (°N)"))
    
    
    maxy <- c()
    miny <- c()
    for (e in 1:8) {
      maxy <- max(c(maxy, a[[e]]$fit + a[[e]]$se))
      miny <- min(c(miny, a[[e]]$fit - a[[e]]$se))
    }
    
    maxscore <- maxy
    minscore <- miny
    #if (s == "AUC") {
    #  maxscore <- 0.98
    #}
    nhalfsteps <- 12
    halfstep <- (maxscore - minscore)/nhalfsteps
    minorbreaks <- ggpubr::get_breaks(n = nhalfsteps+1, halfstep)(c(minscore, maxscore))
    delta <- 0
    while (max(minorbreaks) <= maxscore) {
      delta <- delta + 1/1000
      minorbreaks <- ggpubr::get_breaks(n = nhalfsteps+1, halfstep)(c(minscore, maxscore+delta*halfstep))
      cat(maxscore+delta*halfstep,"\n")
    }
    delta <- 0
    while (min(minorbreaks) >= minscore) {
      delta <- delta + 1/1000
      minorbreaks <- ggpubr::get_breaks(n = nhalfsteps+1, halfstep)(c(minscore-delta*halfstep, maxscore))
      cat(maxscore+delta*halfstep,"\n")
    }
    breaks <- minorbreaks[seq(1, length(minorbreaks), 2)]
    
    
    
    p_obj <- list()
    
    
    for (e in 1:8) {
      # e <- 3
      y <- a[[e]]$xlab
      
      if (grepl("yday", y, fixed=TRUE)) {
        yday <- as.POSIXct(as.Date("20230101", format = "%Y%m%d")) + a[[e]]$x*24*3600
        sm_df <- as.data.frame(a[[e]][c("x", "se", "fit")])
        sm_df$x <- yday
      } else {
        #p_obj[[i]] <- a[[i]]
        sm_df <- as.data.frame(a[[e]][c("x", "se", "fit")])
        #data_df <- as.data.frame(a[[e]][c("raw", "p.resid")])
      }
      
      
      #grepl("height", a[[e]]$ylab, fixed = TRUE)
      #a[[e]]$ylab
      
      if (grepl("height", y, fixed = TRUE)) {
        set_scale_x <- list(scale_x_continuous(name = xnames$xname[which(xnames$model == a[[e]]$xlab)],
                                               breaks = c(seq(0, 2900, 500), round(max(a[[e]]$x))),
                                               #minor_breaks = minorbreaks,
                                               limits = c(min(a[[e]]$x), max(a[[e]]$x)),
                                               expand = c(0, 0)),
                            coord_cartesian(clip = "off")
                            #coord_cartesian(xlim = c(0, 2900), ylim = c(0, maxy), clip = "on")
                            )
      } else if (grepl("yday", y, fixed=TRUE)) {
        set_scale_x <- list(scale_x_datetime(name = xnames$xname[which(xnames$model == a[[e]]$xlab)],
                                             breaks = c(as.POSIXct(as.Date("20230301", format = "%Y%m%d")),
                                                        as.POSIXct(as.Date("20230601", format = "%Y%m%d")),
                                                        as.POSIXct(as.Date("20230901", format = "%Y%m%d")),
                                                        as.POSIXct(as.Date("20231201", format = "%Y%m%d"))
                                                        ),
                                             #date_breaks = "2 months",# breaks_width("1 year"),
                                             date_minor_breaks = "1 month", #minor_breaks_width("1 month", "0 days"),
                                             date_labels = "%b",
                                             limits = c(min(yday), max(yday)),
                                             expand = c(0, 0) )
                            )
          #scale_x_continuous(name = xnames$xname[which(xnames$model == a[[e]]$xlab)],
          #                                     breaks = c(seq(-1, 1, 0.5)),
          #                                     #minor_breaks = minorbreaks,
          #                                     #limits = c(-1, 1),
          #                                     expand = c(0, 0)
        #))
      } else if (grepl("long", y, fixed=TRUE)) {
        set_scale_x <- list(scale_x_continuous(name = xnames$xname[which(xnames$model == a[[e]]$xlab)],
                                               labels = ~ round(.x, 1),
                                               breaks = c(min(a[[e]]$x), seq(9, 16, 1), max(a[[e]]$x)), # c(8.1, seq(9, 16, 1), 16.9),
                                               #minor_breaks = minorbreaks,
                                               limits  = c(min(a[[e]]$x), max(a[[e]]$x)),
                                               expand = c(0, 0))#,
                            #coord_cartesian(xlim = c(8.1, 16.9), ylim = c(0, maxy), clip = "on"
                            )
      } else if (grepl("lat", y, fixed=TRUE)) {
        set_scale_x <- list(scale_x_continuous(name = xnames$xname[which(xnames$model == a[[e]]$xlab)],
                                               labels = ~ round(.x, 1),
                                               breaks = c(min(a[[e]]$x), seq(46, 49, 1), max(a[[e]]$x)), # c(45.1,seq(46, 49, 1), 49.9),
                                               #minor_breaks = minorbreaks,
                                               limits = c(min(a[[e]]$x), max(a[[e]]$x)),
                                               expand = c(0, 0)
        )#,
        #coord_cartesian(xlim = c(45.1, 49.9), ylim = c(0, maxy), clip = "on")
        )
      }
      
      
      

      if (grepl(sprintf("fac_%02d0", i+24*j), a[[e]]$ylab)) {
        set_margin <- theme(plot.margin = grid::unit(c(3, 0, 0, 0), "mm")) # top, right, bottom, and left)
        #set_scale_y <- scale_y_continuous(name = "0",
        #                                  breaks = breaks,
        #                                  #labels = ~ sprintf("%02d", .x),
        #                                  limits = c(min(minorbreaks), max(minorbreaks)),
        #                                  expand = c(0, 0) )
      } else if (grepl(sprintf("fac_%02d1", i+24*j), a[[e]]$ylab)) {
        set_margin <- theme(plot.margin = grid::unit(c(3, 0, 0, 3), "mm")) # top, right, bottom, and left)
        #set_scale_y <- scale_y_continuous(name = "1",
        #                                  breaks = breaks,
        #                                  #labels = ~ sprintf("%02d", .x),
        #                                  limits = c(min(minorbreaks), max(minorbreaks)),
        #                                  expand = c(0, 0) )
      }
      

      rangey <- max(minorbreaks) - min(minorbreaks)
      ymin <- min(minorbreaks) + rangey * 1.08
      ymax <- ymin
      xmin <- 2900/2
      xmax <- xmin
      text_size <- 17
      
      ## plot
      p_obj[[e]] <- ggplot(sm_df, aes(x = x, y = fit)) +
        #geom_rug(data = data_df, mapping = aes(x = raw, y = NULL),
        #         sides = "b") +
        #geom_point(data = data_df, mapping = aes(x = raw, y = p.resid)) +
        geom_hline(yintercept = 0, color = "grey50", linewidth = 0.5) +
        geom_ribbon(aes(ymin = fit - se, ymax = fit + se, y = NULL),
                    alpha = 0.3) +
        geom_line() +
        set_scale_x +
        #set_margin +
        scale_y_continuous(name = NULL, #substr(a[[e]]$ylab, nchar(a[[e]]$ylab), nchar(a[[e]]$ylab)),
                           breaks = c(breaks),
                           #labels = ~ sprintf("%02d", .x),
                           limits = c(min(minorbreaks), max(minorbreaks)),
                           expand = c(0, 0) ) +
        theme(legend.position = "right",
              plot.margin = grid::unit(c(3, 6, 0, 1), "mm"), # top, right, bottom, and left
              text = element_text(size = text_size, color = "black"),
              plot.background = element_rect(fill = "transparent",
                                             colour = NA_character_),
              panel.background = element_rect(fill = "transparent",
                                              colour = NA_character_),
              axis.text = element_text(color = "black"),
              panel.border = element_rect(colour = NA_character_,
                                          fill = NA, linewidth = 0.5),
              #panel.border = element_rect(colour = "gray90",
              #                            fill = NA, linewidth = 0.5),
              panel.grid.major = element_line(linewidth = 0.5, color = "gray90"),
              panel.grid.minor.y = element_line(linewidth = 0.5, color = "gray90"),
              #panel.grid.minor.x = element_line(linewidth = 0.5, color = "gray90"),
              #panel.grid.minor.x = element_line(color = NA_character_)
        ) +
        {if (e == 1) {list(annotation_custom(
          grob = text_grob("No lightning", size = text_size, color = "black", face = "bold"),
          ymin = ymin , ymax = ymax,
          xmin = xmin, xmax = xmax))}} +
        {if (e == 2) {list(annotation_custom(
          grob = text_grob("At least one lightning", size = text_size, color = "black", face = "bold"),
          ymin = ymin , ymax = ymax,
          xmin = xmin, xmax = xmax))}} +
        {if (grepl("yday", y, fixed=TRUE)) {theme(panel.grid.minor.x = element_line(linewidth = 0.5, color = "gray90"))}
          else {theme(panel.grid.minor.x = element_line(color = NA_character_))}}
      
    }
    
    
    #p_obj[[2]]
    
    
    empty_plot <- as_ggplot(gtable(unit(1,"mm"), unit(1,"mm")))
    
    plot_heights <- c(0.08, 1, 1, 1, 1) # 2#c(0.080, 1, 1)
    plot_width <- 3#3.7 #4.9 3.4
    label_x_indent <- c(rep(c(0,0,0),3)) #0.11 0.035 0.022
    label_y_indent <- 1.02
    
    text_size <- 17
    color_bg <- "#FFFFFF"
    effects <- ggarrange(empty_plot, empty_plot,
                         p_obj[[1]], p_obj[[2]],
                         p_obj[[3]], p_obj[[4]],
                         p_obj[[5]], p_obj[[6]],
                         p_obj[[7]], p_obj[[8]],
                         labels = c("", "",
                                    "", "",
                                    "", "",
                                    "", "",
                                    "", "",
                                    "", ""),
                         font.label = list(size = text_size, color = "black",
                                           face = "bold", family = NULL),
                         nrow = 5, ncol = 2,
                         heights = plot_heights,
                         widths = plot_width, #c(plot_width, 1, plot_width, 0.2),
                         legend = "none",
                         label.x = label_x_indent, label.y = label_y_indent,
                         hjust = 0, vjust = 0#, font.label = list(size = text_size)
    ) #+
    #theme(plot.margin = margin(0,0,0,0, "mm"))
    
    
    # Add title to figure
    effects <-
      annotate_figure(effects,top = text_grob(
        sprintf("GAM effects for lead time +%02d h", i+24*j),
        color = "black", face = "bold", size = text_size))
    
    k <- 1.5
    # Save the plot
    save_stat(effects, file.path(ptp, sprintf("Effects_GAM_%02d.svg", i+24*j)), width = 6*k, height = 8*k, bg = color_bg)
    
    
    
    
    
    #a <- plot(Model_alldata, rug = TRUE, pages = 1)
    
    #CairoPNG(file = file.path(ptp, sprintf("BAM_effect_%02d.png", i+24*j)),
    #         width = 1000, height = 2000, res = 150)
    #par(mfrow=c(4,2))
    #a[[1]]
    #a[[2]]
    #a[[3]]
    #a[[4]]
    #a[[5]]
    #a[[6]]
    #a[[7]]
    #a[[8]]
    #dev.off()
    
    
    #CairoPNG(file = file.path(ptp, sprintf("BAM_effect_%02d.png", i+24*j)),
    #         width = 1000, height = 2000, res = 150)
    #par(mfrow=c(4,2))
    #plot(Model_alldata, rug = TRUE, pages = 1)
    #dev.off()
    
    
    
    rm(Model_alldata, a, effects)
    gc()
    
  }
  
}



Model_alldata |>
  modelbased::estimate_relation(length = 50) |>
  plot()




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




# GLM model effects -------------------------------------------------------
# 
ptd <- file.path("C:", "Data", "Uni", "Masterarbeit", "data")
ptp <- file.path("C:", "Data", "Uni", "Masterarbeit", "plots")


# Read in all merge_data.R files
leadtimes <- c(6, 12, 18, 24)
days <- seq(0,2)


yday <- seq(1,365,1)

ysin <- sin(2*pi*yday/365)
ycos <- cos(2*pi*yday/365)
ysin2 <- sin(2*2*pi*yday/365)
ycos2 <- cos(2*2*pi*yday/365)

hcl1 <- diverging_hcl(n = 7, h = c(260, 0), c = 100, l = c(50, 90), power = 1)
text_size <- 17

ddata <- expand.grid(yday = yday,
                     #colr = c("Sin(yday*2\U03C0/365)",
                     #          "Cos(yday*2\U03C0/365)",
                     #          "Sin(2*yday*2\U03C0/365)",
                     #          "Cos(2*yday*2\U03C0/365)")
                     colr = c("Sin(x)",
                              "Cos(x)",
                              "Sin(2*x)",
                              "Cos(2*x)"))
ddata$y = c(ysin, ycos, ysin2, ycos2)

sincosplt <- ggplot(NULL, aes(x = as.Date("2018-12-31") + yday)) +
  geom_line(aes(y = ddata$y[1:365], color = ddata$colr[1:365]), linewidth = 1.5) +
  geom_line(aes(y = ddata$y[(1*365+1):(2*365)], color = ddata$colr[(1*365+1):(2*365)]), linewidth = 1.5) +
  geom_line(aes(y = ddata$y[(2*365+1):(3*365)], color = ddata$colr[(2*365+1):(3*365)]), linewidth = 1) +
  geom_line(aes(y = ddata$y[(3*365+1):(4*365)], color = ddata$colr[(3*365+1):(4*365)]), linewidth = 1) +
  geom_hline(yintercept = 0, color = "grey50", linewidth = 0.5) +
  #geom_line(aes(y = ysin, color = "Sine), linewidth = 1.5) +
  #geom_line(aes(y = ycos, color = "Cosine"), linewidth = 1.5) +
  #geom_line(aes(y = ysin2, color = "Sine 2"), linewidth = 1) +
  #geom_line(aes(y = ycos2, color = "Cosine 2"), linewidth = 1) +
  #scale_color_manual(name = "",
  #                   breaks = c("Sine",
  #                              "Cosine",
  #                              "Sine 2",
  #                              "Cosine 2"),
  #                   values = c("Sine" = hcl1[7],
  #                              "Cosine" = hcl1[1],
  #                              "Sine 2" = hcl1[6],
  #                              "Cosine 2" = hcl1[2])) +
  #scale_color_manual(name = "",
  #                   breaks = c("Sine",
  #                               "Cosine",
  #                               "Sine 2",
  #                               "Cosine 2"),
  #                   values = c("Sine" = hcl1[7],
  #                              "Cosine" = hcl1[1],
  #                              "Sine 2" = hcl1[6],
  #                              "Cosine 2" = hcl1[2]))
  scale_color_manual(name = NULL,# x = yday*2\U03C0/365
                     #breaks = c("Sine",
                     #            "Cosine",
                     #            "Sine 2",
                     #            "Cosine 2"),
                     values = c(hcl1[7],
                                hcl1[1],
                                hcl1[6],
                                hcl1[2])) +
  scale_x_date(name = NULL,
               date_breaks = "1 month",
               date_labels = "%b",
               #breaks = c(1, seq(30, 335, 30), 365),
               limits = c(as.Date("2019-01-01"), as.Date("2019-12-31")),
               expand = c(0, 0),
               sec.axis = dup_axis()
               #position = "bottom"
  ) +
  scale_y_continuous(name = NULL,
                     position = "left",
                     breaks = c(-1, -0.5, 0, 0.5, 1), 
                     limits = c(-1, 1),
                     expand = c(0, 0)
  ) +
  labs(title = "GLM day of the year inclusion") +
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


save_stat(sincosplt, file.path(ptp, "sinecosineplot.svg"), width = 9)

save_cairo <- function(plt, ptp, width = 7, height = 5) {
  cairo_pdf(ptp, width = width, height = height)
  print(plt)
  dev.off()
}

save_cairo(sincosplt, file.path(ptp, "sinecosineplot.pdf"), width = 9)



# Takes about 20 minutes:

# rm(df)

ptd <- file.path("C:", "Data", "Uni", "Masterarbeit", "data")
ptp <- file.path("C:", "Data", "Uni", "Masterarbeit", "plots")


# Read in all merge_data.R files
leadtimes <- c(6, 12, 18, 24)
days <- seq(0,2)

gc()

GLM_coefficients <- list()

for (j in days) {
  for (i in leadtimes) {
    # i <- 6
    # j <- 0
    
    GLM <- readRDS(file.path(ptd, sprintf("Model_%s_leadtime_%02d.rds", "GLM", i+24*j)))
    cat("Lead time", i+24*j, "\n")
    GLM_coefficients[[i+24*j]] <- GLM$coefficients
    #mydf1 <- ggpredict(GLM)#, type = "response")
    mydf2 <- ggeffect(GLM)#, nsim = 20)
    rm(GLM)
    gc()
    a <- plot(mydf2) #, limit_range = TRUE) #, show_data = TRUE) 
    
    maxy <- c()
    miny <- c()
    litota <- sprintf("litota_bin_%02d", i+24*j)
    
    for (y in c("height", "ydaysin", "ydaycos", "ydaysin2", "ydaycos2", litota, "longitude", "latitude")) {
      conv <- 100
      a[[y]]$data$predicted <- conv * a[[y]]$data$predicted
      a[[y]]$data$std.error <- conv * a[[y]]$data$std.error
      a[[y]]$data$conf.low <- conv * a[[y]]$data$conf.low
      a[[y]]$data$conf.high <- conv * a[[y]]$data$conf.high
      
      maxy <- max(c(maxy, a[[y]]$data$predicted + a[[y]]$data$std.error))
      miny <- min(c(miny, a[[y]]$data$predicted + a[[y]]$data$std.error))
    }
    
    #b <- list()
    
    maxscore <- maxy
    #if (s == "AUC") {
    #  maxscore <- 0.98
    #}
    nhalfsteps <- 12
    halfstep <- maxscore/nhalfsteps
    minorbreaks <- ggpubr::get_breaks(n = nhalfsteps+1, halfstep)(c(0, maxscore))
    delta <- 0
    while (max(minorbreaks) <= maxscore) {
      delta <- delta + 1/1000
      minorbreaks <- ggpubr::get_breaks(n = nhalfsteps+1, halfstep)(c(0, maxscore+delta*halfstep))
      cat(maxscore+delta*halfstep,"\n")
    }
    breaks <- minorbreaks[seq(1, length(minorbreaks), 2)]
    
    
    for (y in c("height", "ydaysin", "ydaycos", "ydaysin2", "ydaycos2", litota, "longitude", "latitude")) {
      # y = "height"
      # y = "ydaysin"
      # y = "longitude"
      # y = "latitude"
      xnames <- data.frame(model = c("height", "ydaysin", "ydaycos", "ydaysin2", "ydaycos2", litota, "longitude", "latitude"),
                           xname = c("Height (m MSL)", "Sin(x)", "Cos(x)", "Sin(2x)", "Cos(2x)", "litota6 (ECMWF)", "Longitude (°E)", "Latitude (°N)"))
      
      text_size <- 17
      
      if (y == "height") {
        set_scale_x <- list(scale_x_continuous(name = xnames$xname[which(xnames$model == y)],
                                          breaks = c(seq(0, 2900, 500), 2900),
                                          #minor_breaks = minorbreaks,
                                          #limits = c(0, 2900),
                                          expand = c(0, 0)),
                            coord_cartesian(xlim = c(0, 2900), ylim = c(0, minorbreaks[length(minorbreaks)]), clip = "on"))
      } else if (grepl("yday", y, fixed=TRUE)) {
        set_scale_x <- list(scale_x_continuous(name = xnames$xname[which(xnames$model == y)],
                                          breaks = c(seq(-1, 1, 0.5)),
                                          #minor_breaks = minorbreaks,
                                          #limits = c(-1, 1),
                                          expand = c(0, 0)
                                          ))
      } else if (grepl("litota", y, fixed=TRUE)) {
        set_scale_x <- list(scale_x_continuous(name = xnames$xname[which(xnames$model == y)],
                                          breaks = c(seq(0, 1, 1)),
                                          #minor_breaks = minorbreaks,
                                          #limits = c(0, 1),
                                          expand = c(0, 0)))
      } else if (grepl("long", y, fixed=TRUE)) {
        set_scale_x <- list(scale_x_continuous(name = xnames$xname[which(xnames$model == y)],
                                               labels = ~ round(.x, 1),
                                          breaks = c(8.1, seq(9, 16, 1), 16.9), # seq(9, 16, 1), # c(8.1, seq(9, 16, 1), 16.9),
                                          #minor_breaks = minorbreaks,
                                          #limits  = c(8.1, 16.9),
                                          expand = c(0, 0)),
                            coord_cartesian(xlim = c(8.1, 16.9), ylim = c(0, minorbreaks[length(minorbreaks)]), clip = "on"))
      } else if (grepl("lat", y, fixed=TRUE)) {
        set_scale_x <- list(scale_x_continuous(name = xnames$xname[which(xnames$model == y)],
                                               labels = ~ round(.x, 1),
                                          breaks = c(45.1,seq(46, 49, 1), 49.9), # seq(46, 49, 1), # c(45.1,seq(46, 49, 1), 49.9),
                                          #minor_breaks = minorbreaks,
                                          #limits = c(45.1, 49.9),
                                          expand = c(0, 0)
                                          ),
                            coord_cartesian(xlim = c(45.1, 49.9), ylim = c(0, minorbreaks[length(minorbreaks)]), clip = "on"))
      }
      
      #b[[y]] <- ggplot() +
      #  geom_ribbon(aes(x = a[[y]]$data$x,
      #                  ymin = a[[y]]$data$conf.low, # a[[y]]$data$predicted - 
      #                  ymax = a[[y]]$data$conf.high), # a[[y]]$data$predicted + 
      #              fill = "grey70") +
      #  geom_line(aes(x = a[[y]]$data$x, y = a[[y]]$data$predicted)) +
      #  scale_x_continuous(name = xnames$xname[which(xnames$model == y)],
      #                     #position = "left",
      #                     breaks = c(seq(0, 2900, 500), 3000),
      #                     #minor_breaks = minorbreaks,
      #                     limits = c(0, 3000),
      #                     expand = c(0, 0)
      #                     )
      a[[y]] <- a[[y]] +
        set_scale_x +
        #scale_x_continuous(name = xnames$xname[which(xnames$model == y)]) +
        #scale_y_continuous(limits = c(0, maxy)) +
        scale_y_continuous(name = "%",
                           position = "left",
                           breaks = breaks, 
                           minor_breaks = minorbreaks,
                           limits = c(0, minorbreaks[length(minorbreaks)]),
                           expand = c(0, 0)
        ) +
        labs(title = NULL) +
        theme(legend.position = "right",
              plot.margin = grid::unit(c(3, 6, 0, 0), "mm"), # top, right, bottom, and left
              text = element_text(size = text_size, color = "black"),
              plot.background = element_rect(fill = "transparent",
                                             colour = NA_character_),
              panel.background = element_rect(fill = "transparent",
                                              colour = NA_character_),
              axis.text = element_text(color = "black"),
              axis.title = element_text(color = "black"),
              #axis.line = element_line(linewidth = 0.5, color = "orange"),
              panel.border = element_rect(colour = NA_character_,
                                          fill = NA, linewidth = 0.5),
              #panel.border = element_rect(colour = "gray90",
              #                            fill = NA, linewidth = 0.5),
              panel.grid.major = element_line(linewidth = 0.5, color = "gray90"),
              panel.grid.minor.y = element_line(linewidth = 0.5, color = "gray90"),
              panel.grid.minor.x = element_line(color = NA_character_)) #+
        #coord_cartesian(clip = 'off')
      
    }
    
    #a[["height"]] + scale_y_continuous(limits = c(0, maxy))
    #c <- ggplot(data = NULL) +
    #  theme(panel.background = element_rect(fill = "transparent",
    #                                        colour = NA_character_))
    #                                       
    effects <- ggarrange(a$height, a[[litota]],
                         a$ydaysin, a$ydaycos,
                         a$ydaysin2, a$ydaycos2,
                         a$longitude, a$latitude,
                         ncol = 2, nrow = 4)
    #effects <- ggarrange(a$height, a$ydaysin,
    #                     a$ydaycos, a$ydaysin2,
    #                     a$ydaycos2, a[[litota]],
    #                     a$longitude, a$latitude,
    #                     ncol = 2, nrow = 4)
    #effects <- ggarrange(a$height, c, a$ydaysin, c,
    #                     a$ydaycos, c, a$ydaysin2, c,
    #                     a$ydaycos2, c, a[[litota]], c,
    #                     a$longitude, c, a$latitude, c,
    #                     ncol = 4, nrow = 4,
    #                     widths = c(1, 0.1, 1, 0.1))
    #effects <- ggarrange(b$height, b$ydaysin,
    #                     b$ydaycos, b$ydaysin2,
    #                     b$ydaycos2, b[[litota]],
    #                     b$longitude, b$latitude,
    #                     ncol = 2, nrow = 4)
    
    effects <-
      annotate_figure(effects,top = text_grob(
        sprintf("GLM effects for lead time +%02d h", i+24*j),
        color = "black", face = "bold", size = text_size))
    
    color_bg <- "#FFFFFF"
    
    k <- 1.5
    # Save the plot
    save_stat(effects, file.path(ptp, sprintf("Effects_GLM_%02d.svg", i+24*j)), width = 6*k, height = 8*k, bg = color_bg)
    
    rm(GLM, mydf2, a, effects)
    gc()
    
  }
}

saveRDS(GLM_coefficients, file.path(ptd, "GLM_coefficients.rds"))






#sum(df[[18]]$pred_BAM18_num_bin)
#sum(df[[18]]$pred_GLM18_num_bin)
#sum(df[[18]]$aldis_bin)

#summary(df[[18]]$aldis_bin)
#summary(df[[18]]$pred_BAM18_num_bin)
#summary(df[[18]]$pred_GLM18_num_bin)


#mean(df[[18]]$aldis_bin- df[[18]]$pred_BAM18_num_bin)
#mean(df[[18]]$aldis_bin- df[[18]]$pred_GLM18_num_bin)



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
  # do sum on columns that have abs or bin in them, do mean for the rest of them
  predic_abs <- grepl("abs", collogi, fixed = TRUE)# & !grepl("bin", collogi, fixed = TRUE)
  predic_bin <- grepl("bin", collogi, fixed = TRUE)
  #asdf <- x[,predic1]
  #predic2 <- grepl("abs", collogi, fixed = TRUE) & !grepl("bin", collogi, fixed = TRUE)
  #collogi[]
  excl <- collogi %in% c("time", "year", "season", "month", "day", "hour",
                         "longitude", "latitude", "area", "height", "yday",
                         "ydaysin","ydaycos","ydaysin2","ydaycos2")
  excl_fac <- grepl("fac", collogi, fixed = TRUE)
  
  dat1 <- x %>%
    group_by(longitude, latitude) %>%
    summarise_if(.predicate =  (!predic_abs & !predic_bin) & !excl & !excl_fac, .funs = mean)
  
  dat2 <- x %>%
    group_by(longitude, latitude) %>%
    summarise_if(.predicate =  (predic_abs | predic_bin) & !excl & !excl_fac, .funs = sum)
  
  dat <- inner_join(dat1, dat2, by = c("longitude", "latitude"))
  dat <- dat[, c("longitude", "latitude", collogi[!excl & !excl_fac])]
  dat <- arrange(dat, longitude, latitude)
  rm(dat1, dat2)
  return(dat)
}


dat <- list()

for (i in leadtimes) {
  # i <- 18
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
perc<- 100


set_mean_plots <- function(scale_limits_x, scale_limits_y,
                      a, c, rnd_sum, text_size,
                      set_sum_xxyy,
                      b = "%") { # " \U2607 " # quote(" \U000026A1 ")
  
  return(list(
    
    coord_sf(xlim = scale_limits_x, ylim = scale_limits_y,
             clip = 'off', expand = FALSE),
    
    annotation_custom(grob = text_grob(eval((substitute(
      expression(a0 * a * b * c), list(a0 = "Mean ",
                                       a = format(round(mean(a)*perc, rnd_sum), nsmall = rnd_sum),
                                  b = b,
                                  c = c)) )),
      size = text_size),
      xmin = set_sum_xxyy[1], xmax = set_sum_xxyy[2],
      ymin = set_sum_xxyy[3], ymax = set_sum_xxyy[4])
  ))
}

set_anno_plots <- function(scale_limits_x, scale_limits_y,
                      name, value, unit, rnd_sum, text_size,
                      set_sum_xxyy) { # " \U2607 " # quote(" \U000026A1 ")
  
  return(list(
    
    coord_sf(xlim = scale_limits_x, ylim = scale_limits_y,
             clip = 'off', expand = FALSE),
    
    annotation_custom(grob = text_grob(eval((substitute(
      expression(name * value * unit), list(name = name,
                                       value = format(round(value, rnd_sum), nsmall = rnd_sum),
                                       unit = unit)) )),
      size = text_size),
      xmin = set_sum_xxyy[1], xmax = set_sum_xxyy[2],
      ymin = set_sum_xxyy[3], ymax = set_sum_xxyy[4])
  ))
}

for (i in leadtimes) {
  #i <- 18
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
  rnd_sum <- 1
  text_size <- 17 #15 17
  color_bg <- "#FFFFFF" #"transparent" # #  "#FFFFFF" # "gray50"
  #color_grid <- NA # Gridline color #"gray50" # The lower the number the darker
  color_border <- "black"#"gray70"
  color_border_diff <- "gray30"
  color_na_value <- "orange"
  color_grid_breaks <- "gray30"
  color_grid_breaks_diff <- "gray70"
  height_legend <- 15 # original used to be just 15 but then changed quants to just length 7 instead of 8
  width_border <- .5
  plot_margin_top <- 2
  plot_margin_right <- 4.5
  raster_hjust = 1/2 # d_long <- 0.05
  raster_vjust = 1/2 # d_lat <- -0.05
  #set_axis_title <- 0.77
  set_delta_x <- +0.1
  set_delta_y <- +.08
  set_yy <- c(49.75, 50.3) + set_delta_y
  set_sum_xxyy <- c(15.7 + set_delta_x, 15.7 + set_delta_x, set_yy) # xmin, xmax, ymin, ymax
  set_delta_ts <- c(-6.7, -6.7, 0, 0)
  set_delta_auc <- c(-4.5, -4.5, 0, 0)
  set_delta_bs <- c(-2.3, -2.3, 0, 0)
  set_sum_unit <- ""
  #set_leadtime_xxyy1 <- c(10.3 + set_delta_x, 11.3 + set_delta_x, set_yy)
  #set_leadtime_xxyy1_diff <- c(10.6 + set_delta_x, 11.6 + set_delta_x, set_yy)
  scale_breaks_x <- c(min(x$longitude), seq(9,16,1), max(x$longitude))
  scale_breaks_y <- c(min(x$latitude), seq(46,49,1), max(x$latitude))
  scale_limits_x <- c(min(x$longitude) - .05, max(x$longitude) + .05)
  scale_limits_y <- c(min(x$latitude) - .05 - 10^-12, max(x$latitude) + .05 + 10^-12) # - 10^-12
  
  eu <- st_crop(eu, c(xmin = scale_limits_x[1], xmax = scale_limits_x[2],
                      ymin = scale_limits_y[1], ymax = scale_limits_y[2]))
  
  
  #col <- c("#FFFFFF", sequential_hcl(5, palette = "Purples 2", power = 0.6, rev = TRUE)[2:5])
  
  #col <- diverging_hcl(n = 9, h = c(245, 125), c = c(30, 80), l = c(30, 100), power = c(1.3, 1.3))
  #col <- col[c(5:1, 7, 9)] # technically here would only need col[c(5:1, 7)] when quants is 7 long
  #show_col(col)
  
  colald <- sequential_hcl(n = 5, h = 245, c = c(30, 80, NA), l = c(30, 100), power = 1.3, rev = TRUE) # n = 11
  colec <- sequential_hcl(n = 3, h = 125, c = c(30, 80, NA), l = c(30, 100), power = 1.3, rev = TRUE) # n = 3
  col <- c(colald, colec[c(2)])
  
  breaks <- c(0, 10^-6, quantile(c(x$aldis_bin),
                                 #x[[sprintf("litota_bin_%02d", i)]],
                                 #x[[sprintf("pred_BAM%02d_num_bin", i)]]),
                                 #probs = c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0),
                                 probs = c(0.25, 0.5, 0.75, 1),
                                 names = FALSE, type = 5)) # 
  

  
  
  q75 <- quantile(c(x$aldis_bin), probs = c(0.75), names = FALSE, type = 5)
  q100 <- quantile(c(x$aldis_bin), probs = c(1), names = FALSE, type = 5)
  #q125 <- q100 + q100-q75
  #breaks <- c(breaks, breaks[length(breaks)] + breaks[length(breaks)]-breaks[length(breaks)-1])
  breaks <- c(breaks, q100 + q100-q75)
  breaks <- breaks/timesteps
  
  #dfpower <- data.frame(x = c(0.01, 0.25, 0.5, 0.75, 1), y = breaks[-1]*perc) # seq(1, length(breaks[-1]))
  #dfpower <- data.frame(x = c(1,2,4,5,6,7,8), y = c(1,2,4,5,6,7,8)^2)
  #modelpower <- nls(y ~ x^a, data = dfpower, start = list(a = 2))
  #summary(modelpower)
  
  # Presets for plots
  
  
  set_bin_sf <- list(binned_scale(aesthetics = "fill", scale_name = "stepsn",
                                  palette = function(x) col, name = "%",
                                  breaks = breaks[-c(1,length(breaks))],
                                  limits = c(breaks[1], breaks[length(breaks)]),
                                  show.limits = TRUE, guide = "colorsteps",
                                  # labels function gets called two times because of show.limits = TRUE
                                  labels = ~decimal.align(format(round(.x*perc, 1), nsmall = 1), ndec = 1),# ~ lab(.x, quants, breaks),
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
    set_scale +
    set_mean_plots(scale_limits_x, scale_limits_y,
               x[["aldis_bin"]]/timesteps, set_sum_unit, rnd_sum, text_size,
               set_sum_xxyy,
               b = "%") +
    theme(legend.key.height = unit(height_legend, "mm"),
          #legend.ticks = element_line(color='black')
          )
  #scale_size_binned(range = c(1,10))
    #guides(fill = guide_bins(title.position = "bottom", reverse = TRUE,
    #                         axis = TRUE, axis.color = "black",
    #                         keyheight = unit(height_legend, "mm")))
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
    set_scale +
    set_mean_plots(scale_limits_x, scale_limits_y,
               x[[sprintf("litota_bin_%02d", i)]]/timesteps, set_sum_unit, rnd_sum, text_size,
               set_sum_xxyy,
               b = "%") +
    #set_anno_plots(scale_limits_x, scale_limits_y,
    #               "TS ", EC$TS[which(EC$k==i)], "", 2, text_size,
    #               set_sum_xxyy + set_delta_ts) + 
    set_anno_plots(scale_limits_x, scale_limits_y,
                   "BS ", EC$BS[which(EC$k==i)], "", 3, text_size,
                   set_sum_xxyy + set_delta_bs) + 
    set_anno_plots(scale_limits_x, scale_limits_y,
                   "AUC ", EC$AUC[which(EC$k==i)], "", 2, text_size,
                   set_sum_xxyy + set_delta_auc)
  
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
    ) +
    set_mean_plots(scale_limits_x, scale_limits_y,
               x[[sprintf("pred_BAM%02d_num_bin", i)]]/timesteps, set_sum_unit, rnd_sum, text_size,
               set_sum_xxyy,
               b = "%") + 
    set_anno_plots(scale_limits_x, scale_limits_y,
                   "BS ", allstatsGAM$GAMstats_alldata$BS[which(allstatsGAM$GAMstats_alldata$k==i)], "", 3, text_size,
                   set_sum_xxyy + set_delta_bs) + 
    set_anno_plots(scale_limits_x, scale_limits_y,
                   "AUC ", allstatsGAM$GAMstats_alldata$AUC[which(allstatsGAM$GAMstats_alldata$k==i)], "", 2, text_size,
                   set_sum_xxyy + set_delta_auc)
  
  GL <- ggplot(data = x) +
    geom_raster(aes(x = longitude, y = latitude, fill = x[[sprintf("pred_GLM%02d_num_bin", i)]]/timesteps),
                hjust = raster_hjust, vjust = raster_vjust) +
    #geom_tile(aes(x = longitude, y = latitude, fill = aldis_quant), colour = NA) + #height = 1.01, width = 1.01 linewidth = 0
    set_relief +
    set_bin_sf +
    set +
    set_scale +
    set_mean_plots(scale_limits_x, scale_limits_y,
               x[[sprintf("pred_GLM%02d_num_bin", i)]]/timesteps, set_sum_unit, rnd_sum, text_size,
               set_sum_xxyy,
               b = "%") + 
    set_anno_plots(scale_limits_x, scale_limits_y,
                   "BS ", allstatsGLM$GLMstats_alldata$BS[which(allstatsGLM$GLMstats_alldata$k==i)], "", 3, text_size,
                   set_sum_xxyy + set_delta_bs) + 
    set_anno_plots(scale_limits_x, scale_limits_y,
                   "AUC ", allstatsGLM$GLMstats_alldata$AUC[which(allstatsGLM$GLMstats_alldata$k==i)], "", 2, text_size,
                   set_sum_xxyy + set_delta_auc)
  
  empty_plot <- as_ggplot(gtable(unit(1,"mm"), unit(1,"mm")))
  #GL <- empty_plot
  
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
  AE <- annotate_figure(AE, top = text_grob(sprintf("Average probability of at least one lightning per IFS grid cell from %02d to %02d UTC", i - 6, i), color = "black",
                                            face = "bold", size = text_size))
  
  
  # Save the plot
  save_stat(AE, file.path(ptp, sprintf("Bin_A_E_G_G_num_bin_2019_2022_%02dh_to_%02dh.svg", i-6, i)), width = 12, height = 9.5, bg = color_bg)
  

}

gc()


# CSI in 3 height categories 0 500 1200 -----------------------------------

# CSI TS critical success index threat score


asdf <- NA[1:6371421]

asdf[df[[12]]$pred_BAM12_num_bin>=0.5] <- 1
asdf[df[[12]]$pred_BAM12_num_bin<0.5] <- 0

auc(df[[12]]$aldis_bin, integer(6371421))
Metrics::auc(df[[12]]$aldis_bin, df[[12]]$pred_BAM12_num_bin)

Metrics::auc(c(1,1,0,rep(0,100)),
             c(1,0,1,rep(0,100)))


aucself(c(1,1,0,rep(0,100)),
        c(1,0,1,rep(0,100)))


aucself(c(1,1,0,rep(0,10)),
        c(0.7,0,1,rep(0,10)))

aucself <- function(actual, predicted) {
  #actual <- c(1,1,0)
  #predicted <- c(1,0,1)
  if (length(actual) != length(predicted)) {
    msg <- "longer object length is not a multiple of shorter object length"
    warning(msg)
  }
  r <- rank(predicted)
  cat(r)
  n_pos <- as.numeric(sum(actual == 1))
  n_neg <- length(actual) - n_pos
  return((sum(r[actual == 1]) - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg))
}

AUC(df[[12]]$aldis_bin, df[[12]]$pred_BAM12_num_bin)

#install.packages("verification")
library("verification")
x <- df[[12]]$aldis_bin
y <- df[[12]]$pred_BAM12_num_bin
data <- data.frame(x, y)
names(data) <- c("yes", "no")
roc.plot(data$yes, data$no)

install.packages("pROC")
library("pROC")
pROC::auc(df[[12]]$aldis_bin, df[[12]]$pred_BAM12_num_bin)
roctest <- roc(df[[12]]$aldis_bin, df[[12]]$pred_BAM12_num_bin)
plot(roctest, max.auc.polygon=TRUE)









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

#pers_TS <- pers$TS[1:8]


CSI_df <- data.frame(
  expand.grid(leadtimes = leadtimes,
              days = c("+0 day", "+1 day", "+2 day", "persistence +0 day", "persistence +1 day")),#, "BAM +0 day")),#, "GLM +0 day")),
  CSI = c(CSI, pers$TS[1:4], pers$TS[5:8]))#, GAMMittel[["TS"]][1:4]))#, GLMstats$TS))#, TS_BAM[[6]], TS_BAM[[12]], TS_BAM[[18]], TS_BAM[[24]]))  # leadtimes = rep(leadtimes, 3), days = rep(c("Day 0", "Day 1", "Day 2"), 4)

CSI_plot <- ggplot(data = CSI_df, aes(x = leadtimes, y = CSI, color = days)) +
  geom_line(linewidth = lw, alpha = al) +
  scale_color_manual(name = "",
                     #breaks = c("ya", "y1", "y2", "y3"),
                     values = c("+0 day" = colr[2],
                                "+1 day" = colr[3],
                                "+2 day" = colr[4],
                                "persistence +0 day" = colr[1],
                                "persistence +1 day" = "pink"#,
                                #"BAM +0 day" = "darkgreen"#,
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
  labs(title = "Threat score for all 12 lead times") +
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

save_stat(CSI_plot, file.path(ptp, "TS.svg"), width = 7)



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
  gamsum <- sum(df[[sprintf("pred_BAM%02d_num_bin", leadtime)]][logi])
  glmsum <- sum(df[[sprintf("pred_GLM%02d_num_bin", leadtime)]][logi])
  
  sum <- data.frame(aldis = asum, ecmwf = esum, gam = gamsum, glm = glmsum)
  
  return(sum)
}





plot_data <- function(df, layers, leadtimes, gen = FALSE) {
  # gen <- TRUE

  #sum_layers_df_empty <- data.frame(layers = layers, ALDIS = rep(NA, length(layers)), ECMWF = rep(NA, length(layers)))
  
  sum_layers_leadtimes <- list()
  
  
  
  
  for (leadtime in leadtimes) {
    sum_layers_df <- data.frame(layers = layers,
                                ALDIS = rep(NA, length(layers)),
                                ECMWF = rep(NA, length(layers)),
                                GAM = rep(NA, length(layers)),
                                GLM = rep(NA, length(layers))
                                )
    
    for (layer in layers) {
      easum <- calc_sum(df[[leadtime]], logical_list == layer, leadtime)
      #print(easum)
      index <- which(sum_layers_df$layers==layer)
      #print(index)
      
      sum_layers_df[index, "ALDIS"] <- easum$aldis/grid_points_layer[index]
      sum_layers_df[index, "ECMWF"] <- easum$ecmwf/grid_points_layer[index]
      if (gen == TRUE) {
        sum_layers_df[index, "GAM"] <- easum$gam/grid_points_layer[index]
        sum_layers_df[index, "GLM"] <- easum$glm/grid_points_layer[index]
      }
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
  
  
  if (gen == FALSE) {
    models <- c("ALDIS", "ECMWF")
  }
  
  if (gen == TRUE) {
    models <- c("ALDIS", "ECMWF", "GAM", "GLM")
  }
  
  
  # Reformat data so it fits ggplot
  sum_layers_leadtimes_exp <- data.frame(expand.grid(models = models, layers = layers, values = NA))
  
  sum_layers_leadtimes_exp_list <- list()
  
  for (leadtime in leadtimes) {
    #leadtime <- 6
    sum_layers_leadtimes_exp_list[[leadtime]] <- sum_layers_leadtimes_exp
    #day <- 0
    for (model in models){
      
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


plot_data_bin <- plot_data(df, layers, leadtimes, gen = TRUE)

calc_sum <- function(df, logi, leadtime) {
  
  asum <- sum(df$aldis_abs[logi])
  esum <- sum(df[[sprintf("litota_abs_%02d", leadtime)]][logi])
  
  sum <- data.frame(aldis = asum, ecmwf = esum)
  
  return(sum)
}

plot_data_total <- plot_data(df, layers, leadtimes, gen = FALSE)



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
      grob = text_grob("Number of flashes on ECMWF grid", size = text_size, color = "black", face = "bold"),
      ymin = ymin , ymax = ymax,
      xmin = xmin, xmax = xmax))}} +
    {if (leadtime == 24) {
      list(scale_x_continuous(name = "",  #"Layer (m MSL)",
                              breaks = c(seq(0, 2900, 1000), 2900),
                              #minor_breaks = layers,
                              limits = c(0, layers[length(layers)]),
                              expand = c(0, 0) ),
           scale_y_continuous(name = "Number of flashes per grid cell",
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
                                  "ECMWF" = colr[2],
                                  "GAM" = colr[3],
                                  "GLM" = colr[4]
                                  )
    ) +
    {if (leadtime == 6) {list(annotation_custom(
      grob = text_grob("Binary sum of lightning", size = text_size, color = "black", face = "bold"),
      ymin = ymin/1400*110 , ymax = ymax/1400*110,
      xmin = xmin, xmax = xmax))}} +
    {if (leadtime == 24) {
      list(scale_x_continuous(name = "", #"Layer (m MSL)",
                              breaks = c(seq(0, 2900, 1000), 2900),
                              #minor_breaks = layers,
                              limits = c(0, layers[length(layers)]),
                              expand = c(0, 0) ),
           scale_y_continuous(name = "Sum of binary lightning per grid cell",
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
    "4 year",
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
      grob = text_grob("Number of flashes on SRTM grid", size = text_size, color = "black", face = "bold"),
      ymin = ymin/1400*0.18 , ymax = ymax/1400*0.18,
      xmin = xmin, xmax = xmax))}} +
    {if (leadtime == 24) {
      list(scale_x_continuous(name = "Layer (m MSL)",
                              breaks = xbreaks,
                              #minor_breaks = layers,
                              limits = xlimits,
                              expand = c(0, 0) ),
           scale_y_continuous(name = "Number of flashes per grid cell",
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
    "4 year number of flashes on SRTM grid",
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
    "4 year",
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
  labs(title = "Flashes for ALDIS and all 12 lead times") +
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

#Sum_flashes

save_stat(Sum_flashes, file.path(ptp, "Sum_flashes.svg"), width = 7)




# Sum of flashes ALDIS and ECMWF binary -----------------------------------

#timesteps <- 4*365+1

lw <- 0.7
al <- 1
colr <- hue_pal()(4)
text_size <- 17


dat_sum_flashes_bin <- data.frame(expand.grid(leadtimes = leadtimes, days = c("ALDIS", "+0 day", "+1 day", "+2 day")), sum_flashes = c(
  sum(df[[6]]$aldis_bin),
  sum(df[[12]]$aldis_bin),
  sum(df[[18]]$aldis_bin),
  sum(df[[24]]$aldis_bin),
  
  sum(df[[6]]$litota_bin_06),
  sum(df[[12]]$litota_bin_12),
  sum(df[[18]]$litota_bin_18),
  sum(df[[24]]$litota_bin_24),
  
  sum(df[[6]]$litota_bin_30),
  sum(df[[12]]$litota_bin_36),
  sum(df[[18]]$litota_bin_42),
  sum(df[[24]]$litota_bin_48),
  
  sum(df[[6]]$litota_bin_54),
  sum(df[[12]]$litota_bin_60),
  sum(df[[18]]$litota_bin_66),
  sum(df[[24]]$litota_bin_72)
  
))  # leadtimes = rep(leadtimes, 3), days = rep(c("Day 0", "Day 1", "Day 2"), 4)

dat_sum_flashes_bin$sum_flashes <- dat_sum_flashes_bin$sum_flashes/(10^3) #/1461/(89*49)*100

maxi <- max(dat_sum_flashes_bin$sum_flashes)

Sum_flashes <- ggplot(data = dat_sum_flashes_bin, aes(x = leadtimes, y = sum_flashes, color = days)) +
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
  scale_y_continuous(name = expression(paste("Sum (", 10^bold("3"), ")")), #parse(text = sub("e[+]?", " %*% 10^", scientific_format()(10^6))), #expression(Sum (10^6)),
                     position = "left",
                     breaks = seq(0, 400, 100),
                     minor_breaks = seq(0, 400, 50),
                     limits = c(0, 400), # max(CSI)
                     expand = c(0, 0)) +
  labs(title = "Binary for ALDIS and all 12 lead times") +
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

#Sum_flashes

save_stat(Sum_flashes, file.path(ptp, "Sum_flashes_bin.svg"), width = 7)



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
