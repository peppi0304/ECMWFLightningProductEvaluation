rm(list = ls())
library("ggplot2")
library("scales")
library("svglite")
library("ggpubr")
library("gtable")
library("tidyverse")
library("mgcv")
library("splines")
library("lubridate")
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
      a <- sum((df[[leadtime]]$aldis_abs_bin[logi]==1 & df[[leadtime]][[sprintf("litota_abs_bin_%02d", leadtime+24*day)]][logi]==1))
      # no observed, yes forecasted
      b <- sum((df[[leadtime]]$aldis_abs_bin[logi]==0 & df[[leadtime]][[sprintf("litota_abs_bin_%02d", leadtime+24*day)]][logi]==1))
      # yes observed, no forecasted
      c <- sum((df[[leadtime]]$aldis_abs_bin[logi]==1 & df[[leadtime]][[sprintf("litota_abs_bin_%02d", leadtime+24*day)]][logi]==0))
      
      CSI[leadtime/6, (day+1)]  <- a / (a + b + c)
      
      rm(a, b, c)
    }
  }
  
  return(CSI)
}



TS_calc_short <- function(measurement, forecast, logi = TRUE) {
  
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
df[[6]]$aldis_abs_bin_pers <- c(rep(0, 89*49), df[[6]]$aldis_abs_bin[-c(indexa:indexb)])
df[[12]]$aldis_abs_bin_pers <- c(rep(0, 89*49), df[[12]]$aldis_abs_bin[-c(indexa:indexb)])
df[[18]]$aldis_abs_bin_pers <- c(rep(0, 89*49), df[[18]]$aldis_abs_bin[-c(indexa:indexb)])
df[[24]]$aldis_abs_bin_pers <- c(rep(0, 89*49), df[[24]]$aldis_abs_bin[-c(indexa:indexb)])

TS_pers <- c(
  TS_calc_short(df[[6]]$aldis_abs_bin, df[[6]]$aldis_abs_bin_pers),
  TS_calc_short(df[[12]]$aldis_abs_bin, df[[12]]$aldis_abs_bin_pers),
  TS_calc_short(df[[18]]$aldis_abs_bin, df[[18]]$aldis_abs_bin_pers),
  TS_calc_short(df[[24]]$aldis_abs_bin, df[[24]]$aldis_abs_bin_pers)
)

# persistence 2
df[[6]]$aldis_abs_bin_pers2 <- c(rep(0, 2*89*49), df[[6]]$aldis_abs_bin[-c((indexa-89*49):indexb)])
df[[12]]$aldis_abs_bin_pers2 <- c(rep(0, 2*89*49), df[[12]]$aldis_abs_bin[-c((indexa-89*49):indexb)])
df[[18]]$aldis_abs_bin_pers2 <- c(rep(0, 2*89*49), df[[18]]$aldis_abs_bin[-c((indexa-89*49):indexb)])
df[[24]]$aldis_abs_bin_pers2 <- c(rep(0, 2*89*49), df[[24]]$aldis_abs_bin[-c((indexa-89*49):indexb)])

TS_pers2 <- c(
  TS_calc_short(df[[6]]$aldis_abs_bin, df[[6]]$aldis_abs_bin_pers2),
  TS_calc_short(df[[12]]$aldis_abs_bin, df[[12]]$aldis_abs_bin_pers2),
  TS_calc_short(df[[18]]$aldis_abs_bin, df[[18]]$aldis_abs_bin_pers2),
  TS_calc_short(df[[24]]$aldis_abs_bin, df[[24]]$aldis_abs_bin_pers2)
)


# simple GAM

require(parallel)  
nc <- 8   ## cluster size, set for example portability
if (detectCores()>1) { ## no point otherwise
  cl <- makeCluster(nc) 
  ## could also use makeForkCluster, but read warnings first!
} else cl <- NULL

#day_of_year(ymd("2020-01-05"))
df[[6]]$yday <- as.POSIXlt(df[[6]]$time)$yday

#GAM on binary data
#GAM06_bin <- gam(aldis_abs_bin ~ s(height, k = 5) + s(yday, bs = "cc") + litota_abs_bin_06, data = df[[6]])
#GAM on absolute data
GAM06 <- gam(aldis_abs ~ s(height, k = 5) + s(yday, bs = "cc") + s(litota_abs_06, bs = "cr"), data = df[[6]])
BAM06 <- bam(aldis_abs ~ s(height, k = 5) + s(yday, bs = "cc") + s(litota_abs_06, bs = "cr"), data = df[[6]], cluster = cl)
#GAM06 <- gam(aldis_abs ~ ns(height, df = 5) + ns(yday, df = 5) + ns(litota_abs_06, df = 5), data = df[[6]])

# GAM 06 poisson
#GAM06_poisson <- bam(aldis_abs ~ s(height, k = 5) + s(yday, bs = "cc") + s(litota_abs_06, bs = "cr"),
#                     data = df[[6]], family = poisson, cluster = cl)

#pred_GAM06_poisson <- predict(GAM06_poisson, df[[6]], cluster = cl)
#bin_pred_GAM06_poisson <- NA[1:((4*365+1)*89*49)]
#bin_pred_GAM06_poisson[pred_GAM06_poisson>=1] <- 1
#bin_pred_GAM06_poisson[pred_GAM06_poisson<1] <- 0

#TS_GAM06_poisson <- TS_calc_short(df[[6]]$aldis_abs_bin, bin_pred_GAM06_poisson)

# GAM 06 lonlat
GAM06_lonlat <- gam(aldis_abs ~ s(height, k = 5) + s(yday, k = 12, bs = "cc") + s(litota_abs_06, k = 12, bs = "cr")
                    + s(longitude, bs = "cr") + s(latitude, bs = "cr"),
                     data = df[[6]])

#GAM06_lonlat <- gam(aldis_abs ~ s(height, k = 5) + s(yday, k = 12, bs = "cc") + s(litota_abs_06, k = 12, bs = "cr")
#                    + ti(longitude, latitude, bs = c("cr","cr")),
#                    data = df[[6]])

#GAM06_lonlat <- gam(aldis_abs ~ s(height, k = 5) + s(yday, bs = "cc") + s(litota_abs_06, bs = "cr")
#                    + ti(longitude, latitude, bs = c("tp","tp")),
#                    data = df[[6]])


#pred_GAM06_lonlat <- predict(GAM06_lonlat, df[[6]], cluster = cl)
#bin_pred_GAM06_lonlat <- NA[1:((4*365+1)*89*49)]
#bin_pred_GAM06_lonlat[pred_GAM06_lonlat>=1] <- 1
#bin_pred_GAM06_lonlat[pred_GAM06_lonlat<1] <- 0

#TS_GAM06_lonlat <- TS_calc_short(df[[6]]$aldis_abs_bin, bin_pred_GAM06_lonlat)


#pen.edf(GAM06)
#plot.gam(GAM06, shift = GAM06$coefficients[1], col = "darkgreen", lwd = 1.8)
#lines(Tmean, type = "p", col = "grey", pch = 20, cex = 0.7)

#pred_GAM06_bin <- predict(GAM06_bin, df[[6]])
#TS_calc_short(df[[6]]$aldis_abs_bin, pred_GAM06_bin)


# GAM make absolute GAM to binary again
# GAM06

pred_GAM06 <- predict(GAM06, df[[6]], cluster = cl)
pred_BAM06 <- predict(BAM06, df[[6]], cluster = cl)
bin_pred_GAM06 <- NA[1:((4*365+1)*89*49)]
bin_pred_GAM06[pred_GAM06>=1] <- 1
bin_pred_GAM06[pred_GAM06<1] <- 0
  
TS_GAM06 <- TS_calc_short(df[[6]]$aldis_abs_bin, bin_pred_GAM06)

# GAM12
df[[12]]$yday <- as.POSIXlt(df[[12]]$time)$yday
GAM12 <- gam(aldis_abs ~ s(height, k = 5) + s(yday, bs = "cc") + s(litota_abs_12, bs = "cr"), data = df[[12]])

pred_GAM12 <- predict(GAM12, df[[12]])
bin_pred_GAM12 <- NA[1:((4*365+1)*89*49)]
bin_pred_GAM12[pred_GAM12>=1] <- 1
bin_pred_GAM12[pred_GAM12<1] <- 0

TS_GAM12 <- TS_calc_short(df[[12]]$aldis_abs_bin, bin_pred_GAM12)

# GAM18
df[[18]]$yday <- as.POSIXlt(df[[18]]$time)$yday
GAM18 <- gam(aldis_abs ~ s(height, k = 5) + s(yday, bs = "cc") + s(litota_abs_18, bs = "cr"), data = df[[18]])

pred_GAM18 <- predict(GAM18, df[[18]])
bin_pred_GAM18 <- NA[1:((4*365+1)*89*49)]
bin_pred_GAM18[pred_GAM18>=1] <- 1
bin_pred_GAM18[pred_GAM18<1] <- 0

TS_GAM18 <- TS_calc_short(df[[18]]$aldis_abs_bin, bin_pred_GAM18)

# GAM24
df[[24]]$yday <- as.POSIXlt(df[[24]]$time)$yday
GAM24 <- gam(aldis_abs ~ s(height, k = 5) + s(yday, bs = "cc") + s(litota_abs_24, bs = "cr"), data = df[[24]])

pred_GAM24 <- predict(GAM24, df[[24]])
bin_pred_GAM24 <- NA[1:((4*365+1)*89*49)]
bin_pred_GAM24[pred_GAM24>=1] <- 1
bin_pred_GAM24[pred_GAM24<1] <- 0

TS_GAM24 <- TS_calc_short(df[[24]]$aldis_abs_bin, bin_pred_GAM24)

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
              days = c("+0 day", "+1 day", "+2 day", "persistence +0 day", "persistence +1 day", "GAM +0 day")),
  CSI = c(CSI, TS_pers, TS_pers2, TS_GAM06, TS_GAM12, TS_GAM18, TS_GAM24))  # leadtimes = rep(leadtimes, 3), days = rep(c("Day 0", "Day 1", "Day 2"), 4)

CSI_plot <- ggplot(data = CSI_df, aes(x = leadtimes, y = CSI, color = days)) +
  geom_line(linewidth = lw, alpha = al) +
  scale_color_manual(name = "",
                     #breaks = c("ya", "y1", "y2", "y3"),
                     values = c("+0 day" = colr[2],
                                "+1 day" = colr[3],
                                "+2 day" = colr[4],
                                "persistence +0 day" = colr[1],
                                "persistence +1 day" = "pink",
                                "GAM +0 day" = "darkgreen")) +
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
  TS_pers_layers[[6]][[layer]] <- TS_calc_short(df[[6]]$aldis_abs_bin, df[[6]]$aldis_abs_bin_pers, logi = logical_list == layer)
  TS_pers_layers[[12]] <- list()
  TS_pers_layers[[12]][[layer]] <- TS_calc_short(df[[12]]$aldis_abs_bin, df[[12]]$aldis_abs_bin_pers, logi = logical_list == layer)
  TS_pers_layers[[18]] <- list()
  TS_pers_layers[[18]][[layer]] <- TS_calc_short(df[[18]]$aldis_abs_bin, df[[18]]$aldis_abs_bin_pers, logi = logical_list == layer)
  TS_pers_layers[[24]] <- list()
  TS_pers_layers[[24]][[layer]] <- TS_calc_short(df[[24]]$aldis_abs_bin, df[[24]]$aldis_abs_bin_pers, logi = logical_list == layer)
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
  asum <- sum(df$aldis_abs_bin[logi])
  esum <- sum(df[[sprintf("litota_abs_bin_%02d", leadtime)]][logi])
  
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


r <- readRDS(file.path(ptd, "srtm2.rds"))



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
