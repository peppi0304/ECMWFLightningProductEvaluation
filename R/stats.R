rm(list = ls())
library(ggplot2)
library(scales)
library(svglite)
library(ggpubr)
library(gtable)
Sys.setenv("TZ" = "UTC")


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

# CSI in 3 height categories 0 500 1200 -----------------------------------




# CSI TS critical success index threat score



CSI <- matrix(data= NA, nrow = length(leadtimes), ncol = length(days))
colnames(CSI) <- c("+0 day", "+1 day", "+2 day")
rownames(CSI) <- leadtimes

for (leadtime in leadtimes) {
  #leadtime <- 18
  for (day in days) {
    #day <- 2
    # yes observed, yes forecasted
    a <- sum((df[[leadtime]]$aldis_abs_bin==1 & df[[leadtime]][[sprintf("litota_abs_bin_%02d", leadtime+24*day)]]==1))
    # no observed, yes forecasted
    b <- sum((df[[leadtime]]$aldis_abs_bin==0 & df[[leadtime]][[sprintf("litota_abs_bin_%02d", leadtime+24*day)]]==1))
    # yes observed, no forecasted
    c <- sum((df[[leadtime]]$aldis_abs_bin==1 & df[[leadtime]][[sprintf("litota_abs_bin_%02d", leadtime+24*day)]]==0))
    
    CSI[leadtime/6, (day+1)]  <- a / (a + b + c)
    
    rm(a, b, c)
  }
}

CSI_percent_rounded <- round(CSI*100)


logical_500 <- df[[6]]$height<=500
logical_500_1200 <- df[[6]]$height>500 & df[[6]]$height<=1200
logical_1200 <- df[[6]]$height>1200



# CSI for <500 m

CSI_500 <- matrix(data= NA, nrow = length(leadtimes), ncol = length(days))
colnames(CSI_500) <- c("+0 day", "+1 day", "+2 day")
rownames(CSI_500) <- leadtimes

for (leadtime in leadtimes) {
  #leadtime <- 18
  for (day in days) {
    #day <- 2
    # yes observed, yes forecasted
    a <- sum((df[[leadtime]]$aldis_abs_bin[logical_500]==1 & df[[leadtime]][[sprintf("litota_abs_bin_%02d", leadtime+24*day)]][logical_500]==1))
    # no observed, yes forecasted
    b <- sum((df[[leadtime]]$aldis_abs_bin[logical_500]==0 & df[[leadtime]][[sprintf("litota_abs_bin_%02d", leadtime+24*day)]][logical_500]==1))
    # yes observed, no forecasted
    c <- sum((df[[leadtime]]$aldis_abs_bin[logical_500]==1 & df[[leadtime]][[sprintf("litota_abs_bin_%02d", leadtime+24*day)]][logical_500]==0))
    
    CSI_500[leadtime/6, (day+1)]  <- a / (a + b + c)
    
    rm(a, b, c)
  }
}

CSI_500_rounded <- round(CSI_500*100)





# CSI for 500 to 1200 m

CSI_500_1200 <- matrix(data= NA, nrow = length(leadtimes), ncol = length(days))
colnames(CSI_500_1200) <- c("+0 day", "+1 day", "+2 day")
rownames(CSI_500_1200) <- leadtimes

for (leadtime in leadtimes) {
  #leadtime <- 18
  for (day in days) {
    #day <- 2
    # yes observed, yes forecasted
    a <- sum((df[[leadtime]]$aldis_abs_bin[logical_500_1200]==1 & df[[leadtime]][[sprintf("litota_abs_bin_%02d", leadtime+24*day)]][logical_500_1200]==1))
    # no observed, yes forecasted
    b <- sum((df[[leadtime]]$aldis_abs_bin[logical_500_1200]==0 & df[[leadtime]][[sprintf("litota_abs_bin_%02d", leadtime+24*day)]][logical_500_1200]==1))
    # yes observed, no forecasted
    c <- sum((df[[leadtime]]$aldis_abs_bin[logical_500_1200]==1 & df[[leadtime]][[sprintf("litota_abs_bin_%02d", leadtime+24*day)]][logical_500_1200]==0))
    
    CSI_500_1200[leadtime/6, (day+1)]  <- a / (a + b + c)
    
    rm(a, b, c)
  }
}

CSI_500_1200_rounded <- round(CSI_500_1200*100)




# CSI for >1200 m

CSI_1200 <- matrix(data= NA, nrow = length(leadtimes), ncol = length(days))
colnames(CSI_1200) <- c("+0 day", "+1 day", "+2 day")
rownames(CSI_1200) <- leadtimes

for (leadtime in leadtimes) {
  #leadtime <- 18
  for (day in days) {
    #day <- 2
    # yes observed, yes forecasted
    a <- sum((df[[leadtime]]$aldis_abs_bin[logical_1200]==1 & df[[leadtime]][[sprintf("litota_abs_bin_%02d", leadtime+24*day)]][logical_1200]==1))
    # no observed, yes forecasted
    b <- sum((df[[leadtime]]$aldis_abs_bin[logical_1200]==0 & df[[leadtime]][[sprintf("litota_abs_bin_%02d", leadtime+24*day)]][logical_1200]==1))
    # yes observed, no forecasted
    c <- sum((df[[leadtime]]$aldis_abs_bin[logical_1200]==1 & df[[leadtime]][[sprintf("litota_abs_bin_%02d", leadtime+24*day)]][logical_1200]==0))
    
    CSI_1200[leadtime/6, (day+1)]  <- a / (a + b + c)
    
    rm(a, b, c)
  }
}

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


CSI_df <- data.frame(expand.grid(leadtimes = leadtimes, days = c("+0 day", "+1 day", "+2 day")), CSI = c(CSI))  # leadtimes = rep(leadtimes, 3), days = rep(c("Day 0", "Day 1", "Day 2"), 4)

CSI_plot <- ggplot(data = CSI_df, aes(x = leadtimes, y = CSI, color = days)) +
  geom_line(linewidth = lw, alpha = al) +
  scale_color_manual(name = "",
                     #breaks = c("ya", "y1", "y2", "y3"),
                     values = c("+0 day" = colr[2],
                                "+1 day" = colr[3],
                                "+2 day" = colr[4])) +
  scale_x_continuous(name = "Time of day (h)",
                     breaks = c(6, 12, 18, 24),
                     limits = c(6, 24),
                     expand = c(0, 0) ) +
  scale_y_continuous(name = "CSI",
                     position = "left",
                     breaks = seq(0, max(CSI)+0.02, 0.04),
                     minor_breaks = seq(0, max(CSI)+0.02, 0.02),
                     limits = c(0, max(seq(0, max(CSI)+0.02, 0.02))), # max(CSI)
                     expand = c(0, 0) ) +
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

CSI_plot

save_stat(CSI_plot, file.path(ptp, "CSI.svg"), width = 7)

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
  scale_y_continuous(name = "CSI of layer / CSI (%)",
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

CSI_plot_rel

save_stat(CSI_plot_rel, file.path(ptp, "CSI_rel.svg"), width = 8)




# CSI in layers 100 -------------------------------------------------------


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





layers <- c(seq(0, max(df[[6]]$height), 100), max(df[[6]]$height))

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





# Layer percent plot
layer_percent <- c()
for (i in seq(1, length(layers), 1)) {
  layer_percent <- append(layer_percent, sum(layers[i]==logical_list)/length(logical_list)*100)
}


CSI_plot_layer_percent <- ggplot(data = NULL, aes(x = layers)) +
  geom_point(aes(y = layer_percent))

save_stat(CSI_plot_layer_percent, file.path(ptp, "CSI_layer_percent.svg"))





for (leadtime in leadtimes) {
  #leadtime <- 18
  for (day in days) {
    #day <- 2
    CSI_layers_vec <- c()
    for (layer in layers) {
      CSI_layers_vec <- append(CSI_layers_vec, CSI_layers[[layer]][leadtime/6, day+1])
    }
    
    CSI_plot_layer <- ggplot(data = NULL, aes(x = layers)) +
      geom_point(aes(y = CSI_layers_vec))
    
    save_stat(CSI_plot_layer, file.path(ptp, sprintf("CSI_layer_%02d_%d.svg", leadtime, day)))
    
  }
}




#CSI_calc_df <- data.frame(expand.grid(leadtimes = leadtimes, days = c("+0 day", "+1 day", "+2 day"), layers = layers, CSI = NA))

#which(CSI_calc_df$leadtimes == 6 & CSI_calc_df$days == "+0 day" & CSI_calc_df$layers == 200)


#for (leadtime in leadtimes) {
#  #leadtime <- 6
#  for (day in days) {
#    #day <- 0
#    CSI_layers_vec <- c()
#    for (layer in layers) {
#      #layer <- 100
#      index <- which(CSI_calc_df$leadtimes == leadtime & CSI_calc_df$days == sprintf("+%d day", day) & CSI_calc_df$layers == layer)
#      CSI_calc_df$CSI[index] <- CSI_layers[[layer]][leadtime/6, day+1]
#      
#    }
#    
#  }
#}


CSI_calc_df_empty <- data.frame(expand.grid(days = c("+0 day", "+1 day", "+2 day"), layers = layers, CSI = NA))

CSI_calc_list <- list()



for (leadtime in leadtimes) {
  #leadtime <- 6
  CSI_calc_list[[leadtime]] <- CSI_calc_df_empty
  for (day in days) {
    #day <- 0
    CSI_layers_vec <- c()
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
      list(scale_x_continuous(name = "Layer (m)",
                              breaks = c(seq(0, 2900, 500), 2900),
                              #minor_breaks = layers,
                              limits = c(0, layers[length(layers)]),
                              expand = c(0, 0) ),
           scale_y_continuous(name = "CSI",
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

leg <- get_legend

CSI_calc_plot_combined <- ggarrange(CSI_calc_plot[[6]], CSI_calc_plot[[12]],
                                    CSI_calc_plot[[18]], CSI_calc_plot[[24]],
                labels = c("Leadtime 00 to 06 UTC",
                           "Leadtime 06 to 12 UTC",
                           "Leadtime 12 to 18 UTC",
                           "Leadtime 18 to 24 UTC"),
                font.label = list(size = text_size, color = "black",
                                  face = "bold", family = NULL),
                nrow = 4, ncol = 1,
                #heights = 20,
                #widths = c(plot_width, 1, plot_width+0.19), legend = "none",
                #label.x = label_x_indent, label.y = label_y_indent,
                hjust = 0, vjust = 0#, font.label = list(size = text_size)
) 



CSI_calc_plot_combined

save_stat(CSI_calc_plot_combined, file.path(ptp, "CSI_all_leadtimes.svg"), width = 8, height = 15)





#CSI_calc_plot <- ggplot(data = CSI_calc_list[[6]], aes(x = layers, y = CSI, color = days)) +
#  #geom_line(linewidth = lw, alpha = al) +
#  geom_point(alpha = al) +
#  scale_color_manual(name = "",
#                     #breaks = c("ya", "y1", "y2", "y3"),
#                     values = c("+0 day" = colr[2],
#                                "+1 day" = colr[3],
#                                "+2 day" = colr[4])) +
#  scale_x_continuous(name = "Layer",
#                     breaks = c(seq(0, 2900, 500), 2900),
#                     minor_breaks = layers,
#                     limits = c(0, layers[length(layers)]),
#                     expand = c(0, 0) ) +
#  scale_y_continuous(name = "CSI",
#                     position = "left",
#                     breaks = seq(0, CSI_max+0.02, 0.04),
#                     minor_breaks = seq(0, CSI_max+0.02, 0.02),
#                     limits = c(0, max(seq(0, CSI_max+0.02, 0.02))),
#                     expand = c(0, 0) ) +
#  theme(legend.position = "right",
#        plot.margin = grid::unit(c(0, 0, 0, 0), "mm"),
#        text = element_text(size = text_size, color = "black"),
#        #plot.background = element_rect(fill = "transparent",
#        #                               colour = NA_character_),
#        panel.background = element_rect(fill = "transparent",
#                                        colour = NA_character_),
#        axis.text = element_text(color = "black"),
#        #panel.border = element_rect(colour = NA_character_,
#        #                            fill = NA, linewidth = 0.5),
#        panel.grid.major = element_line(linewidth = 0.5, color = "gray90"),
#        panel.grid.minor.y = element_line(linewidth = 0.5, color = "gray90"),
#        panel.grid.minor.x = element_line(linewidth = 0.5, color = "gray90")
#  )