library(av)
library(ggplot2)

# Tandem pair
{
  # data preparation
  # Data from Mizumoto and Reiter 2025
  make_df_tra <- function(df){
    df %>% filter(frame %% step == 0) %>%
      transmute(
        name = video,
        time = frame / 30,
        x0 = fBody_x,
        y0 = fBody_y,
        x1 = mBody_x,
        y1 = mBody_y
      )
  }
  
  df <- arrow::read_feather("data_raw/Mizumoto-Reiter-2025/pos_Cop_for_df.feather")
  df_tra <- make_df_tra(df)
  
  r_min <- 1990
  r_max <- 2044
  video <- "Cop_for_FM_220522_01"
  
  df_temp <- df_tra %>% filter(name == video) %>% slice(r_min:r_max) %>%
    pivot_longer(
      cols = c(x0, y0, x1, y1),
      names_to = c(".value", "id"),
      names_pattern = "([xy])(\\d)"
    )
  
  scale_invert <- 2000 / 90
  df_long <- df_temp %>%
    mutate(
      id = as.integer(id),
      time_sec = as.numeric(time),
      x = x * scale_invert,
      y = y * scale_invert
    ) %>% select(
      video_id = name,
      time_sec,
      id,
      x,
      y
    ) %>% 
    arrange(video_id, id, time_sec)
  
  file_name <- sprintf("trajectory_visualization/%s_%d-%d.csv", video, r_min, r_max)
  write_csv(df_long, file_name)
  
  # visualization within R
  if(F){
    ggplot() +
      geom_path(data = df_temp[r_min:r_max,],
                aes(x = x0, y = y0), col = "red") +
      geom_path(data = df_temp[r_min:r_max,],
                aes(x = x1, y = y1), col = "blue") +
      geom_point(data = df_temp[r_max,],
                 aes(x = x0, y = y0), col = "red") +
      geom_point(data = df_temp[r_max,],
                 aes(x = x1, y = y1), col = "blue") +
      theme_classic() +
      coord_fixed() + 
      theme(aspect.ratio = 1)
    
    
    #
    theta <- seq(0, 2*pi, length.out = 500)
    
    c_x <- 45 + 45 * cos(theta)
    c_y <- 45 + 45 * sin(theta)
    
    draw_frame <- function(i, df_temp,
                           trail = 10,
                           xlim = c(0, 90),
                           ylim = c(0, 90)) {
      
      plot(NA,
           xlim = xlim, ylim = ylim,
           xlab = "x", ylab = "y",
           asp = 1)
      lines(c_x, c_y, lwd = 1, col = "gray80")
      
      idx <- max(1, i - trail):i
      
      lines(df_temp$x0[idx], df_temp$y0[idx], col = "red", lwd = 2)
      lines(df_temp$x1[idx], df_temp$y1[idx], col = "blue", lwd = 2)
      
      points(df_temp$x0[i], df_temp$y0[i], col = "red", pch = 16, cex = 1.2)
      points(df_temp$x1[i], df_temp$y1[i], col = "blue", pch = 16, cex = 1.2)
      
    }
    
    av_capture_graphics(
      expr = {
        for (i in r_min:r_max) {
          draw_frame(i, df_temp)
        }
      },
      output = "pair.mp4",
      width = 600,
      height = 600,
      framerate = 10
    )
  }
}

# Single termite
