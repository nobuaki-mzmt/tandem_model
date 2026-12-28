# ============================================================
# 6_trajectory_example.R
# Input:  data_fmt/stan_traj/, output/model_fit/sim_model_fit.rda
# Output: trajectory_visualization/, output/
# Jobs:   produce csv files for trajectory visualization + output trajectory
# ============================================================

# library ----
{
  library(ggplot2)
  source("code/source.R")
  library(Rcpp)
  library(tidyverse)
  load("output/model_fit/sim_model_fit.rda")
  dir.create("trajectory_visualization", showWarnings = FALSE)
  sourceCpp("code/3_model_simple.cpp", rebuild = TRUE,showOutput = TRUE,
            verbose = TRUE)
}

# visualization functions ----
{
  theta <- seq(0, 2*pi, length.out = 500)
  c_x <- 45 + 45 * cos(theta)
  c_y <- 45 + 45 * sin(theta)
  
  df_frame <- data.frame(theta, c_x, c_y )
  
  traj_plot <- function(df_temp, r_min, r_max){
    ggplot() +
      geom_path(data = df_temp[r_min:r_max,],
                aes(x = x0, y = y0), col = "#1B7837") +
      geom_path(data = df_temp[r_min:r_max,],
                aes(x = x1, y = y1), col = "#D8B58A", alpha = 0.8) +
      geom_point(data = df_temp[r_max,],
                 aes(x = x0, y = y0), col = "#1B7837") +
      geom_point(data = df_temp[r_max,],
                 aes(x = x1, y = y1), col = "#D8B58A") +
      geom_path(data = df_frame, aes(x = c_x, y = c_y), col = "#999999") +
      theme_classic() +
      coord_fixed() + 
      scale_y_reverse(breaks = c(0,90)) +
      scale_x_continuous(position = "top", breaks = c(0,90)) +
      theme(aspect.ratio = 1) +
      labs(x = "", y = "")
  }
}

# Tandem pair empirical ----
{
  # data preparation
  load("data_fmt/stan_traj/stan_trajectory_Mizumoto-2025-JRSI_Cop_for.rda")
  r_min <- 1990
  r_max <- 2044
  video <- "Cop_for_FM_220522_01"
  df_temp <- df_tra %>% filter(name == video) 
  
  # for python videos
  {
    scale_invert <- 2000 / 90
    df_long <- df_temp %>% slice(r_min:r_max) %>%
      pivot_longer(
        cols = c(x0, y0, x1, y1),
        names_to = c(".value", "id"),
        names_pattern = "([xy])(\\d)"
      )  %>%
      mutate(
        id = as.integer(id),
        time_sec = as.numeric(time),
        x = x * scale_invert,
        y = y * scale_invert
      ) %>% select(
        video_id = name,
        time_sec, id, x, y
      ) %>% 
      arrange(video_id, id, time_sec)
    file_name <- sprintf("trajectory_visualization/%s.csv", video)
    write_csv(df_long, file_name)
  }
  
  # plot trajectories
  p <- traj_plot(df_temp, r_min, r_max)
  save_panel("output/pair_trajectory.pdf", plot = p,
         width = 2.5, height = 2.5,
         device = cairo_pdf, family = "Arial")
  
  # model fitting
  df_L <- df_temp %>% dplyr::select(x0, y0)
  df_list <- get_xF(as.matrix(df_L), lambda = global_lambda)
  df_F <- data.frame(df_list$xF)
  
  ggplot() +
    geom_path(data = df_L[r_min:r_max,], aes(x = x0, y = y0, color = "L")) +
    geom_path(data = df_F[r_min:r_max,], aes(x = x0, y = y0, color = "F")) +
    geom_point(data = df_L[r_max,], aes(x = x0, y = y0, color = "L")) +
    geom_point(data = df_F[r_max,], aes(x = x0, y = y0, color = "F")) +
    geom_path(data = df_frame, aes(x = c_x, y = c_y), col = "#999999") +
    scale_color_manual(values = c("L" = "#1B7837", "P" = "purple", "F" = "#D8B58A")) +
    coord_fixed() +
    theme_classic() +
    scale_y_reverse(breaks = c(0,90)) +
    scale_x_continuous(position = "top", breaks = c(0,90)) +
    theme(aspect.ratio = 1) +
    labs(x = "", y = "")
  
}

# Single termite empirical ----
{
  # data preparation
  load("data_fmt/stan_traj/stan_trajectory_solo_Mizumoto-2025-JRSI_Cop_for.rda")
  video_name <- "Cop_for_F_220522_01"
  df_temp <- df_tra %>% filter(name == video_name)

  shift_v <- 3010  
  r_min <- 1020 + shift_v
  r_max <- 1070 + shift_v
  traj_plot(df_temp, r_min, r_max)
  save_panel("output/single_trajectory.pdf", plot = traj_plot(df_temp, r_min, r_max),
         width = 2.5, height = 2.5,
         device = cairo_pdf, family = "Arial")
  
  # for python
  {
    scale_invert <- 2000 / 90
    df_long <- df_temp %>% slice(r_min:r_max) %>% 
      pivot_longer(
        cols = c(x0, y0, x1, y1),
        names_to = c(".value", "id"),
        names_pattern = "([xy])(\\d)"
      ) %>%
      mutate(
        time_sec = as.numeric(time),
        x = x * scale_invert,
        y = y * scale_invert
      ) %>% select(
        video_id = name, time_sec, id, x, y) %>%
      arrange(video_id, id, time_sec)
    
    file_name <- sprintf("trajectory_visualization/%s.csv", video_name)
    write_csv(df_long, file_name)
  }
  
  # model fitting
  df_L <- df_temp %>% select(x0, y0)
  df_list <- get_xF(as.matrix(df_L), lambda = global_lambda)
  df_F <- data.frame(df_list$xF)
  
  plot(sqrt(apply((df_L - df_F)^2,1,sum)))
  
  ggplot() +
    geom_path(data = df_L[r_min:r_max,], aes(x = x0, y = y0, color = "L")) +
    geom_path(data = df_F[r_min:r_max,], aes(x = x0, y = y0, color = "F")) +
    geom_point(data = df_L[r_max,], aes(x = x0, y = y0, color = "L")) +
    geom_point(data = df_F[r_max,], aes(x = x0, y = y0, color = "F")) +
    geom_path(data = df_frame, aes(x = c_x, y = c_y), col = "#999999") +
    scale_color_manual(values = c("L" = "#1B7837", "P" = "purple", "F" = "#D8B58A")) +
    coord_fixed() +
    theme_classic() +
    scale_y_reverse(breaks = c(0,90)) +
    scale_x_continuous(position = "top", breaks = c(0,90)) +
    theme(aspect.ratio = 1) +
    labs(x = "", y = "")
}
