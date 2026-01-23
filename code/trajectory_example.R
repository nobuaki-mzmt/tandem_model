# produce csv files for trajectory visualization + output trajectory
# library
library(ggplot2)
library(arrow)
sourceCpp("code/model.cpp", rebuild = TRUE,showOutput = TRUE,
          verbose = TRUE)

# visualization functions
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

# Tandem pair emp
{
  # data preparation
  load("data_fmt/stan_traj/stan_trajectory_Mizumoto-2025-JRSI_Cop_for.rda")
  r_min <- 1990
  r_max <- 2044
  video <- "Cop_for_FM_220522_01"
  
  # for python videos
  {
    df_temp <- df_tra %>% filter(name == video) 
    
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
  ggsave("output/pair_trajectory.pdf", plot = p,
         width = 2.5, height = 2.5,
         device = cairo_pdf, family = "Arial")
  
  # model fitting
  load("data_fmt/best_param.rda")
  param <- df_param %>% filter(type == "Cop_for_tandem") %>% slice(1)
  
  df_L <- df_temp %>% select(x0, y0)
  
  df_list <- get_xF(as.matrix(df_L, ncol = 2),
                    alpha = param$alpha, lambda = param$lambda, mu = param$mu)
  
  df_F <- data.frame(df_list$xF)
  df_P <- data.frame(df_list$xP)
  ggplot() +
    geom_path(data = df_frame, aes(x = c_x, y = c_y), col = "#999999") +
    geom_path(data = df_L %>% slice(r_min:r_max), aes(x = x0, y = y0, color = "L")) +
    #geom_path(data = df_P %>% slice(r_min:r_max), aes(x = x0, y = y0, color = "P"), linetype = 2) +
    geom_path(data = df_F %>% slice(r_min:r_max), aes(x = x0, y = y0, color = "F")) +
    geom_point(data = df_L[r_max,], aes(x = x0, y = y0), col = "#1B7837") +
    geom_point(data = df_F[r_max,], aes(x = x0, y = y0), col = "#D8B58A") +
    scale_color_manual(values = c("L" = "#1B7837", "P" = "purple", "F" = "#D8B58A")) +
    coord_fixed() +
    scale_y_reverse(breaks = c(0,90)) +
    scale_x_continuous(position = "top", breaks = c(0,90)) +
    theme_classic() +
    theme(aspect.ratio = 1) +
    labs(x = "", y = "") +
    theme(legend.position = c(0.1,0.9))
  
  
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
  
  
  example_plot <- function(alpha, lambda, mu){
    load("data_raw/ant-termite/coptotermes.RData")
    df_L <- df %>% 
      filter(Frame %% 6 == 0,
             ID == "172-170627-1",
             Frame < 400,
             Frame > 000) %>%
      select(LeaderX, LeaderY)
    df_list <- get_xF(as.matrix(df_L, ncol = 2),
                      alpha = alpha, lambda = lambda, mu = mu)
    df_F <- df_list$xF
    df_P <- df_list$xP
    p <- ggplot() +
      geom_path(data = df_L, aes(x = LeaderX, y = LeaderY, color = "L")) +
      geom_path(data = df_P, aes(x = LeaderX, y = LeaderY, color = "P"), 
                linetype = 2) +
      geom_path(data = df_F, aes(x = LeaderX, y = LeaderY, color = "F")) +
      scale_color_manual(values = c("L" = "red", "P" = "purple", "F" = "blue")) +
      coord_fixed() +
      labs(
        title = sprintf("param λ:%.2f, μ:%.2f, α: %.2f", lambda, mu, alpha)
      ) +
      theme(legend.position = c(0.1,0.85))
    return(p)
  }
  alpha = 0.145
  lambda = 0.145
  mu =   0.525
  df_plot %>% filter(
    near(alpha, !!alpha), 
    near(mu, !!mu), 
    near(lambda, !!lambda)
  )
  example_plot(lambda = lambda, mu = mu, alpha = alpha)
  #
}

# Single termite emp
{
  # data preparation
  df <- arrow::read_feather("data_raw/solo/Cop_for_df.feather")
  video_name <- "Cop_for_F_220522_01"
  df_temp <- df %>% filter(frame %% step == 0 & video == video_name) %>% 
    mutate(time = frame/30) %>%
    mutate(
      x0 = Head_x, y0 = Head_y, x1 = Tip_x, y1 = Tip_y
    ) 
  
  shift_v <- 2010  
  shift_v <- 3010  
  r_min <- 1020 + shift_v
  r_max <- 1070 + shift_v

  ggsave("output/single_trajectory.pdf", plot = traj_plot(df_temp, r_min, r_max),
         width = 2.5, height = 2.5,
         device = cairo_pdf, family = "Arial")
  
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
      video_id = video, time_sec, id = id, x, y) %>% 
    arrange(video_id, id, time_sec)
  
  file_name <- sprintf("trajectory_visualization/%s.csv", video_name)
  write_csv(df_long, file_name)
}
