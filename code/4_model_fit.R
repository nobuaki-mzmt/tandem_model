# ============================================================
# 4_model_fit.R
# Input:  data_fmt/stan_traj/
# Output: output/model_fit/
#
# Notes:  Main calculation will be performed by 3_model_simple.cpp
# ============================================================

# Dependencies ----
{
  library(dplyr)
  library(tidyr)
  library(broom)
  library(ggplot2)
  library(patchwork)
  library(pbapply)
  library(Rcpp)
  source("code/source.R")
  
  sourceCpp("code/3_model_simple.cpp", rebuild = TRUE, showOutput = TRUE, verbose = TRUE)
}

# Model fitting ----
# fit to obtain λ for each trajectory
# fitting is evaluated by trajectory similarity in RMSE

# data preparation
df <- data_prep()
dir.create("output/model_fit", recursive = TRUE, showWarnings = FALSE)

# model fitting
{
  tracks <- split(as.data.frame(df), df$name)
  process_name <- function(current_name, lambda) {
    df_L <- tracks[[current_name]]
    L_coords <- as.matrix(df_L[c("x0", "y0")])
    df_list <- get_xF(L_coords, lambda = lambda)

    x <- df_list$xF[, 1]
    y <- df_list$xF[, 2]
    dx <- x - df_L$x1
    dy <- y - df_L$y1
    df_error <- c(
      RMSE = sqrt(mean((dx^2 + dy^2)[df_L$tandem])),
      vector_RMSE = sqrt(mean((diff(dx)^2 + diff(dy)^2)[df_L$interval[-1]])),
      ave_dis = mean(euclid(x, y, df_L$x0, df_L$y0)[df_L$tandem]),
      follower_dis = sum(sqrt(diff(x)^2 + diff(y)^2)[df_L$interval[-1]])
    )
    return(df_error)
    
  }
  
  name_list <- unique(df$name)
  lambda_list <- seq(0, 1, by = 0.01)
  
  grid <- expand_grid(lambda = lambda_list, name = name_list)
  
  results_list <- pbmapply(
    process_name, 
    current_name = grid$name, 
    lambda = grid$lambda, 
    SIMPLIFY = FALSE
  )
  
  df_res <- grid %>%
    bind_cols(as.data.frame(do.call(rbind, results_list)))
  
  df_ref <- df |> group_by(name, type, focal_species) |>
    mutate(leader_step = euclid(x0, y0, lag(x0), lag(y0))) |>
    summarise(
      leader_dis = sum(leader_step[interval]),
      empirical_dis_ratio = sum(euclid(x1, y1, lag(x1), lag(y1))[interval]) / leader_dis,
      .groups = "drop"
    )
    
  df_res <- df_res |> left_join(df_ref, by = "name")
  df_res <- df_res |> mutate(dis_ratio = follower_dis / leader_dis)
  
  stopifnot(all(is.finite(df_res$RMSE)), all(is.finite(df_res$vector_RMSE)))
}

# compare best λ ----
{
  df_best <- df_res |> group_by(name, type, focal_species) |>
    summarise(best_lambda = lambda[which.min(RMSE)], .groups = "drop")

  global_lambda <- lambda_list[which.min(abs(lambda_list - mean(df_best$best_lambda)))]
  df_common <- df_res |> group_by(lambda) |> summarise(mean_RMSE = mean(RMSE))
  common_lambda <- df_common$lambda[which.min(df_common$mean_RMSE)]
  save(df_res, global_lambda, common_lambda, file = "output/model_fit/sim_model_fit.rda")
  write.csv(df_best, "output/model_fit/individual_lambda.csv", row.names = FALSE)
  write.csv(df_common, "output/model_fit/common_calibration.csv", row.names = FALSE)

  set.seed(1)
  # plot  
  ggplot(df_best, aes(x = type, y = best_lambda)) + 
    geom_boxplot(outlier.shape = NA, width = 0.3, color = "gray40", fill = "gray95") +
    geom_jitter(width = 0.05, height = 0, alpha = 0.4, color = "steelblue") +
    stat_summary(fun = "mean", geom = "point", color = "#D55E00", size = 3) + 
    scale_y_continuous(breaks = c(0,0.3,0.6), labels  = c(0,0.3,0.6)) +
    labs(x = "", y = "best λ") +
    theme_classic(base_size =  12) +
    theme(aspect.ratio = 1, axis.ticks.x = element_blank())+
    facet_wrap(~focal_species)
  save_panel(filename = sprintf("output/model_fit/modelfit_best_lambda.pdf"),
         device = cairo_pdf, family = "Arial",
         width = 6, height = 3)
  
  # stat
  r1 <- t.test(best_lambda ~ type, data = df_best |> filter(focal_species == "Cop_for"))
  r1 <- tidy(r1) %>%
    mutate(focal_species = "Cop_for", p.value = round(p.value, 4)) %>%
    dplyr::select(focal_species, statistic, df = parameter, p.value, estimate, method)
  
  r2 <- t.test(best_lambda ~ type, data = df_best |> filter(focal_species == "Ret_spe"))
  r2 <- tidy(r2) %>%
    mutate(focal_species = "Ret_spe", p.value = round(p.value, 4)) %>%
    dplyr::select(focal_species, statistic, df = parameter, p.value, estimate, method)
  
  df_ttst <- rbind(r1, r2)
  write.csv(df_ttst, file = "output/model_fit/modelfit_best_lambda_ttest.csv")
  
  df_best %>%
    group_by(focal_species, type) %>%
    summarize(
      norm_p      = shapiro.test(best_lambda)$p.value,
      .groups = "drop"
    )
  
  r1 <- wilcox.test(best_lambda ~ type, exact = FALSE, data = df_best |> filter(focal_species == "Cop_for"))
  r1 <- tidy(r1) %>%
    mutate(focal_species = "Cop_for", p.value = round(p.value, 4)) %>%
    dplyr::select(focal_species, statistic, p.value, method)
  
  r2 <- wilcox.test(best_lambda ~ type, exact = FALSE, data = df_best |> filter(focal_species == "Ret_spe"))
  r2 <- tidy(r2) %>%
    mutate(focal_species = "Ret_spe", p.value = round(p.value, 4)) %>%
    dplyr::select(focal_species, statistic, p.value, method)
  
  
  df_wilcox <- rbind(r1, r2)
  write.csv(df_wilcox, file = "output/model_fit/modelfit_best_lambda_wilcox.csv")

  df_best_summary <- df_best |> 
    group_by(focal_species, type) |> 
    summarise(
      n = n(),
      mean = mean(best_lambda),
      sd = sd(best_lambda),
      se = sd / sqrt(n),
      ci_lower = mean - (1.96 * se),
      ci_upper = mean + (1.96 * se),
      .groups = "drop"
    ) |>
    mutate(across(where(is.numeric), \(x) round(x, 4)))
  
  df_global <- df_best |>  ungroup() |> 
    summarise(
      focal_species = "Global",
      type = "All",
      n = n(),
      mean = mean(best_lambda),
      sd = sd(best_lambda),
      se = sd / sqrt(n),
      ci_lower = mean - (1.96 * se),
      ci_upper = mean + (1.96 * se),
      .groups = "drop"
    )
  
  df_combined_summary <- bind_rows(df_best_summary, df_global) |>
    mutate(across(where(is.numeric), \(x) round(x, 4))) |>
    dplyr::select(focal_species, type, n, mean, sd, se, ci_lower, ci_upper)
  
  write.csv(df_combined_summary, file = "output/model_fit/modelfit_best_lambda_summary.csv")
  
}

# SA lambda ----
{
  mean_ci <- function(x) mean_se(x, mult = qt(0.975, length(x) - 1))

  plot_aug <- list(
    theme_classic(base_size = 10),
    geom_vline(xintercept = global_lambda, linetype = 2, alpha = 0.75, col = "gray20"),
    scale_x_continuous(breaks = c(0, global_lambda, 1), labels = c("0", as.character(global_lambda), "1")),
    theme(aspect.ratio = 1)
  )
  
  p1 <- ggplot(df_res, aes(x = lambda, y = dis_ratio)) +
    stat_summary(geom = "ribbon", fun.data = mean_ci,
                 alpha = 0.2, fill = "gray20" ) +
    stat_summary(geom = "line", fun = mean,
                 linewidth = 0.5, color = "gray20") +
    scale_y_continuous(breaks = c(0:1)) +
    labs( x = "λ", y = "Distance Ratio (Mean ± 95CI)" ) +
    plot_aug
  
  p2 <- ggplot(df_res, aes(x = lambda, y = ave_dis)) +
    stat_summary(geom = "ribbon", fun.data = mean_ci,
                 alpha = 0.2, fill = "gray20" ) +
    stat_summary(geom = "line", fun = mean,
                 linewidth = 0.5, color = "gray20") +
    scale_y_continuous(breaks = c(0:3)) +
    coord_cartesian(ylim = c(0,3.25)) +
    labs( x = "λ", y = "Mean Distance (BL, Mean ± 95CI)" ) +
    plot_aug
  
  p <- p1 + p2
  
  p
  
  save_panel(plot = p, filename = "output/model_fit/modelfit_SA_lambda.pdf",
         device = cairo_pdf, family = "Arial",
         width = 4, height = 2)  
}

# best parameter trajectories ----
{
  # data preparation
  best_lambda <- global_lambda
  load("data_fmt/stan_traj/stan_trajectory_Mizumoto-2025-JRSI_Cop_for.rda")

  example_plot <- function(df_L, lambda, bl, r_min, r_max){
    theta <- seq(0, 2*pi, length.out = 500)
    c_x <- 45/bl + 45/bl * cos(theta)
    c_y <- 45/bl + 45/bl * sin(theta)
    df_frame <- data.frame(theta, c_x, c_y )
    
    df_list <- get_xF(as.matrix(df_L), lambda = lambda)
    df_F <- data.frame(df_list$xF)
    df_F <- df_F[r_min:r_max, ]
    df_L <- df_L[r_min:r_max, ]
    p <- ggplot() +
      geom_path(data = df_L, aes(x = x0, y = y0), col = "#1B7837") +
      geom_path(data = df_F, aes(x = x0, y = y0), col = "#D8B58A") +
      geom_point(data = df_L[dim(df_L)[1],], aes(x = x0, y = y0), col = "#1B7837") +
      geom_point(data = df_F[dim(df_F)[1],], aes(x = x0, y = y0), col = "#D8B58A") +
      geom_path(data = df_frame, aes(x = c_x, y = c_y), col = "#999999") +
      theme_classic() +
      coord_fixed() +
      scale_y_reverse() +
      scale_x_continuous(position = "top") +
      theme(aspect.ratio = 1,
            axis.text  = element_blank(),
            axis.ticks = element_blank()) +
      labs(x = "", y = "",
        title = sprintf("λ:%.2f", lambda)
      ) 
    
    return(p)
  }
  
  # pair 
  r_min <- 1990
  r_max <- 2044
  video <- "Cop_for_FM_220522_01"
  df_tra <- scale_BL(df_tra, df_ind)
  df_L <- df_tra %>% filter(name == video) %>% slice(1:r_max) %>% dplyr::select(x0, y0)
  bl <- df_ind %>% filter(name == video) %>%  dplyr::select(bodyLength0, bodyLength1) %>% 
    rowMeans() %>% as.numeric()

  p1 <- example_plot(df_L, lambda = 0.1, bl = bl, r_min = r_min, r_max = r_max)
  p2 <- example_plot(df_L, lambda = 0.3, bl = bl, r_min = r_min, r_max = r_max)
  p3 <- example_plot(df_L, lambda = 0.5, bl = bl, r_min = r_min, r_max = r_max)
   p <- p1 + p2 + p3
  
   save_panel(plot = p, filename = "output/model_fit/sim_traj_lambad.pdf",
          device = cairo_pdf, family = "Arial",
          width = 6, height = 2)
    
  p1 <- example_plot(df_L, lambda = best_lambda, bl = bl, r_min = r_min, r_max = r_max)
  
  
  
  # solo 
  
  load("data_fmt/stan_traj/stan_trajectory_solo_Mizumoto-2025-JRSI_Cop_for.rda")
  video_name <- "Cop_for_F_220522_01"
  shift_v <- 3010
  r_min <- 1020 + shift_v
  r_max <- 1070 + shift_v

  bl <- df_ind |> filter(name == video_name) |> pull(bodyLength0)
  df_L <- scale_BL(df_tra, df_ind) |> filter(name == video_name) |>
    slice(1:r_max) |> dplyr::select(x0, y0)

  p2 <- example_plot(df_L, lambda = best_lambda, bl = bl, r_min = r_min, r_max = r_max)

  p <- p1+p2
  save_panel(plot = p, filename = "output/model_fit/sim_traj.pdf",
         device = cairo_pdf, family = "Arial",
         width = 5, height = 3)
  
}
