# ============================================================
# model.R
# Input:  data_raw/, data_fmt/stan_traj/, data_fmt/dis_comp.rda
# Output: data_fmt/sim_res/
#
# Notes:  Main calculation will be performed by model.cpp
#         Model fitting - Feed empirical leader trajectory and compare model prediction with empirical follower trajectory to find the best parameters for each species. Best parameters are determined by two steps. First, the distance between leader and follower needs to be within 80% quantile of empirical data distribution to be considered as doing tandem runs. The model output with 0% of tandem run was removed. Then, we measured the proportion of time of tandem running and the movement distance of model followers. Both these are compared with empirical data (using RMSE).
# ============================================================

# Dependencies ----
{
  library(arrow)
  library(data.table)
  library(progressr)
  library(Rcpp)
  library(tidyr)
  library(tidyverse)
  
  library(MASS)
  
  library(patchwork)
  library(viridis)
  
  sourceCpp("code/model_full.cpp", rebuild = TRUE, showOutput = TRUE,
            verbose = TRUE)
  
  # common helper function
  euclid_dis <- function(x0, y0, x1, y1){
    sqrt((x0-x1)*(x0-x1) + (y0-y1)*(y0-y1))
  }
  
}

# Parameters ----
{
  
  p_min <- 0.1
  p_max <- 0.9
  p_len <- 9
  
  # λ: cue deposition rate 0 < λ < 1; 
  # 0 => no cue from leader; 1 => only current information
  lambda_list = seq(p_min, p_max, length = p_len); 
  
  # μ cue process rate 0 < μ < 1; 
  # 0 => no cue incorporation; 1 => only use current cue
  mu_list     = seq(p_min, p_max, length = p_len); 
  mu2_list    = seq(p_min, p_max, length = p_len); 
  
  # α: locomotor update rate 0 < α < 1; 
  # 0 => follower is independent; 1 => follower isnt affected by previous motion
  alpha_list  = seq(p_min, p_max, length = p_len); 
  alpha2_list = seq(p_min, p_max, length = p_len); 
  
  param_grid <- expand.grid(alpha  = alpha_list,
                            alpha2 = alpha2_list,
                            lambda = lambda_list,
                            mu     = mu_list,
                            mu2    = mu2_list)
  
  # α and μ are symmetric. I only consider when α <= μ
  param_grid <- param_grid %>% filter(alpha <= mu)
  
}

# Helper Functions ----
scale_BL <- function(df_tra, df_ind){
  df_ind_scaled <- df_ind %>% mutate(meanBL = (bodyLength0 + bodyLength1) / 2) %>%
    dplyr::select(name, meanBL)
  
  df_tra %>% left_join(df_ind_scaled, by = "name") %>%
    mutate( across(c(x0, x1, y0, y1), ~ .x / meanBL)) %>%
    dplyr::select(name, time, x0, y0, x1, y1)
}

# Simulation Function ----
sim_run <- function(df, id_list, thresh_max, thresh_min){
  # main loop
  res_list <- NULL
  i_res = 1
  
  handlers(global = TRUE)
  handlers("progress")
  
  with_progress({
    p <- progressr::progressor(steps = length(id_list))
    
    for(i_v in seq_along(id_list)){
      
      # initialization
      df_temp <- df %>% filter(name == id_list[i_v]) %>%
        dplyr::select(x0, y0)
      xL <- as.matrix(df_temp)
      leader_dis <- sum(sqrt(apply(diff(xL)^2, 1, sum)))
      
      # param loop
      res_loop <- tandem_sim(matrix(xL, ncol = 2),
                             as.matrix(param_grid, ncol = 5),
                             thresh_max = as.numeric(thresh_max), 
                             thresh_min = as.numeric(thresh_min))
      
      df_res <- data.frame( param_grid,
                            tandem_prop = res_loop$tandem_prop,
                            follower_dis = res_loop$follower_dis,
                            leader_dis,
                            mean_dis = res_loop$ave_dis)
      df_res$video <- id_list[i_v]
      #df_res <- df_res %>% filter(tandem_prop > 0)
      res_list[[i_res]] <- df_res
      i_res <- i_res+ 1
      p(message = sprintf("Processing pair %s", i_v))
    }
    
  })
  
  df_res <- rbindlist(res_list)
}

# Model fitting ----
{
  list_param <- NULL
  
  param_SA <- function(df, species_focal, data_type){
    print(sprintf("working on %s %s", species_focal, data_type))
    
    id_list <- unique(df$name)
    
    partner_dis <- euclid_dis(df$x0, df$y0, df$x1, df$y1)
    
    #thresh_max <- quantile(partner_dis, probs = 0.9, na.rm = FALSE)
    #thresh_min <- quantile(partner_dis, probs = 0.1, na.rm = FALSE)
    #truehist(partner_dis, xlim = c(0,3), h = 0.01)
    #print(sprintf("thresh max: %.3f, thresh min: %.3f", thresh_max, thresh_min))
    
    df_sim_res <- sim_run(df, id_list, thresh_max = 2, thresh_min = 0.5)
    save(df_sim_res, file = sprintf("data_fmt/sim_res2/simres_%s_%s.rda", species_focal, data_type))
  }
  
  # Cop_for head
  df <- arrow::read_feather("data_raw/solo/Cop_for_df.feather")
  df <- df %>% filter(frame%%6 == 0) %>%
    mutate(time = frame / 30) %>%
    rename(name = video,
           x0 = Head_x, y0 = Head_y,
           x1 = Tip_x, y1 = Tip_y)  
  df <- df %>% left_join(df %>%  mutate(BL = euclid_dis(x0, y0, x1, y1)) %>% 
                           group_by(name) %>%
                           summarise(mean_BL = mean(BL)), by = "name") %>%
    mutate( across(c(x0, x1, y0, y1), ~ .x / mean_BL))%>%
    dplyr::select(name, time, x0, y0, x1, y1)
  
  param_SA(df, "Cop_for", "solo")
  
  # Ret_spe head
  df <- arrow::read_feather("data_raw/solo/Ret_spe_df.feather")
  df <- df %>% filter(frame%%6 == 0) %>%
    mutate(time = frame / 30) %>%
    rename(name = video,
           x0 = Head_x, y0 = Head_y,
           x1 = Tip_x, y1 = Tip_y)  
  df <- df %>% left_join(df %>%  mutate(BL = euclid_dis(x0, y0, x1, y1)) %>% 
                           group_by(name) %>%
                           summarise(mean_BL = mean(BL)), by = "name") %>%
    mutate( across(c(x0, x1, y0, y1), ~ .x / mean_BL))%>%
    dplyr::select(name, time, x0, y0, x1, y1)
  param_SA(df, "Ret_spe", "solo")
  
  # Cop_for
  {
    list_df <- NULL
    
    load("data_fmt/stan_traj/stan_trajectory_Mizumoto_SciAd_2019_Cop_for.rda")
    list_df[[1]] <- scale_BL(df_tra, df_ind)
    
    load("data_fmt/stan_traj/stan_trajectory_Mizumoto-2025-JRSI_Cop_for.rda")
    list_df[[2]] <- scale_BL(df_tra, df_ind)
    
    load("data_fmt/stan_traj/stan_trajectory_Mizumoto-etal-2021_PRSB.rda")
    list_df[[3]] <- scale_BL(df_tra %>% filter(str_detect(name, "CF")), df_ind)
    
    df <- rbindlist(list_df)
  }
  param_SA(df, "Cop_for", "tandem")
  
  # Ret_spe
  {
    list_df <- NULL
    
    load("data_fmt/stan_traj/stan_trajectory_Mizumoto_SciAd_2019_Ret_spe.rda")
    list_df[[1]] <- scale_BL(df_tra, df_ind)
    
    load("data_fmt/stan_traj/stan_trajectory_Mizumoto-2025-JRSI_Ret_spe.rda")
    list_df[[2]] <- scale_BL(df_tra, df_ind)
    
    df <- rbindlist(list_df)
  }
  param_SA(df, "Ret_spe", "tandem")
  
  # Cop_ges
  {
    list_df <- NULL
    
    load("data_fmt/stan_traj/stan_trajectory_Mizumoto-etal-2021_PRSB.rda")
    list_df[[1]] <- scale_BL(df_tra %>% filter(str_detect(name, "CG")), df_ind)
    
    load("data_fmt/stan_traj/stan_trajectory_Mizumoto-JAE-2020_PRSB.rda")
    list_df[[2]] <- scale_BL(df_tra, df_ind)
    
    df <- rbindlist(list_df)
  }
  param_SA(df, "Cop_ges", "tandem")
  
  # Dia sp
  load("data_fmt/stan_traj/stan_trajectory_Mizumoto_iScience_2023_Dia_sp.rda")
  param_SA(scale_BL(df_tra, df_ind), "Dia_sp", "tandem")
  
  # Tem rug
  load("data_fmt/stan_traj/stan_trajectory_Valentini_eLife_2020_Tem_rut.rda")
  param_SA(scale_BL(df_tra, df_ind), "Tem_rug", "tandem")
}



# Obtain Best Parameter ----
{
  folder_path <- "data_fmt/sim_res2"
  file_list <- list.files(path = folder_path, pattern = "\\.rda$", full.names = TRUE)
  
  load("data_fmt/dis_comp.rda")
  list_param <- NULL
  for (file in file_list) {
    load(file)
    species_focal = paste(str_split_i(file, "_", 4), str_split_i(file, "_", 5), sep="_")
    data_type     = str_remove(str_split_i(file, "_", 6), ".rda")
    
    if(data_type == "tandem"){
      df_emp <- df_pair %>% filter(species == species_focal) %>% 
        rename(video = name) %>% 
        mutate(dis_ratio_emp = follower_dis_total/leader_dis_total,
               tandem_prop_emp = tandem_time/total_time) %>%
        dplyr::select(video, dis_ratio_emp, tandem_prop_emp)
    } else{
      df_emp <- df_solo %>% filter(species == species_focal) %>% 
        mutate(dis_ratio_emp = tip_dis_total/head_dis_total,
               tandem_prop_emp = 1) %>%
        dplyr::select(video, dis_ratio_emp, tandem_prop_emp)
    }
    
    df_pred <- df_sim_res %>% 
      mutate(dis_ratio = follower_dis/leader_dis) %>%
      dplyr::select(alpha, lambda, mu, alpha2, mu2, dis_ratio, video, tandem_prop)
    
    df_anal <- df_pred %>%
      inner_join(df_emp, by = "video") %>%
      mutate(
        #sq_error = ((dis_ratio - dis_ratio_emp)^2)
        sq_error = ((dis_ratio - dis_ratio_emp)^2 + (tandem_prop - tandem_prop_emp)^2)
      )
    
    df_param <- df_anal %>%
      group_by(alpha, lambda, mu, alpha2, mu2) %>%
      summarise(
        RMSE = sqrt(mean(sq_error)),
        dis_ratio = mean(dis_ratio),
        tandem_prop = mean(tandem_prop),
        n_videos = n(), 
        .groups = "drop"
      ) %>%
      arrange(RMSE) %>%
      #arrange(desc(tandem_prop)) %>%
      filter(n_videos == max(n_videos)) %>%
      slice_head(n = 100) %>%
      mutate(
        species = species_focal,
        type    = data_type
      )
    list_param[[length(list_param) + 1]] <- df_param
  }
  
  df_param <- rbindlist(list_param)
  df_best_param <- df_param %>% group_by(species, type) %>% filter(RMSE == min(RMSE))
  save(df_param, df_best_param, file = "data_fmt/best_param2.rda")
}

ggplot(df_param, aes(dis_ratio, tandem_prop, col = species)) +
  geom_point()


# sensitivity analysis ----
{
  if(F){
    folder_path <- "data_fmt/sim_res2"
    file_list <- list.files(path = folder_path, pattern = "\\.rda$", full.names = TRUE)
    
    list_df <- NULL
    for (file in file_list) {
      load(file)
      list_df[[length(list_df)+1]] <- df_sim_res
    }
    df_sim_all <- rbindlist(list_df)
    
    df_sum <- df_sim_all %>% group_by(alpha, lambda, mu) %>%
      summarise(
        mean_dis = mean(mean_dis),
        dis_ratio  = mean(follower_dis/leader_dis),
        n_videos = n(), 
        .groups = "drop"
      ) 
    save(df_sum, file = "data_fmt/sim_summary2.rda")
  }
  
  load("data_fmt/sim_summary2.rda")
  
  lambda_cuts <- c(0.1, 0.3, 0.5, 0.8)
  
  df_plot <- df_sum %>%
    filter(round(lambda, 2) %in% lambda_cuts) %>%
    mutate(lambda_lab = paste0("λ = ", lambda))
  
  aug_plot_SA <- function(plot_SA, name){
    plot_SA <- plot_SA + geom_tile() +
      scale_fill_gradient2(
        low      = "steelblue",
        mid      = "white",
        high     = "firebrick",
        midpoint = 1,
        name     = name,
        breaks = c(0, 1, 2, 3)
      ) +
      scale_x_continuous(breaks = seq(0, 1, 0.5), labels = c("0", "0.5", "1"))+
      scale_y_continuous(breaks = seq(0, 1, 0.5), labels = c("0", "0.5", "1"))+
      facet_wrap(~lambda_lab, nrow= 1) +
      theme_classic() +
      theme(panel.grid = element_blank(),
            strip.placement = "outside",
            strip.background = element_blank(),
            aspect.ratio = 1) +
      labs(x = "α", y = "μ")
  }
  
  p1 <- ggplot(df_plot, aes(x = alpha, y = mu, fill = mean_dis))
  p1 <- aug_plot_SA(p1, "Mean distance")
  
  p2 <- ggplot(df_plot, aes(x = alpha, y = mu, fill = dis_ratio )) 
  p2 <- aug_plot_SA(p2, "Distance ratio")
  
  p <- p1/p2
  ggsave(plot = p, filename = "output/sensitivity_analysis.png", 
         device   = "png",
         width = 6, height = 4, dpi = 300)
  
  
  # Simple eta-squared (effect size) from ANOVA
  install.packages("effectsize")
  library(effectsize)
  
  fit <- aov(mean_dis ~ alpha * lambda * mu, data = df_sum)
  eta_squared(fit, partial = FALSE)
  
  fit <- aov(dis_ratio ~ alpha * lambda * mu, data = df_sum)
  eta_squared(fit, partial = FALSE)
}

# best parameter analysis ----
{
  folder_path <- "data_fmt/sim_res2"
  file_list <- list.files(path = folder_path, pattern = "\\.rda$", full.names = TRUE)
  load("data_fmt/best_param2.rda")
  
  df_plot <- list()
  for (file in file_list) {
    load(file)
    species_focal = paste(str_split_i(file, "_", 4), str_split_i(file, "_", 5), sep="_")
    data_type     = str_remove(str_split_i(file, "_", 6), ".rda")
    
    df_pred <- df_sim_res %>% 
      mutate(dis_ratio = follower_dis/leader_dis) %>%
      dplyr::select(alpha, lambda, mu, dis_ratio, video, tandem_prop)
    
    param <- df_best_param %>% filter(species == species_focal, type == data_type) %>% 
      dplyr::select(alpha, lambda, mu)
    
    df_pred <- df_pred %>% 
      filter(alpha == param$alpha, lambda == param$lambda, mu == param$mu) %>%
      mutate(species = species_focal, type = data_type)
    
    df_plot[[length(df_plot)+1]] <- df_pred
  }
  
  df_plot <- rbindlist(df_plot)
  
  species_color <- c("Cop_for" = "#003366", "Ret_spe" = "#E66100")
  
  ggplot(df_plot %>% filter(species %in% c("Cop_for", "Ret_spe") & type == "tandem"), 
         aes(dis_ratio)) +
    geom_histogram(
      aes(y = after_stat(ncount), fill = species), 
      binwidth = 0.01, boundary = 0, color = "white", linewidth = 0.2) +
    facet_wrap(~species, ncol = 1, labeller = as_labeller(species_labels)) +
    scale_x_continuous(limits = c(0.75, 1.25), breaks = seq(0.8, 1.2, 0.1)) +
    scale_y_continuous(breaks = c(0, 1), expand = expansion(mult = c(0, 0.05))) +
    scale_fill_manual(values = species_color) +
    geom_vline(xintercept = 1, linetype = "dashed", col = "black", alpha = 0.8) +
    labs(x = "Follower / Leader",
         y = "Scaled count") +#, title = "within 2 body length") +
    theme_bw(base_size = 7) +
    theme(aspect.ratio = 2/3,
          legend.position = "none",
          panel.grid = element_blank(),
          strip.text = element_text(face = "italic", size = 8),
          strip.background = element_blank())  
  ggsave("output/sim_main_tandem_dis.pdf",  
         device = cairo_pdf, family = "Arial",
         width = 4, height = 2.5)
  
  ggplot(df_plot %>% filter(species %in% c("Cop_for", "Ret_spe") & type == "solo"), 
         aes(dis_ratio)) +
    geom_histogram(
      aes(y = after_stat(ncount), fill = species), 
      binwidth = 0.01, boundary = 0, color = "white", linewidth = 0.2, alpha = 0.8) +
    facet_wrap(~species, ncol = 1, labeller = as_labeller(species_labels)) +
    scale_x_continuous(limits = c(0.75, 1.25), breaks = seq(0.8, 1.2, 0.1)) +
    scale_y_continuous(breaks = c(0, 1), expand = expansion(mult = c(0, 0.05))) +
    scale_fill_manual(values = species_color) +
    geom_vline(xintercept = 1, linetype = "dashed", col = "black", alpha = 0.8) +
    labs(x = "Posterior / Anterior", y = "Scaled Count")+#,title = "Solo data") +
    theme_bw(base_size = 7) +
    theme(
      aspect.ratio = 2/3, 
      legend.position = "none",
      panel.grid = element_blank(),
      strip.text = element_text(face = "italic", size = 8),
      strip.background = element_blank()
    )
  ggsave("output/sim_main_solo_dis.pdf",  
         device = cairo_pdf, family = "Arial",
         width = 4, height = 2.5)
  
  ggplot(df_plot %>% filter(!(species %in% c("Cop_for", "Ret_spe"))),
         aes(x = dis_ratio)) +
    geom_histogram(
      aes(y = after_stat(ncount), fill = species),
      binwidth = 0.01,
      boundary = 0,
      color = "white",
      linewidth = 0.2,
      alpha = 0.8
    ) +
    facet_wrap(~species, ncol = 1, labeller = as_labeller(species_labels)) +
    scale_x_continuous(limits = c(0.75, 1.25), breaks = seq(0.8, 1.2, 0.1)) +
    scale_y_continuous(breaks = c(0, 1), expand = expansion(mult = c(0, 0.05))) +
    scale_fill_brewer(palette = "Set2") + 
    geom_vline(xintercept = 1, linetype = "dashed", col = "black", alpha = 0.8) +
    labs(
      x = "Follower / Leader",
      y = "Scaled Count"
    ) +
    theme_bw() +
    theme(
      aspect.ratio = 2/3,
      legend.position = "none",
      panel.grid = element_blank(),
      strip.text = element_text(face = "italic", size = 9),
      strip.background = element_blank()
    )
  ggsave("output/sim_other_pair_dis.pdf",  
         device = cairo_pdf, family = "Arial",
         width = 4, height = 7.5)
}

# best parameter trajectories ----
{
  # data preparation
  load("data_fmt/stan_traj/stan_trajectory_Mizumoto-2025-JRSI_Cop_for.rda")
  load("data_fmt/best_param2.rda")
  
  example_plot <- function(df_L, alpha, alpha2, lambda, mu, mu2, bl = 1){
    theta <- seq(0, 2*pi, length.out = 500)
    c_x <- 45/bl + 45/bl * cos(theta)
    c_y <- 45/bl + 45/bl * sin(theta)
    df_frame <- data.frame(theta, c_x, c_y )
    
    df_list <- get_xF(as.matrix(df_L, ncol = 2),
                      alpha = alpha, alpha2 = alpha2, lambda = lambda, mu = mu, mu2 = mu2)
    df_F <- data.frame(df_list$xF)
    df_P <- data.frame(df_list$xP)
    p <- ggplot() +
      geom_path(data = df_L, aes(x = x0, y = y0), col = "#1B7837") +
      #geom_path(data = df_P, aes(x = x0, y = y0), col = "#3d2254") +
      geom_path(data = df_F, aes(x = x0, y = y0), col = "#D8B58A") +
      geom_point(data = df_L[dim(df_L)[1],], aes(x = x0, y = y0), col = "#1B7837") +
      #geom_point(data = df_P[dim(df_P)[1],], aes(x = x0, y = y0), col = "#3d2254") +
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
           title = sprintf("λ:%.2f, μ:%.2f, α: %.2f", lambda, mu, alpha)
      ) 
    
    return(p)
  }
  
  # pair 
  r_min <- 1990
  r_max <- 2044
  video <- "Cop_for_FM_220522_01"
  df_tra <- scale_BL(df_tra, df_ind)
  df_L <- df_tra %>% filter(name == video) %>% slice(r_min:r_max) %>% dplyr::select(x0, y0)
  bl <- df_ind %>% filter(name == video) %>%  dplyr::select(bodyLength0, bodyLength1) %>% 
    rowMeans() %>% as.numeric()
  param <- df_best_param %>% filter(species == "Cop_for", type == "tandem") %>% 
    dplyr::select(alpha, alpha2, lambda, mu, mu2)
  param <- param[1,]
  p1 <- example_plot(df_L, alpha = param$alpha, lambda = param$lambda, mu = param$mu,
                     alpha2 = param$alpha2, mu2 = param$mu2, bl = bl)
  
  # solo 
  
  df <- arrow::read_feather("data_raw/solo/Cop_for_df.feather")
  
  video_name <- "Cop_for_F_220522_01"
  shift_v <- 2010  
  shift_v <- 3010  
  r_min <- 1020 + shift_v
  r_max <- 1070 + shift_v
  
  bl <- df %>% filter(video == video_name) %>% 
    mutate(BL = euclid_dis(Head_x, Head_y, Tip_x, Tip_y)) %>% 
    summarise(mean_BL = mean(BL)) %>% as.numeric()
  
  df_L <- df %>% dplyr::filter(frame %% 6 == 0 & video == video_name) %>% 
    mutate(time = frame/30) %>%
    dplyr::select(x0 = Head_x, y0 = Head_y) %>% 
    slice(r_min:r_max)
  
  param <- df_best_param %>% filter(species == "Cop_for", type == "solo") %>% 
    dplyr::select(alpha, lambda, mu)
  
  p2 <- example_plot(df_L/bl, alpha = param$alpha, lambda = param$lambda, mu = param$mu, bl = bl)
  
  p <- p1+p2
  ggsave(plot = p, filename = "output/sim_traj.pdf", 
         device = cairo_pdf, family = "Arial",
         width = 5, height = 3)
  
}

# best parameter traectory analysis ----
df_best_param
lalpha = 0.76
lambda = 0.38
mu = 0.82
{
  
  # data preparation
  load("data_fmt/stan_traj/stan_trajectory_Mizumoto-2025-JRSI_Cop_for.rda")
  load("data_fmt/best_param2.rda")
  
  # pair 
  df_tra <- scale_BL(df_tra, df_ind)
  param <- df_best_param %>% filter(species == "Cop_for", type == "tandem") %>% 
    dplyr::select(alpha, lambda, mu)
  param <- df_best_param %>% filter(species == "Cop_for", type == "solo") %>% 
    dplyr::select(alpha, lambda, mu)
  param <- df_best_param %>% filter(species == "Ret_spe", type == "tandem") %>% 
    dplyr::select(alpha, alpha2, lambda, mu, mu2)
  
  process_name <- function(current_name, df, params) {
    df_L <- df |> filter(name == current_name)
    df_list <- get_xF(
      as.matrix(df_L %>% dplyr::select(x0, y0), ncol = 2), 
      alpha = params$alpha, 
      lambda = params$lambda, 
      mu = params$mu,
      alpha2 = params$alpha2,
      mu2 = params$mu2
    )
    list(
      df_F = data.frame(df_list$xF) |> mutate(name = current_name),
      df_P = data.frame(df_list$xP) |> mutate(name = current_name)
    )
  }
  
  name_list <- unique(df_tra$name)
  result_list <- map(name_list, ~process_name(.x, df_tra, param[1,]))
  
  df_F <- map_df(result_list, "df_F")
  df_P <- map_df(result_list, "df_P")
  df_L <- df_tra |> dplyr::select(time, x0, y0, name)
  
  df_model <- data.frame(df_L, x1 = df_F$x0, y1 = df_F$y0)
  
  df_model <- df_model |> mutate(
    partner_dis = euclid(x0, y0, x1, y1),
    ante_step = if_else(
      time == 0, NA_real_,
      euclid(x0, y0, lag(x0), lag(y0))
    ),
    post_step = if_else(
      time == 0, NA_real_,
      euclid(x1, y1, lag(x1), lag(y1))
    )) %>%
    mutate(
      ante_theta_prev = atan2(y0 - lag(y0), x0 - lag(x0)),
      ante_theta_next = atan2(lead(y0) - y0, lead(x0) - x0),
      
      post_theta_prev = atan2(y1 - lag(y1), x1 - lag(x1)),
      post_theta_next = atan2(lead(y1) - y1, lead(x1) - x1)
    ) %>% 
    mutate(
      ante_direction_change = atan2(
        sin(ante_theta_next - ante_theta_prev),
        cos(ante_theta_next - ante_theta_prev)
      ),
      post_direction_change = atan2(
        sin(post_theta_next - post_theta_prev),
        cos(post_theta_next - post_theta_prev)
      )
    )|>
    mutate(p_to_a_angle = atan2(y0 - y1, x0 - x1),
           p_to_a_angle_change = atan2(sin(p_to_a_angle - lag(p_to_a_angle)), cos(p_to_a_angle - lag(p_to_a_angle))),
           p_to_a_angle_change_deg = abs(p_to_a_angle_change))%>%
    mutate( ante_pause = ante_step < 0.2,
            post_pause = post_step < 0.2) |>
    filter(!is.na(ante_pause) & !is.na(post_pause)) |>
    mutate(
      state = case_when(
        !ante_pause & !post_pause ~ "FF",
        ante_pause  & !post_pause ~ "TF",
        !ante_pause &  post_pause ~ "FT",
        ante_pause  &  post_pause ~ "TT" 
      ),
      state = factor(state, levels = c("FF", "TF", "FT", "TT"))
    )
  
  df_long <- df_model %>% 
    pivot_longer(
      cols = matches("^(ante|post)_"),
      names_to = c("pos", ".value"),
      names_pattern = "(ante|post)_(.*)"
    ) #%>% filter(partner_dis < 2)
  
  ggplot(df_long, aes(x = step, fill = pos)) +
    geom_density(col = "gray20", size = 0.5, alpha = 0.75) +
    theme_bw(base_size = 11) + 
    scale_x_continuous(limits=c(0,1.3), breaks = c(0,0.5,1), labels = c(0,0.5,1)) +
    scale_y_continuous(expand = c(0, 0.1), breaks = c(0,1, 2), labels = c(0,1,2)) +
    theme(aspect.ratio = 3/4,
          legend.position = "none",
          panel.grid = element_blank(),
          strip.placement = "outside",
          strip.background = element_blank()) +
    geom_vline(xintercept = 0.20, linetype = 2, alpha= 0.6) +
    labs(x = "Step length (body length)", y = "", fill = "") +
    scale_fill_manual(values = c("ante" = "#1B7837", "post" = "#D8B58A"))
  
  
}
