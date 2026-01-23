# package
{
  library(arrow)
  library(data.table)
  library(progressr)
  library(Rcpp)
  library(tidyr)
  library(tidyverse)
  
  sourceCpp("code/model.cpp", rebuild = TRUE,showOutput = TRUE,
            verbose = TRUE)
  
  # common helter function
  euclid_dis <- function(x0, y0, x1, y1){
    sqrt((x0-x1)*(x0-x1) + (y0-y1)*(y0-y1))
  }
}
library(patchwork)

# parameters
{
  p_min <- 0.05
  p_max <- 0.95
  p_len <- 19
  
  # λ: cue deposition rate 0 < λ < 1; 
  # 0 => no cue from leader; 1 => only current information
  lambda_list = c( seq(0.01, 0.09, 0.01), 
    seq(0.1, 0.5, 0.05), 0.8, 0.95); 
  
  # μ cue process rate 0 < μ < 1; 
  # 0 => no cue incorporation; 1 => only use current cue
  mu_list     = seq(p_min, p_max, length = 19); 
  
  # α: locomotor update rate 0 < α < 1; 
  # 0 => follower is independent; 1 => follower isnt affected by previous motion
  alpha_list  = seq(p_min, p_max, length = 19); 
  
  param_grid <- expand.grid(alpha  = alpha_list,
                            lambda = lambda_list,
                            mu     = mu_list)
  
  # α and μ are symmetric. I only consider when α <= μ
  param_grid <- param_grid %>% filter(alpha <= mu)
  
}

# Simulation code
sim_run <- function(df, id_list, tandem_thresh){
  # main loop
  res_list <- NULL
  i_res = 1
  
  handlers(global = TRUE)
  handlers("progress")
  
  with_progress({
    p <- progressr::progressor(steps = length(id_list))
    
    for(i_v in seq_along(id_list)){
      
      # initialization
      df_temp <- df %>% filter(ID == id_list[i_v]) %>%
        select(LeaderX, LeaderY)
      xL <- as.matrix(df_temp)
      leader_dis <- sum(sqrt(apply(diff(xL)^2, 1, sum)))
      
      # param loop
      res_loop <- tandem_sim(matrix(xL, ncol = 2),
                         as.matrix(param_grid, ncol = 3),
                         tandem_thresh)
      
      df_res <- data.frame( param_grid,
                  tandem_prop = res_loop$tandem_prop,
                  follower_dis = res_loop$follower_dis,
                  leader_dis,
                  mean_dis = res_loop$ave_dis)
      df_res$video <- id_list[i_v]
      res_list[[i_res]] <- df_res
      i_res <- i_res+ 1
      p(message = sprintf("Processing pair %s", i_v))
    }
    
  })
  
  df_res <- rbindlist(res_list)
}

# summarize the best parameters
{
  list_param <- NULL
  
  # Input head trajectory and obtain the best parameter sets
  {
    head_param <- function(df, species){
      df <- df %>% filter(frame %% 6 == 0) %>%
        rename(LeaderX = Head_x, LeaderY = Head_y, ID = video)
      
      id_list <- unique(df$ID)
      tandem_thresh <- max(euclid_dis(df$LeaderX, df$LeaderY, df$Tip_x, df$Tip_y))
      
      df_res <- sim_run(df, id_list, tandem_thresh)
      
      load("data_fmt/dis_comp.rda")
      df_emp <- df_solo %>% filter(species == species) %>% 
        mutate(dis_ratio_emp = tip_dis_total/head_dis_total) %>%
        select(video, dis_ratio_emp)
      
      df_pred <- df_res %>% mutate(dis_ratio = follower_dis/leader_dis) %>%
        select(alpha, lambda, mu, dis_ratio, video)
    
      df_anal <- df_pred %>%
        inner_join(df_emp, by = "video") %>%
        mutate(sq_error = (dis_ratio - dis_ratio_emp)^2)
      
      best_param <- df_anal %>%
        group_by(alpha, lambda, mu) %>%
        summarise(
          RMSE = sqrt(mean(sq_error)),
          n_videos = n(), 
          .groups = "drop"
        ) %>%
        arrange(RMSE) %>%
        slice_head(n = 10)
      
      return(list(df_res, best_param))
    }
    
    # Cop_for head
    df <- arrow::read_feather("data_raw/solo/Cop_for_df.feather")
    sim_res <- head_param(df, "Cop_for")
    df_param <- sim_res[[2]]
    df_sim_res <- sim_res[[1]]
    df_param$type <- "Cop_for_solo"
    list_param[[length(list_param) + 1]] <- df_param
    save(df_sim_res, file = "data_fmt/sim_res/simres_Cop_for_solo.rda")
    
    # Ret_spe head
    df <- arrow::read_feather("data_raw/solo/Ret_spe_df.feather")
    sim_res <- head_param(df, "Ret_spe")
    df_param <- sim_res[[2]]
    df_sim_res <- sim_res[[1]]
    df_param$type <- "Ret_spe_solo"
    list_param[[length(list_param) + 1]] <- df_param
    save(df_sim_res, file = "data_fmt/sim_res/simres_Ret_spe_solo.rda")
  }
  
  # Input leader trajectory and obtain the best parameter sets
  {
    leader_param <- function(df, tandem_thresh, species_focal){
      print(sprintf("working on %s tandem", species_focal))
      df <- df %>% 
        rename(LeaderX = x0, LeaderY = y0, ID = name)
      
      id_list <- unique(df$ID)
    
      df_res <- sim_run(df, id_list, tandem_thresh)
      
      load("data_fmt/dis_comp.rda")
      df_emp <- df_pair %>% filter(species == species_focal) %>% 
        rename(video = name) %>% 
        mutate(dis_ratio_emp = follower_dis_total/leader_dis_total) %>%
        select(video, dis_ratio_emp)
      
      df_pred <- df_res %>% mutate(dis_ratio = follower_dis/leader_dis) %>%
        select(alpha, lambda, mu, dis_ratio, video)
      
      df_anal <- df_pred %>%
        inner_join(df_emp, by = "video") %>%
        mutate(sq_error = (dis_ratio - dis_ratio_emp)^2)
      
      best_param <- df_anal %>%
        group_by(alpha, lambda, mu) %>%
        summarise(
          RMSE = sqrt(mean(sq_error)),
          n_videos = n(), 
          .groups = "drop"
        ) %>%
        arrange(RMSE) %>%
        slice_head(n = 10)
      
      return(list(df_res, best_param))
    }
    
    # Cop_for
    list_df <- NULL
    
    load("data_fmt/stan_traj/stan_trajectory_Mizumoto_SciAd_2019_Cop_for.rda")
    list_df[[1]] <- df_tra
    
    load("data_fmt/stan_traj/stan_trajectory_Mizumoto-2025-JRSI_Cop_for.rda")
    list_df[[2]] <- df_tra
    
    load("data_fmt/stan_traj/stan_trajectory_Mizumoto-EcolEnt-2022.rda")
    list_df[[3]] <- df_tra %>% filter(str_detect(name, "Cf"))
    
    load("data_fmt/stan_traj/stan_trajectory_Mizumoto-etal-2021_PRSB.rda")
    list_df[[4]] <- df_tra %>% filter(str_detect(name, "CF"))
    
    df <- rbindlist(list_df)
    
    tandem_thresh <- 8.89 * 2
    save_data <- function(sim_res, data_type){
      df_param <- sim_res[[2]]
      df_param$type <- data_type
      list_param[[length(list_param) + 1]] <- df_param
      df_sim_res <- sim_res[[1]]
      save(df_sim_res, file = sprintf("data_fmt/sim_res/simres_%s.rda", data_type))
    }
    sim_res <- leader_param(df, tandem_thresh, "Cop_for")
    save_data(sim_res, "Cop_for_tandem")
    
    # Ret_spe
    list_df <- NULL
    
    load("data_fmt/stan_traj/stan_trajectory_Mizumoto_SciAd_2019_Ret_spe.rda")
    list_df[[1]] <- df_tra
    
    load("data_fmt/stan_traj/stan_trajectory_Mizumoto-2025-JRSI_Ret_spe.rda")
    list_df[[2]] <- df_tra
    
    load("data_fmt/stan_traj/stan_trajectory_Mizumoto-EcolEnt-2022.rda")
    list_df[[3]] <- df_tra %>% filter(str_detect(name, "Rs"))
    
    df <- rbindlist(list_df)
    
    tandem_thresh <- 5.5 * 2
    sim_res <- leader_param(df, tandem_thresh, "Ret_spe")
    save_data(sim_res, "Ret_spe_tandem")
    
    
    # Cop_ges
    list_df <- NULL
    
    load("data_fmt/stan_traj/stan_trajectory_Mizumoto-etal-2021_PRSB.rda")
    list_df[[1]] <- df_tra %>% filter(str_detect(name, "CG"))
    
    load("data_fmt/stan_traj/stan_trajectory_Mizumoto-JAE-2020_PRSB.rda")
    list_df[[2]] <- df_tra
    
    df <- rbindlist(list_df)
    
    tandem_thresh <- 12.60381
    sim_res <- leader_param(df, tandem_thresh, "Cop_ges")
    save_data(sim_res, "Cop_ges_tandem")
    
    # Dia sp
    load("data_fmt/stan_traj/stan_trajectory_Mizumoto_iScience_2023_Dia_sp.rda")
    tandem_thresh <- 10.54032 * 2
    sim_res <- leader_param(df_tra, tandem_thresh, "Dia_sp")
    save_data(sim_res, "Dia_sp_tandem")
    
    # Tem rug
    load("data_fmt/stan_traj/stan_trajectory_Valentini_eLife_2020_Tem_rut.rda")
    tandem_thresh <- 2.34 * 2
    sim_res <- leader_param(df_tra, tandem_thresh, "Tem_rug")
    save_data(sim_res, "Tem_rug_tandem")
    
  }
  
  
  df_param <- rbindlist(list_param)
  save(df_param, file = "data_fmt/best_param.rda")
}


load("data_fmt/sim_res/simres_Cop_for_solo.rda")
load("data_fmt/sim_res/simres_Cop_for_tandem.rda")
load("data_fmt/sim_res/simres_Cop_ges_tandem.rda")
load("data_fmt/sim_res/simres_Dia_sp_tandem.rda")
load("data_fmt/sim_res/simres_Tem_rug_tandem.rda")
load("data_fmt/sim_res/simres_Ret_spe_tandem.rda")
load("data_fmt/sim_res/simres_Ret_spe_solo.rda")

plot_heatmap(df_sim_res)

folder_path <- "data_fmt/sim_res"
file_list <- list.files(path = folder_path, pattern = "\\.rda$", full.names = TRUE)

list_df <- NULL
for (file in file_list) {
  load(file)
  list_df[[length(list_df)+1]] <- df_sim_res
}

df_sim_all <- rbindlist(list_df)
plot_heatmap(df_sim_all)


plot_heatmap <- function(df_sim_res){
  df_plot <- df_sim_res %>% group_by(alpha, lambda, mu) %>%
    summarise(mean_dis = mean(mean_dis),
              dis_ratio  = mean(follower_dis/leader_dis)) %>% 
    filter(round(lambda,2) %in% c(0.05, 0.20, 0.30, 0.50, 0.95))
  
  p1 <- ggplot(df_plot, aes(x = alpha, y = mu, fill = mean_dis)) +
    geom_tile()+
    scale_fill_gradient2(
      low = "blue", 
      mid = "white", 
      high = "red", 
      midpoint = 6,
      limits = c(0, 12)
    ) +
    facet_wrap(.~lambda, ncol = 7) +
    labs(title = "Mean distance between leader and follower",
      subtitle = "across lambda") +
    theme(aspect.ratio = 1)
  
  p2 <- ggplot(df_plot,
         aes(x = alpha, y = mu, fill = dis_ratio)) +
    geom_tile()+
    facet_wrap(.~lambda, ncol = 7) +
    scale_fill_gradient2(
      low = "blue", 
      mid = "white", 
      high = "red", 
      midpoint = 1, 
      limits = c(0.5, 1.5)
    )  +
    theme(aspect.ratio = 1) +
    labs(title = "Follower distance / Leader distance") 
  
  df_plot <- df_sim_res %>% group_by(alpha, lambda, mu) %>%
    summarise(mean_dis = mean(mean_dis),
              dis_ratio  = mean(follower_dis/leader_dis)) 
  p3 <- ggplot(df_plot, aes(x = dis_ratio, y = mean_dis, col = lambda))+
    geom_point() +
    scale_x_continuous(limits = c(0.75, 1.5)) +
    scale_y_continuous(limits = c(0,10)) +
    geom_vline(xintercept = 1)+
    theme_classic()+
    theme(aspect.ratio = 2) +
    scale_color_viridis()

  (p1/p2) | p3
  
}



df_plot %>% filter(dis_ratio < 0.95, dis_ratio > 0.8 & tandem_prop > 0.5)%>%
  filter(mu < 0.7)

alpha = 0.8
lambda = 0.45
mu =   0.95
df_plot %>% filter(
  near(alpha, !!alpha), 
  near(mu, !!mu), 
  near(lambda, !!lambda)
)
example_plot(lambda = lambda, mu = mu, alpha = alpha)
#
#



## plot example trajectory

sourceCpp("code/model.cpp", rebuild = TRUE,showOutput = TRUE,
          verbose = TRUE)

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


p1 <- example_plot(lambda = 0.3, mu = 0.9, alpha = 0.9)
p2 <- example_plot(lambda = 0.3, mu = 0.9, alpha = 0.3)
p1 + p2

#















## R implementation before c++

# Obtain follower trajectory
est_follower <- function(xL, lambda, mu, alpha){
  xP <- matrix(0, nrow = dim(xL), ncol = 2)
  xF <- matrix(0, nrow = dim(xL), ncol = 2)
  vF <- matrix(0, nrow = dim(xL), ncol = 2)
  y  <- matrix(0, nrow = dim(xL), ncol = 2)
  xF[1,] <- xL[1,]
  xP[1,] <- xL[1,]
  
  for(i_t in 2:dim(xL)[1]){
    
    # (1) proxy: Leader position cue
    #  xP(t) = (1-λ)xP(t-1) + λxL(t)
    xP[i_t,] = (1 - lambda) * xP[i_t-1,] + lambda * xL[i_t,];
    
    # (2)  Follower's perception of cue
    # e(t) = xP(t) - xF(t-1)
    e = xP[i_t,] - xF[i_t-1,];
    
    # (3) Follower's internal processing of the information
    # y(t) = (1 - μ)y(t-1) + μe(t);
    y[i_t,] = (1-mu)*y[i_t-1,] + mu*e;          # y is the processed "desired displacement" vector
    
    # (4) Incorporate internal processing to locomotion
    # vF(t) = (1-α)vF(t-1) + αy(t)
    vF[i_t,] = (1-alpha)*vF[i_t-1,] + alpha*y[i_t,];        # vF is a velocity vector
    
    # (5) follower locomotion (only once)
    # xF(t) = vF(t) + xF(t-1)
    xF[i_t,] = xF[i_t-1,] + vF[i_t,];                   # update position once
    
  }
  return(xF)
}

# leader trajectories come from empitical data
load("data_raw/ant-termite/coptotermes.RData")
tandem_thresh <- 8.89 * 2
pair_list <- unique(df$ID)

# main loop
dis_ratio   <- numeric(length(pair_list) * dim(param_grid)[1])
tandem_prop <- numeric(length(pair_list) * dim(param_grid)[1])
i_res <- 1

handlers(global = TRUE)
handlers("progress")

#with_progress({
  for(i_v in pair_list){
    #p <- progressr::progressor(along = i_v)
    
    # initialization
    df_temp <- df %>% filter(ID == i_v) %>%
      select(LeaderX, LeaderY)
    xL <- as.matrix(df_temp)
    leader_dis <- sum(sqrt(apply(diff(xL)^2, 1, sum)))
    
    # param loop
    for(i_p in 1:dim(param_grid)[1]){
      print(i_p)
      xF <- est_follower(xL, 
                         lambda = param_grid$lambda[i_p],
                         mu     = param_grid$mu[i_p],
                         alpha  = param_grid$alpha[i_p])
      tandem <- apply(sqrt((xL - xF)^2), 1, sum) < tandem_thresh
      follower_dis <- sum(sqrt(apply(diff(xF)^2, 1, sum)))
      
      dis_ratio[i_res] <- follower_dis/leader_dis
      tandem_prop[i_res] <- mean(tandem)
    }
  }
#})



