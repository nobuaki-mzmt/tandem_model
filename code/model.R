# ============================================================
# model.R
# Input:  data_raw/,data_fmt/stan_traj/
# Output: data_fmt/sim_res/
# Notes:  Main calculation will be performed by model.cpp
#         Model fitting - Feed empirical leader trajectory and compare model prediction with empirical follower trajectory to find the best parameters for each species. Best parameters are determined by two steps. First, the distance between leader and follower needs to be within 80% quantile of empirical data distribution to be considered as doing tandem runs. The model output with 0% of tandem run was removed. Then, we measured the proportion of time of tandem running and the movement distance of model followers. Both these are compared with empirical data.
# ============================================================

# Dependencies ----
{
  library(arrow)
  library(data.table)
  library(progressr)
  library(Rcpp)
  library(tidyr)
  library(tidyverse)
  
  library(patchwork)
  library(viridis)
  
  sourceCpp("code/model.cpp", rebuild = TRUE, showOutput = TRUE,
            verbose = TRUE)
  
  # common helper function
  euclid_dis <- function(x0, y0, x1, y1){
    sqrt((x0-x1)*(x0-x1) + (y0-y1)*(y0-y1))
  }
  
}

# Parameters ----
{
  # λ: cue deposition rate 0 < λ < 1; 
  # 0 => no cue from leader; 1 => only current information
  lambda_list = c( seq(0.01, 0.29, 0.01), 
                   seq(0.3, 0.95, 0.05)); 
  
  p_min <- 0.01
  p_max <- 0.99
  p_len <- 99
  
  lambda_list = seq(p_min, p_max, length = p_len); 
  
  # μ cue process rate 0 < μ < 1; 
  # 0 => no cue incorporation; 1 => only use current cue
  mu_list     = seq(p_min, p_max, length = p_len); 
  
  # α: locomotor update rate 0 < α < 1; 
  # 0 => follower is independent; 1 => follower isnt affected by previous motion
  alpha_list  = seq(p_min, p_max, length = p_len); 
  
  param_grid <- expand.grid(alpha  = alpha_list,
                            lambda = lambda_list,
                            mu     = mu_list)
  
  # α and μ are symmetric. I only consider when α <= μ
  param_grid <- param_grid %>% filter(alpha <= mu)
  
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
                         as.matrix(param_grid, ncol = 3),
                         thresh_max = as.numeric(thresh_max), 
                         thresh_min = as.numeric(thresh_min))
      
      df_res <- data.frame( param_grid,
                  tandem_prop = res_loop$tandem_prop,
                  follower_dis = res_loop$follower_dis,
                  leader_dis,
                  mean_dis = res_loop$ave_dis)
      df_res$video <- id_list[i_v]
      df_res <- df_res %>% filter(tandem_prop > 0)
      res_list[[i_res]] <- df_res
      i_res <- i_res+ 1
      p(message = sprintf("Processing pair %s", i_v))
    }
    
  })
  
  df_res <- rbindlist(res_list)
}

# Model fitting
{
  list_param <- NULL
  
  param_SA <- function(df, species_focal, data_type){
      print(sprintf("working on %s %s", species_focal, data_type))
      
      id_list <- unique(df$name)
      
      partner_dis <- euclid_dis(df$x0, df$y0, df$x1, df$y1)
      
      thresh_max <- quantile(partner_dis, probs = 0.9, na.rm = FALSE)
      thresh_min <- quantile(partner_dis, probs = 0.1, na.rm = FALSE)
      truehist(partner_dis, xlim = c(0,3), h = 0.01)
      print(sprintf("thresh max: %.3f, thresh min: %.3f", thresh_max, thresh_min))
      
      df_sim_res <- sim_run(df, id_list, thresh_max = thresh_max, thresh_min = thresh_min)
      save(df_sim_res, file = sprintf("data_fmt/sim_res/simres_%s_%s.rda", species_focal, data_type))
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
    scale_BL <- function(df_tra, df_ind){
      df_ind_scaled <- df_ind %>% mutate(meanBL = (bodyLength0 + bodyLength1) / 2) %>%
        dplyr::select(name, meanBL)
      
      df_tra %>% left_join(df_ind_scaled, by = "name") %>%
        mutate( across(c(x0, x1, y0, y1), ~ .x / meanBL)) %>%
        dplyr::select(name, time, x0, y0, x1, y1)
    }
    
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



# best param
folder_path <- "data_fmt/sim_res"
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
      mutate(dis_ratio_emp = follower_dis_total/leader_dis_total) %>%
      dplyr::select(video, dis_ratio_emp)
  } else{
    df_emp <- df_solo %>% filter(species == species_focal) %>% 
      mutate(dis_ratio_emp = tip_dis_total/head_dis_total ) %>%
      dplyr::select(video, dis_ratio_emp)
  }
  
  df_pred <- df_sim_res %>% mutate(dis_ratio = follower_dis/leader_dis) %>%
    dplyr::select(alpha, lambda, mu, dis_ratio, video, tandem_prop)
  
  df_anal <- df_pred %>%
    inner_join(df_emp, by = "video") %>%
    mutate(sq_error = (dis_ratio - dis_ratio_emp)^2)
  
  df_param <- df_anal %>%
    group_by(alpha, lambda, mu) %>%
    summarise(
      RMSE = sqrt(mean(sq_error)),
      tandem_prop = mean(tandem_prop),
      n_videos = n(), 
      .groups = "drop"
    ) %>%
    #arrange(RMSE) %>%
    arrange(desc(tandem_prop)) %>%
    #filter(n_videos == max(n_videos)) %>%
    slice_head(n = 100) %>%
    mutate(
      species = species_focal,
      type    = data_type
    )
  list_param[[length(list_param) + 1]] <- df_param
}

df_param <- rbindlist(list_param)
save(df_param, file = "data_fmt/best_param.rda")

ggplot(df_param, aes(RMSE, tandem_prop, col = species)) +
  geom_point()


for (file in file_list) {
  load(file)
  print(file)
  print(max(df_sim_res$tandem_prop))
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


df_sum <- df_sim_res %>% group_by(alpha, lambda, mu) %>%
  summarise(mean_dis = mean(mean_dis),
            dis_ratio  = mean(follower_dis/leader_dis)) 
df_sum_narrow <- df_sum %>% filter(mean_dis < 1.05 & mean_dis > 0.95) %>%
  filter(dis_ratio >0.9 & dis_ratio < 1)

table(df_sum_narrow$lambda)

hist(df_sum_narrow$mu - df_sum_narrow$alpha)
hist(df_sum_narrow$alpha + df_sum_narrow$mu)

hist(df_sum_narrow$mu/(1-df_sum_narrow$alpha))
hist(df_sum_narrow$alpha*(1-df_sum_narrow$mu))


df_sum_narrow %>% filter(round(lambda,2) == 0.19 & alpha == 0.45 & mu == 0.45)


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
      midpoint = 1,
      limits = c(0, 5)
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
    scale_x_continuous(limits = c(0.5, 1.5)) +
    scale_y_continuous(limits = c(0,5)) +
    geom_vline(xintercept = 1)+
    theme_classic()+
    theme(aspect.ratio = 2) +
    scale_color_viridis()

  (p1/p2) | p3
  
}



# 
df_param %>% group_by(species, type) %>%
  summarise(min(RMSE), first(alpha), first(lambda), first(mu)) %>%
  arrange(type)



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
    dplyr::select(LeaderX, LeaderY)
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
      dplyr::select(LeaderX, LeaderY)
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



