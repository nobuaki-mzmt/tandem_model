library(data.table)
library(progressr)
library(Rcpp)
library(tidyr)
library(tidyverse)

sourceCpp("code/model.cpp", rebuild = TRUE,showOutput = TRUE,
          verbose = TRUE)

# parameters
{
  
  # λ: cue deposition rate 0 < λ < 1; 
  # 0 => no cue from leader; 1 => only current information
  lambda_list = seq(0, 1, 0.1);  
  lambda_list = seq(0, 1, length = 21); 
  
  # μ cue process rate 0 < μ < 1; 
  # 0 => no cue incorporation; 1 => only use current cue
  mu_list     = seq(0, 1, 0.1); 
  mu_list     = seq(0, 1, length = 21); 
  
  # α: locomotor update rate 0 < α < 1; 
  # 0 => follower is independent; 1 => follower is not affected by previous motion
  alpha_list  = seq(0, 1, 0.1);   
  alpha_list  = seq(0, 1, length = 21);
  
  param_grid <- expand.grid(alpha  = alpha_list,
                            lambda = lambda_list,
                            mu     = mu_list)
}

#
library(arrow)
df <- arrow::read_feather("data_raw/solo/Cop_for_df.feather")
df <- df %>% filter(frame %% 6 == 0) %>%
  rename(LeaderX = Head_x, LeaderY = Head_y, ID = video)
pair_list <- unique(df$ID)
tandem_thresh <- 8.89 * 1.2

# leader trajectories come from empitical data
load("data_raw/ant-termite/coptotermes.RData")
tandem_thresh <- 8.89 * 2
df <- df %>% filter(Frame %% 6 == 0)
pair_list <- unique(df$ID)

# main loop
res_list <- NULL
i_res = 1

handlers(global = TRUE)
handlers("progress")

with_progress({
  p <- progressr::progressor(steps = length(pair_list))
  
  for(i_v in seq_along(pair_list)){
    
    
    # initialization
    df_temp <- df %>% filter(ID == pair_list[i_v]) %>%
      select(LeaderX, LeaderY)
    xL <- as.matrix(df_temp)
    leader_dis <- sum(sqrt(apply(diff(xL)^2, 1, sum)))
    
    # param loop
    res_loop <- tandem_sim(matrix(xL, ncol = 2),
                       as.matrix(param_grid, ncol = 3),
                       tandem_thresh)
    
    df_temp <- data.frame( param_grid,
                tandem_prop = res_loop$tandem_prop,
                follower_dis = res_loop$follower_dis,
                leader_dis)
    res_list[[i_res]] <- df_temp
    i_res <- i_res+ 1
    p(message = sprintf("Processing pair %s", i_v))
  }
  
})

df_res <- rbindlist(res_list)

df_plot <- df_res %>% group_by(alpha, lambda, mu) %>%
  summarise(tandem_prop = mean(tandem_prop),
            dis_ratio  = mean(follower_dis/leader_dis)) 

p1 <- ggplot(df_plot, aes(x = alpha, y = mu, fill = tandem_prop)) +
  geom_tile()+
  facet_grid(.~lambda) +
  labs(title = "Proportion of tandem",
    subtitle = "across lambda") +
  theme(aspect.ratio = 1)

p2 <- ggplot(df_plot,
       aes(x = alpha, y = mu, fill = dis_ratio)) +
  geom_tile()+
  facet_grid(.~lambda)+
  scale_fill_gradient2(
    low = "blue", 
    mid = "white", 
    high = "red", 
    midpoint = 1, 
    limits = c(0.5, 1.5),
    oob = scales::squish # Ensures values outside [0, 2] are clamped to the colors
  )  +
  theme(aspect.ratio = 1) +
  labs(title = "Follower distance / Leader distance",
       subtitle = "across lambda (only when tandem_prop > 0.8)") 
library(patchwork)
p1/p2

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



