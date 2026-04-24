
## Boid model
library(Rcpp)
library(tidyr)
library(tidyverse)
library(data.table)

sourceCpp("code/boid.cpp", rebuild = TRUE, showOutput = TRUE, verbose = TRUE)

run_boid <- function(df_L, w_att, w_ali, w_rep, r_rep = 1, max_speed) {
  # df_L should be a dataframe with x0, y0, x_vec, y_vec
  
  n <- nrow(df_L)
  
  # initial position is the same with the leader's initial position
  # initial velocity is 0, 0
  df_F <- df_L
  df_F <- df_F |> mutate(across(everything(),~ 0))
  df_F[1, 1:2] <- df_L[1, 1:2]
  
  for (i in 2:n) {
    lp  <- df_L[i, 1:2]           # leader position at current step
    lv  <- df_L[i, 3:4]           # leader velocity at current step
    fp  <- df_F[i - 1, 1:2]
    fv  <- df_F[i - 1, 3:4]
    
    dis  <- sqrt(sum((lp - fp)^2))
    
    # attraction: toward leader
    f_att <- w_att * (lp - fp)/dis
    
    # alignment: match leader velocity
    f_ali <- w_ali * lv/sqrt(sum(lv^2))
    
    # repulsion: away from leader when too close
    f_rep  <- if (dis < r_rep) {
      - w_rep * (lp - fp)/dis
    } else {
      c(0, 0)
    }
    
    # locomotion
    locom  <- f_att + f_ali + f_rep
    fv_new <- fv + locom
    
    speed <- sqrt(sum(fv_new^2))
    if (speed > max_speed) fv_new <- fv_new / speed * max_speed
    
    df_F[i, 1:2] <- fp + fv_new
    df_F[i, 3:4] <- fv_new
  }
  return(df_F |> select(x1= x0, y1 = y0))
}
euclid <- function(x0, y0, x1, y1) sqrt((x0 - x1)^2 + (y0 - y1)^2)

scale_BL <- function(df_tra, df_ind){
  df_ind_scaled <- df_ind %>% mutate(meanBL = (bodyLength0 + bodyLength1) / 2) %>%
    dplyr::select(name, meanBL)
  
  df_tra %>% left_join(df_ind_scaled, by = "name") %>%
    mutate( across(c(x0, x1, y0, y1), ~ .x / meanBL)) %>%
    dplyr::select(name, time, x0, y0, x1, y1)
}

# data prep
{
  list_df <- NULL
  load("data_fmt/stan_traj/stan_trajectory_Mizumoto_SciAd_2019_Cop_for.rda")
  list_df[[1]] <- scale_BL(df_tra, df_ind) |> mutate(type = "tandem")
  load("data_fmt/stan_traj/stan_trajectory_Mizumoto-2025-JRSI_Cop_for.rda")
  list_df[[2]] <- scale_BL(df_tra, df_ind) |> mutate(type = "tandem")
  load("data_fmt/stan_traj/stan_trajectory_Mizumoto-etal-2021_PRSB.rda")
  list_df[[3]] <- scale_BL(df_tra %>% filter(str_detect(name, "CF")), df_ind) |>
    mutate(type = "tandem")
  load("data_fmt/stan_traj/stan_trajectory_solo_Mizumoto-2025-JRSI_Cop_for.rda")
  list_df[[4]] <- scale_BL(df_tra, df_ind) |> mutate(type = "solo")
  df <- rbindlist(list_df)
  
  df_L <- df |> group_by(name) |>
    mutate(x_vec = x0-lag(x0), y_vec = y0-lag(y0)) |>
    dplyr::select(x0, y0, x_vec, y_vec, name, type)
  
  summary_df_L <- df_L |> group_by(name) |>
    summarise(total_distance_L = sum(sqrt(x_vec^2 + y_vec^2), na.rm =T ))
  
  distance <- df |> mutate(dis = euclid(x0, y0, x1, y1)) |> pull(dis)
  r_rep <-  quantile(distance, 0.05)
  
  speed <- df_L |> mutate(speed = sqrt(x_vec^2 + y_vec^2)) |> pull(speed)
  max_speed <- quantile(speed, na.rm=T, 0.999)
  
  name_list <- unique(df_L$name)
}





process_name <- function(current_name, df,
                         w_att, w_ali, w_rep, r_rep, max_speed) {
  df_L <- df |> filter(name == current_name)
  res <- run_boid_cpp(
    as.matrix(df_L[,1:4], ncol = 4), 
    w_att, w_ali, w_rep, r_rep, max_speed
  )
  
  list(
    #df_F = tibble(data.frame(res$df_F)) |> 
    #  dplyr::select(x1 = X1, y1 = X2, x1_vec = X3, y1_vec = X4) |>
    #  mutate(name = current_name),
    mean_distance = res$mean_distance,
    total_distance_F = res$total_distance_F
  )
}

run_one_param <- function(w_att, w_ali, w_rep) {
  
  result_list <- map(name_list, ~process_name(.x, df_L, w_att, w_ali, w_rep, r_rep, max_speed))
  
  tibble(
    name = name_list,
    mean_distance = map_dbl(result_list, "mean_distance"),
    total_distance_F = map_dbl(result_list, "total_distance_F")
  ) |>
    left_join(summary_df_L, by = "name") |>
    summarise(
      mean_distance = mean(mean_distance),
      dis_ratio = mean(total_distance_F / total_distance_L)
    ) |>
    mutate(
      w_att = w_att,
      w_ali = w_ali,
      w_rep = w_rep
    )
}


param_grid <- expand.grid(w_att = seq(0.1, 1, 0.1),
                          w_ali = seq(0.1, 1, 0.1),
                          w_rep = seq(0.1, 1, 0.1))

results <- pmap_dfr(param_grid, run_one_param, .progress = TRUE)


ggplot(results, aes(w_att, y = dis_ratio)) +
  geom_point() 
