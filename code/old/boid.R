# Other movement coordination model

# prep
{
  library(Rcpp)
  library(tidyr)
  library(tidyverse)
  library(data.table)
  
  sourceCpp("code/boid.cpp", rebuild = TRUE, showOutput = TRUE, verbose = TRUE)
  
  euclid <- function(x0, y0, x1, y1) sqrt((x0 - x1)^2 + (y0 - y1)^2)
  scale_BL <- function(df_tra, df_ind){
    df_ind_scaled <- df_ind %>% mutate(meanBL = (bodyLength0 + bodyLength1) / 2) %>%
      dplyr::select(name, meanBL)
    
    df_tra %>% left_join(df_ind_scaled, by = "name") %>%
      mutate( across(c(x0, x1, y0, y1), ~ .x / meanBL)) %>%
      dplyr::select(name, time, x0, y0, x1, y1)
  }
  wrap_angle <- function(x) {((x + pi) %% (2 * pi)) - pi}
  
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

# run sim SA
{
  # boid (2 zones)
  {
    process_name <- function(current_name, df,
                             w_att, r_rep, max_speed) {
      df_L <- df |> filter(name == current_name)
      res <- run_boid_cpp(
        as.matrix(df_L[,1:4], ncol = 4), 
        w_att, r_rep, max_speed
      )
      
      list(
        #df_F = tibble(data.frame(res$df_F)) |> 
        #  dplyr::select(x1 = X1, y1 = X2, x1_vec = X3, y1_vec = X4) |>
        #  mutate(name = current_name),
        mean_distance = res$mean_distance,
        total_distance_F = res$total_distance_F
      )
    }
    
    
    run_one_param <- function(w_att) {
      
      result_list <- map(name_list, ~process_name(.x, df_L, w_att, r_rep, max_speed))
      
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
          w_att = w_att
        )
    }
    
    
    param_grid <- expand.grid(w_att = seq(0, 1, 0.01))
    results_boid <- pmap_dfr(param_grid, run_one_param, .progress = TRUE)
  }
  
  # zone 3
  {
    process_name <- function(current_name, df,
                             r_ali, r_rep, max_speed) {
      df_L <- df |> filter(name == current_name)
      res <- run_zone_cpp(
        as.matrix(df_L[,1:4], ncol = 4), 
        r_ali, r_rep, max_speed
      )
      
      list(
        #df_F = tibble(data.frame(res$df_F)) |> 
        #  dplyr::select(x1 = X1, y1 = X2, x1_vec = X3, y1_vec = X4) |>
        #  mutate(name = current_name),
        mean_distance = res$mean_distance,
        total_distance_F = res$total_distance_F
      )
    }
    
    run_one_param <- function(r_ali) {
      
      result_list <- map(name_list, ~process_name(.x, df_L, r_ali, r_rep, max_speed))
      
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
          r_ali = r_ali
        )
    }
    
    param_grid <- expand.grid(r_ali = seq(0.5, 5, 0.1))
    results_zone3 <- pmap_dfr(param_grid, run_one_param, .progress = TRUE)
  }
  
  # run_vicsek_cpp
  {
    process_name <- function(current_name, df, f_weight) {
      df_L <- df |> filter(name == current_name)
      res <- run_vicsek_cpp(
        as.matrix(df_L[,1:4], ncol = 4), f_weight
      )
      
      list(
        #df_F = tibble(data.frame(res$df_F)) |> 
        #  dplyr::select(x1 = X1, y1 = X2, x1_vec = X3, y1_vec = X4) |>
        #  mutate(name = current_name),
        mean_distance = res$mean_distance,
        total_distance_F = res$total_distance_F
      )
    }
    
    run_one_param_vicsek <- function(f_weight) {
      
      result_list <- map(name_list, ~process_name(.x, df_L, f_weight))
      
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
          f_weight = f_weight
        )
    }
    
    param_grid <- expand.grid(f_weight = seq(0, 1, 0.01))
    results_vicsek <- pmap_dfr(param_grid, run_one_param_vicsek, .progress = TRUE)
  }
}

load("data_fmt/best_param_global.rda")


shared_elements <- list(
  geom_hline(yintercept = 1, linetype = "dashed", alpha = 0.5),
  scale_y_continuous(limits = c(0, 3), breaks = 0:3),
  scale_x_continuous(breaks = c(0, 1, 5))
)

p1 <- ggplot(df_param, aes(x = lambda, y = dis_ratio)) + geom_line() +
  geom_point(data = df_best_param) + labs(x = "λ", y = "Distance ratio\n(follower / leader)")

p2 <- ggplot(results_boid, aes(x = w_att, y = dis_ratio)) + geom_line() + labs(x = "w_att", y = "")

p3 <- ggplot(results_zone3, aes(x = r_ali, y = dis_ratio)) + geom_line() + labs(x = "r_ali", y = "")

p4 <- ggplot(results_vicsek, aes(x = f_weight, y = dis_ratio)) + geom_line() + labs(x = "f_weight", y = "")

(p1 | p2 | p3 | p4) + 
  plot_layout(guides = "collect") & 
  shared_elements &
  theme_classic(base_size = 9) &
  theme(
    aspect.ratio = 1,
    axis.title.y = element_text(margin = margin(r = 10))
  )




shared_elements <- list(
  geom_hline(yintercept = 1, linetype = "dashed", alpha = 0.5),
  scale_y_continuous(limits = c(0, 5), breaks = c(0, 1, 3, 5)),
  scale_x_continuous(breaks = c(0, 1, 5))
)

p1 <- ggplot(df_param, aes(x = lambda, y = mean_dis)) + geom_line() +
  geom_point(data = df_best_param) + labs(x = "λ", y = "Distance ratio\n(follower / leader)")

p2 <- ggplot(results_boid, aes(x = w_att, y = mean_distance)) + geom_line() + labs(x = "w_att", y = "")

p3 <- ggplot(results_zone3, aes(x = r_ali, y = mean_distance)) + geom_line() + labs(x = "r_ali", y = "")

p4 <- ggplot(results_vicsek, aes(x = f_weight, y = mean_distance)) + geom_line() + labs(x = "f_weight", y = "")

(p1 | p2 | p3 | p4) + 
  plot_layout(guides = "collect") & 
  shared_elements &
  theme_classic(base_size = 9) &
  theme(
    aspect.ratio = 1,
    axis.title.y = element_text(margin = margin(r = 10))
  )


df_best_param

results_vicsek |> filter(near(round(mean_distance,1), 1))

process_name <- function(current_name, df, f_weight) {
  df_L <- df |> filter(name == current_name)
  res <- run_vicsek_cpp(
    as.matrix(df_L[, 1:4], ncol = 4), f_weight
  )
  list(
    df_F = as_tibble(res$df_F) |> 
      setNames(c("x1", "y1", "x1_vec", "y1_vec")) |> 
      mutate(name = current_name)
  )
}

single_run_results <- map(name_list, ~process_name(.x, df_L, f_weight = 0.5))

df_F <- map(single_run_results, "df_F") |> list_rbind()

df_vicsek <- cbind(df_L, df_F |> select(-name))

df_vicsek <- df_vicsek |> na.omit() |>
  mutate(
    partner_dis = euclid(x0, y0, x1, y1),
    partner_dir = wrap_angle(atan2(y1 - y0, x1 - x0) - atan2(y_vec, x_vec)),
    rx = partner_dis * cos(partner_dir),
    ry = partner_dis * sin(partner_dir)
  )

ggplot(df_vicsek, aes(rx, ry))+
  geom_bin_2d()


ggplot(df_vicsek[1:100,])+
  geom_path(aes(x0,y0), col = "red")+
  geom_path(aes(x1,y1), col = "blue" )




