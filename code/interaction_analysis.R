# ============================================================
# interaction_analysis.R
# Input:  data_fmt/stan_traj
# Output: 
# Notes:  produces plots for all empirical analysis
# ============================================================

# prep ----
{
  library(data.table)
  library(tidyr)
  library(tidyverse)
  library(purrr)
  
  library(RTransferEntropy)
  
  library(ggplot2)
  library(ggridges)
  
  euclid <- function(x1, y1, x2, y2) sqrt((x1 - x2)^2 + (y1 - y2)^2)
}

# data prep ----
{
  # trajectory read
  {
    df_tra_list <- list()
    df_ind_list <- list()
    
    load("data_fmt/stan_traj/stan_trajectory_Mizumoto-2025-JRSI_Cop_for.rda")
    df_tra_list[[1]] <- df_tra %>% mutate(species = "Cop_for", study = "Mizumoto-Reiter-2025", type = "tandem")
    df_ind_list[[1]] <- df_ind %>% mutate(type = "tandem")
    load("data_fmt/stan_traj/stan_trajectory_Mizumoto-etal-2021_PRSB.rda")
    df_tra_list[[2]] <- df_tra %>% filter(str_detect(name, "CF_")) %>% mutate(species = "Cop_for", study = "Mizumoto-etal-2021", type = "tandem")
    df_ind_list[[2]] <- df_ind %>% mutate(type = "tandem")
    load("data_fmt/stan_traj/stan_trajectory_Mizumoto_SciAd_2019_Cop_for.rda")
    df_tra_list[[3]] <- df_tra %>% mutate(species = "Cop_for", study = "Mizumoto_SciAd_2019", type = "tandem")
    df_ind_list[[3]] <- df_ind %>% mutate(type = "tandem")
    load("data_fmt/stan_traj/stan_trajectory_Mizumoto_SciAd_2019_Ret_spe.rda")
    df_tra_list[[4]] <- df_tra %>% mutate(species = "Ret_spe", study = "Mizumoto_SciAd_2019", type = "tandem")
    df_ind_list[[4]] <- df_ind %>% mutate(type = "tandem")
    load("data_fmt/stan_traj/stan_trajectory_Mizumoto-2025-JRSI_Ret_spe.rda")
    df_tra_list[[5]] <- df_tra %>% mutate(species = "Ret_spe", study = "Mizumoto-Reiter-2025", type = "tandem")
    df_ind_list[[5]] <- df_ind %>% mutate(type = "tandem")
    
    load("data_fmt/stan_traj/stan_trajectory_solo_Mizumoto-2025-JRSI_Cop_for.rda")
    df_tra_list[[6]] <- df_tra %>% mutate(species = "Cop_for", study = "Mizumoto-Reiter-2025", type = "solo")
    df_ind_list[[6]] <- df_ind %>% mutate(type = "solo")
    load("data_fmt/stan_traj/stan_trajectory_solo_Mizumoto-2025-JRSI_Ret_spe.rda")
    df_tra_list[[7]] <- df_tra %>% mutate(species = "Ret_spe", study = "Mizumoto-Reiter-2025", type = "solo")
    df_ind_list[[7]] <- df_ind %>% mutate(type = "solo")
    
    df_tra <- rbindlist(df_tra_list)
    df_ind <- rbindlist(df_ind_list)
  }
  
  # scale by body length
  {
    df_ind <- df_ind %>% mutate(
      bodyLength = (bodyLength0 + bodyLength1)/2,
      name = paste(name, type, sep = "_")) %>%
      select(name, species, type, bodyLength)
    
    df_tra <- df_tra %>% 
      mutate(name = paste(name, type, sep = "_")) %>%
      left_join(df_ind %>% select(-species, - type),  by = "name") %>%
      mutate(x0 = x0 / bodyLength,
             y0 = y0 / bodyLength,
             x1 = x1 / bodyLength,
             y1 = y1 / bodyLength) 
  }
  
  # obtain partner dis, step length, turning angles
  {
    df_tra <- df_tra %>% 
      mutate(
        partner_dis = euclid(x0, y0, x1, y1),
        ante_step = if_else(
          time == 0, NA_real_,
          sqrt((x0 - lag(x0))^2 + (y0 - lag(y0))^2)
        ),
        post_step = if_else(
          time == 0, NA_real_,
          sqrt((x1 - lag(x1))^2 + (y1 - lag(y1))^2)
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
      )
  }
  
  # pausing behaviors
  {
    df_pause <- df_tra %>%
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
        state = factor(state, levels = c("FF", "TF", "FT", "TT")),
        group = paste(species, type, sep = " | ")
      )
  }
  
  # remove short tandem events (less than 600 sec)
  pair_thresh <- 600
  {
    df_tandem <- df_pause |>
      group_by(name) |>
      arrange(time, .by_group = TRUE) |>
      mutate(
        in_range = partner_dis < 2,
        cluster_start = in_range & (lag(!in_range, default = TRUE)),
        cluster_idx = cumsum(cluster_start),
        cluster_idx = if_else(in_range, cluster_idx, NA_integer_),
        pair_event = if_else(
          !is.na(cluster_idx),
          sprintf("%s_%02d", name, cluster_idx),
          NA_character_
        )
      ) |>
      select(-in_range, -cluster_start, -cluster_idx) |>
      ungroup()
    
    df_pair_dur <- df_tandem |>
      filter(!is.na(pair_event)) |>
      group_by(pair_event, species, type, name) |>
      summarise(
        duration = (n() * 0.2),   # each row = 0.2 s time step
        .groups = "drop"
      )
    
    valid_events <- df_pair_dur |>
      filter(duration >= 600) |>
      pull(pair_event)
    
    df_tandem <- df_tandem |>
      filter(pair_event %in% valid_events)
    
  }
  
  
  
}

# plot step length distribution ----
{
  df_long <- df_tra %>%
    pivot_longer(
      cols = matches("^(ante|post)_"),
      names_to = c("pos", ".value"),
      names_pattern = "(ante|post)_(.*)"
    )
  
  ggplot(df_long %>% filter(partner_dis < 2),
         aes(x = step, y = interaction(species, type, sep = "_"),
             fill = pos)) +
    geom_density_ridges(alpha = 0.25) +
    theme_ridges(font_size = 11) +
    scale_x_continuous(limits=c(0,1.5)) +
    theme(aspect.ratio = 5/3,
          legend.position = c(0.60,0.95)) +
    geom_vline(xintercept = 0.20, linetype = 2, alpha= 0.6) +
    labs(x = "Step length (body length)", y = "", fill = "") +
    scale_fill_manual(values = c("ante" = "#1B7837", "post" = "#D8B58A"))
  ggsave("output/step_length_distribution.pdf", 
         device = cairo_pdf, family = "Arial",
         width = 4, height = 5)
  
  
  ggplot(df_long %>% filter(partner_dis < 2),
         aes(x = direction_change, y = interaction(species, type, sep = "_"),
             fill = pos)) +
    geom_density_ridges(alpha = 0.25) +
    theme_ridges() +
    scale_x_continuous(limits=c(-1, 1)) +
    theme(aspect.ratio = 5/3,
          legend.position = c(0.60,0.95)) +
    labs(x = "Angle change (rad)", y = "", fill = "") +
    scale_fill_manual(values = c("ante" = "#1B7837", "post" = "#D8B58A"))
}

# proportion of pausing patterns ----
{
  df_prop <- df_pause |> filter(partner_dis < 2) |>
    count(group, state) |>
    group_by(group) |>
    mutate(prop = n / sum(n)) |>
    ungroup()
  
  p_prop <- ggplot(df_prop, aes(x = state, y = prop, fill = state)) +
    geom_col(color = "white", width = 0.7) +
    geom_text(aes(label = scales::percent(prop, accuracy = 0.1)),
              vjust = -0.4, size = 3) +
    facet_wrap(~ group, scales = "free_y") +
    scale_fill_viridis_d(option = "D", end = 0.85) +
    scale_y_continuous(labels = scales::percent_format(), 
                       breaks = c(0, 0.5, 1),
                       limits = c(0,1),
                       expand = expansion(mult = c(0, 0))) +
    labs(
      x = "State (ante | post)",
      y = "Proportion"
    ) +
    theme_bw(base_size = 11) +
    theme(
      aspect.ratio       = 1,
      legend.position    = "none",
      panel.grid         = element_blank(),
      strip.background   = element_blank(),
      strip.text         = element_text(face = "bold.italic")
    )
  
  ggsave(plot = p_prop, filename = "output/pause_patterns.pdf", 
         device = cairo_pdf, family = "Arial",
         width = 4, height = 4)
  
}

# tandem duration ----
{
  ggplot(df_pair_dur, aes(x = type, y = duration, color = type)) +
    geom_jitter(width = 0.2, alpha = 0.5, size = 0.8, shape = 16) +
    geom_hline(yintercept = 600, linetype = 2, alpha = 0.65) +
    scale_y_log10(breaks = c(1, 10, 100, 1000)) +
    scale_color_viridis_d(option = "D", end = 0.7) +
    facet_wrap(~ species, labeller = as_labeller(c(
      Cop_for = "C. formosanus",
      Ret_spe = "R. speratus"
    ))) +
    labs(x     = NULL, y     = "Duration (s)") +
    theme_classic(base_size = 12) +
    theme(
      aspect.ratio       = 1,
      legend.position    = "none",
      panel.grid         = element_blank(),
      strip.background   = element_blank(),
      strip.text         = element_text(face = "bold.italic")
    )
  ggsave("output/tandem_duration.pdf", 
         device = cairo_pdf, family = "Arial",
         width = 5, height = 3)
}

# transfer entropy ----

df <- df_tandem |> filter(pair_event == "163-170524-3_tandem_01")

calc_te <- function(df, ...) {
  te <- transfer_entropy(as.numeric(df$ante_pause), as.numeric(df$post_pause), nboot = 0, )
  data.frame(
    te_ante_post = te$coef[1,1], 
    te_post_ante = te$coef[2,1]
  )
}

te_results <- df_tandem %>%
  group_by(species, type, pair_event) %>%
  group_modify(~ calc_te(.x))


# Updated function to handle a specific lag
calc_te_lagged <- function(df, lags) {
  map_dfr(lags, function(l) {
    te <- transfer_entropy(as.numeric(df$ante), as.numeric(df$post), 
                           lx = l, ly = l, nboot = 0)
    
    data.frame(
      lag = l,
      te_ante_post = te$coef[1, 1], 
      te_post_ante = te$coef[2, 1]
    )
  })
}

# Run the analysis for lags 1 through 10
te_lag_results <- df_pause_long %>%
  group_by(species, type, pair_event) %>%
  group_modify(~ calc_te_lagged(.x, lags = 1:10))

save(te_lag_results, file = "data_fmt/transfer_entropy_pause.rda")

# Pivot for plotting
te_lag_long <- te_lag_results %>%
  pivot_longer(cols = c(te_ante_post, te_post_ante), 
               names_to = "direction", 
               values_to = "te_value")

te_lag_results %>% 
  mutate( te_diff = te_ante_post - te_post_ante) |>
  group_by(lag, species, type) |>
  summarise( te_ante_post  = mean(te_ante_post ),
             te_post_ante  = mean(te_post_ante ),
             te_diff  = mean(te_diff )
             ) |> ungroup() |>
  ggplot(aes(x = lag)) +
  geom_point(aes(y = te_ante_post), col = 1) +
  geom_point(aes(y = te_post_ante), col = 2) +
  geom_point(aes(y = te_diff), col = 3) +
  facet_wrap(type~species)

ggplot(te_lag_long, aes(x = lag, y = te_value, color = direction, group = interaction(pair_event, direction))) +
  geom_line(alpha = 0.2) + # Individual paths
  stat_summary(fun = mean, geom = "line", size = 1.2, aes(group = direction)) + # Average path
  facet_grid(species ~ type) +
  theme_minimal() +
  labs(title = "Transfer Entropy across Different Lags",
       subtitle = "Thick lines represent the mean; thin lines represent individual pairs",
       x = "Lag (steps)",
       y = "Transfer Entropy (bits)")


# Run the analysis for lags 1 through 10
# Updated function to handle a specific lag
calc_te_lagged <- function(df, lags, x_name, y_name) {
  map_dfr(lags, function(l) {
    te <- transfer_entropy(as.numeric(df[[x_name]]), as.numeric(df[[y_name]]), 
                           lx = l, ly = l, nboot = 0)
    
    data.frame(
      lag = l,
      te_ante_post = te$coef[1, 1], 
      te_post_ante = te$coef[2, 1]
    )
  })
}

te_lag_results_step <- df_tandem %>%
  group_by(species, type, pair_event) %>%
  group_modify(~ calc_te_lagged(.x, lags = 1:10, x = "ante_step", y = "post_step"))

save(te_lag_results_step, file = "data_fmt/transfer_entropy_step.rda")


te_lag_results_step %>% 
  mutate( te_diff = te_ante_post - te_post_ante) |>
  group_by(lag, species, type) |>
  summarise( te_ante_post  = mean(te_ante_post ),
             te_post_ante  = mean(te_post_ante ),
             te_diff  = mean(te_diff )
  ) |> ungroup() |>
  ggplot(aes(x = lag)) +
  geom_point(aes(y = te_ante_post), col = 1) +
  geom_point(aes(y = te_post_ante), col = 2) +
  geom_point(aes(y = te_diff), col = 3) +
  facet_wrap(type~species)


# lagged distance ----
df_lag <- df_tandem |> select(time, x0, y0, x1, y1, pair_event, species, type, group)

lags <- 0:5
library(dplyr)

lags <- 0:5

df_lagged_dist <- lapply(lags, function(L) {
  df_lag %>%
    group_by(pair_event) %>%
    arrange(time, .by_group = TRUE) %>%
    mutate(
      x0_lag = lag(x0, L),
      y0_lag = lag(y0, L),
      dist_F_to_Lpast = sqrt((x1 - x0_lag)^2 + (y1 - y0_lag)^2),
      
      x1_lag = lag(x1, L),
      y1_lag = lag(y1, L),
      dist_L_to_Fpast = sqrt((x0 - x1_lag)^2 + (y0 - y1_lag)^2),
      
      lag = L
    ) %>%
    ungroup()
}) %>%
  bind_rows()

df_plot <- df_lagged_dist %>%
  group_by(pair_event, lag, group) %>%
  summarise(
    med_F_to_Lpast = median(dist_F_to_Lpast, na.rm = TRUE),
    med_L_to_Fpast = median(dist_L_to_Fpast, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  pivot_longer(
    cols = c(med_F_to_Lpast, med_L_to_Fpast),
    names_to = "direction",
    values_to = "distance"
  )

ggplot(df_plot, aes(x = lag, y = distance, color = direction)) +
  geom_point(alpha = 0.5, size = 0.8) +
  scale_color_viridis_d(option = "D", end = 0.7) +
  stat_smooth(method = "loess") +
  facet_wrap(~group) +
  theme_bw(base_size = 11) +
  labs(x = "Lag (frame)", y = "Median distance (body length)") +
  scale_y_continuous(limits =  c(0, 5.3),
                     expand = expansion(mult = c(0, 0))) +
  theme(
    aspect.ratio       = 1,
    legend.position    = c(0,1),
    panel.grid         = element_blank(),
    strip.background   = element_blank(),
    strip.text         = element_text(face = "bold.italic"))

ggsave("output/lagged_partner_dis.pdf", 
       device = cairo_pdf, family = "Arial",
       width = 4, height = 4)


