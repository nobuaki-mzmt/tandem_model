# ============================================================
# 5_model_plot.R
# Input:  data_fmt/stan_traj/, output/model_fit/sim_model_fit.rda
# Output: output/model_analysis/
#
# Notes:  Main calculation will be performed by 3_model_simple.cpp
#         
# ============================================================

# Dependencies ----
{
  library(dplyr)
  library(tidyr)
  library(broom)
  library(slider)
  library(ggplot2)
  library(viridis)
  library(pbapply)
  library(Rcpp)
  source("code/source.R")
  sourceCpp("code/3_model_simple.cpp", rebuild = TRUE, showOutput = TRUE, verbose = TRUE)
  load("output/model_fit/sim_model_fit.rda")
  out_dir <- "output/model_analysis"
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
}

# dis_ratio comparison ----
{
  df_plot <- df_res |> filter(near(lambda, global_lambda))
  
  # plot
  
  ggplot(df_plot, aes(dis_ratio)) +
      geom_histogram(
        aes(y = after_stat(ncount), fill = focal_species), 
        binwidth = 0.01, boundary = 0, color = "white", linewidth = 0.2) +
      facet_grid(focal_species ~ type, labeller = as_labeller(all_label)) +
      scale_x_continuous(limits = c(0.75, 1.25), breaks = seq(0.8, 1.2, 0.1)) +
      scale_y_continuous(breaks = c(0, 1), expand = expansion(mult = c(0, 0.05))) +
      scale_fill_manual(values = species_color) +
      geom_vline(xintercept = 1, linetype = "dashed", col = "black", alpha = 0.8) +
      labs(x = "Posterior / Anterior",
           y = "Scaled count") +#, title = "within 2 body length") +
      theme_bw(base_size = 7) +
      theme(aspect.ratio = 2/3,
            legend.position = "none",
            panel.grid = element_blank(),
            strip.text = element_text(face = "italic", size = 8),
            strip.background = element_blank())  
    
  save_panel(file.path(out_dir, "modelanalysis_dis_ratio.pdf"),
           device = cairo_pdf, family = "Arial",
           width = 4, height = 4)
  
  # stat 
  {
    results <- df_plot %>%
      group_by(focal_species, type) %>%
      summarize(
        n = n(), estimate = mean(dis_ratio),
        conf.low = t.test(dis_ratio, mu = 1)$conf.int[1],
        conf.high = t.test(dis_ratio, mu = 1)$conf.int[2],
        parameter = (t.test(dis_ratio, mu = 1))$parameter,
        stat = (t.test(dis_ratio, mu = 1))$stat,
        P = (t.test(dis_ratio, mu = 1))$p.value,
        norm_p      = shapiro.test(dis_ratio)$p.value,
        wilcox_p    = wilcox.test(dis_ratio, mu = 1)$p.value,
        .groups = "drop"
      )
    
    write.csv(results, file.path(out_dir, "modelanalysis_dis_ratio_ttest.csv"))
    
    df_stat <- rbind(
      df_plot |> mutate(data = "model") |> dplyr::select(species = focal_species, type, data, dis_ratio, name),
      df_plot |> dplyr::select(species = focal_species, type, dis_ratio = empirical_dis_ratio, name) |>
        mutate(data = "emp")
    )
    
    ggplot(df_stat, aes(x = data, y = dis_ratio, col = data)) +
      geom_point() + facet_wrap(species~type)
    
    df_stat <- df_stat |> group_by(name) |>
      pivot_wider(values_from = dis_ratio, names_from = data)
    
    write.csv(df_stat, file.path(out_dir, "distance_ratios.csv"), row.names = FALSE)
    results <- df_stat %>%
      group_by(species, type) %>%
      summarize(
        n = n(), estimate = mean(model - emp),
        conf.low = t.test(model, emp, paired = T)$conf.int[1],
        conf.high = t.test(model, emp, paired = T)$conf.int[2],
        parameter = (t.test(model, emp, paired = T))$parameter,
        stat = (t.test(model, emp, paired = T))$stat,
        P = (t.test(model, emp, paired = T))$p.value,
        .groups = "drop"
      )
    
    write.csv(results, file.path(out_dir, "modelanalysis_model-emp_disratio_ttest.csv"))
  }
}
 
# get follower trajectory at the rounded mean of individual optima ----
{
  df <- data_prep()
  name_list <- unique(df$name)
  
  process_name <- function(current_name, df, lambda) {
    df_L <- df |> filter(name == current_name)
    L_coords <- as.matrix(df_L %>% dplyr::select(x0, y0))
    df_list <- get_xF(L_coords, lambda = lambda)
    
    res <- as.data.frame(df_list$xF) %>%
      setNames(c("x1_mod", "y1_mod")) %>%
      bind_cols(df_L %>% dplyr::select(x0, y0, x1, y1, time, name, focal_species, type, tandem, interval))
    
    return(res)
  }
  
  grid <- expand_grid(lambda = global_lambda, name = name_list)
  
  results_list <- pbmapply(
    process_name, 
    current_name = grid$name, 
    lambda = grid$lambda, 
    MoreArgs = list(df = df), 
    SIMPLIFY = FALSE
  )
  
  df_model <- bind_rows(results_list)
  calc_step <- function(x, y) { euclid(x, y, lag(x), lag(y)) }
  
  df_model <- df_model |> group_by(name) |> mutate(
    ante_step       = calc_step(x0, y0),
    post_step_emp   = calc_step(x1, y1),
    post_step_model = calc_step(x1_mod, y1_mod)) |>
    mutate(across(c(ante_step, post_step_emp, post_step_model), ~ if_else(interval, .x, NA_real_))) |>
    ungroup()
  
}

# straightness index ----
{
  k <- 3
  calc_path_stats <- function(x, y, step, k) {
    net_disp <- euclid(lag(x, k), lag(y, k), lead(x, k), lead(y, k))
    gross_disp <- slide_dbl(step, sum, .before = k - 1, .after = k)
    tibble(
      net_disp = net_disp,
      gross_disp = gross_disp,
      straightness = net_disp / gross_disp
    )
  }
  
  df_straight <- df_model |>
    group_by(name) |> 
    mutate(
      ante       = calc_path_stats(x0, y0, ante_step, k),
      model_post = calc_path_stats(x1_mod, y1_mod, post_step_model, k),
      post       = calc_path_stats(x1, y1, post_step_emp, k)
    ) |>
    ungroup() |> 
    tidyr::unpack(c(ante, model_post, post), names_sep = "_") |>
    dplyr::select(time, name, focal_species, type, tandem, 
                  ante_straightness, model_post_straightness, post_straightness)
  
  df_straight <- df_straight |> filter(tandem) |> 
    group_by(name, type, focal_species) |> 
    summarise(across(ends_with("straightness"), \(x) mean(x, na.rm = TRUE))) |> 
    ungroup() |>
    mutate(mod_straightness_ratio = model_post_straightness / ante_straightness,
           emp_straightness_ratio = post_straightness / ante_straightness)
  
  write.csv(df_straight, file.path(out_dir, "straight_ratios.csv"), row.names = FALSE)
  # plot
  {
    ggplot(df_straight, aes(x = mod_straightness_ratio)) +
      geom_histogram(aes(y = after_stat(ncount), fill = focal_species), 
                     binwidth = 0.01, boundary = 0, color = "white", linewidth = 0.2) +
      facet_grid(focal_species~type, labeller = as_labeller(all_label), switch = "both") +
      scale_x_continuous(breaks = seq(0.8, 1.2, 0.1)) +
      coord_cartesian(xlim = c(0.78, 1.22))+
      scale_y_continuous(breaks = c(0, 1), expand = expansion(mult = c(0, 0.05))) +
      scale_fill_manual(values = species_color) +
      geom_vline(xintercept = 1, linetype = "dashed", col = "black", alpha = 0.8) +
      labs(x = "Path straightness ratio (posterior/anterior)",
           y = "Scaled count") +#, title = "within 2 body length") +
      theme_bw(base_size = 7) +
      theme(aspect.ratio = 2/3,
            legend.position = "none",
            panel.grid = element_blank(),
            strip.text.y.left = element_text(face = "italic", size = 8, angle = 90),
            strip.text.x.bottom = element_text(face = "plain", size = 8),
            strip.placement = "outside",
            strip.background = element_blank()) 
    
    ggsave(file.path(out_dir, "straightness_index_model.pdf"),
           device = cairo_pdf, family = "Arial",
           width = 5, height = 3.5)
    ggsave(file.path(out_dir, "straightness_index_model.svg"),
           width = 5, height = 3.5)
    }
  
  # stat
  {
    t_stats_df <- df_straight %>%
      group_by(focal_species, type) %>%
      summarize(
        t_results   = list(tidy(t.test(mod_straightness_ratio, mu = 1))),
        norm_p      = shapiro.test(mod_straightness_ratio)$p.value,
        wilcox_p    = wilcox.test(mod_straightness_ratio, mu = 1)$p.value,
        .groups = "drop"
      ) %>%
      unnest(t_results) %>%
      dplyr::select(focal_species, type, 
                    estimate, conf.low, conf.high,
                    t_stat = statistic,
                    df = parameter, 
                    p_t = p.value,
                    p_norm = norm_p, 
                    p_wilcox = wilcox_p)
    
    write.csv(t_stats_df, file.path(out_dir, "straightness_model_ttest.csv"))
    
    t_stats_df <- df_straight %>%
      group_by(focal_species, type) %>%
      summarize(
        t_results   = list(tidy(t.test(mod_straightness_ratio, emp_straightness_ratio, paired = T))),
        wilcox_p    = wilcox.test(mod_straightness_ratio, emp_straightness_ratio, paired = T)$p.value,
        .groups = "drop"
      ) %>%
      unnest(t_results) %>%
      dplyr::select(focal_species, type, 
                    estimate, conf.low, conf.high,
                    t_stat = statistic,
                    df = parameter, 
                    p_t = p.value,
                    p_wilcox = wilcox_p)
    
    write.csv(t_stats_df, file.path(out_dir, "straightness-emp-comp.csv"))
  }
  
}

# turning angle ----
{
  # data
  df_turn <- df_model |> group_by(name) |> mutate(
    ante_pause = ante_step < pause_cutoff,
    post_pause_model = post_step_model < pause_cutoff,
    post_pause = post_step_emp < pause_cutoff,
    ante_theta_prev = atan2(y0 - lag(y0), x0 - lag(x0)),
    ante_theta_next = atan2(lead(y0) - y0, lead(x0) - x0),
    post_theta_prev_model = atan2(y1_mod - lag(y1_mod), x1_mod - lag(x1_mod)),
    post_theta_next_model = atan2(lead(y1_mod) - y1_mod, lead(x1_mod) - x1_mod),
    post_theta_prev = atan2(y1 - lag(y1), x1 - lag(x1)),
    post_theta_next = atan2(lead(y1) - y1, lead(x1) - x1),
    ante_direction_change = atan2(
      sin(ante_theta_next - ante_theta_prev),
      cos(ante_theta_next - ante_theta_prev)
    ),
    post_direction_change_model = atan2(
      sin(post_theta_next_model - post_theta_prev_model),
      cos(post_theta_next_model - post_theta_prev_model)
    ),
    post_direction_change = atan2(
      sin(post_theta_next - post_theta_prev),
      cos(post_theta_next - post_theta_prev)
    ),
    ante_direction_change = ifelse(
      ante_pause | lead(ante_pause), NA_real_, abs(wrap_angle(ante_direction_change))),
    post_direction_change_model = ifelse(
      post_pause_model | lead(post_pause_model), NA_real_, abs(wrap_angle(post_direction_change_model))),
    post_direction_change = ifelse(
      post_pause | lead(post_pause), NA_real_, abs(wrap_angle(post_direction_change))))|>
    filter(tandem) |> 
    group_by(name, focal_species, type) |> summarise(
      ante_direction_change = mean(ante_direction_change, na.rm = T),
      post_direction_change_model = mean(post_direction_change_model, na.rm = T),
      post_direction_change = mean(post_direction_change, na.rm = T),
      mean_angle_diff = ante_direction_change/post_direction_change_model,
      mean_angle_diff_emp = ante_direction_change/post_direction_change
      
    )
  
  write.csv(df_turn, file.path(out_dir, "turn_ratios.csv"), row.names = FALSE)
  # plot
  {
    ggplot(df_turn, aes(x = mean_angle_diff)) +
      geom_histogram(aes(y = after_stat(ncount), fill = focal_species), 
                     binwidth = 0.05, boundary = 0, color = "white", linewidth = 0.2) +
      facet_grid(focal_species~type, labeller = as_labeller(all_label), switch = "both") +
      scale_x_continuous(breaks = seq(0, 3, 0.5)) +
      coord_cartesian(xlim = c(0, 3))+
      scale_y_continuous(breaks = c(0, 1), expand = expansion(mult = c(0, 0.05))) +
      scale_fill_manual(values = species_color) +
      geom_vline(xintercept = 1, linetype = "dashed", col = "black", alpha = 0.8) +
      labs(x = "Mean absolute turning angle ratio (anterior/posterior)", y = "Scaled count") +
      theme_bw(base_size = 7) +
      theme(aspect.ratio = 2/3,
            legend.position = "none",
            panel.grid = element_blank(),
            strip.text.y.left = element_text(face = "italic", size = 8, angle = 90),
            strip.text.x.bottom = element_text(face = "plain", size = 8),
            strip.placement = "outside",
            strip.background = element_blank()) 
    
    ggsave(file.path(out_dir, "turn_angle_model.pdf"),
           device = cairo_pdf, family = "Arial",
           width = 5, height = 3.5)
    ggsave(file.path(out_dir, "turn_angle_model.svg"),
           width = 5, height = 3.5)
  }
  
  # stat
  {
    t_stats_df <- df_turn %>%
      group_by(focal_species, type) %>%
      summarize(
        t_results   = list(tidy(t.test(mean_angle_diff, mu = 1))),
        norm_p      = shapiro.test(mean_angle_diff)$p.value,
        wilcox_p    = wilcox.test(mean_angle_diff, mu = 1)$p.value,
        .groups = "drop"
      ) %>%
      unnest(t_results) %>%
      dplyr::select(focal_species, type, 
                    estimate, conf.low, conf.high,
                    t_stat = statistic,
                    df = parameter, 
                    p_t = p.value,
                    p_norm = norm_p, 
                    p_wilcox = wilcox_p)
    
    write.csv(t_stats_df, file.path(out_dir, "sinuousity_model_ttest.csv"))
    
    t_stats_df <- df_turn %>%
      group_by(focal_species, type) %>%
      summarize(
        t_results   = list(tidy(t.test(mean_angle_diff, mean_angle_diff_emp, paired = T))),
        wilcox_p    = wilcox.test(mean_angle_diff, mean_angle_diff_emp, paired = T)$p.value,
        .groups = "drop"
      ) %>%
      unnest(t_results) %>%
      dplyr::select(focal_species, type, 
                    estimate, conf.low, conf.high,
                    t_stat = statistic,
                    df = parameter, 
                    p_t = p.value,
                    p_wilcox = wilcox_p)
    
    write.csv(t_stats_df, file.path(out_dir, "sinuousity_model-emp-comp.csv"))
    
  }
}

# step-length distribution ----
{
  df_long <- df_model %>% filter(interval) %>% dplyr::select(ante_step, post_step = post_step_model,
                                        species = focal_species, type) |>
    pivot_longer(
      cols = matches("^(ante|post)_"),
      names_to = c("pos", ".value"),
      names_pattern = "(ante|post)_(.*)"
    )
  
  ggplot(df_long, aes(x = step, fill = pos)) +
    geom_density(col = "gray20", linewidth = 0.5, alpha = 0.75) +
    theme_bw(base_size = 11) + 
    facet_grid(species~type, labeller = as_labeller(all_label),
               switch = "both", scales = "free_y") +
    coord_cartesian(xlim = c(0, 1.3)) +
    scale_x_continuous(breaks = c(0,0.5,1), labels = c(0,0.5,1)) +
    scale_y_continuous(expand = c(0, 0.1), breaks = c(0,1, 2), labels = c(0,1,2)) +
    theme(aspect.ratio = 3/4,
          legend.position = "none",
          panel.grid = element_blank(),
          strip.text.y.left = element_text(face = "italic", size = 8, angle = 90),
          strip.text.x.bottom = element_text(face = "plain", size = 8),
          strip.placement = "outside",
          strip.background = element_blank()) +
    geom_vline(xintercept = pause_cutoff, linetype = 2, alpha= 0.6) +
    labs(x = "Step length (body length)", y = "", fill = "") +
    scale_fill_manual(values = c("ante" = "#1B7837", "post" = "#D8B58A"))
  
  ggsave(filename = file.path(out_dir, "step_length_distribution_model.pdf"),
         device = cairo_pdf, family = "Arial",
         width = 4, height = 4)
  
  ggsave(filename = file.path(out_dir, "step_length_distribution_model.svg"),
         width = 4, height = 4)
}

# pause prop ----
{
  df_pause <- df_model |>
    mutate( ante_pause = ante_step < pause_cutoff,
            post_pause = post_step_model < pause_cutoff) |>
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

  df_prop <- df_pause |>
    count(focal_species, type, state) |>
    group_by(focal_species, type) |>
    mutate(prop = n / sum(n)) |>
    ungroup()
  
  p_prop <- ggplot(df_prop, aes(x = state, y = prop, fill = state)) +
    geom_col(width = 0.7) +
    geom_text(aes(label = scales::percent(prop, accuracy = 0.1)),
              vjust = -0.4, size = 3) +
    facet_grid(focal_species~type, labeller = as_labeller(all_label),
               switch = "both", scales = "free_y") +
    scale_fill_viridis_d(option = "D", end = 0.85) +
    scale_y_continuous(labels = scales::percent_format(), 
                       breaks = c(0, 0.5, 1),
                       limits = c(0,1),
                       expand = expansion(mult = c(0, 0))) +
    labs(
      x = "State (ante | post)",
      y = "Proportion"
    ) +
    theme_void(base_size = 11) +
    theme(
      aspect.ratio       = 1,
      legend.position    = "none",
      panel.grid         = element_blank(),
      strip.background   = element_blank(),
      strip.text.y.left = element_text(face = "italic", size = 8, angle = 90),
      strip.text.x.bottom = element_text(face = "plain", size = 8),
    )
  save_panel(file.path(out_dir, "pause_patterns.pdf"), plot = p_prop,
         device = cairo_pdf, family = "Arial", width = 4, height = 4)
  write.csv(df_prop, file.path(out_dir, "pause_proportions.csv"), row.names = FALSE)

  df_summary <- df_pause |>
    group_by(name, focal_species, type) |>
    summarise(
      n_total = n(),
      n_FF = sum(state == "FF"), n_FT = sum(state == "FT"),
      n_TF = sum(state == "TF"), n_TT = sum(state == "TT"),
      contrast = (n_FT - n_TF) / n_total,
      empirical = (sum(!ante_pause & post_step_emp < pause_cutoff) -
                   sum(ante_pause & post_step_emp >= pause_cutoff)) / n_total,
      .groups = "drop"
    )
  write.csv(df_summary, file.path(out_dir, "pause_counts.csv"), row.names = FALSE)

  df_asymmetry <- df_summary |> group_by(focal_species, type) |>
    reframe(tidy(t.test(contrast, mu = 0)))
  write.csv(df_asymmetry, file.path(out_dir, "pause_asymmetry_ttest.csv"), row.names = FALSE)

  df_sign <- df_summary |> group_by(focal_species, type) |>
    summarise(positive = sum(contrast > 0), negative = sum(contrast < 0), ties = sum(contrast == 0),
              p = if (positive + negative > 0) binom.test(positive, positive + negative, p = 0.5)$p.value else NA_real_,
              .groups = "drop")
  write.csv(df_sign, file.path(out_dir, "pause_sign_test.csv"), row.names = FALSE)

  df_comparison <- df_summary |> group_by(focal_species, type) |>
    reframe(tidy(t.test(contrast, empirical, paired = TRUE)))
  write.csv(df_comparison, file.path(out_dir, "pause_model-emp-comp.csv"), row.names = FALSE)
}

# orientation ----
{
  df_orient <- df_model |> group_by(name) |>
    mutate(p_to_a_angle = if_else(x0 != x1_mod | y0 != y1_mod, atan2(y0 - y1_mod, x0 - x1_mod), NA_real_),
           p_to_a_angle_change = atan2(sin(p_to_a_angle - lag(p_to_a_angle)), cos(p_to_a_angle - lag(p_to_a_angle))),
           p_to_a_angle_change_rad = abs(p_to_a_angle_change),
           post_step_model_group = round(post_step_model, 2)) |>
    filter(interval, is.finite(p_to_a_angle_change_rad)) |>
    group_by(post_step_model_group, type, focal_species) |>
    summarise(mean_p_to_a_angle_change_rad = mean(p_to_a_angle_change_rad, na.rm = T),
              sd_p_to_a_angle_change_rad = sd(p_to_a_angle_change_rad, na.rm = T),
              n = n())
  
  ggplot(df_orient |> filter(n > 100), 
         aes(x = post_step_model_group, y = mean_p_to_a_angle_change_rad,
             group = type, fill = type)) +
    geom_point(aes(col = type))+
    geom_line(aes(col = type)) +
    scale_color_viridis(discrete = T, option = "A", begin = 0.2, end = 0.8) +
    geom_ribbon(aes(ymin = mean_p_to_a_angle_change_rad - sd_p_to_a_angle_change_rad,
                    ymax = mean_p_to_a_angle_change_rad + sd_p_to_a_angle_change_rad),
                alpha = 0.25) +
    coord_cartesian(xlim = c(0, 1)) +
    scale_x_continuous(breaks = c(0,0.5,1), labels = c(0,0.5,1)) +
    scale_y_continuous(expand = c(0, 0.1), breaks = c(0, 1, 2), labels = c(0,1,2)) +
    scale_fill_viridis(discrete = T, option = "A", begin = 0.2, end = 0.8) +
    labs(x = "Posterior step length (bl)", y = "Angle change (rad)") +
    facet_wrap(~focal_species, labeller = as_labeller(all_label),
               scales = "free_y") +
    theme_classic(base_size = 9) +
    theme(aspect.ratio = 1,
          legend.position = "top",
          panel.grid = element_blank(),
          strip.placement = "outside",
          strip.text = element_text(face = "italic", size = 8),
          strip.background = element_blank())
  
  ggsave(filename = file.path(out_dir, "model_orientation.pdf"),
         device = cairo_pdf, family = "Arial",
         width = 4, height = 2)    
  ggsave(filename = file.path(out_dir, "model_orientation.svg"),
         width = 4, height = 2)    
}

