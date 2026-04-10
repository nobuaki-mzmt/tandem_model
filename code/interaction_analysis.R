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
  library(slider)
  
  library(RTransferEntropy)
  library(lme4)
  library(car)
  
  library(ggplot2)
  library(ggridges)
  
  euclid <- function(x0, y0, x1, y1) sqrt((x0 - x1)^2 + (y0 - y1)^2)
  wrap_angle <- function(x) {((x + pi) %% (2 * pi)) - pi}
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
    
    remove_list <- df_pair |> 
      filter(tandem_prop <= 0.75, species %in% c("Cop_for", "Ret_spe")) |> pull(name)
    
    df_tra <- df_tra |> filter(!(name %in% remove_list))
    df_ind <- df_ind |> filter(!(name %in% remove_list))
    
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
             x1 = x1 / bodyLength,
             y0 = y0 / bodyLength,
             y1 = y1 / bodyLength) 
  }
  
  # obtain partner dis, step length, turning angles
  {
    df_tra <- df_tra %>% 
      mutate(
        group = paste(species, type, sep = " | "),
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
        state = factor(state, levels = c("FF", "TF", "FT", "TT"))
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
  
  # transition structure analysis
  df_trans <- df_tandem |> select(name, species, study, type, ante_pause,
                                  post_pause, state, pair_event)
  
  df_trans <- df_trans %>% group_by(pair_event) %>% arrange(pair_event) %>% 
    mutate( state_next = lead(state) ) %>%
    filter(!is.na(state_next)) %>%
    ungroup()
  
  ## transition probability within each group
  df_trans_probs <- df_trans %>% group_by(species, type) |>
    count(state, state_next) %>%
    group_by(state) %>%
    mutate(prob = n / sum(n)) %>%
    ungroup() 

  df_trans_probs %>%
    filter(state == "FF", state_next %in% c("TF", "FT"))
  
  
  ggplot(df_trans_probs, aes(x = state, y = state_next, fill = prob)) +
    geom_tile() +
    scale_fill_viridis_c() +
    theme_minimal() +
    facet_grid(species~type)
  
  
  # straightness index
  {
    k <- 5
    df_tra <- df_tra |>
      group_by(name) |> 
      mutate(
        ante_net_disp = euclid(lag(x0, k), lag(y0, k), lead(x0, k), lead(y0, k)),
        ante_gross_disp = slide_dbl(ante_step, ~ sum(.x),.before = k-1,.after = k),
        ante_path_straightness = ante_net_disp / ante_gross_disp,
        post_net_disp = euclid(lag(x1, k), lag(y1, k), lead(x1, k), lead(y1, k)),
        post_gross_disp = slide_dbl(post_step, ~ sum(.x),.before = k-1,.after = k),
        post_path_straightness = post_net_disp / post_gross_disp
      ) |> 
      ungroup()
  }
  
}

# other index than distance
{
  # straightness
  {
    df <- df_tra |> filter(partner_dis < 2) |> 
      group_by(name, species, type, group, study) |> 
      summarise(ante_path_straightness = mean(ante_path_straightness, na.rm = T),
                post_path_straightness = mean(post_path_straightness, na.rm = T),
                PSI_diff = ante_path_straightness/post_path_straightness
    ) |> ungroup()
    
    species_color <- c("Cop_for" = "#003366", "Ret_spe" = "#E66100")
    
    all_labels <- c(
      species_labels,
      "tandem" = "Leader / Follower",
      "solo" = "Anterior / Posterior"
    )
    
    df <- df |> mutate(type = factor(type, levels = c("tandem", "solo")))
    ggplot(df, aes(x = PSI_diff)) +
      geom_histogram(aes(y = after_stat(ncount), fill = species), 
                     binwidth = 0.01, boundary = 0, color = "white", linewidth = 0.2) +
      facet_grid(species~type, labeller = as_labeller(all_labels), switch = "both") +
      scale_x_continuous(breaks = seq(0.8, 1.2, 0.1)) +
      coord_cartesian(xlim = c(0.85, 1.15))+
      scale_y_continuous(breaks = c(0, 1), expand = expansion(mult = c(0, 0.05))) +
      scale_fill_manual(values = species_color) +
      geom_vline(xintercept = 1, linetype = "dashed", col = "black", alpha = 0.8) +
      labs(x = "",
           y = "Scaled count") +#, title = "within 2 body length") +
      theme_bw(base_size = 7) +
      theme(aspect.ratio = 2/3,
            legend.position = "none",
            panel.grid = element_blank(),
            strip.text.y.left = element_text(face = "italic", size = 8, angle = 90),
            strip.text.x.bottom = element_text(face = "plain", size = 8),
            strip.placement = "outside",
            strip.background = element_blank()) 
    ggsave("output/main_straightness_index.pdf",  
           device = cairo_pdf, family = "Arial",
           width = 3.5, height = 3.5)
    ggsave("output/main_straightness_index.png",  
           width = 3.5, height = 3.5)
    
    # stat
    species_names <- c("Cop_for" = "C. formosanus", "Ret_spe" = "R. speratus")
    
    results <- df %>%
      group_by(species, type) %>%
      summarize(
        test = list(t.test(PSI_diff, alternative = "less", mu = 1)),
        .groups = "drop"
      ) %>%
      mutate(
        formatted = pmap_chr(list(as.character(species), as.character(type), test), 
                             function(sp, ty, r) {
          sp_name <- species_names[[sp]]
          
          sprintf("%s, _%s_: _t_<sub>%d</sub> = %.2f, _P_ = %.3f\r\n", 
                  tools::toTitleCase(ty), 
                  sp_name, 
                  r$parameter, 
                  r$statistic, 
                  r$p.value)
        })
      )
    
    full_text <- c("## Straightness comparison",
                   "### One-sample t-test",
                   "one-sample t-test to test if the straightness ratio is smaller than 1\r\n", 
      results |> pull(formatted))
    
    
    # comp between species / type
    r <- lmer(PSI_diff ~ species * type + (1|study), data = df)
    r1 <- summary(r)
    r2 <- Anova(r)
    
    stats_text <- sprintf("LMM, %s: χ<sup>2</sup><sub>%d</sub> = %.3f, _P_ = %.3f;\r\n",
                          c("species", "type", "interaction"),
                          r2$Df[1:3], 
                          r2$Chisq[1:3], 
                          r2$`Pr(>Chisq)`[1:3])
    
    full_text <- c(full_text, 
                   "### LMM type II ANOVA comp between species / type\r\n", 
                   paste(deparse(formula(r)), "\r\n", collapse = ""),
                         stats_text)
    
    output_file <- "output/straightness_stat.md"
    writeLines(full_text, output_file)
    
    
  }
  
  # turning angle
  {
    # data
    df <- df_pause |> mutate(
      ante_direction_change = ifelse(
        ante_pause, NA_real_, (wrap_angle(ante_direction_change))),
      post_direction_change = ifelse(
        post_pause, NA_real_, (wrap_angle(post_direction_change)))
    )|> filter(partner_dis < 2) |> 
      group_by(name, species, type, group, study) |> summarise(
        ante_direction_change = sd(ante_direction_change, na.rm = T),
        post_direction_change = sd(post_direction_change, na.rm = T),
        mean_angle_diff = ante_direction_change/post_direction_change
      )
    
    # plot
    ggplot(df, aes(x = mean_angle_diff)) +
      geom_histogram(aes(y = after_stat(ncount), fill = species), 
                     binwidth = 0.02, boundary = 0, color = "white", linewidth = 0.2) +
      facet_grid(species~type, labeller = as_labeller(all_labels), switch = "both") +
      scale_x_continuous(breaks = seq(0.4, 1.6, 0.6)) +
      coord_cartesian(xlim = c(0.35, 1.65))+
      scale_y_continuous(breaks = c(0, 1), expand = expansion(mult = c(0, 0.05))) +
      scale_fill_manual(values = species_color) +
      geom_vline(xintercept = 1, linetype = "dashed", col = "black", alpha = 0.8) +
      labs(x = "", y = "Scaled count") +
      theme_bw(base_size = 7) +
      theme(aspect.ratio = 2/3,
            legend.position = "none",
            panel.grid = element_blank(),
            strip.text.y.left = element_text(face = "italic", size = 8, angle = 90),
            strip.text.x.bottom = element_text(face = "plain", size = 8),
            strip.placement = "outside",
            strip.background = element_blank()) 
    ggsave("output/main_turn_angle.pdf",  
           device = cairo_pdf, family = "Arial",
           width = 3.5, height = 3.5)
    ggsave("output/main_turn_angle.png",  
           width = 3.5, height = 3.5)
    
    # stat
    species_names <- c("Cop_for" = "C. formosanus", "Ret_spe" = "R. speratus")
    
    results <- df %>%
      group_by(species, type) %>%
      summarize(
        test = list(t.test(mean_angle_diff, alternative = "greater", mu = 1)),
        .groups = "drop"
      ) %>%
      mutate(
        formatted = pmap_chr(list(as.character(species), as.character(type), test), 
                             function(sp, ty, r) {
                               sp_name <- species_names[[sp]]
                               
                               sprintf("%s, _%s_: _t_<sub>%d</sub> = %.2f, _P_ = %.3f\r\n", 
                                       tools::toTitleCase(ty), 
                                       sp_name, 
                                       r$parameter, 
                                       r$statistic, 
                                       r$p.value)
                             })
      )
    
    full_text <- c("## turning angle SD comparison",
                   "### One-sample t-test",
                   "one-sample t-test to test if the straightness ratio is smaller than 1\r\n", 
                   results |> pull(formatted))
    
    # comp between species / type
    r <- lmer(mean_angle_diff ~ species * type + (1|study), data = df)
    r1 <- summary(r)
    r2 <- Anova(r)
    
    stats_text <- sprintf("LMM, %s: χ<sup>2</sup><sub>%d</sub> = %.3f, _P_ = %.3f;\r\n",
                          c("species", "type", "interaction"),
                          r2$Df[1:3], 
                          r2$Chisq[1:3], 
                          r2$`Pr(>Chisq)`[1:3])
    
    full_text <- c(full_text, 
                   "### LMM type II ANOVA comp between species / type\r\n", 
                   paste(deparse(formula(r)), "\r\n", collapse = ""),
                   stats_text)
    
    output_file <- "output/turning_stat.md"
    writeLines(full_text, output_file)
    
  }
}

# plot step length distribution ----
{
  df_long <- df_tra %>%
    pivot_longer(
      cols = matches("^(ante|post)_"),
      names_to = c("pos", ".value"),
      names_pattern = "(ante|post)_(.*)"
    ) %>% filter(partner_dis < 2)
  
  step_dist_plot <- function(species_name){
    p <- ggplot(df_long %>% filter(species == species_name), aes(x = step, y = type,
             fill = pos)) +
      geom_density_ridges(col = "gray20", size = 0.5,
                          alpha = 0.75, scale = 1, rel_min_height = 0.01) +
      theme_ridges(font_size = 11) +
      scale_x_continuous(limits=c(0,1.3), breaks = c(0,0.5,1), labels = c(0,0.5,1)) +
      scale_y_discrete(expand = c(0, 0)) +
      theme(aspect.ratio = 1,
            #legend.position = c(0.60,0.95)) +
            legend.position = "none") +
      geom_vline(xintercept = 0.20, linetype = 2, alpha= 0.6) +
      labs(x = "Step length (body length)", y = "", fill = "") +
      scale_fill_manual(values = c("ante" = "#1B7837", "post" = "#D8B58A"))
    
    print(p)
    
    ggsave(plot = p, filename = sprintf("output/step_length_distribution_%s.pdf", species_name), 
           device = cairo_pdf, family = "Arial",
           width = 3, height = 3)
  }
  step_dist_plot("Ret_spe")
  step_dist_plot("Cop_for")

  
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
  
  p_prop
  
  ggsave(plot = p_prop, filename = "output/pause_patterns.pdf", 
         device = cairo_pdf, family = "Arial",
         width = 4, height = 4)
  
  ggsave(plot = p_prop, filename = "output/pause_patterns.png", 
         width = 4, height = 4)
  
  # stat
  ## test if LP ~ 0; FP > 0 is not due to randomness = > randomization test
  
  df_summary <- df_tandem %>%
    group_by(name, species, study, type, group) %>%
    summarize(
      n_total = n(),
      n_FF = sum(state == "FF"),
      n_FT = sum(state == "FT"),
      n_TF = sum(state == "TF"),
      n_TT = sum(state == "TT"),
      n_asym = n_FT + n_TF,
      prop_asym = n_asym / n_total
    )
  
  ggplot(df_summary, aes(x = n_FT / n_total, y = n_TF / n_total)) +
    geom_point() +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed")+
    scale_x_log10() +
    scale_y_log10() +
    theme_classic()+
    coord_fixed()+
    facet_wrap(~group)
  
  remove_list <- df_summary |> filter(prop_asym < 0.01) |> pull(name)
  
  df_tandem <- df_tandem %>% filter(!(name %in% c(remove_list))) |>
    mutate(p_to_a_angle = atan2(y0 - y1, x0 - x1),
           p_to_a_angle_change = atan2(sin(p_to_a_angle - lag(p_to_a_angle)), cos(p_to_a_angle - lag(p_to_a_angle))),
           p_to_a_angle_change_deg = abs(p_to_a_angle_change))
  df_compare <- df_tandem |> 
    group_by(name, species, study, type, group, state) %>%
    summarize(
      mean_p_to_a_angle_change_deg = mean(p_to_a_angle_change_deg, na.rm = T)
    )
  
  ggplot(df_compare |> filter(state %in% c("FF", "FT")),
         aes(x = state, y = mean_p_to_a_angle_change_deg)) +
    geom_point(alpha = 0.4) +
    theme_classic() +
    facet_wrap(~group)
  
  ggplot(df_compare |> filter(state %in% c("FF", "TF")),
         aes(x = state, y = mean_p_to_a_angle_change_deg)) +
    geom_point(alpha = 0.4) +
    theme_classic() +
    facet_wrap(~group)
  
  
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
{
  calc_te <- function(df, var_ante, var_post) {
    print(df$name[1])
    te <- transfer_entropy(as.numeric(df[[var_ante]]), as.numeric(df[[var_post]]),
                           nboot = 0, quiet = T)
    data.frame(
      te_ante_post = te$coef[1,1], 
      te_post_ante = te$coef[2,1]
    )
  }
  
  te_results <- df_tandem %>%
    group_by(species, type, pair_event) %>%
    group_modify(~ calc_te(.x, "ante_step", "post_step"))
  
  te_results %>%
    pivot_longer(cols = c(te_ante_post, te_post_ante), 
                 names_to = "direction", 
                 values_to = "te_value") |>
    ggplot(aes(x = interaction(species, type), y = te_value, col = direction)) +
    geom_point(position = position_dodge(0.5))
  
  
  te_results <- df_tandem %>%
    group_by(species, type, pair_event) %>%
    group_modify(~ calc_te(.x, "ante_direction_change", "post_step"))
  
  te_results %>%
    pivot_longer(cols = c(te_ante_post, te_post_ante), 
                 names_to = "direction", 
                 values_to = "te_value") |>
    ggplot(aes(x = interaction(species, type), y = te_value, col = direction)) +
    geom_point(position = position_dodge(0.5))
  
  
  te_results <- df_tandem %>%
    group_by(species, type, pair_event) %>%
    group_modify(~ calc_te(.x, "ante_step", "post_direction_change"))
  
  te_results %>%
    pivot_longer(cols = c(te_ante_post, te_post_ante), 
                 names_to = "direction", 
                 values_to = "te_value") |>
    ggplot(aes(x = interaction(species, type), y = te_value, col = direction)) +
    geom_point(position = position_dodge(0.5))
  
  te_results <- df_tandem %>%
    group_by(species, type, pair_event) %>%
    group_modify(~ calc_te(.x, "ante_direction_change", "post_direction_change"))
  
  te_results %>%
    pivot_longer(cols = c(te_ante_post, te_post_ante), 
                 names_to = "direction", 
                 values_to = "te_value") |>
    ggplot(aes(x = interaction(species, type), y = te_value, col = direction)) +
    geom_point(position = position_dodge(0.5))
  
  
  te_results <- df_tandem %>%
    group_by(species, type, pair_event) %>%
    group_modify(~ calc_te(.x, "ante_pause", "post_direction_change"))
  
  te_results %>%
    pivot_longer(cols = c(te_ante_post, te_post_ante), 
                 names_to = "direction", 
                 values_to = "te_value") |>
    ggplot(aes(x = interaction(species, type), y = te_value, col = direction)) +
    geom_point(position = position_dodge(0.5))
  
  te_results <- df_tandem %>%
    group_by(species, type, pair_event) %>%
    group_modify(~ calc_te(.x, "ante_direction_change", "post_pause"))
  
  te_results %>%
    pivot_longer(cols = c(te_ante_post, te_post_ante), 
                 names_to = "direction", 
                 values_to = "te_value") |>
    ggplot(aes(x = interaction(species, type), y = te_value, col = direction)) +
    geom_point(position = position_dodge(0.5))
  
  
  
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
}

# lagged distance ----
{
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
      legend.position    = "top",
      panel.grid         = element_blank(),
      strip.background   = element_blank(),
      strip.text         = element_text(face = "bold.italic"))
  
  ggsave("output/lagged_partner_dis.pdf", 
         device = cairo_pdf, family = "Arial",
         width = 4, height = 4)
  ggsave("output/lagged_partner_dis.png", 
         width = 4, height = 4)
}


