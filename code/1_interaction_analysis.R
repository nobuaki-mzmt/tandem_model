# ============================================================
# 1_interaction_analysis.R
# Input:  data_fmt/stan_traj, data_fmt/dis_comp.rda
# Output: output, data_fmt/te_results.rda
# Notes:  produces plots and perform stat analysis for all empirical analysis
# ============================================================

# prep ----
{
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(stringr)
  library(broom)
  library(slider)
  library(RTransferEntropy)
  library(lme4)
  library(car)
  library(multcomp)
  library(ggplot2)
  library(ggridges)
  library(progressr)
  source("code/0_source.R")
}

# Overall distance ratio analysis ----
{
  load("data_fmt/dis_comp.rda")
  df_ant <- df_pair %>% filter(!(species %in% c("Cop_for", "Ret_spe", "Cop_ges")))
                     
  # tandem duration
  {
    df_pair$species <- factor(df_pair$species, levels = species_level)
    df_solo$species <- factor(df_solo$species, levels = species_level)
    
    ggplot(df_pair, aes(x = species, y = tandem_prop)) +
      geom_boxplot(outlier.shape = NA, alpha = 0.5, width = 0.25) +
      geom_jitter(width = 0.1, height = 0, alpha = 0.6, color = "steelblue") +
      scale_x_discrete(labels = species_labels) +
      scale_y_continuous(breaks = c(0,0.5,1), labels = c(0, 0.5, 1)) +
      coord_cartesian(ylim = c(0, 1)) +
      labs(x = "", y = "Proportion of tandem time") +
      theme_classic() +
      theme(
        axis.text.x = element_text(face = "italic", angle = 45, hjust = 1),
        aspect.ratio = 3/4
      ) +
      geom_hline(yintercept = 0.75, linetype = 2)
  }
  
  # tandem main distance comp
  {
    df_pair <- df_pair %>% filter(species %in% c("Cop_for", "Ret_spe"))  |>
      filter(tandem_prop > 0.75)
    
    ggplot(df_pair, aes(x = dis_ratio)) +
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
    ggsave("output/discomp_termite_tandem.pdf",  
           device = cairo_pdf, family = "Arial",
           width = 4, height = 2.5)
    
  }
  
  # solo main distance comp
  {
    df_solo <- df_solo %>% 
      mutate(dis_ratio = tip_dis_total / head_dis_total,
             sex = str_split_i(video, "_", 3),
             colony = str_split_i(video, "_", 4))
    
    ggplot(df_solo, aes(x = dis_ratio)) +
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
    ggsave("output/discomp_termite_solo.pdf",  
           device = cairo_pdf, family = "Arial",
           width = 4, height = 2.5)
  }
  
  # distance comparison beween head and tail within tandem leader and follower
  {
    all_labels <- c(
      species_labels,
      "leader" = "Leader",
      "follower" = "Follower"
    )
    df_tandem_ind <- df_tandem_ind |> mutate(dis_ratio = tip_dis_total/head_dis_total)
    ggplot(df_tandem_ind, aes(x = dis_ratio)) +
      geom_histogram(
        aes(y = after_stat(ncount), fill = species), 
        binwidth = 0.01, boundary = 0, color = "white", linewidth = 0.2, alpha = 0.8) +
      facet_grid(role~species, labeller = as_labeller(all_labels)) +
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
    ggsave("output/discomp_termite_tandem_ind.pdf",  
           device = cairo_pdf, family = "Arial",
           width = 4, height = 2.5)
    ggsave("output/discomp_termite_tandem_ind.png",  
           width = 4, height = 2.5)
  }
  
  # stat
  {
    species_names <- c("Cop_for" = "C. formosanus", "Ret_spe" = "R. speratus")
    
    df_stat <- rbind(
      df_pair |> 
        mutate(type = "tandem") |>
        dplyr::select(species, type, dis_ratio, study), 
      df_solo|> 
        mutate(type = "solo",
               study = "Mizumoto_2025_JRSI") |>
        dplyr::select(species, type, dis_ratio, study)
    )
    
    # t_test
    {
      t_stats_df <- df_stat %>%
        group_by(species, type) %>%
        summarize(
          t_results   = list(tidy(t.test(dis_ratio, alternative = "less", mu = 1))),
          norm_p      = shapiro.test(dis_ratio)$p.value,
          wilcox_p    = wilcox.test(dis_ratio, mu = 1)$p.value,
          .groups = "drop"
        ) %>%
        unnest(t_results) %>%
        mutate(p.value = round(p.value, 4),
               norm_p = round(norm_p, 4), 
               wilcox_p = round(wilcox_p, 4)) |>
        dplyr::select(species, type, 
               t_stat = statistic, 
               df = parameter, 
               p_t = p.value,
               p_norm = norm_p, 
               p_wilcox = wilcox_p)
      
      write.csv(t_stats_df, "output/discomp_termite_ttest.csv")
    }
    
    # LM / LMM
    {
      tidy_anova <- function(model, label) {
        anova_res <- car::Anova(model)
        test_type <- ifelse("F value" %in% colnames(anova_res), "F", "Chisq")
        anova_res %>% 
          tidy() %>% 
          filter(!term %in% c("(Intercept)", "Residuals")) %>%
          mutate(test_stat_type = test_type,
                 p.value = round(p.value, 4),
                 model_id = label, 
                 formula = deparse(formula(model)))%>%
          dplyr::select(model_id, term, test_stat_type, 
                        statistic, df, p.value, formula)
      }
      
      # comp between species / type
      r1 <- lmer(dis_ratio ~ species + type + (1|study), data = df_stat)
      anova_results <- bind_rows(
        tidy_anova(r1, "Species/type Comp")
      ) 
      
      write.csv(anova_results, "output/discomp_termite_anova.csv")
    }
    
  }
  
  # ant
  {
    ggplot(df_ant, aes(x = dis_ratio)) +
      geom_histogram(
        aes(y = after_stat(ncount), fill = species),
        binwidth = 0.01,
        boundary = 0,
        color = "white",
        linewidth = 0.2,
        alpha = 0.8
      ) +
      facet_wrap(~species, ncol = 1, labeller = as_labeller(species_labels)) +
      scale_x_continuous(limits = c(0.75, 1.25), breaks = seq(0.8, 1.2, 0.2)) +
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
    
    ggsave("output/discomp_ant_tandem_ind.pdf",  
           device = cairo_pdf, family = "Arial",
           width = 4, height = 7.5)
    
    # t_test
    {
      t_stats_df <- df_ant %>%
        group_by(species) %>%
        summarize(
          t_results   = list(tidy(t.test(dis_ratio, mu = 1))),
          norm_p      = shapiro.test(dis_ratio)$p.value,
          wilcox_p    = wilcox.test(dis_ratio, mu = 1)$p.value,
          .groups = "drop"
        ) %>%
        unnest(t_results) %>%
        mutate(p.value = round(p.value, 4),
               norm_p = round(norm_p, 4), 
               wilcox_p = round(wilcox_p, 4)) |>
        dplyr::select(species, 
                      t_stat = statistic, 
                      df = parameter, 
                      p_t = p.value,
                      p_norm = norm_p, 
                      p_wilcox = wilcox_p)
      
      write.csv(t_stats_df, "output/discomp_ant_ttest.csv")
    }
  }
}

# Trajectory analysis ----
# data prep ----
{
  load("data_fmt/dis_comp.rda")
  
  df_pair |> dplyr::select(study, species) |> table()
  df_solo |> dplyr::select(species) |> table()
  
  df_pair |> group_by(study) |> summarise(mean(total_time))
  
  # trajectory read
  {
    df_tra_list <- list()
    df_ind_list <- list()
    
    load("data_fmt/stan_traj/stan_trajectory_Mizumoto-2025-JRSI_Cop_for.rda")
    df_tra_list[[1]] <- df_tra %>% mutate(species = "Cop_for", study = "Mizumoto-Reiter-2025", type = "tandem")
    df_ind_list[[1]] <- df_ind %>% mutate(type = "tandem")
    load("data_fmt/stan_traj/stan_trajectory_Mizumoto-etal-2021_PRSB.rda")
    df_tra_list[[2]] <- df_tra %>% filter(str_detect(name, "CF_")) %>%
      mutate(species = "Cop_for", study = "Mizumoto-etal-2021", type = "tandem")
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
      name = paste(name, type, sep = "_")
      ) %>%
      dplyr::select(name, species, type, bodyLength)
    
    df_tra <- df_tra %>% 
      mutate(name = paste(name, type, sep = "_")) %>%
      left_join(df_ind %>% dplyr::select(-species, - type),  by = "name") %>%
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
  
  # add post to ante angle
  {
    df_tra <- df_tra %>% filter(!(name %in% c(remove_list))) |>
      mutate(p_to_a_angle = atan2(y0 - y1, x0 - x1),
             p_to_a_angle_change = atan2(sin(p_to_a_angle - lag(p_to_a_angle)), cos(p_to_a_angle - lag(p_to_a_angle))),
             p_to_a_angle_change_deg = abs(p_to_a_angle_change))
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
      dplyr::select(-in_range, -cluster_start, -cluster_idx) |>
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

# path smoothness
{
  # straightness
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
    
    df_straight <- df_tra |> 
      group_by(name, species, type, group, study) |> 
      mutate(
        ante       = calc_path_stats(x0, y0, ante_step, k),
        post   = calc_path_stats(x1, y1, post_step, k)
      ) |>
      tidyr::unpack(c(ante, post), names_sep = "_") |>
      filter(partner_dis < 2) |> 
      summarise(across(ends_with("straightness"), \(x) mean(x, na.rm = TRUE))) |> 
      ungroup() |>
      mutate(straightness_ratio = post_straightness / ante_straightness)
    
    # plot
    {
      ggplot(df_straight, aes(x = straightness_ratio)) +
        geom_histogram(aes(y = after_stat(ncount), fill = species), 
                       binwidth = 0.005, boundary = 0, color = "white", linewidth = 0.2) +
        facet_grid(species~type, labeller = as_labeller(all_label), switch = "both") +
        scale_x_continuous(breaks = seq(0.8, 1.2, 0.1)) +
        coord_cartesian(xlim = c(0.88, 1.12))+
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
      
      ggsave("output/straightness_index_emp.pdf",  
             device = cairo_pdf, family = "Arial",
             width = 5, height = 3.5)
      ggsave("output/straightness_index_emp.png",  
             width = 5, height = 3.5)
      ggsave("output/straightness_index_emp.svg",  
             width = 5, height = 3.5)
      }
    
    # stat
    {
      t_stats_df <- df_straight %>%
        group_by(species, type) %>%
        summarize(
          t_results   = list(tidy(t.test(straightness_ratio, alternative = "greater", mu = 1))),
          norm_p      = shapiro.test(straightness_ratio)$p.value,
          wilcox_p    = wilcox.test(straightness_ratio, mu = 1)$p.value,
          .groups = "drop"
        ) %>%
        unnest(t_results) %>%
        mutate(p.value = round(p.value, 4),
               norm_p = round(norm_p, 4), 
               wilcox_p = round(wilcox_p, 4)) |>
        dplyr::select(species, type, 
                      t_stat = statistic, 
                      df = parameter, 
                      p_t = p.value,
                      p_norm = norm_p, 
                      p_wilcox = wilcox_p)
      
      write.csv(t_stats_df, "output/straightness_emp_ttest.csv")
    }
  }
  
  # turning angle
  {
    # data
    df_turn <- df_pause |> mutate(
      ante_direction_change = ifelse(
        ante_pause, NA_real_, abs(wrap_angle(ante_direction_change))),
      post_direction_change = ifelse(
        post_pause, NA_real_, abs(wrap_angle(post_direction_change)))
    )|> filter(partner_dis < 2) |> 
      group_by(name, species, type, group, study) |> summarise(
        ante_direction_change = mean(ante_direction_change, na.rm = T),
        post_direction_change = mean(post_direction_change, na.rm = T),
        mean_angle_diff = ante_direction_change/post_direction_change
      )
    
    # plot
    {
      ggplot(df, aes(x = mean_angle_diff)) +
        geom_histogram(aes(y = after_stat(ncount), fill = species), 
                       binwidth = 0.05, boundary = 0, color = "white", linewidth = 0.2) +
        facet_grid(species~type, labeller = as_labeller(all_label), switch = "both") +
        scale_x_continuous(breaks = seq(0.5, 1.5, 0.5)) +
        coord_cartesian(xlim = c(0, 2))+
        scale_y_continuous(breaks = c(0, 1), expand = expansion(mult = c(0, 0.05))) +
        scale_fill_manual(values = species_color) +
        geom_vline(xintercept = 1, linetype = "dashed", col = "black", alpha = 0.8) +
        labs(x = "Sinuousity ratio (posterior/anterior)", y = "Scaled count") +
        theme_bw(base_size = 7) +
        theme(aspect.ratio = 2/3,
              legend.position = "none",
              panel.grid = element_blank(),
              strip.text.y.left = element_text(face = "italic", size = 8, angle = 90),
              strip.text.x.bottom = element_text(face = "plain", size = 8),
              strip.placement = "outside",
              strip.background = element_blank()) 
      
      ggsave("output/turn_angle_emp.pdf",  
             device = cairo_pdf, family = "Arial",
             width = 5, height = 3.5)
      ggsave("output/turn_angle_emp.svg",  
             width = 5, height = 3.5)
    }
      
    # stat
    {
      t_stats_df <- df_turn %>%
        group_by(species, type) %>%
        summarize(
          t_results   = list(tidy(t.test(mean_angle_diff, alternative = "greater", mu = 1))),
          norm_p      = shapiro.test(mean_angle_diff)$p.value,
          wilcox_p    = wilcox.test(mean_angle_diff, mu = 1)$p.value,
          .groups = "drop"
        ) %>%
        unnest(t_results) %>%
        mutate(p.value = round(p.value, 4),
               norm_p = round(norm_p, 4), 
               wilcox_p = round(wilcox_p, 4)) |>
        dplyr::select(species, type, 
                      t_stat = statistic, 
                      df = parameter, 
                      p_t = p.value,
                      p_norm = norm_p, 
                      p_wilcox = wilcox_p)
      
      write.csv(t_stats_df, "output/sinuousity_emp_ttest.csv")
    }
  }
}

# plot step length distribution ----
{
  df_long <- df_pause %>% 
    pivot_longer(
      cols = matches("^(ante|post)_"),
      names_to = c("pos", ".value"),
      names_pattern = "(ante|post)_(.*)"
    ) %>% filter(partner_dis < 2)
  
  step_dist_plot <- function(species_name){
    p <- ggplot(df_long %>% filter(species == species_name), 
                aes(x = step, fill = pos)) +
      geom_density(col = "gray20", size = 0.5, alpha = 0.75) +
      theme_bw(base_size = 11) + 
      facet_wrap(~type, scales = "free_y")+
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
    
    ggsave(plot = p, filename = sprintf("output/step_length_distribution_%s.pdf", species_name), 
           device = cairo_pdf, family = "Arial",
           width = 3, height = 3)
    
    p <- ggplot(df_long %>% filter(species == species_name), 
                aes(x = step, fill = pos, y = name)) +
      geom_density_ridges(alpha = 0.5) +
      theme_bw(base_size = 5) + 
      facet_wrap(~type, scales = "free_y")+
      scale_fill_manual(values = c("ante" = "#1B7837", "post" = "#D8B58A"))    +
      scale_x_continuous(limits=c(0,1.3), breaks = c(0,0.5,1), labels = c(0,0.5,1)) +
      theme(aspect.ratio = 8,
            legend.position = "none",
            panel.grid = element_blank(),
            strip.placement = "outside",
            strip.background = element_blank()) +
      geom_vline(xintercept = 0.20, linetype = 2, alpha= 0.6) +
      labs(x = "Step length (body length)", y = "", fill = "")
      
    ggsave(plot = p, filename = sprintf("output/step_length_distribution_all_%s.png", species_name), 
           width = 5, height = 8)
  }
  step_dist_plot("Ret_spe")
  step_dist_plot("Cop_for")
}

# pausing patterns ----
{
  # pause prop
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
    
   ggsave(plot = p_prop, filename = "output/pause_patterns.png", 
           width = 4, height = 4)
  }
  
  # asymmetry
  {
    df_summary <- df_pause %>% filter(partner_dis < 2) |>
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
    
    plot_aug <- list(
      geom_abline(slope = 1, intercept = 0, linetype = "dashed"),
      theme_bw(base_size = 11),
        theme(aspect.ratio = 1,
              legend.position = "none",
              panel.grid = element_blank(),
              strip.placement = "outside",
              strip.background = element_blank()),
        labs(x = "Prop Posterior pause - Anterior move",
             y = "Prop Posterior pause - Anterior move")
    )
    
    ggplot(df_summary |> filter(species == "Cop_for"),
                aes(x = n_FT / n_total, y = n_TF / n_total)) +
      geom_point() +
      scale_x_log10(breaks = c( 0.01, 0.1), labels= c( 0.01, 0.1)) +
      scale_y_log10(breaks = c( 0.01, 0.1), labels= c( 0.01, 0.1)) +
      coord_fixed(ratio = 1, xlim = c(0.001, 0.2), ylim = c(0.001, 0.2)) +
      facet_wrap(~type) +
      plot_aug
      
    ggsave(filename = "output/pause_asymmetry_Cop_for.pdf", 
           device = cairo_pdf, family = "Arial",
           width = 4, height = 3)
    
    ggplot(df_summary |> filter(species == "Ret_spe"),
           aes(x = n_FT / n_total, y = n_TF / n_total)) +
      geom_point() +
      scale_x_log10(breaks = c(0.001, 0.01, 0.1), labels= c(0.001, 0.01, 0.1)) +
      scale_y_log10(breaks = c(0.001, 0.01, 0.1), labels= c(0.001, 0.01, 0.1)) +
      coord_fixed(ratio = 1, xlim = c(0.0001, 0.2), ylim = c(0.0001, 0.2)) +
      facet_wrap(~group) +
      plot_aug
      
    ggsave(filename = "output/pause_asymmetry_Ret_spe.pdf", 
           device = cairo_pdf, family = "Arial",
           width = 4, height = 3)
  }
  
  # post to ante angle change
  {
    remove_list <- df_summary |> filter(prop_asym < 0.01) |> pull(name)
    
    df_compare <- df_pause %>% filter(partner_dis < 2, !(name %in% remove_list)) |>
      group_by(name, species, study, type, group, state) %>%
      summarize(
        mean_p_to_a_angle_change_deg = mean(p_to_a_angle_change_deg, na.rm = T)
      )
    
    plot_aug <- list(
      scale_color_viridis_d(option = "D", begin = 0, end = 0.85),
      theme_bw(base_size = 11),
      theme(aspect.ratio = 1,
            legend.position = "none",
            panel.grid = element_blank(),
            strip.placement = "outside",
            strip.background = element_blank()),
        labs(x = "Pause pattern",
             y = "Post-ante angle change (rad)")
    )
    
    ggplot(df_compare |> filter(species == "Cop_for"),
           aes(x = state, y = mean_p_to_a_angle_change_deg, col= state)) +
      geom_jitter(alpha = 0.4, width = 0.1, size = 0.5) +
      stat_summary()+
      scale_y_continuous(limits = c(0, 0.7), breaks = c(0,0.5), labels = c(0,0.5)) +
      facet_wrap(~type) +
      plot_aug
    
    ggsave(filename = "output/pause_anglechange_Cop_for.pdf", 
           device = cairo_pdf, family = "Arial",
           width = 4, height = 3)
    
    ggplot(df_compare |> filter( species == "Ret_spe"),
           aes(x = state, y = mean_p_to_a_angle_change_deg, col= state)) +
      geom_jitter(alpha = 0.4, width = 0.1, size = 0.5) +
      stat_summary()+
      scale_y_continuous(limits = c(0, 0.55), breaks = c(0,0.5), labels = c(0,0.5)) +
      facet_wrap(~type) +
      plot_aug

    ggsave(filename = "output/pause_anglechange_Ret_spe.pdf", 
           device = cairo_pdf, family = "Arial",
           width = 4, height = 3)
  }
  
  # stat
  {
    ## test if LP ~ 0; FP > 0 is not due to randomness = > randomization test
    if(F){ # skip due to computation time
      df_stat <- df_pause |> filter(partner_dis < 2) |> 
        dplyr::select(species,study, type, name, ante_pause, post_pause, state)
      df_stat
      
      calc_asym <- function(df) {
        df %>%
          summarize(
            TF = sum(ante_pause & !post_pause),
            FT = sum(!ante_pause & post_pause),
            .by = c(species, type)
          ) %>%
          mutate(asym = log((FT) / (TF)))
      }
      obs <- df_stat |> calc_asym()
      
      # randomization test
      {
        permute <- function(df) {
          df %>%
            group_by(species, type, name) %>%
            mutate(
              post_pause = sample(post_pause)
            ) %>%
            ungroup()
        }
        
        nperm <- 1000
        
        null <- replicate(nperm, {
          df_stat %>%
            permute() %>%
            calc_asym()
        }, simplify = FALSE) %>%
          bind_rows(.id = "perm_id")
        
        res <- null %>%
          left_join(obs, by = c("species", "type"), suffix = c("_null", "_obs"))
        
        pvals <- res %>%
          summarize(
            p = mean(asym_null >= asym_obs),
            .by = c(species, type)
          )
      }
      
      write.csv(pvals, "output/pause_assymetry_permutation.csv")
      
      
    }
    
    ## angle 
    {
      group_list <- unique(df_compare$group)
      
      full_text <- c()
      results <- list()
      
      for (i_g in group_list) {
        
        df_sub <- df_compare[df_compare$group == i_g, ]
        
        r <- lmer(mean_p_to_a_angle_change_deg ~ state + (1|name), 
                  data = df_sub)
        
        r1 <- summary(r)
        r2 <- Anova(r)
        r3 <- summary(glht(r, linfct = mcp(state = "Tukey")))
        
        stats_text <- sprintf(
          "LMM, group %s: χ<sup>2</sup><sub>%d</sub> = %.3f, _P_ = %.3f;\r\n",
          i_g, r2$Df, r2$Chisq, r2$`Pr(>Chisq)`
        )
        
        tukey_text <- capture.output(summary(glht(r, linfct = mcp(state = "Tukey")))) |>
          paste(collapse = "\r\n")
        
        full_text <- c( full_text,
          paste0("### Group ", i_g, "\r\n"),
          paste(deparse(formula(r)), "\r\n", collapse = ""),
          stats_text,
          "### Tukey pairwise comparison\r\n",
          tukey_text
        )
        
        results[[as.character(i_g)]] <- list(
          model = r,
          summary = r1,
          anova = r2,
          tukey = r3
        )
      }
      
      output_file <- "output/pause_p_to_a_angle_comp.md"
      writeLines(full_text, output_file)
    }
  }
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
  # transfer entropy with lag = 1
  {
    # calc
    if(F){
      calc_te <- function(df, var_ante, var_post) {
        print(paste(df$name[1], var_ante, var_post))
        te <- transfer_entropy(as.numeric(df[[var_ante]]), as.numeric(df[[var_post]]),
                               nboot = 100, quiet = T)
        data.frame(
          te_ante_post = te$coef[1,2], 
          te_post_ante = te$coef[2,2]
        )
      }
      
      df_tandem|>colnames()
      df_tandem |> filter(type == "solo") |> pull(name) |> unique()
      df_tandem |> group_by(species, type, pair_event) |> summarise(count = n()) |> group_by(species, type) |> summarise(min = min(count), count = n())
      
      ante_vals <- c("x0", "y0", "ante_theta_prev", "ante_pause", "ante_step", "ante_direction_change")
      post_vals <- c("x1", "y1", "post_theta_prev", "post_pause", "post_step", "post_direction_change")
      combos <- data.frame(ante = ante_vals, post = post_vals)
      all_te_results <- combos %>%
        pmap_dfr(function(ante, post) {
          df_tandem %>%
            group_by(species, type, pair_event) %>%
            group_modify(~ calc_te(.x, ante, post)) %>%
            mutate(ante_var = ante, post_var = post)
        })
      
      save(all_te_results, file = "data_fmt/te_results.rda")
    }
    
    # plot
    {
      load("data_fmt/te_results.rda")
      
      plot_aug <- list(
        scale_y_continuous(breaks = c(-0.1, 0, 0.1, 0.2), labels = c(-0.1, 0, 0.1, 0.2)),
        facet_wrap(~type),
        geom_hline(yintercept = 0, linetype = 2),
        theme_bw(base_size = 10),
        labs(x = "Net Transfer Entropy (Ante->Post - Post->Ante)", y = "") ,
        theme(aspect.ratio = 4,
              panel.grid = element_blank(),
              strip.placement = "outside",
              strip.background = element_blank())
      )
      
      all_te_results %>% filter(species == "Cop_for") |>
        ggplot(aes(x = ante_var, y = te_ante_post - te_post_ante)) +
        geom_jitter(alpha = 0.1, width = 0.1) +
        stat_summary(fun.data = mean_cl_normal)+
        coord_flip(ylim = c(-0.1, 0.2)) +
        plot_aug
        
      ggsave("output/transfer_entropy_Cop_for.pdf", 
             device = cairo_pdf, family = "Arial",
             width = 6, height = 5)
      
      all_te_results %>% filter(species == "Ret_spe") |>
        ggplot(aes(x = ante_var, y = te_ante_post - te_post_ante)) +
        geom_jitter(alpha = 0.1, width = 0.1) +
        stat_summary(fun.data = mean_cl_normal)+
        coord_flip(ylim = c(-0.1, 0.25)) +
        plot_aug
      
      ggsave("output/transfer_entropy_Ret_spe.pdf", 
             device = cairo_pdf, family = "Arial",
             width = 6, height = 5)
    }
    
    # stat
    {
      res <- all_te_results %>%
        mutate(treat = paste(ante_var, post_var),
               te_diff = te_ante_post - te_post_ante) |>
        group_by(treat, species, type) |>
        reframe(tidy(t.test(te_diff, alternative = "greater", mu = 0)))
      
      res <- res |> mutate(
        estimate = round(estimate, 3),
        statistic   = round(statistic  , 3),
        p.value = round(  p.value, 3)  ) |>
        dplyr::select(treat, species, type, estimate, statistic, p.value, parameter, method, alternative)
      
      write.table(res, "output/transfer_entropy_ttest.csv", sep=",", row.names=FALSE)
      
      
      all_te_results  %>%
        mutate(treat = paste(ante_var, post_var),
               te_diff = te_ante_post - te_post_ante) |>
        group_by(treat, species) |>
        reframe(tidy(t.test(te_diff~type)))|> mutate(
          estimate = round(estimate, 3),
          statistic   = round(statistic  , 3),
          p.value = round(  p.value, 3)  ) |>
        dplyr::select(treat, species, estimate, statistic, p.value, parameter, method, alternative)
    }
  }
  
  # check lag > 1
  {
    # calc
    if(F){
      calc_te_lagged <- function(df, lags, var_ante, var_post) {
        print(paste(df$name[1], var_ante, var_post))
        map_dfr(lags, function(l) {
          te <- transfer_entropy(as.numeric(df[[var_ante]]), 
                                 as.numeric(df[[var_post]]),
                                 lx = l, ly = l, nboot = 0, quiet = T)
          data.frame(
            lag = l,
            te_ante_post = te$coef[1, 1], 
            te_post_ante = te$coef[2, 1]
          )
        })
      }
      
      combos <- data.frame(ante = ante_vals, post = post_vals)
      
      handlers(global = TRUE)
      
      with_progress({
        p <- progressor(steps = nrow(combos))
        
        all_te_results_lag <- combos %>%
          pmap_dfr(function(ante, post) {
            
            res <- df_tandem %>%
              group_by(species, type, pair_event) %>%
              group_modify(~ {
                calc_te_lagged(.x, lags = 1:10, ante, post)
              }) %>%
              mutate(ante_var = ante, post_var = post)
            
            p()
            return(res)
          })
      })
      te_lag_results <- all_te_results_lag
      save(te_lag_results, file = "data_fmt/te_results_lag.rda")
    }
    
    # 2026-05-01 11:35
    load("data_fmt/te_results_lag.rda")
    
    # plot
    te_lag_results <- te_lag_results %>% 
      mutate( te_diff = te_ante_post - te_post_ante)
    
    te_lag_sum <- te_lag_results |> group_by(lag, species, type, ante_var) |>
      summarise( te_ante_post  = mean(te_ante_post ),
                 te_post_ante  = mean(te_post_ante ),
                 te_diff  = mean(te_diff )
      ) |> ungroup()
    
    ggplot(te_lag_sum, aes(x =lag, y = te_diff, col = ante_var)) +
      geom_point()+
      scale_y_continuous(limits = c(-0.1, 0.15), breaks = c(-0.1, 0, 0.1), labels = c(-0.1, 0, 0.1))+
      scale_color_brewer(palette = "Dark2") +
      geom_hline(yintercept = 0, linetype = 2) +
      theme_classic(base = 9) +
      theme(aspect.ratio = 1) +
      labs(x = "Lag", y = "Net Transfer Entropy") +
      facet_wrap(type~species)
    
    ggsave(filename = "output/transfer_entropy_lags.pdf", 
           device = cairo_pdf, family = "Arial",
           width = 5, height = 4)
  }
  
  # directional change and pausing
  {
    # data
    if(F){
      # calc
      calc_te <- function(df, var_ante, var_post) {
        print(paste(df$name[1], var_ante, var_post))
        te <- transfer_entropy(as.numeric(df[[var_ante]]), as.numeric(df[[var_post]]),
                               nboot = 500, quiet = T)
        data.frame(
          te_ante_post = te$coef[1,2], 
          te_post_ante = te$coef[2,2]
        )
      }
        
      ante_vals <- c("ante_direction_change", "ante_pause")
      post_vals <- c("post_pause", "post_direction_change")
      combos <- data.frame(ante = ante_vals, post = post_vals)
      te_pause_curve_results <- combos %>%
        pmap_dfr(function(ante, post) {
          df_tandem %>%
            group_by(species, type, pair_event) %>%
            group_modify(~ calc_te(.x, ante, post)) %>%
            mutate(ante_var = ante, post_var = post)
        })
      
      save(te_pause_curve_results, file = "data_fmt/te_pause_curve.rda")
    }
    
    load("data_fmt/te_pause_curve.rda")
    
    te_pause_curve_results <- te_pause_curve_results %>%  mutate(treat = paste(ante_var, post_var),
                               te_diff = te_ante_post - te_post_ante)
    te_pause_curve_results |>
      ggplot(aes(x = treat, y = te_diff)) +
      geom_jitter(alpha = 0.1, width = 0.1) +
      stat_summary()+
      coord_flip(ylim = c(-0.1, 0.15)) +
      scale_y_continuous(breaks = c(-0.1, 0, 0.1), labels = c(-0.1, 0, 0.1))+
      facet_wrap(species~type)+
      geom_hline(yintercept = 0, linetype = 2) +
      theme_bw(base_size = 10) +
      labs(x = "Net Transfer Entropy (Ante->Post - Post->Ante)", y = "") +
      theme(aspect.ratio = 1,
            panel.grid = element_blank(),
            strip.placement = "outside",
            strip.background = element_blank())
    
    ggsave(filename = "output/transfer_entropy_pause-direction.pdf", 
           device = cairo_pdf, family = "Arial",
           width = 5, height = 4)
    ggsave(filename = "output/transfer_entropy_pause-direction.png", 
           width = 5, height = 4)
    
    
    res <- te_pause_curve_results %>%
      mutate(treat = paste(ante_var, post_var),
             te_diff = te_ante_post - te_post_ante) |>
      group_by(treat, species, type) |>
      reframe(tidy(t.test(te_diff, alternative = "greater", mu = 0)))
    
    res <- res |> mutate(
      estimate = round(estimate, 3),
      statistic   = round(statistic  , 3),
      p.value = round(  p.value, 3)  ) |>
      dplyr::select(treat, species, type, estimate, statistic, p.value, parameter, method, alternative)
    
    te_pause_curve_results %>%
      mutate(treat = as.factor(paste(ante_var, post_var))) |>
      group_by(species, type) |>
      reframe(
        tidy(t.test(
          te_diff[treat == levels(treat)[1]], 
          te_diff[treat == levels(treat)[2]], 
          paired = TRUE
        ))
      )|> mutate(
        estimate = round(estimate, 3),
        statistic   = round(statistic  , 3),
        p.value = round(  p.value, 3)  )
  }
}