library(slider)
library(broom)

# best parameter trajectory analysis ----
{
  
  # data preparation
  load("data_fmt/best_param_species.rda")
  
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
  
  # pair 
  param <- df_best_param %>% filter(species == "Cop_for")
  
  process_name <- function(current_name, df, params) {
    df_L <- df |> filter(name == current_name)
    df_list <- get_xF(
      as.matrix(df_L %>% dplyr::select(x0, y0), ncol = 2), 
      alpha = params$alpha, 
      lambda = params$lambda, 
      mu = params$mu
    )
    list(
      df_F = data.frame(df_list$xF) |> mutate(name = current_name),
      df_P = data.frame(df_list$xP) |> mutate(name = current_name)
    )
  }
  
  name_list <- unique(df$name)
  result_list <- map(name_list, ~process_name(.x, df, param))
  
  df_F <- map_df(result_list, "df_F")
  df_P <- map_df(result_list, "df_P")
  df_L <- df |> dplyr::select(time, x0, y0, name,
                              xf_emp = x1, yf_emp = y1, type)
  
  df_model <- data.frame(df_L, x1 = df_F$x0, y1 = df_F$y0)
  
  calc_step <- function(x, y) { euclid(x, y, lag(x), lag(y)) }
  df_model <- df_model |> mutate(
    partner_dis = euclid(x0, y0, xf_emp, yf_emp),
    ante_step = calc_step(x0, y0),
    post_step_model = calc_step(x1, y1),
    post_step_emp = calc_step(xf_emp, yf_emp))
  
  # straightness index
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
        ante = calc_path_stats(x0, y0, ante_step, k),
        post = calc_path_stats(x1, y1, post_step_model, k),
        emp  = calc_path_stats(xf_emp, yf_emp, post_step_emp, k)
      ) |>
      ungroup() |> 
      tidyr::unpack(c(ante, post, emp), names_sep = "_") 
    
    df_plot <- df_straight |> filter(partner_dis < 2) |> 
      group_by(name, type) |> 
      summarise(across(ends_with("straightness"), \(x) mean(x, na.rm = TRUE))) |> 
      ungroup() |>
      pivot_longer(
        cols = ends_with("straightness"),
        names_to = "measure",
        values_to = "mean_straightness"
      ) |>
      mutate(
        measure = str_remove(measure, "_straightness")
      )
    
    ggplot(df_plot, aes(x = measure, y = mean_straightness, group = name)) +
      geom_line(linetype = 5, alpha = 0.25, linewidth = 0.25) + 
      geom_point(size = 2, aes(color = measure))  +
      scale_color_manual(values = c(ante = "#5C4033", post = "#1B7837", emp = "#5AAE61")) + 
      scale_y_continuous(limits = c(0.75,1), breaks = c(0.8, 1), labels = c(0.8, 1),  
                         expand = expansion(mult = c(0, 0))) +
      facet_wrap(~type)+
      labs(x = "", y = "Straightness") +
      theme_bw(base_size = 9) +
      theme(aspect.ratio = 1,
            legend.position = "none",
            panel.grid = element_blank(),
            strip.text.y.left = element_text(face = "italic", size = 8, angle = 90),
            strip.text.x.bottom = element_text(face = "plain", size = 8),
            strip.placement = "outside",
            strip.background = element_blank()) 
    ggsave(filename = "output/straightness.pdf", 
           device = cairo_pdf, family = "Arial",
           width = 5, height = 4)
    

    df_straight |> group_by(type) |>
      reframe(tidy(t.test(ante_straightness, emp_straightness, paired = TRUE)))
    df_straight |> group_by(type) |>
      reframe(tidy(t.test(ante_straightness, post_straightness, paired = TRUE)))
  }
  
  # angle sd
  {
    calc_angle_stats <- function(x, y, step) {
      theta_prev <- atan2(y - lag(y), x - lag(x))
      theta_next <- atan2(lead(y) - y, lead(x) - x)
      direction_change <- atan2(
        sin(theta_next - theta_prev), cos(theta_next - theta_prev)
      )
      direction_change <- ifelse(
        step < 0.2, NA_real_, (wrap_angle(direction_change)))
      return(direction_change)
    }
    wrap_angle <- function(x) {((x + pi) %% (2 * pi)) - pi}
    
    df_turn <- df_model |> 
      mutate(
        ante_direction_change = calc_angle_stats(x0, y0, ante_step),
        post_direction_change = calc_angle_stats(x1, y1, post_step_model),
        emp_direction_change = calc_angle_stats(xf_emp, yf_emp, post_step_emp)
      ) |> group_by(name, type) |> filter(partner_dis < 2) |>summarise(
        ante_direction_change = sd(ante_direction_change, na.rm = T),
        post_direction_change = sd(post_direction_change, na.rm = T),
        emp_direction_change = sd(emp_direction_change, na.rm = T), .groups = "drop"
      )
    
    df_turn <- df_model |> 
      mutate(
        ante_direction_change = calc_angle_stats(x0, y0, ante_step),
        post_direction_change = calc_angle_stats(x1, y1, post_step_model),
        emp_direction_change = calc_angle_stats(xf_emp, yf_emp, post_step_emp)
      ) |> group_by(name, type) |> filter(partner_dis < 2) |>summarise(
        ante_direction_change = mean(abs(ante_direction_change), na.rm = T),
        post_direction_change = mean(abs(post_direction_change), na.rm = T),
        emp_direction_change = mean(abs(emp_direction_change), na.rm = T), .groups = "drop"
      )
    
    df_plot <- df_turn |>
      pivot_longer(cols = ends_with("direction_change"),
                   values_to = "direction_change",
                   names_to = "measure")|>
      mutate(
        measure = str_remove(measure, "_direction_change")
      )
    
    ggplot(df_plot, aes(x = measure, y = direction_change, group = name)) +
      geom_line(linetype = 5, alpha = 0.25, linewidth = 0.25) + 
      geom_point(size = 2, aes(color = measure))  +
      scale_color_manual(values = c(ante = "#5C4033", post = "#1B7837", emp = "#5AAE61")) + 
      scale_y_continuous(limits = c(0,0.65), breaks = c(0, 0.5), labels = c(0, 0.5),  
                         expand = expansion(mult = c(0, 0))) +
      facet_wrap(~type)+
      labs(x = "", y = "Mean turning angle (rad)") +
      theme_bw(base_size = 9) +
      theme(aspect.ratio = 1,
            legend.position = "none",
            panel.grid = element_blank(),
            strip.text.y.left = element_text(face = "italic", size = 8, angle = 90),
            strip.text.x.bottom = element_text(face = "plain", size = 8),
            strip.placement = "outside",
            strip.background = element_blank()) 
    ggsave(filename = "output/turning_angle.pdf", 
           device = cairo_pdf, family = "Arial",
           width = 5, height = 4)
    
    df_turn |> group_by(type) |>
      reframe(tidy(t.test(ante_direction_change, emp_direction_change, paired = TRUE)))
    df_turn |> group_by(type) |>
      reframe(tidy(t.test(ante_direction_change, post_direction_change, paired = TRUE)))
  }
  
  
  # plot dis ratio
  species_focal = "Cop_for"
  load(sprintf("data_fmt/sim_res/simres_%s_solo.rda", species_focal))
  df_sim <- df_sim_res |> mutate(type = "solo")
  load(sprintf("data_fmt/sim_res/simres_%s_tandem.rda", species_focal))   
  df_sim <- rbind(df_sim, df_sim_res |> mutate(type = "tandem"))
  
  df_plot <- df_sim |> 
    filter(alpha == param$alpha, lambda == param$lambda, mu == param$mu)|>
    mutate(dis_ratio = follower_dis / leader_dis)
  
  species_color <- c("Cop_for" = "#003366", "Ret_spe" = "#E66100")
  
  ggplot(df_plot, aes(x = dis_ratio)) +
    geom_histogram(
      aes(y = after_stat(ncount), fill = species), 
      binwidth = 0.01, boundary = 0, color = "white", linewidth = 0.2) +
    facet_wrap(~type, nrow = 1) +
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
  
  ggsave(filename = "output/cop_for_model_distance_ratio.pdf", 
         device = cairo_pdf, family = "Arial",
         width = 5, height = 4)
  
  #
  
  
  
  
  
  
  
  
  
  
  
  
  
  
  
  
  
  
  
  |>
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
  
  
  ggplot(df_model,
         aes(x = post_step, y = p_to_a_angle_change_deg)) +
    #geom_point(alpha = 0.4, size = 0.5) +
    stat_smooth()+
    scale_y_continuous(limits = c(0, 0.55), breaks = c(0,0.5), labels = c(0,0.5)) +
    theme_bw(base_size = 11) +
    scale_color_viridis_d(option = "D", begin = 0, end = 0.85) +
    theme(aspect.ratio = 1,
          legend.position = "none",
          panel.grid = element_blank(),
          strip.placement = "outside",
          strip.background = element_blank()) +
    labs(x = "Pause pattern",
         y = "Post-ante angle change (rad)")
  
  
  
}