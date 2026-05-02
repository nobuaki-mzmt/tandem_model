# ============================================================
# model.R
# Input:  data_raw/, data_fmt/stan_traj/, data_fmt/dis_comp.rda
# Output: data_fmt/sim_res/
#
# Notes:  Main calculation will be performed by model_simple.cpp
#         
# ============================================================

# Dependencies ----
{
  source("code/source.R")
  sourceCpp("code/model_simple.cpp", rebuild = TRUE, showOutput = TRUE, verbose = TRUE)
  global_lambda <- 0.38
  
  load("data_fmt/sim_model_fit.rda")
  load("data_fmt/dis_comp.rda")
}

# dis_ratio comparison ----
{
  df_plot <- df_res |> filter(near(lambda, global_lambda))
  
  # plot
  all_label <- c(species_labels, tandem = "tandem", solo = "solo")
  
  ggplot(df_plot, aes(dis_ratio)) +
      geom_histogram(
        aes(y = after_stat(ncount), fill = focal_species), 
        binwidth = 0.01, boundary = 0, color = "white", linewidth = 0.2) +
      facet_grid(focal_species ~ type, labeller = as_labeller(all_label)) +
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
    
  ggsave("output/modelanalysis_dis_ratio.pdf",  
           device = cairo_pdf, family = "Arial",
           width = 4, height = 4)
  
  # stat 
  {
    results <- df_plot %>%
      group_by(focal_species, type) %>%
      summarize(
        parameter = (t.test(dis_ratio, alternative = "less", mu = 1))$parameter,
        stat = (t.test(dis_ratio, alternative = "less", mu = 1))$stat,
        P = round((t.test(dis_ratio, alternative = "less", mu = 1))$p.value, 3),
        norm_p      = shapiro.test(dis_ratio)$p.value,
        wilcox_p    = wilcox.test(dis_ratio, mu = 1)$p.value,
        .groups = "drop"
      )
    
    write.csv(results, "output/modelanalysis_dis_ratio_ttest.csv")
    
    df_stat <- rbind(
      df_plot |> mutate(data = "model") |> dplyr::select(species = focal_species, type, data, dis_ratio, name),
      df_pair |> mutate(data = "emp", type = "tandem") |> filter(species %in% c("Cop_for" ,"Ret_spe")) |>
        dplyr::select(species, type, data, dis_ratio, name),
      df_solo |> mutate(data = "emp", type = "solo", dis_ratio = tip_dis_total/head_dis_total ) |> 
        dplyr::select(species, type, data, dis_ratio, name = video)
    )
    
    ggplot(df_stat, aes(x = data, y = dis_ratio, col = data)) +
      geom_point() + facet_wrap(species~type)
    
    df_stat <- df_stat |> group_by(name) |>
      pivot_wider(values_from = dis_ratio, names_from = data)
    
    results <- df_stat %>%
      group_by(species, type) %>%
      summarize(
        parameter = (t.test(model, emp, paired = T))$parameter,
        stat = (t.test(model, emp, paired = T))$stat,
        P = round((t.test(model, emp, paired = T))$p.value, 3),
        .groups = "drop"
      )
    
    write.csv(results, "output/modelanalysis_model-emp_disratio_ttest.csv")
  }
}
 
# get follower trajectory when lambda = 0.38 ----
{
  df <- data_prep()
  name_list <- unique(df$name)
  
  process_name <- function(current_name, df, lambda) {
    df_L <- df |> filter(name == current_name)
    L_coords <- as.matrix(df_L %>% dplyr::select(x0, y0))
    df_list <- get_xF(L_coords, lambda = lambda)
    
    res <- as.data.frame(df_list$xF) %>%
      setNames(c("x1_mod", "y1_mod")) %>%
      bind_cols(df_L %>% dplyr::select(x0, y0, x1, y1, time, name, focal_species, type, tandem))
    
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
  
  df_model <- df_model |> mutate(
    ante_step       = calc_step(x0, y0),
    post_step_emp   = calc_step(x1, y1),
    post_step_model = calc_step(x1_mod, y1_mod))
  
}

## 2026-05-01 11:18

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
      emp_post   = calc_path_stats(x1, y1, post_step_emp, k),
      model_post = calc_path_stats(x1_mod, y1_mod, post_step_model, k)
    ) |>
    ungroup() |> 
    tidyr::unpack(c(ante, emp_post, model_post), names_sep = "_") |>
    dplyr::select(time, name, focal_species, type, tandem, 
                  emp_post_straightness, ante_straightness, model_post_straightness)
  
  df_straight <- df_straight |> filter(tandem) |> 
    group_by(name, type, focal_species) |> 
    summarise(across(ends_with("straightness"), \(x) mean(x, na.rm = TRUE))) |> 
    ungroup() |>
    mutate(emp_straightness_ratio = emp_post_straightness / ante_straightness,
           mod_straightness_ratio = model_post_straightness / ante_straightness)
  
  df_plot <- df_straight |>
    pivot_longer(
      cols = ends_with("straightness_ratio"),
      names_to = "measure",
      values_to = "mean_straightness_ratio"
    ) |>
    mutate(
      measure = str_remove(measure, "_straightness_ratio")
    ) |>
    dplyr::select(-emp_post_straightness, -ante_straightness ,-model_post_straightness )
  
  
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
  
  
  ggplot(df_plot, aes(x = measure, y = mean_straightness_ratio, group = name)) +
    geom_line(linetype = 5, alpha = 0.25, linewidth = 0.25) + 
    geom_point(size = 2, aes(color = measure))  +
    scale_color_manual(values = c(ante = "#5C4033", post = "#1B7837", emp = "#5AAE61")) + 
    scale_y_continuous(breaks = c(0.8, 1), labels = c(0.8, 1),  
                       expand = expansion(mult = c(0.1, 0.1))) +
    facet_grid(focal_species ~type)+
    labs(x = "", y = "Straightness") +
    theme_bw(base_size = 9) +
    theme(aspect.ratio = 1,
          legend.position = "none",
          panel.grid = element_blank(),
          strip.text.y.left = element_text(face = "italic", size = 8, angle = 90),
          strip.text.x.bottom = element_text(face = "plain", size = 8),
          strip.placement = "outside",
          strip.background = element_blank()) 
  
  ggsave(filename = sprintf("output/straightness_%s.pdf", species_focal), 
         device = cairo_pdf, family = "Arial",
         width = 5, height = 4)
  

  df_straight |> group_by(type) |>
    reframe(tidy(t.test(ante_straightness, emp_straightness, paired = TRUE)))
  df_straight |> group_by(type) |>
    reframe(tidy(t.test(ante_straightness, post_straightness, paired = TRUE)))
  
  r <- lmer(mean_straightness ~ measure + (1|name), data = df_plot|> filter(type == "tandem"))
  summary(glht(r, linfct = mcp(measure = "Tukey")))
  
  r <- lmer(mean_straightness ~ measure + (1|name), data = df_plot|> filter(type == "solo"))
  summary(glht(r, linfct = mcp(measure = "Tukey")))
  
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
    
   ggsave(filename = sprintf("output/turning_angle_%s.pdf", species_focal), 
           device = cairo_pdf, family = "Arial",
           width = 5, height = 4)
    
    df_turn |> group_by(type) |>
      reframe(tidy(t.test(ante_direction_change, emp_direction_change, paired = TRUE)))
    df_turn |> group_by(type) |>
      reframe(tidy(t.test(ante_direction_change, post_direction_change, paired = TRUE)))
    
    r <- lmer(direction_change ~ measure + (1|name), data = df_plot|> filter(type == "tandem"))
    summary(glht(r, linfct = mcp(measure = "Tukey")))
    
    r <- lmer(direction_change ~ measure + (1|name), data = df_plot|> filter(type == "solo"))
    summary(glht(r, linfct = mcp(measure = "Tukey")))
    
  }
  
  # orientation
  df_orient <- df_model |>
    mutate(p_to_a_angle = atan2(y0 - y1, x0 - x1),
           p_to_a_angle_change = atan2(sin(p_to_a_angle - lag(p_to_a_angle)), cos(p_to_a_angle - lag(p_to_a_angle))),
           p_to_a_angle_change_deg = abs(p_to_a_angle_change),
           post_step_model_group = round(post_step_model, 2)) |>
    group_by(post_step_model_group, type) |>
    summarise(mean_p_to_a_angle_change_deg = mean(p_to_a_angle_change_deg, na.rm = T),
              sd_p_to_a_angle_change_deg = sd(p_to_a_angle_change_deg, na.rm = T),
              n = n())
  
  ggplot(df_orient |> filter(n > 100), 
         aes(x = post_step_model_group, y = mean_p_to_a_angle_change_deg, 
             group = type, fill = type)) +
    geom_point(aes(col = type))+
    geom_line(aes(col = type)) +
    scale_color_viridis(discrete = T, option = "A", begin = 0.2, end = 0.8) +
    geom_ribbon(aes(ymin = mean_p_to_a_angle_change_deg - sd_p_to_a_angle_change_deg, 
                    ymax = mean_p_to_a_angle_change_deg + sd_p_to_a_angle_change_deg),
                alpha = 0.25) +
    scale_x_continuous(limits=c(0, 1), breaks = c(0,0.5,1), labels = c(0,0.5,1)) +
    scale_y_continuous(expand = c(0, 0.1), breaks = c(0, 1, 2), labels = c(0,1,2)) +
    scale_fill_viridis(discrete = T, option = "A", begin = 0.2, end = 0.8) +
    labs(x = "Posterior step length (bl)", y = "Angle change (rad)" ) +
    theme_classic(base_size = 9) +
    theme(aspect.ratio = 1,
          legend.position = "top",
          panel.grid = element_blank(),
          strip.placement = "outside",
          strip.background = element_blank())
  
  ggsave(filename = sprintf("output/model_orientation_%s.pdf", species_focal), 
         device = cairo_pdf, family = "Arial",
         width = 2, height = 2)    
}

