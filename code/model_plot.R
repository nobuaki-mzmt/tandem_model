# packages
{
  library(stringr)
  library(data.table)
  
  library(slider)
  library(broom)
  library(tidyr)
  library(tidyverse)
  
  library(car)
  library(lme4)
  library(multcomp)
  
  sourceCpp("code/model_simple.cpp", rebuild = TRUE, showOutput = TRUE, verbose = TRUE)
  
}

load("data_fmt/best_param.rda")
df_best_param

# best parameter trajectory analysis ----
{
  
  # distance ratio
  {
    folder_path <- "data_fmt/sim_res"
    
    file_list <- list.files(path = folder_path, pattern = "\\.rda$", full.names = TRUE)
    file_list <- file_list[(file_list |> str_detect("Cop_for") | file_list |> str_detect("Ret_spe"))]
    
    load("data_fmt/best_param_global.rda")
    best_lambda <- df_best_param |> pull(lambda)
    best_lambda <- 0.379
    
    df_plot <- list()
    
    for (file in file_list) {
      load(file)
      species_focal = paste(str_split_i(file, "_", 4), str_split_i(file, "_", 5), sep="_")
      data_type     = str_remove(str_split_i(file, "_", 6), ".rda")
      
      df_pred <- df_sim_res %>% 
        mutate(dis_ratio = follower_dis/leader_dis) %>%
        dplyr::select(lambda, dis_ratio, video, tandem_prop) |>
        filter(lambda == best_lambda) %>%
        mutate(species = species_focal, type = data_type)
      
      df_plot[[length(df_plot)+1]] <- df_pred
    }
    
    df_plot <- rbindlist(df_plot)
    
    species_color <- c("Cop_for" = "#003366", "Ret_spe" = "#E66100")
    species_labels <- c(
      "Ret_spe"  = "R. speratus",
      "Cop_for"  = "C. formosanus"
    )
    ggplot(df_plot %>% filter(species %in% c("Cop_for", "Ret_spe") & type == "tandem"), 
           aes(dis_ratio)) +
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
    ggsave("output/sim_main_tandem_dis.pdf",  
           device = cairo_pdf, family = "Arial",
           width = 4, height = 2.5)
    
    ggplot(df_plot %>% filter(species %in% c("Cop_for", "Ret_spe") & type == "solo"), 
           aes(dis_ratio)) +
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
    ggsave("output/sim_main_solo_dis.pdf",  
           device = cairo_pdf, family = "Arial",
           width = 4, height = 2.5)
    
    results <- df_plot %>%
      group_by(species, type) %>%
      summarize(
        parameter = (t.test(dis_ratio, alternative = "less", mu = 1))$parameter,
        stat = (t.test(dis_ratio, alternative = "less", mu = 1))$stat,
        P = (t.test(dis_ratio, alternative = "less", mu = 1))$p.value,
        .groups = "drop"
      )
    
    load("data_fmt/dis_comp.rda")
    df_stat <- rbind(
      df_plot |> mutate(data = "model") |> dplyr::select(species, type, data, dis_ratio, name = video),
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
        P = (t.test(model, emp, paired = T))$p.value,
        .groups = "drop"
      )
    
    
  }
  
  # data preparation
  focal_species = "Cop_for"
  species_focal = focal_species
  {
    load("data_fmt/best_param_global.rda")
    best_lambda <- df_best_param |> pull(lambda)
    best_lambda = 0.379
    list_df <- NULL
    
    if (focal_species == "Cop_for"){
      load("data_fmt/stan_traj/stan_trajectory_Mizumoto_SciAd_2019_Cop_for.rda")
      list_df[[1]] <- scale_BL(df_tra, df_ind) |> mutate(type = "tandem")
      load("data_fmt/stan_traj/stan_trajectory_Mizumoto-2025-JRSI_Cop_for.rda")
      list_df[[2]] <- scale_BL(df_tra, df_ind) |> mutate(type = "tandem")
      load("data_fmt/stan_traj/stan_trajectory_Mizumoto-etal-2021_PRSB.rda")
      list_df[[3]] <- scale_BL(df_tra %>% filter(str_detect(name, "CF")), df_ind) |>
        mutate(type = "tandem")
      load("data_fmt/stan_traj/stan_trajectory_solo_Mizumoto-2025-JRSI_Cop_for.rda")
      list_df[[4]] <- scale_BL(df_tra, df_ind) |> mutate(type = "solo")
    } else if (focal_species == "Ret_spe"){
      load("data_fmt/stan_traj/stan_trajectory_Mizumoto_SciAd_2019_Ret_spe.rda")
      list_df[[1]] <- scale_BL(df_tra, df_ind)|> mutate(type = "tandem")
      
      load("data_fmt/stan_traj/stan_trajectory_Mizumoto-2025-JRSI_Ret_spe.rda")
      list_df[[2]] <- scale_BL(df_tra, df_ind)|> mutate(type = "tandem")
      
      load("data_fmt/stan_traj/stan_trajectory_solo_Mizumoto-2025-JRSI_Ret_spe.rda")
      list_df[[3]] <- scale_BL(df_tra, df_ind) |> mutate(type = "solo")
      
    }
    df <- rbindlist(list_df)
    
    # pair 
  
    process_name <- function(current_name, df, lambda) {
      df_L <- df |> filter(name == current_name)
      df_list <- get_xF(
        as.matrix(df_L %>% dplyr::select(x0, y0), ncol = 2), lambda = lambda
      )
      list(
        df_F = data.frame(df_list$xF) |> mutate(name = current_name)
      )
    }
    
    name_list <- unique(df$name)
    result_list <- map(name_list, ~process_name(.x, df, best_lambda))
    
    df_F <- map_df(result_list, "df_F")
    df_L <- df |> dplyr::select(time, x0, y0, name,
                                xf_emp = x1, yf_emp = y1, type)
    
    df_model <- data.frame(df_L, x1 = df_F$x0, y1 = df_F$y0)
    
    calc_step <- function(x, y) { euclid(x, y, lag(x), lag(y)) }
    df_model <- df_model |> mutate(
      partner_dis = euclid(x0, y0, xf_emp, yf_emp),
      ante_step = calc_step(x0, y0),
      post_step_model = calc_step(x1, y1),
      post_step_emp = calc_step(xf_emp, yf_emp))
  }
  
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
      scale_y_continuous(breaks = c(0.8, 1), labels = c(0.8, 1),  
                         expand = expansion(mult = c(0.1, 0.1))) +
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

# model fit to obtain λ for each trajectory

# data preparation
{
  focal_species = "Cop_for"
  {
    load("data_fmt/best_param_global.rda")
    best_lambda <- df_best_param |> pull(lambda)
    
    list_df <- NULL
    
    {
      load("data_fmt/stan_traj/stan_trajectory_Mizumoto_SciAd_2019_Cop_for.rda")
      list_df[[1]] <- scale_BL(df_tra, df_ind) |> mutate(type = "tandem", focal_species = "Cop_for")
      load("data_fmt/stan_traj/stan_trajectory_Mizumoto-2025-JRSI_Cop_for.rda")
      list_df[[2]] <- scale_BL(df_tra, df_ind) |> mutate(type = "tandem", focal_species = "Cop_for")
      load("data_fmt/stan_traj/stan_trajectory_Mizumoto-etal-2021_PRSB.rda")
      list_df[[3]] <- scale_BL(df_tra %>% filter(str_detect(name, "CF")), df_ind) |>
        mutate(type = "tandem", focal_species = "Cop_for")
      load("data_fmt/stan_traj/stan_trajectory_solo_Mizumoto-2025-JRSI_Cop_for.rda")
      list_df[[4]] <- scale_BL(df_tra, df_ind) |> mutate(type = "solo", focal_species = "Cop_for")

      load("data_fmt/stan_traj/stan_trajectory_Mizumoto_SciAd_2019_Ret_spe.rda")
      list_df[[5]] <- scale_BL(df_tra, df_ind)|> mutate(type = "tandem", focal_species = "Ret_spe")
      
      load("data_fmt/stan_traj/stan_trajectory_Mizumoto-2025-JRSI_Ret_spe.rda")
      list_df[[6]] <- scale_BL(df_tra, df_ind)|> mutate(type = "tandem", focal_species = "Ret_spe")
      
      load("data_fmt/stan_traj/stan_trajectory_solo_Mizumoto-2025-JRSI_Ret_spe.rda")
      list_df[[7]] <- scale_BL(df_tra, df_ind) |> mutate(type = "solo", focal_species = "Ret_spe")
      
    }
    df <- rbindlist(list_df)
    df <- df |> mutate(tandem = euclid(x0, y0, x1, y1) < 2)
  }
  
  
  
  process_name <- function(current_name, df, lambda) {
    df_L <- df |> filter(name == current_name)
    df_list <- get_xF(
      as.matrix(df_L %>% dplyr::select(x0, y0), ncol = 2), lambda = lambda
    )
    df_model = data.frame(df_list$xF) |> mutate(name = current_name)
    df_error <- data.frame(df_list$xF) |> 
      cbind(df |> filter(name == current_name) |> dplyr::select(x1, y1, tandem, focal_species)) |>
      mutate(xse = (x0 - x1)^2,
             yse = (y0 - y1)^2) |>
      filter(tandem) |>
      summarise(RMSE = sqrt(sum(xse, yse)))
    return(df_error)
  }
  
  name_list <- unique(df$name)
  lambda_list <- seq(0.1, 0.6, by = 0.01)
  
  df_res <- expand_grid(lambda = lambda_list, 
                        name = unique(df$name)) |>
    rowwise() |>
    mutate(rmse_data = list(process_name(name, df, lambda))) |>
    unnest(rmse_data)
  
  df_best <- df_res |> group_by(name) |> summarise(best_lambda = lambda[which(RMSE == min(RMSE))]) 
  
  df_best |> View()
  
  df_best <- df_best |> left_join(df |> filter(time == 0) |> dplyr::select(name, type, focal_species), by = "name")
    
  ggplot(df_best, aes(x = type, y = best_lambda)) + 
    geom_boxplot(outlier.shape = NA, width = 0.3, color = "gray40", fill = "gray95") +
    geom_jitter(width = 0.05, alpha = 0.4, color = "steelblue") + 
    stat_summary(fun = "mean", geom = "point", color = "#D55E00", size = 3) + 
    scale_y_continuous(limits = c(0, 0.6), breaks = c(0,0.3,0.6), labels  = c(0,0.3,0.6)) + 
    labs(x = "", y = "best λ") +
    theme_classic(base_size =  12) +
    theme(aspect.ratio = 1, axis.ticks.x = element_blank())+
    facet_wrap(~focal_species)
  ggsave(filename = sprintf("output/best_lambda.pdf"), 
         device = cairo_pdf, family = "Arial",
         width = 6, height = 3)
  
  t.test(best_lambda ~ type, data = df_best |> filter(focal_species == "Cop_for"))
  t.test(best_lambda ~ type, data = df_best |> filter(focal_species == "Ret_spe"))
  
  df_best |> summarise(mean(best_lambda))
  
}
