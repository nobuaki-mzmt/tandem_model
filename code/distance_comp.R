# ============================================================
# distance_comp.R
# Input:  data_raw/,data_fmt/dis_comp.rda
# Output: data_fmt/stan_traj, data_fmt/dis_comp.rda
# Notes:  produces plots for all empirical analysis
# ============================================================

# Prep ----
{
  library(arrow)
  library(dplyr)
  library(purrr)
  library(stringr)
  
  library(car)
  library(lme4)
  
  library(ggplot2)
  
  tandem_thresh <- 2 # two body length
}

# Helper Functions ----
{
  # data summarize after obtaining 
  # formatted trajectory data = df_tra 
  # meta data = df_ind
  
  data_summarize <- function(df_tra, df_ind, tandem_thresh){
    # obtain dis, step length
    df_tra <- df_tra %>%
      group_by(name) %>%
      arrange(time, .by_group = TRUE) %>%
      mutate(
        dis = sqrt((x0 - x1)^2 + (y0 - y1)^2),
        leader_step = if_else(
          time == 0, NA_real_,
          sqrt((x0 - lag(x0))^2 + (y0 - lag(y0))^2)
        ),
        follower_step = if_else(
          time == 0, NA_real_,
          sqrt((x1 - lag(x1))^2 + (y1 - lag(y1))^2)
        )
      ) %>%
      ungroup()
    
    df_tra_scaled <- df_tra %>%
      left_join(
        df_ind %>%
          mutate(meanBL = (bodyLength0 + bodyLength1) / 2) %>%
          dplyr::select(name, meanBL, species, study),
        by = "name"
      ) %>%
      mutate(dis_scaled = dis / meanBL)
    
    df_sum <- df_tra_scaled %>% 
      group_by(name) %>%
      mutate(
        total_time  = max(time) + 0.2,
        tandem_time = sum(dis_scaled < tandem_thresh) * 0.2
      ) %>% ungroup() %>%
      filter(dis_scaled < tandem_thresh) %>%
      group_by(name) %>%
      summarise(
        leader_dis_total = sum(leader_step, na.rm = T),
        follower_dis_total = sum(follower_step, na.rm = T),
        total_time = first(total_time),
        tandem_time = first(tandem_time),
        species = first(species),
        study = first(study))
  
    return(df_sum)
  }
  
  # data formatting
  classify_species <- function(name) {
    case_when(str_detect(name, "CF_|Cf_") ~ "Cop_for",
              str_detect(name, "CG_|Cg_") ~ "Cop_ges",
              str_detect(name, "Rs_") ~ "Ret_spe",
              TRUE ~ "others")
  }
}

# Data Processing ----
{
  # Paired tandem
  {
    df_sum_list <- list()
    
    ## Data summarized in Mizumoto et al 2024 Behav Ecol
    {
      file_place <- "data_raw/Florida/data_fmt/"
      # I do not use the data from Mizumoto et al 2024 BehavEcol as I do not distinguish leader and follower
      
      # data from Mizumoto et al 2021 PRSB 
      load(paste0(file_place, "data_trajectory_Mizumoto-etal-2021_PRSB.rda"))
      df_ind <- df_ind %>% mutate(
        species = classify_species(name),
        study = "Mizumoto_PRSB_2021"
      )
      df_sum_list[[length(df_sum_list) + 1]] <- 
        data_summarize(df_tra, df_ind, tandem_thresh)
      save(df_tra, df_ind, file = "data_fmt/stan_traj/stan_trajectory_Mizumoto-etal-2021_PRSB.rda")
      
      # data from Mizumoto et al 2020 JAE
      load(paste0(file_place, "data_trajectory_Mizumoto-etal-2020_JAE.rda"))
      df_ind <- df_ind %>% mutate(
        species = classify_species(name),
        study = "Mizumoto_JAE_2020"
      )
      df_ind$name <- paste(df_ind$name, "JAE", sep = "_")
      df_tra$name <- paste(df_tra$name, "JAE", sep = "_")
      df_sum_list[[length(df_sum_list) + 1]] <- 
        data_summarize(df_tra, df_ind, tandem_thresh)
      save(df_tra, df_ind, file = "data_fmt/stan_traj/stan_trajectory_Mizumoto-JAE-2020_PRSB.rda")
    }
    
    ## Data summarized at Mizumoto et al 2023 iScience
    {
      bodylength = c(10.54032, 2.34, 8.89, 5.5)
      names(bodylength) = c("Dia_sp", "Tem_rug", "Cop_for", "Ret_spe")
      make_df_tra_iscience <- function(df){
        df %>% filter(Frame %% step == 0) %>%
          transmute(
            name = ID,
            time = Frame / 30,
            x0 = LeaderX,
            y0 = LeaderY,
            x1 = FollowerX,
            y1 = FollowerY
          )
      }
      make_df_ind_iscience <- function(df_tra, species_name, study_name) {
        bl <- as.numeric(bodylength[species_name])
        tibble(
          name = unique(df_tra$name),
          bodyLength0 = bl,
          bodyLength1 = bl,
          species = species_name,
          study = study_name
        )
      }
      dt <- 0.2
      step <- dt * 30
      
      run_dataset <- function(df, species, paper) {
        df_tra <- make_df_tra_iscience(df)
        df_ind <- make_df_ind_iscience(df_tra, species, paper)
        save(df_tra, df_ind, file =
               sprintf("data_fmt/stan_traj/stan_trajectory_%s_%s.rda", paper, species)
        )
        data_summarize(df_tra, df_ind, tandem_thresh)
        
      }
      
      load("data_raw/ant-termite/coptotermes.RData")
      df <- df %>% 
        mutate(
          FollowerX = ifelse(ID == "172-170703-4" & Frame == 111522, (lag(FollowerX) + lead(FollowerX)) / 2, FollowerX),
          FollowerY = ifelse(ID == "172-170703-4" & Frame == 111522, (lag(FollowerY) + lead(FollowerY)) / 2, FollowerY)
        )
      
      df_sum_list[[length(df_sum_list) + 1]] <- run_dataset(df, "Cop_for", "Mizumoto_SciAd_2019")
      
      load("data_raw/ant-termite/reticulitermes.RData")
      df <- df|>
        mutate(
          FollowerX = ifelse(ID == "168-170518-1", LeaderX, FollowerX),
          FollowerY = ifelse(ID == "168-170518-1", LeaderY, FollowerY),
          LeaderX = ifelse(ID == "168-170518-1", FollowerX, LeaderX),
          LeaderY = ifelse(ID == "168-170518-1", FollowerY, LeaderY)
        )
      
      df_sum_list[[length(df_sum_list) + 1]] <- run_dataset(df, "Ret_spe", "Mizumoto_SciAd_2019")
      
      load("data_raw/ant-termite/temnothorax.RData")
      df_sum_list[[length(df_sum_list) + 1]] <- run_dataset(df, "Tem_rug", "Valentini_eLife_2020")
      
      load("data_raw/ant-termite/diacamma.rda")
      df_sum_list[[length(df_sum_list) + 1]] <- run_dataset(df, "Dia_sp", "Mizumoto_iScience_2023")
    }
    
    # Data from Mizumoto and Reiter 2025
    {
      make_df_tra <- function(df){
        df %>% filter(frame %% step == 0) %>%
          transmute(
            name = video,
            time = frame / 30,
            x0 = fBody_x,
            y0 = fBody_y,
            x1 = mBody_x,
            y1 = mBody_y
          )
      }
      
      make_df_ind <- function(df, species_name, study_name) {
        euclid <- function(x1, y1, x2, y2) sqrt((x1 - x2)^2 + (y1 - y2)^2)
        
        df %>%
          mutate(
            name = video,
            bodyLength0 = euclid(fHead_x, fHead_y, fBody_x, fBody_y) +
              euclid(fBody_x, fBody_y, fTip_x, fTip_y),
            bodyLength1 = euclid(mHead_x, mHead_y, mBody_x, mBody_y) +
              euclid(mBody_x, mBody_y, mTip_x, mTip_y)
          ) %>%
          group_by(name) %>%
          summarise(
            bodyLength0 = mean(bodyLength0, na.rm = TRUE),
            bodyLength1 = mean(bodyLength1, na.rm = TRUE),
            species = species_name,
            study = study_name,
            .groups = "drop"
          )
      }
      
      df <- arrow::read_feather("data_raw/Mizumoto-Reiter-2025/pos_Cop_for_df.feather")
      df_tra <- make_df_tra(df)
      df_ind <- make_df_ind(df, "Cop_for", "Mizumoto_2025_JRSI")
      df_sum_list[[length(df_sum_list) + 1]] <- 
        data_summarize(df_tra, df_ind, tandem_thresh)
      save(df_tra, df_ind, file = "data_fmt/stan_traj/stan_trajectory_Mizumoto-2025-JRSI_Cop_for.rda")
      
      df <- arrow::read_feather("data_raw/Mizumoto-Reiter-2025/pos_Ret_spe_df.feather")
      df_tra <- make_df_tra(df)
      df_ind <- make_df_ind(df, "Ret_spe", "Mizumoto_2025_JRSI")
      df_sum_list[[length(df_sum_list) + 1]] <- 
        data_summarize(df_tra, df_ind, tandem_thresh)
      save(df_tra, df_ind, file = "data_fmt/stan_traj/stan_trajectory_Mizumoto-2025-JRSI_Ret_spe.rda")
    }
    
    ## Mizumoto and Bourguignon 2022 Ecol Entomol
    # we skip this dataset as the body length is not measured correctly
    if(F){
      load("data_raw/LDtandem/tandem.all.rda")
      
      df_tra <- map2_df( # provide .x and .y and then run ~ to combine together
        df.all$meta[[2]], 1:length(df.all$meta[[2]]),  # treatment & index
        ~{
          if(.x == "Dark") return(NULL)
          v <- .y
          d <- df.all[[2]][[v]]
          
          name <- paste(df.all$meta[[1]][v], df.all$meta[[3]][v], 
                        df.all$meta[[4]][v], sep = "_")
          
          tibble(
            name = name, time = d[,1,1],
            x0 = d[,2,1], y0 = d[,3,1],
            x1 = d[,2,2], y1 = d[,3,2]
          )
        }
      )
      
      df_ind <- tibble( name = unique(df_tra$name)) %>%
        mutate(
          species = classify_species(name),
          study = "Mizumoto_EcolEnt_2022",
          bodyLength0 = bodylength[species],
          bodyLength1 = bodylength[species]
        ) %>%
        dplyr::select(name, bodyLength0, bodyLength1, species, study)
      
      df_sum_list[[length(df_sum_list) + 1]] <- 
        data_summarize(df_tra, df_ind, tandem_thresh)
      save(df_tra, df_ind, file = "data_fmt/stan_traj/stan_trajectory_Mizumoto-EcolEnt-2022.rda")
      
    }
    
    ## not use the species who shows both male leader and female leader: 
    ## e.g., Glypto and Hodotermopsis
    
    ## Carroll et al., 2026 Proceedings B
    if(F){
      load("data_raw/AUS/df_comp.rda")
      load("data_raw/AUS/combined_bodysize.rda")
      df_ind <- combined_bodysize_data %>%
        filter(!str_detect(video, "_FwM_")) %>%
        transmute(
          name = video,
          bodyLength0 = female,
          bodyLength1 = male,
          species = str_extract(video, "^[^_]+_[^_]+"),
          study = "Carroll_2025_PRSB"
        )
      df_tra <- df_comp %>% 
        filter(!str_detect(video, "_FwM_")) %>% 
        transmute(
          name = video,
          time = time,
          x0 = fx, y0 = fy, x1 = mx, y1 = my
        )
      df_sum <- data_summarize(df_tra, df_ind, tandem_thresh)
      df_sum_all <- rbind(df_sum, df_sum_all)
    }
    
    df_pair <- bind_rows(df_sum_list)
  }
  
  # Solo termite
  {
    dt <- 0.2
    step <- dt * 30
    
    create_df_solo <- function(df, species){ 
      df <- df %>% filter(frame %% step == 0) %>%
        group_by(video) %>%
        mutate(
          head_step = if_else(
            frame == 0, NA_real_,
            sqrt((Head_x - lag(Head_x))^2 + (Head_y - lag(Head_y))^2)
          ),
          tip_step = if_else(
            frame == 0, NA_real_,
            sqrt((Tip_x - lag(Tip_x))^2 + (Tip_y - lag(Tip_y))^2)
          ),
          time = frame/30
        ) %>%
        ungroup()
      
      df_tra <- df %>% dplyr::select(name = video, time, 
                              x0 = Head_x, y0 = Head_y, x1 = Tip_x, y1 = Tip_y)
      df_ind <- df %>% 
        mutate(name = video) %>%
        group_by(name) %>%
        summarise(
          bodyLength0 = mean( sqrt((Tip_x - Head_x)^2 + (Tip_y - Head_y)^2))
        ) %>% 
        mutate(bodyLength1 = bodyLength0, species = species, study = "Mizumoto_2025_JRSI") %>%
        ungroup()
      
      save(df_tra, df_ind, 
           file = sprintf("data_fmt/stan_traj/stan_trajectory_solo_Mizumoto-2025-JRSI_%s.rda", species))
      
      df_sum <- df %>% 
        group_by(video) %>%
        summarise(
          head_dis_total = sum(head_step, na.rm = T),
          tip_dis_total = sum(tip_step, na.rm = T)
        )
      
      df_sum$species <- species
      df_sum
    }
    
    df_solo <- list()
    
    df <- arrow::read_feather("data_raw/solo/Ret_spe_df.feather")
    df_solo[[length(df_solo) + 1]] <- create_df_solo(df, "Ret_spe")
    
    df <- arrow::read_feather("data_raw/solo/Cop_for_df.feather")
    df_solo[[length(df_solo) + 1]] <- create_df_solo(df, "Cop_for")
    
    df_solo <- bind_rows(df_solo)
    
    # individual level analysis (head vs tail) on tandem leader / follower
    df_tandem_ind <-  list()
    
    df <- arrow::read_feather("data_raw/Mizumoto-Reiter-2025/pos_Cop_for_df.feather")
    df_temp <- df %>% select(
      frame, Head_x = fHead_x, Head_y = fHead_y, Tip_x = fTip_x, Tip_y = fTip_y, video
    )
    df_tandem_ind[[length(df_tandem_ind) + 1]] <- create_df_solo(df_temp, "Cop_for") %>% mutate(role = "leader")
    
    df_temp <- df %>% select(
      frame, Head_x = mHead_x, Head_y = mHead_y, Tip_x = mTip_x, Tip_y = mTip_y, video
    )
    df_tandem_ind[[length(df_tandem_ind) + 1]] <- create_df_solo(df_temp, "Cop_for") %>% mutate(role = "follower")
    
    df <- arrow::read_feather("data_raw/Mizumoto-Reiter-2025/pos_Ret_spe_df.feather")
    df_temp <- df %>% select(
      frame, Head_x = fHead_x, Head_y = fHead_y, Tip_x = fTip_x, Tip_y = fTip_y, video
    )
    df_tandem_ind[[length(df_tandem_ind) + 1]] <- create_df_solo(df_temp, "Ret_spe") %>% mutate(role = "leader")
    
    df_temp <- df %>% select(
      frame, Head_x = mHead_x, Head_y = mHead_y, Tip_x = mTip_x, Tip_y = mTip_y, video
    )
    df_tandem_ind[[length(df_tandem_ind) + 1]] <- create_df_solo(df_temp, "Ret_spe") %>% mutate(role = "follower")
    
    df_tandem_ind <- bind_rows(df_tandem_ind)
    
  }
  
  df_pair <- df_pair %>%
    mutate(dis_ratio = follower_dis_total / leader_dis_total,
           tandem_prop = tandem_time / total_time)
  save(df_pair, df_solo, df_tandem_ind, file = "data_fmt/dis_comp.rda")  
}

# Distance ratio analysis ----
{
  load("data_fmt/dis_comp.rda")
  
  # tandem duration
  {
    species_level <- c("Ret_spe", "Cop_for", "Cop_ges", "Dia_sp", "Tem_rug")
    
    species_labels <- c(
      "Ret_spe"  = "R. speratus",
      "Cop_for"  = "C. formosanus",
      "Cop_ges"  = "C. gestroi",
      "Dia_sp"   = "D. indicum",
      "Tem_rug"  = "T. rugatulus"
    )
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
    
    ggsave("output/comp_tandem_time.pdf",  
           device = cairo_pdf, family = "Arial",
           width = 4, height = 3)
    ggsave("output/comp_tandem_time.png", 
           type = "cairo", 
           width = 4, height = 3, 
           dpi = 300)
  }
  
  # tandem main distance comp
  {
    species_color <- c("Cop_for" = "#003366", "Ret_spe" = "#E66100")
    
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
    ggsave("output/main_tandem_dis.pdf",  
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
    ggsave("output/main_solo_dis.pdf",  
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
    ggsave("output/tandem_ind_dis.pdf",  
           device = cairo_pdf, family = "Arial",
           width = 4, height = 2.5)
    ggsave("output/tandem_ind_dis.png",  
           width = 4, height = 2.5)
  }
  
  # stat
  {
    species_names <- c("Cop_for" = "C. formosanus", "Ret_spe" = "R. speratus")
    
    df_stat <- rbind(
      df_pair |> 
        mutate(type = "tandem") |>
        select(species, type, dis_ratio, study), 
      df_solo|> 
        mutate(type = "solo",
               study = "Mizumoto_2025_JRSI") |>
        select(species, type, dis_ratio, study)
    )
    
    # t_test
    {
      results <- df_stat %>%
        group_by(species, type) %>%
        summarize(
          test = list(t.test(dis_ratio, alternative = "less", mu = 1)), .groups = "drop"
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
                                         r$p.value)})
        )
      
      full_text_ttest <- c("## Distance comparison",
                           "### One-sample t-test",
                           "one-sample t-test to test if the distance ratio is smaller than 1\r\n", 
                           results |> pull(formatted))
    }
    
    # comp between species / type
    {
      r <- lmer(dis_ratio ~ species * type + (1|study), data = df_stat)
      r1 <- summary(r)
      r2 <- Anova(r)
      
      stats_text <- sprintf("LMM, %s: χ<sup>2</sup><sub>%d</sub> = %.3f, _P_ = %.3f;\r\n",
                            c("species", "type", "interaction"),
                            r2$Df[1:3], 
                            r2$Chisq[1:3], 
                            r2$`Pr(>Chisq)`[1:3])
      
      full_text_anova1 <- c("### LMM type II ANOVA comp between species / type\r\n", 
                            paste(deparse(formula(r)), "\r\n", collapse = ""),
                            stats_text)
    }
    
    # comp between sexes in solo
    {
      r <- lm(dis_ratio ~ species * sex, data = df_solo)
      r1 <- summary(r)
      r2 <- Anova(r)
      
      stats_text <- sprintf("LM, %s: χ<sup>2</sup><sub>%d</sub> = %.3f, _P_ = %.3f;\r\n",
                            c("species", "type", "interaction"),
                            r2$Df[1:3], 
                            r2$`F value`[1:3], 
                            r2$`Pr(>F)`[1:3])
      
      full_text_anova2 <- c("### LMM type II ANOVA comp between species / type\r\n", 
                            paste(deparse(formula(r)), "\r\n", collapse = ""),
                            stats_text)
    }
    
    # other tests
    {
      results <- df_tandem_ind %>%
        group_by(species, role) %>%
        summarize(
          test = list(t.test(dis_ratio, alternative = "less", mu = 1)), .groups = "drop"
        ) %>%
        mutate(
          formatted = pmap_chr(list(as.character(species), as.character(role), test), 
                               function(sp, ty, r) {
                                 sp_name <- species_names[[sp]]
                                 sprintf("%s, _%s_: _t_<sub>%d</sub> = %.2f, _P_ = %.3f\r\n", 
                                         tools::toTitleCase(ty), 
                                         sp_name, 
                                         r$parameter, 
                                         r$statistic, 
                                         r$p.value)})
        )
      
      r <- lm(dis_ratio ~ species * role, data = df_tandem_ind)
      r1 <- summary(r)
      r2 <- Anova(r)
      
      stats_text <- sprintf("LM, %s: χ<sup>2</sup><sub>%d</sub> = %.3f, _P_ = %.3f;\r\n",
                            c("species", "type", "interaction"),
                            r2$Df[1:3], 
                            r2$`F value`[1:3], 
                            r2$`Pr(>F)`[1:3])
      
      full_text_other <- c("## Between head and tail within leader and follower",
                           "## Distance comparison",
                           "### One-sample t-test",
                           "one-sample t-test to test if the distance ratio is smaller than 1\r\n", 
                           results |> pull(formatted),
                           "### LMM type II ANOVA comp between species / type\r\n", 
                            paste(deparse(formula(r)), "\r\n", collapse = ""),
                            stats_text)
    }
    
    full_text <- c(full_text_ttest, full_text_anova1, full_text_anova2, full_text_other)
    
    output_file <- "output/distance_comp_stat.md"
    writeLines(full_text, output_file)
  }
  
  load("data_fmt/dis_comp.rda")
  
  ggplot(df_pair %>% filter(!(species %in% c("Cop_for", "Ret_spe"))),
         aes(x = follower_dis_total / leader_dis_total)) +
    geom_histogram(
      aes(y = after_stat(ncount), fill = species),
      binwidth = 0.01,
      boundary = 0,
      color = "white",
      linewidth = 0.2,
      alpha = 0.8
    ) +
    facet_wrap(~species, ncol = 1, labeller = as_labeller(species_labels)) +
    scale_x_continuous(limits = c(0.75, 1.25), breaks = seq(0.8, 1.2, 0.1)) +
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
  ggsave("output/other_pair_dis.pdf",  
         device = cairo_pdf, family = "Arial",
         width = 4, height = 7.5)
}

