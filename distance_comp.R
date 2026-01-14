
library(dplyr)
library(purrr)

library(ggplot2)


data_summarize <- function(df_tra, df_ind, tandem_thresh = 2){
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
        select(name, meanBL, species, study),
      by = "name"
    ) %>%
    mutate(dis_scaled = dis / meanBL)
  
  df_sum <- df_tra_scaled %>% 
    group_by(name) %>%
    mutate(
      total_time = max(time),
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


# data formating
classify_species <- function(name) {
  case_when(str_detect(name, "CF_|Cf_") ~ "Cop_for",
            str_detect(name, "CG_|Cg_") ~ "Cop_ges",
            str_detect(name, "Rs_") ~ "Ret_spe",
            TRUE ~ "others")
}

df_sum_list <- list()


## Data summarized in Mizumoto et al 2024 Behav Ecol
file_place <- "data_raw/Florida/data_fmt/"
# I do not use the data from Mizumoto et al 2024 BehavEcol as I do not distinguish leader and follower

# data from Mizumoto et al 2021 PRSB 
load(paste0(file_place, "data_trajectory_Mizumoto-etal-2021_PRSB.rda"))
df_ind <- df_ind %>% mutate(
  species = classify_species(name),
  study = "Mizumoto_PRSB_2021"
)
df_sum_list[[length(df_sum_list) + 1]] <- 
  data_summarize(df_tra, df_ind, tandem_thresh = 2)

# data from Mizumoto et al 2020 JAE
load(paste0(file_place, "data_trajectory_Mizumoto-etal-2020_JAE.rda"))
df_ind <- df_ind %>% mutate(
  species = classify_species(name),
  study = "Mizumoto_JAE_2020"
)
df_sum_list[[length(df_sum_list) + 1]] <- 
  data_summarize(df_tra, df_ind, tandem_thresh = 2)

## Data summarized at Mizumoto et al 2023 iScience
bodylength = c(10.54032, 2.34, 8.89, 5.5)
names(bodylength) = c("Dia_sp", "Tem_rut", "Cop_for", "Ret_spe")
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
  data_summarize(df_tra, df_ind, tandem_thresh = 2)
}

load("data_raw/ant-termite/coptotermes.RData")
df_sum_list[[length(df_sum_list) + 1]] <- run_dataset(df, "Cop_for", "Mizumoto_SciAd_2019")

load("data_raw/ant-termite/reticulitermes.RData")
df_sum_list[[length(df_sum_list) + 1]] <- run_dataset(df, "Ret_spe", "Mizumoto_SciAd_2019")

load("data_raw/ant-termite/temnothorax.RData")
df_sum_list[[length(df_sum_list) + 1]] <- run_dataset(df, "Tem_rut", "Valentini_eLife_2020")

load("data_raw/ant-termite/diacamma.rda")
df_sum_list[[length(df_sum_list) + 1]] <- run_dataset(df, "Dia_sp", "Mizumoto_iScience_2023")

# Data from Mizumoto and Reiter 2025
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
  data_summarize(df_tra, df_ind, tandem_thresh = 2)

df <- arrow::read_feather("data_raw/Mizumoto-Reiter-2025/pos_Ret_spe_df.feather")
df_tra <- make_df_tra(df)
df_ind <- make_df_ind(df, "Cop_for", "Mizumoto_2025_JRSI")
df_sum_list[[length(df_sum_list) + 1]] <- 
  data_summarize(df_tra, df_ind, tandem_thresh = 2)


## Mizumoto and Bourguignon 2022 Ecol Entomol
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
  select(name, bodyLength0, bodyLength1, species, study)

df_sum_list[[length(df_sum_list) + 1]] <- 
  data_summarize(df_tra, df_ind, tandem_thresh = 2)

## not use the species who shows both male leader and female leader: Glypto and Hodotermopsis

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
  df_sum <- data_summarize(df_tra, df_ind, tandem_thresh = 2)
  df_sum_all <- rbind(df_sum, df_sum_all)
}

## plot
df_sum_all <- bind_rows(df_sum_list)

ggplot(df_sum_all, aes(fill = species, x = total_time)) +
  geom_histogram() +
  facet_wrap(~species)

ggplot(df_sum_all, aes(x = species, y = tandem_time/total_time)) +
  geom_point() 

#ggplot(subset(df_sum_all, tandem_time/total_time > 0.5),
ggplot(df_sum_all, 
       aes(follower_dis_total / leader_dis_total)) +
  geom_histogram(
    aes(y = after_stat(ncount)),
    binwidth = 0.01,
    boundary = 0) +
  scale_x_continuous(limits = c(0.85, 1.15)) +
  #scale_x_continuous(limits = c(0.75, 1.25)) +
  #scale_x_continuous(limits = c(0.5, 1.5)) +
  geom_vline(xintercept = 1, col = "red", alpha = .6) + 
  theme_minimal()+
  theme(aspect.ratio = 3/5) +
  labs(x = "Follower dis / Leader dis",
       y = "ncount",
       title = "within 2 body length") + 
  facet_wrap(species~.)


ggplot(subset(df_sum_all, species == "Cop_for" | species == "Ret_spe"), 
       aes(follower_dis_total / leader_dis_total)) +
  geom_histogram(
    aes(y = after_stat(ncount)),
    binwidth = 0.01,
    boundary = 0) +
  #scale_x_continuous(limits = c(0.85, 1.15)) +
  scale_x_continuous(limits = c(0.75, 1.25)) +
  #scale_x_continuous(limits = c(0.5, 1.5)) +
  geom_vline(xintercept = 1, col = "red", alpha = .6) + 
  theme_minimal()+
  theme(aspect.ratio = 3/5) +
  labs(x = "Follower dis / Leader dis",
       y = "ncount",
       title = "within 2 body length") + 
  facet_wrap(species~., ncol = 1)

ggplot(subset(df_sum_all, species != "Cop_for" & species != "Ret_spe"), 
       aes(follower_dis_total / leader_dis_total)) +
  geom_histogram(
    aes(y = after_stat(ncount)),
    binwidth = 0.01,
    boundary = 0) +
  #scale_x_continuous(limits = c(0.85, 1.15)) +
  scale_x_continuous(limits = c(0.75, 1.25)) +
  #scale_x_continuous(limits = c(0.5, 1.5)) +
  geom_vline(xintercept = 1, col = "red", alpha = .6) + 
  theme_minimal()+
  theme(aspect.ratio = 3/5) +
  labs(x = "Follower dis / Leader dis",
       y = "ncount",
       title = "within 2 body length") + 
  facet_wrap(species~., ncol = 1)



ggplot(df_sum_all, 
       aes(y = tandem_time/total_time, x = follower_dis_total / leader_dis_total, col = species)) +
  geom_point()
  scale_x_continuous(limits = c(0.85, 1.15)) +
  #scale_x_continuous(limits = c(0.75, 1.25)) +
  #scale_x_continuous(limits = c(0.5, 1.5)) +
  geom_vline(xintercept = 1, col = "red", alpha = .6) + 
  theme_minimal()+
  theme(aspect.ratio = 3/5) +
  labs(x = "Follower dis / Leader dis",
       y = "ncount",
       title = "within 2 body length") + 
  facet_wrap(species~.)


df_sum <- data_summarize(df_tra, df_ind)

load(paste0(file_place, "data_trajectory.rda"))
library(stringr)
df_ind <- df_ind %>% filter(!str_detect(name, "FF|MM"))
df_tra <- df_tra %>% filter(!str_detect(name, "FF|MM"))

df_sum <- data_summarize(df_tra, df_ind)


ggplot(df_sum, aes(follower_dis_total / leader_dis_total)) +
  geom_histogram(
                 aes(y = after_stat(ncount)),
                 binwidth = 0.01,
                 boundary = 0) +
  scale_x_continuous(limits = c(0,2)) +
  geom_vline(xintercept = 1)

ggplot(df_sum, aes(log(fol_dis_total / lea_dis_total))) +
  geom_histogram(
    aes(y = after_stat(density)),
    binwidth = 0.01,
    boundary = 0
  ) +
  geom_vline(xintercept = 0, linetype = "dashed")

ggplot(df_sum, aes(fol_dis_total / lea_dis_total)) +
  stat_ecdf() +
  scale_x_log10() +
  geom_vline(xintercept = 1, linetype = "dashed")
