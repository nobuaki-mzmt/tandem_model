# packages
# data handle
library(arrow)
library(data.table)
library(tidyr)
library(tidyverse)
library(purrr)
library(dplyr)
library(broom)
library(stringr)
library(slider)

# stat
library(RTransferEntropy)
library(lme4)
library(car)
library(multcomp)
library(MASS)

# plot
library(ggplot2)
library(ggridges)
library(patchwork)
library(viridis)

# sim
library(pbapply)
library(progressr)
library(Rcpp)

# helper function
euclid <- function(x0, y0, x1, y1) sqrt((x0 - x1)^2 + (y0 - y1)^2)
wrap_angle <- function(x) {((x + pi) %% (2 * pi)) - pi}

species_level <- c("Ret_spe", "Cop_for", "Cop_ges", "Dia_sp", "Tem_rug")

species_labels <- c(
  "Ret_spe"  = "R. speratus",
  "Cop_for"  = "C. formosanus",
  "Cop_ges"  = "C. gestroi",
  "Dia_sp"   = "D. indicum",
  "Tem_rug"  = "T. rugatulus"
)

species_color <- c("Cop_for" = "#003366", "Ret_spe" = "#E66100")

species_labels <- c(
  "Ret_spe"  = "R. speratus",
  "Cop_for"  = "C. formosanus"
)

all_label <- c(species_labels, tandem = "tandem", solo = "solo")


# freq use data
# Helper Functions ----
scale_BL <- function(df_tra, df_ind){
  df_ind_scaled <- df_ind %>% mutate(meanBL = (bodyLength0 + bodyLength1) / 2) %>%
    dplyr::select(name, meanBL)
  
  df_tra %>% left_join(df_ind_scaled, by = "name") %>%
    mutate( across(c(x0, x1, y0, y1), ~ .x / meanBL)) %>%
    dplyr::select(name, time, x0, y0, x1, y1)
}
# data preparation
data_prep <- function(){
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
  return(df)
}
