library(arrow)

library(data.table)
library(tidyr)
library(tidyverse)
library(purrr)
library(dplyr)
library(broom)
library(stringr)
library(slider)

library(RTransferEntropy)
library(lme4)
library(car)
library(multcomp)

library(ggplot2)
library(ggridges)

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
