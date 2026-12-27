source("code/format_trajectory.R")

df_path <- data.frame(name = "test", time = 10 + (0:4) / 5, x0 = 0:4, x1 = c(1, 2, 4, 4, 5), y0 = 0, y1 = 0)
df_meta <- data.frame(name = "test", bodyLength0 = 1, bodyLength1 = 1, species = "Cop_for", study = "test")
df_test <- summarize_distances(df_path[5:1, ], df_meta, FALSE)
stopifnot(df_test$intervals == 2, df_test$total_time == 1, df_test$tandem_prop == 0.8, df_test$leader_dis_total == 2, df_test$follower_dis_total == 2)
df_raw <- data.frame(ID = "172-170703-4", Frame = c(111523, 111521, 111522), FollowerX = c(7, 3, 99), FollowerY = c(6, 2, 99))
df_fixed <- correct_2019(df_raw, "Cop_for")
stopifnot(df_fixed$FollowerX[3] == 5, df_fixed$FollowerY[3] == 4, inherits(try(correct_2019(df_raw[-1, ], "Cop_for"), silent = TRUE), "try-error"))

check_format <- function(output = tempfile()) {
  threads <- arrow::cpu_count()
  df_files <- format_trajectories(output)
  stopifnot(threads == arrow::cpu_count(), nrow(df_files) == 14, setequal(df_files$file, list.files("data_fmt/stan_traj", pattern = "[.]rda$")))
  stopifnot(inherits(try(format_trajectories(output), silent = TRUE), "try-error"))
  for (file in df_files$file) {
    original <- read_objects(file.path("data_fmt/stan_traj", file), c("df_tra", "df_ind"))
    rebuilt <- read_objects(file.path(output, "stan_traj", file), c("df_tra", "df_ind"))
    stopifnot(identical(original$df_tra, rebuilt$df_tra), identical(original$df_ind, rebuilt$df_ind))
  }
  df_inputs <- read.csv(file.path(output, "inputs.csv"))
  df_sources <- read.csv("repro/verified/provenance.csv")
  stopifnot(all(df_sources$md5 == df_inputs$md5[match(df_sources$source, basename(df_inputs$source))]))
  x <- read_objects(file.path(output, "dis_comp.rda"), c("df_pair", "df_solo", "df_tandem_ind"))
  df_pair <- filter(x$df_pair, species %in% c("Cop_for", "Ret_spe"))
  stopifnot(nrow(x$df_pair) == 159, nrow(x$df_tandem_ind) == 60, nrow(df_pair) == 77, sum(df_pair$strict) == 71, nrow(x$df_solo) == 60)
  df_actual <- bind_rows(transmute(df_pair, id = name, intervals, ratio = dis_ratio),
                         transmute(x$df_solo, id = video, intervals, ratio = tip_dis_total / head_dis_total))
  df_ref <- filter(read.csv("repro/verified/empirical.csv"), window == "all", cutoff == 0.04)
  stopifnot(setequal(df_actual$id, df_ref$id), !anyDuplicated(df_actual$id))
  i <- match(df_actual$id, df_ref$id)
  stopifnot(all(df_actual$intervals == df_ref$intervals[i]), max(abs(df_actual$ratio - df_ref$ratio[i])) < 1e-12)
  message("PASS: 14 standardized files and 137 focal distance ratios and interval counts")
}

check_format()
