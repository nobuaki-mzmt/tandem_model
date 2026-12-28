check_empirical <- function(folder = "output/empirical") {
  result <- function(file) read.csv(file.path(folder, paste0(file, ".csv")))
  reference <- function(file) read.csv(file.path("repro/verified", paste0(file, ".csv")))
  group <- function(sp, context) paste(sp, sub("pair", "tandem", context), sep = " | ")
  check <- function(x, y, tol = 1e-10) stopifnot(length(x) == length(y), length(x) > 0, all(abs(x - y) < tol))

  df_ref <- reference("turns")
  df_pair <- result("pair_distances")
  df_pause <- result("pause_counts")
  df_turn <- result("turn_angles")
  stopifnot(nrow(df_pair) == 77, nrow(df_ref) == 137, all(df_ref$cutoff == 0.20))
  stopifnot(setequal(df_pair$name, df_ref$id[df_ref$context == "pair"]))
  check(df_pair$dis_ratio, df_ref$ratio[match(df_pair$name, df_ref$id)])
  i <- match(df_ref$id, df_pause$name)
  j <- match(df_ref$id, df_turn$name)
  check(df_pause$n_total[i], df_ref$intervals)
  check(df_pause$contrast[i], df_ref$contrast)
  check(df_turn$ante_direction_change[j], df_ref$front_turn_rad)
  check(df_turn$post_direction_change[j], df_ref$rear_turn_rad)
  check(df_turn$mean_angle_diff[j], df_ref$turn_ratio)

  df_axis <- result("axis_rotation")
  df_angles <- subset(reference("angles"), eligible)
  states <- c(FF = "both_moving", FT = "front_only", TF = "rear_only", TT = "both_low")
  k <- match(paste(df_axis$name, states[df_axis$state]), paste(df_angles$id, df_angles$state))
  stopifnot(identical(sort(k), seq_len(nrow(df_angles))))
  check(df_axis$mean_p_to_a_angle_change_rad, df_angles$rotation_rad[k])
  df_fit <- result("angle_anova")
  df_lmm <- reference("angle_lmm")
  check(df_fit$Chisq, df_lmm$chisq[match(df_fit$group, group(df_lmm$species, df_lmm$context))], 1e-5)

  df_sign <- result("pause_sign_test")
  df_counts <- reference("pause_sign_test")
  i <- match(group(df_sign$species, df_sign$type), group(df_counts$species, df_counts$context))
  for (key in c("positive", "negative", "ties")) check(df_sign[[key]], df_counts[[key]][i])
  check(log(df_sign$p), log(df_counts$p[i]))
  df_t <- result("pause_asymmetry_ttest")
  df_tests <- subset(reference("paired_tests"), window == "all" & metric == "contrast")
  j <- match(group(df_t$species, df_t$type), group(df_tests$species, df_tests$context))
  check(df_t$statistic, df_tests$t[j])
  check(log(df_t$p.value), log(df_tests$p[j]))
  for (species in c("Tem_rug", "Dia_sp")) {
    suffix <- if (species == "Tem_rug") "Valentini_eLife_2020" else "Mizumoto_iScience_2023"
    load(sprintf("data_fmt/stan_traj/stan_trajectory_%s_%s.rda", suffix, species))
    ratios <- vapply(split(as.data.frame(df_tra), df_tra$name), function(d) {
      d <- d[order(d$time), ]
      i <- match(d$name[1], df_ind$name)
      valid <- with(d, sqrt((x0 - x1)^2 + (y0 - y1)^2)) < df_ind$bodyLength0[i] + df_ind$bodyLength1[i]
      keep <- head(valid, -1) & tail(valid, -1) & abs(diff(d$time) - 0.2) < 1e-6
      path <- function(x, y) sum(sqrt(diff(x)^2 + diff(y)^2)[keep])
      with(d, path(x1, y1) / path(x0, y0))
    }, numeric(1))
    ant <- result("discomp_ant_ttest")
    check(ant$t_stat[ant$species == species], t.test(ratios, mu = 1)$statistic)
  }
  message("PASS: both ant distance tests use consecutive eligible endpoints")
  message("PASS: distances, turns, rotations and pause tests for 60 solos and 77 pairs")
}

check_empirical()
