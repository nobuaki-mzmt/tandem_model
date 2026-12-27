check_fit <- function(folder = "output/model_fit") {
  load(file.path(folder, "sim_model_fit.rda"))
  tracks <- readRDS("repro/full/grid.rds")$tracks
  observed <- read.csv("repro/verified/turns.csv")
  scores <- subset(read.csv("repro/verified/scores.csv"), scenario == "primary" & model == "filter")
  check <- function(x, y) stopifnot(length(x) == length(y), all(abs(x - y) < 1e-10))
  fits <- split(df_res, df_res$name)
  stopifnot(length(fits) == 137, setequal(names(fits), names(tracks)), setequal(names(fits), scores$id))
  for (id in names(fits)) {
    d <- fits[[id]]
    ref <- tracks[[id]]$grids$primary
    check(d$lambda, (0:100) / 100)
    check(d$RMSE, ref[, "filter", "position"])
    check(d$vector_RMSE, ref[, "filter", "vector"])
    check(d$dis_ratio[c(1, 101)], c(0, 1))
    check(d$ave_dis[101], 0)
    check(unique(d$empirical_dis_ratio), observed$ratio[match(id, observed$id)])
    s <- scores[scores$id == id, ]
    train <- subset(df_res, focal_species == s$species & name != id)
    best <- function(x) which.min(tapply(x$RMSE, x$lambda, mean))
    i <- best(train[train$type != d$type[1], ])
    j <- best(train[train$type == d$type[1], ])
    check(d$lambda[c(i, j)], c(s$cross, s$within))
    check(d$RMSE[c(i, j)], c(s$pos, s$pos_loo))
    check(d$vector_RMSE[c(i, j)], c(s$vector, s$vector_loo))
  }
  check(global_lambda, round(mean(vapply(fits, function(d) d$lambda[which.min(d$RMSE)], numeric(1))), 2))
  check(common_lambda, (which.min(tapply(df_res$RMSE, df_res$lambda, mean)) - 1) / 100)
  message("PASS: 137 recordings, 101 grid points, both transfer directions and within-context fits")
}

check_fit()
