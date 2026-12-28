# ============================================================
# 2_transfer_entropy.R
# Input:  data_fmt/stan_traj/
# Output: output/transfer_entropy/
# Notes:  effective transfer entropy within continuous bouts
# ============================================================

# data preparation ----
library(dplyr)
library(RTransferEntropy)
source("code/source.R")
out_dir <- "output/transfer_entropy"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

df_tra <- data_prep() |> as.data.frame() |> filter(tandem)
df_bouts <- df_tra |>
  group_by(name, focal_species, type, study, bout) |>
  summarise(start = min(time), end = max(time), steps = n() - 1L, .groups = "drop") |>
  mutate(duration = end - start, eligible = steps > 3000L)
stopifnot(all(abs(df_bouts$duration - 0.2 * df_bouts$steps) < 1e-6))
df_events <- df_bouts |> filter(eligible) |> arrange(name, bout)
df_tandem <- df_tra |> inner_join(mutate(df_events, event = row_number()) |> dplyr::select(name, bout, event),
                                 by = c("name", "bout"))
events <- split(df_tandem, df_tandem$event)
stopifnot(length(events) == nrow(df_events), all(vapply(events, nrow, integer(1)) == df_events$steps + 1L))

# movement variables ----
series <- function(x, y, variable) {
  step <- sqrt(diff(x)^2 + diff(y)^2)
  if (variable == "heading") {
    angle <- atan2(-diff(y), diff(x)) %% (2 * pi)
    return(ifelse(step < pause_cutoff, 0, 1 + floor(angle / (pi / 2)) %% 4))
  }
  if (variable == "turn") {
    moving <- step >= pause_cutoff
    cross <- diff(x)[-length(step)] * diff(y)[-1] - diff(y)[-length(step)] * diff(x)[-1]
    valid <- head(moving, -1) & tail(moving, -1)
    stopifnot(!any(valid & cross == 0))
    return(ifelse(valid, ifelse(cross > 0, 1, 2), 0))
  }
  switch(variable,
         x = x, y = y, step = step, pause = as.numeric(step < pause_cutoff),
         stop("Unknown variable"))
}

# effective transfer entropy ----
variables <- c("x", "y", "step", "pause", "heading", "turn")
histories <- 1L
calc_te <- function(i, variable, history) {
  d <- events[[i]]
  a <- series(d$x0, d$y0, variable)
  p <- series(d$x1, d$y1, variable)
  stopifnot(all(is.finite(a)), all(is.finite(p)), all(abs(diff(d$time) - 0.2) < 1e-6))
  seed <- 261226L + 100000L * history + 1000L * match(variable, variables) + i
  limits <- switch(variable, pause = 0.5, heading = seq(0.5, 3.5, 1), turn = c(0.5, 1.5), NULL)
  encoding <- if (is.null(limits)) "quantiles" else "limits"
  if (!is.null(limits)) {
    limits <- limits[limits > min(a, p) & limits < max(a, p)]
    if (!length(limits)) stop("No variation in either series")
  }
  te <- transfer_entropy(a, p, lx = history, ly = history, entropy = "Shannon",
                         type = encoding, limits = limits, quantiles = c(5, 95),
                         shuffles = 100, nboot = 0, seed = seed, quiet = TRUE, na.rm = FALSE)
  data.frame(df_events[i, ], variable, history, seed, observations = length(a),
             ante_post = te$coef["X->Y", "ete"], post_ante = te$coef["Y->X", "ete"])
}

run_variable <- function(variable, history) {
  message(variable, " history ", history)
  result <- bind_rows(lapply(seq_along(events), calc_te, variable = variable, history = history)) |>
    mutate(net = ante_post - post_ante)
  stopifnot(all(is.finite(result$net)))
  write.csv(result, file.path(out_dir, paste0(variable, "_history_", history, ".csv")), row.names = FALSE)
  result
}

selected <- getOption("tandem.variables", variables)
stopifnot(all(selected %in% variables), !anyDuplicated(selected))
df_te <- bind_rows(lapply(histories, function(h) bind_rows(lapply(selected, run_variable, history = h))))

# one value per recording ----
summarize_te <- function(df_te) {
  df_recordings <- df_te |>
    group_by(focal_species, type, study, name, variable, history) |>
    summarise(bouts = n(), across(c(ante_post, post_ante, net), mean), .groups = "drop")
  df_tests <- df_recordings |>
    group_by(focal_species, type, variable, history) |>
    reframe(n = n(), positive = sum(net > 0), negative = sum(net < 0), ties = sum(net == 0),
            broom::tidy(t.test(net, mu = 0, alternative = "two.sided"))) |>
    group_by(history) |>
    mutate(p_holm = p.adjust(p.value, method = "holm")) |>
    ungroup()
  write.csv(df_bouts, file.path(out_dir, "bouts.csv"), row.names = FALSE)
  write.csv(df_te, file.path(out_dir, "events.csv"), row.names = FALSE)
  write.csv(df_recordings, file.path(out_dir, "recordings.csv"), row.names = FALSE)
  write.csv(df_tests, file.path(out_dir, "tests.csv"), row.names = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(out_dir, "session.txt"))

  # Fig. 2E ----
  if (1L %in% df_te$history) {
    labels <- c(x = "X position", y = "Y position", heading = "Heading / low motion",
                turn = "Turn / low motion", step = "Step length", pause = "Low motion")
    counts <- df_recordings |> filter(history == 1) |> distinct(focal_species, type, name) |>
      count(focal_species, type)
    p <- ggplot2::ggplot(filter(df_recordings, history == 1), ggplot2::aes(x = net, y = variable)) +
      ggplot2::geom_vline(xintercept = 0, linetype = 2) +
      ggplot2::geom_point(position = ggplot2::position_jitter(width = 0, height = 0.12, seed = 261226),
                          alpha = 0.32, size = 1) +
      ggplot2::geom_segment(data = filter(df_tests, history == 1),
                            ggplot2::aes(x = conf.low, xend = conf.high, yend = variable),
                            colour = "#00695c", linewidth = 0.8) +
      ggplot2::geom_point(data = filter(df_tests, history == 1), ggplot2::aes(x = estimate),
                          colour = "#00695c", size = 2) +
      ggplot2::geom_text(data = counts, ggplot2::aes(x = Inf, y = Inf, label = paste0("n = ", n)),
                         hjust = 1.1, vjust = 1.2, size = 3) +
      ggplot2::scale_y_discrete(limits = rev(names(labels)), labels = labels,
                                expand = ggplot2::expansion(add = c(0.5, 1.1))) +
      ggplot2::facet_grid(focal_species ~ type, labeller = ggplot2::as_labeller(all_label)) +
      ggplot2::labs(x = "Net effective TE (bits per step)", y = NULL) +
      ggplot2::theme_bw(base_size = 10)
    ggplot2::ggsave(file.path(out_dir, "transfer_entropy.pdf"), plot = p,
                    device = grDevices::cairo_pdf, width = 7.5, height = 4.5)
  }
}
if (setequal(selected, variables)) summarize_te(df_te)
