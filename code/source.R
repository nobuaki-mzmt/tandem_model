euclid <- function(x0, y0, x1, y1) sqrt((x0 - x1)^2 + (y0 - y1)^2)
wrap_angle <- function(x) ((x + pi) %% (2 * pi)) - pi

species_labels <- c(Ret_spe = "R. speratus", Cop_for = "C. formosanus", Cop_ges = "C. gestroi", Dia_sp = "D. indicum", Tem_rug = "T. rugatulus")
species_level <- names(species_labels)
pause_cutoff <- 0.20
species_color <- c(Cop_for = "#003366", Ret_spe = "#E66100")
all_label <- c(species_labels, tandem = "tandem", solo = "solo")

scale_BL <- function(df_tra, df_ind) {
  stopifnot(all(c("name", "bodyLength0", "bodyLength1") %in% names(df_ind)), !anyNA(df_ind$name), !anyDuplicated(df_ind$name))
  lengths <- c(df_ind$bodyLength0, df_ind$bodyLength1)
  stopifnot(all(is.finite(lengths)), all(lengths > 0))
  coords <- c("x0", "y0", "x1", "y1")
  df_tra <- as.data.frame(df_tra)[c("name", "time", coords)]
  i <- match(df_tra$name, df_ind$name)
  stopifnot(!anyNA(i), all(is.finite(df_tra$time)))
  bl <- (df_ind$bodyLength0[i] + df_ind$bodyLength1[i]) / 2
  df_tra[coords] <- lapply(df_tra[coords], function(x) x / bl)
  stopifnot(all(is.finite(as.matrix(df_tra[coords]))))
  df_tra
}

prepare_recording <- function(df_one, solo) {
  stopifnot(length(unique(df_one$name)) == 1L, length(solo) == 1L, !is.na(solo))
  df_one <- df_one[order(df_one$time), ]
  if (any(abs(diff(df_one$time) - 0.2) >= 1e-6)) stop("Expected 0.2 s intervals in ", df_one$name[1])
  valid <- solo | with(df_one, euclid(x0, y0, x1, y1) < 2)
  previous <- function(x) c(FALSE, head(x, -1))
  start <- valid & !previous(valid)
  df_one$tandem <- valid
  df_one$bout <- cumsum(start) * valid
  df_one$interval <- valid & previous(valid)
  df_one
}

read_trajectory <- function(path) {
  input <- new.env(parent = emptyenv())
  stopifnot(all(c("df_tra", "df_ind") %in% load(path, envir = input)))
  df_ind <- as.data.frame(input$df_ind)
  df_tra <- as.data.frame(input$df_tra)
  stopifnot(all(c("species", "study") %in% names(df_ind)), !anyNA(df_ind$species), !anyDuplicated(df_ind$name), setequal(df_ind$name, df_tra$name))
  df_ind <- df_ind[df_ind$species %in% c("Cop_for", "Ret_spe"), ]
  stopifnot(nrow(df_ind) > 0)
  df_tra <- scale_BL(df_tra[df_tra$name %in% df_ind$name, ], df_ind)
  solo <- startsWith(basename(path), "stan_trajectory_solo_")
  i <- match(df_tra$name, df_ind$name)
  df_tra$type <- if (solo) "solo" else "tandem"
  df_tra$focal_species <- df_ind$species[i]
  df_tra$study <- df_ind$study[i]
  groups <- split(seq_len(nrow(df_tra)), match(df_tra$name, unique(df_tra$name)))
  lapply(groups, function(idx) prepare_recording(df_tra[idx, ], solo))
}

data_prep <- function(folder = "data_fmt/stan_traj") {
  files <- c("Mizumoto_SciAd_2019_Cop_for", "Mizumoto-2025-JRSI_Cop_for", "Mizumoto-etal-2021_PRSB",
             "solo_Mizumoto-2025-JRSI_Cop_for", "Mizumoto_SciAd_2019_Ret_spe", "Mizumoto-2025-JRSI_Ret_spe",
             "solo_Mizumoto-2025-JRSI_Ret_spe")
  paths <- file.path(folder, paste0("stan_trajectory_", files, ".rda"))
  tracks <- do.call(c, lapply(paths, read_trajectory))
  ids <- vapply(tracks, function(df_one) as.character(df_one$name[1]), character(1))
  if (anyDuplicated(ids)) stop("Duplicate recording ID: ", ids[anyDuplicated(ids)])
  data.table::rbindlist(tracks)
}

# Export editable artwork without changing jitter or the analysis random stream.
save_panel <- function(filename, plot = ggplot2::last_plot(), width, height, ...) {
  svg_file <- paste0(tools::file_path_sans_ext(filename), ".svg")
  withr::with_preserve_seed(
    ggplot2::ggsave(svg_file, plot = plot, width = width, height = height,
                    device = svglite::svglite)
  )
  ggplot2::ggsave(filename, plot = plot, width = width, height = height, ...)
}
