library(dplyr)
source("code/source.R")

read_objects <- function(path, required) {
  input <- new.env(parent = emptyenv())
  if (!all(required %in% load(path, envir = input))) stop("Missing objects in ", path)
  input
}

summarize_distances <- function(df_tra, df_ind, solo) {
  stopifnot(nrow(df_tra) > 0, setequal(df_tra$name, df_ind$name))
  df_scaled <- scale_BL(df_tra, df_ind)
  groups <- split(seq_len(nrow(df_tra)), df_tra$name)
  bind_rows(lapply(groups, function(i) {
    i <- i[order(df_tra$time[i])]
    df_one <- prepare_recording(df_scaled[i, ], solo)
    df_raw <- df_tra[i, ]
    df_meta <- df_ind[df_ind$name == df_one$name[1], ]
    use <- df_one$interval[-1]
    distance <- function(x, y) sum(sqrt(diff(x)^2 + diff(y)^2)[use])
    front <- distance(df_raw$x0, df_raw$y0)
    rear <- distance(df_raw$x1, df_raw$y1)
    if (solo) return(tibble(video = df_meta$name, head_dis_total = front, tip_dis_total = rear, species = df_meta$species, intervals = sum(use)))
    tibble(name = df_meta$name, leader_dis_total = front, follower_dis_total = rear,
           total_time = nrow(df_one) * 0.2, tandem_time = sum(df_one$tandem) * 0.2,
           species = df_meta$species, study = df_meta$study, dis_ratio = if (front > 0) rear / front else NA_real_,
           tandem_prop = mean(df_one$tandem), intervals = sum(use), strict = df_one$strict[1])
  }))
}

correct_2019 <- function(df_raw, species) {
  if (species == "Cop_for") {
    i <- which(df_raw$ID == "172-170703-4" & df_raw$Frame %in% 111521:111523)
    i <- i[order(df_raw$Frame[i])]
    stopifnot(length(i) == 3, all(df_raw$Frame[i] == 111521:111523))
    for (k in c("FollowerX", "FollowerY")) df_raw[[k]][i[2]] <- mean(df_raw[[k]][i[c(1, 3)]])
  }
  if (species == "Ret_spe") {
    i <- which(df_raw$ID == "168-170518-1")
    stopifnot(length(i) > 0)
    df_raw[i, c("LeaderX", "LeaderY", "FollowerX", "FollowerY")] <- df_raw[i, c("FollowerX", "FollowerY", "LeaderX", "LeaderY")]
  }
  df_raw
}

format_trajectories <- function(output, raw = "data_raw") {
  folder <- file.path(output, "stan_traj")
  if (file.exists(output) || !dir.create(folder, recursive = TRUE)) stop("Choose a new output directory")
  threads <- arrow::cpu_count()
  arrow::set_cpu_count(min(threads, 2L))
  on.exit(arrow::set_cpu_count(threads))
  manifest <- list()
  write_study <- function(df_tra, df_ind, label, input, solo = FALSE) {
    file <- paste0("stan_trajectory_", label, ".rda")
    path <- file.path(folder, file)
    df_summary <- summarize_distances(df_tra, df_ind, solo)
    save(df_tra, df_ind, file = path)
    manifest[[file]] <<- tibble(file, source = input, recordings = nrow(df_ind), frames = nrow(df_tra))
    df_summary
  }

  florida <- function(year, paper, label) {
    input <- paste0("Florida/data_fmt/data_trajectory_Mizumoto-etal-", year, "_", paper, ".rda")
    x <- read_objects(file.path(raw, input), c("df_tra", "df_ind"))
    df_tra <- x$df_tra
    df_ind <- x$df_ind
    df_ind$species <- unname(c(CF = "Cop_for", CG = "Cop_ges")[toupper(sub("_.*", "", df_ind$name))])
    stopifnot(!anyNA(df_ind$species))
    df_ind$study <- paste("Mizumoto", paper, year, sep = "_")
    if (year == 2020) {
      df_tra$name <- paste0(df_tra$name, "_JAE")
      df_ind$name <- paste0(df_ind$name, "_JAE")
    }
    write_study(df_tra, df_ind, label, input)
  }

  df_lengths <- read.table(file.path(raw, "ant-termite/body-length.txt"), header = TRUE)
  species_bl <- function(sp) {
    df_one <- subset(df_lengths, Species == sp)
    round(mean(df_one$PixelPerAnt / df_one$PixelPerMM), 2)
  }
  legacy_pair <- function(file, sp, study, bl) {
    input <- file.path("ant-termite", file)
    df_raw <- read_objects(file.path(raw, input), "df")$df
    if (study == "Mizumoto_SciAd_2019") df_raw <- correct_2019(df_raw, sp)
    df_tra <- df_raw |> filter(Frame %% 6 == 0) |>
      transmute(name = ID, time = Frame / 30, x0 = LeaderX, y0 = LeaderY, x1 = FollowerX, y1 = FollowerY)
    df_ind <- tibble(name = unique(df_tra$name), bodyLength0 = bl, bodyLength1 = bl, species = sp, study = study)
    write_study(df_tra, df_ind, paste(study, sp, sep = "_"), input)
  }

  posture <- function(df_raw, sp, input, role = NULL) {
    label <- if (is.null(role)) sp else paste(sp, role, sep = "_")
    df_tra <- df_raw |> filter(frame %% 6 == 0) |>
      transmute(name = video, time = frame / 30, x0 = Head_x, y0 = Head_y, x1 = Tip_x, y1 = Tip_y)
    df_ind <- df_tra |> group_by(name) |>
      summarise(bodyLength0 = mean(euclid(x0, y0, x1, y1)), bodyLength1 = bodyLength0, species = label, study = "Mizumoto_2025_JRSI")
    df_sum <- write_study(df_tra, df_ind, paste0("solo_Mizumoto-2025-JRSI_", label), input, TRUE)
    df_sum$species <- sp
    df_sum$role <- role
    df_sum
  }

  jrsi <- function(sp) {
    input <- paste0("Mizumoto-Reiter-2025/pos_", sp, "_df.feather")
    df_raw <- arrow::read_feather(file.path(raw, input))
    df_ind <- df_raw |> group_by(name = video) |>
      summarise(bodyLength0 = mean(euclid(fHead_x, fHead_y, fBody_x, fBody_y) + euclid(fBody_x, fBody_y, fTip_x, fTip_y), na.rm = TRUE),
                bodyLength1 = mean(euclid(mHead_x, mHead_y, mBody_x, mBody_y) + euclid(mBody_x, mBody_y, mTip_x, mTip_y), na.rm = TRUE),
                species = sp, study = "Mizumoto_2025_JRSI")
    df_tra <- df_raw |> filter(frame %% 6 == 0) |>
      transmute(name = video, time = frame / 30, x0 = fBody_x, y0 = fBody_y, x1 = mBody_x, y1 = mBody_y)
    df_pair <- write_study(df_tra, df_ind, paste0("Mizumoto-2025-JRSI_", sp), input)
    df_leader <- dplyr::select(df_raw, frame, video, Head_x = fHead_x, Head_y = fHead_y, Tip_x = fTip_x, Tip_y = fTip_y)
    df_follower <- dplyr::select(df_raw, frame, video, Head_x = mHead_x, Head_y = mHead_y, Tip_x = mTip_x, Tip_y = mTip_y)
    df_roles <- bind_rows(posture(df_leader, sp, input, "leader"), posture(df_follower, sp, input, "follower"))
    solo_input <- paste0("solo/", sp, "_df.feather")
    df_solo <- posture(arrow::read_feather(file.path(raw, solo_input)), sp, solo_input)
    list(pair = df_pair, solo = df_solo, roles = df_roles)
  }

  studies <- lapply(c("Cop_for", "Ret_spe"), jrsi)
  df_pair <- bind_rows(
    florida(2021, "PRSB", "Mizumoto-etal-2021_PRSB"),
    florida(2020, "JAE", "Mizumoto-JAE-2020_PRSB"),
    legacy_pair("coptotermes.RData", "Cop_for", "Mizumoto_SciAd_2019", species_bl("coptotermes")),
    legacy_pair("reticulitermes.RData", "Ret_spe", "Mizumoto_SciAd_2019", species_bl("reticulitermes")),
    legacy_pair("temnothorax.RData", "Tem_rug", "Valentini_eLife_2020", 2.34),
    legacy_pair("diacamma.rda", "Dia_sp", "Mizumoto_iScience_2023", 10.54032),
    lapply(studies, "[[", "pair")
  )
  df_solo <- bind_rows(lapply(studies, "[[", "solo"))
  df_tandem_ind <- bind_rows(lapply(studies, "[[", "roles"))
  stopifnot(!anyDuplicated(df_pair$name), !anyDuplicated(df_solo$video))
  save(df_pair, df_solo, df_tandem_ind, file = file.path(output, "dis_comp.rda"))
  df_files <- bind_rows(manifest)
  inputs <- unique(c(df_files$source, "ant-termite/body-length.txt"))
  df_inputs <- data.frame(source = inputs, md5 = unname(tools::md5sum(file.path(raw, inputs))))
  write.csv(df_inputs, file.path(output, "inputs.csv"), row.names = FALSE)
  write.csv(df_files, file.path(output, "files.csv"), row.names = FALSE)
  invisible(df_files)
}
