source("code/source.R")

df_test <- data.frame(name = "test", time = (0:24) / 5, x0 = 0, y0 = 0, x1 = 1, y1 = 0)
df_test$x1[13] <- 2
df_pair <- prepare_recording(df_test, FALSE)
stopifnot(identical(which(df_pair$scored), c(11:12, 24:25)), identical(which(df_pair$scored_interval), c(12L, 25L)))
stopifnot(!any(df_pair$interval[c(1, 13, 14)]), all(prepare_recording(df_test, TRUE)$tandem))
df_ind <- data.frame(name = "test", bodyLength0 = 1, bodyLength1 = 1)
fails <- function(expr) inherits(try(expr, silent = TRUE), "try-error")
stopifnot(fails(prepare_recording(rbind(df_test, transform(df_test, name = "other")), FALSE)))
stopifnot(fails(prepare_recording(df_test[-5, ], FALSE)), fails(scale_BL(df_test, rbind(df_ind, df_ind))))
stopifnot(fails(scale_BL(df_test, transform(df_ind, bodyLength0 = 0))), fails(scale_BL(df_test, transform(df_ind, name = "other"))))
stopifnot(fails(scale_BL(transform(df_test, x0 = Inf), df_ind)))

ref <- new.env()
sys.source("repro/source.R", envir = ref)
df_main <- data_prep()
df_meta <- read.csv("repro/verified/recordings.csv")
stopifnot(nrow(df_main) == 1221984, nrow(df_meta) == 137, setequal(df_main$name, df_meta$id))
groups <- split(seq_len(nrow(df_main)), df_main$name)
compare_recording <- function(df_path, df_info) {
  df_one <- df_main[groups[[df_info$id]], ]
  solo <- df_info$context == "solo"
  mask <- ref$masks(df_path, solo)
  stopifnot(all(df_one$type == if (solo) "solo" else "tandem"), all(df_one$focal_species == df_info$species), all(df_one$study == df_info$study))
  stopifnot(identical(df_one$time, df_path$time), identical(df_one$x0, df_path$x), identical(df_one$y0, df_path$y))
  stopifnot(identical(df_one$x1, df_path$u), identical(df_one$y1, df_path$v))
  stopifnot(identical(df_one$tandem, mask$valid), identical(df_one$bout, mask$bout), identical(df_one$interval, mask$valid & ref$prior(mask$valid)))
  stopifnot(identical(df_one$scored, mask$keep), identical(df_one$scored_interval, mask$use))
  stopifnot(sum(df_one$scored_interval) == df_meta$intervals[match(df_info$id, df_meta$id)])
  df_info$id
}
ids <- unlist(lapply(ref$study_files("."), ref$read_study, fun = compare_recording), use.names = FALSE)
stopifnot(identical(sort(ids), sort(df_meta$id)))
message("PASS: input validation, recording boundaries and all 137 trajectories")
