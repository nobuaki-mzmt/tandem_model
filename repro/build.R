source("source.R")
args <- commandArgs(TRUE)
repo <- args[1]
dest <- args[2]
stopifnot(dir.create(dest,recursive=TRUE))
files <- study_files(repo)
compile_grid()
source("lengths.R")
bl_file <- file.path(repo,"data_raw/ant-termite/body-length.txt")
df_pairs <- length_table(repo)
alt <- list()
tracks <- list()
for(path in files) {
  message(basename(path))
  tracks <- c(tracks,read_study(path,process_track))
  if(grepl("2019",basename(path))) alt <- c(alt,read_study(path,pair_scores))
  gc()
}
df_meta <- rows(lapply(tracks,"[[","info"))
stopifnot(!anyDuplicated(df_meta$id),length(tracks)==137,sum(df_meta$context=="solo")==60,sum(df_meta$context=="pair" & df_meta$strict)==71)
write_table(df_meta,"recordings")
df_alt <- rows(lapply(alt,"[[","info"))
stopifnot(setequal(df_alt$id,df_pairs$id))
for(i in seq_along(tracks)) {
  j <- match(df_meta$id[i],df_alt$id)
  tracks[[i]]$grids$pair_lengths <- if(is.na(j)) tracks[[i]]$grids$primary else alt[[j]]$grid
}
saveRDS(list(hashes=tools::md5sum(c(files,bl_file,"source.R","grid.cpp","build.R","lengths.R")),tracks=tracks,alt=df_alt),file.path(dest,"grid.rds"))
