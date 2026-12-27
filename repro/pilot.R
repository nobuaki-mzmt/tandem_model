source("source.R")
args <- commandArgs(TRUE)
dest <- args[1]
df_old <- read.csv(file.path(args[2],"transfer_scores.csv"))
df_new <- subset(read.csv(file.path(dest,"scores.csv")),scenario=="pilot_window")
df_meta <- rows(lapply(study_files(args[3]),function(path) rows(read_study(path,function(df_path,df_info) {
  m <- masks(df_path,df_info$context=="solo",warm=2)
  data.frame(id=df_info$id,intervals=sum(m$use),scored=sum(m$keep))
}))))
i <- match(df_meta$id,df_old$id)
stopifnot(!anyNA(i),all(df_meta$intervals==df_old$intervals[i]),all(df_meta$scored==df_old$scored[i]))
df_check <- rows(lapply(c("delay","filter","link"),function(k) {
  z <- subset(df_new,model==k)
  j <- match(z$id,df_old$id)
  data.frame(model=k,n=nrow(z),max_cross=max(abs(z$pos-df_old[[paste0(k,"_cross")]][j])),max_loo=max(abs(z$pos_loo-df_old[[paste0(k,"_within")]][j])))
}))
print(df_check)
stopifnot(max(df_check$max_cross,df_check$max_loo)<1e-8)
write_table(df_check,"pilot_match")

