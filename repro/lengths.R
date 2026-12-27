length_table <- function(repo) {
  df_bl <- read.table(file.path(repo,"data_raw/ant-termite/body-length.txt"),header=TRUE)
  df_bl <- subset(df_bl,Species %in% c("coptotermes","reticulitermes"))
  parts <- do.call(rbind,strsplit(df_bl$TandemRun,"_",fixed=TRUE))
  df_bl$id <- paste(parts[,2],parts[,1],as.integer(parts[,3]),sep="-")
  df_bl$pair_bl <- df_bl$PixelPerAnt/df_bl$PixelPerMM
  stopifnot(all(table(df_bl$id)==2),length(unique(df_bl$id))==37)
  aggregate(pair_bl~id,df_bl,mean)
}
pair_scores <- function(df_path,df_info) {
  i <- match(df_info$id,df_pairs$id)
  stopifnot(!is.na(i))
  df_alt <- df_path
  df_alt[2:5] <- df_alt[2:5]*df_info$bl/df_pairs$pair_bl[i]
  m <- masks(df_alt,FALSE)
  m0 <- masks(df_path,FALSE)
  j <- m$use[-1]
  ratio <- with(df_alt,sum(norm2(diff(u),diff(v))[j])/sum(norm2(diff(x),diff(y))[j]))
  list(grid=grid_scores(df_alt,m,0.2),info=data.frame(id=df_info$id,original=df_info$bl,pair_bl=df_pairs$pair_bl[i],fraction=mean(m$valid),changed_frames=sum(m$valid!=m0$valid),ratio))
}
