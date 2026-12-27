source("source.R")
args <- commandArgs(TRUE)
repo <- args[1]
dest <- args[2]
verify_raw <- function(path,hz=5) {
  solo <- grepl("_solo_",basename(path))
  cop <- grepl("Cop_for",basename(path))
  sp <- if(cop) "Cop_for" else "Ret_spe"
  raw <- file.path(repo,"data_raw")
  if(grepl("2019",basename(path))) {
    input <- file.path(raw,"ant-termite",if(cop) "coptotermes.RData" else "reticulitermes.RData")
    env <- new.env()
    load(input,env)
    df_raw <- env$df
    rm(env)
    if(cop) {
      j <- which(df_raw$ID=="172-170703-4" & df_raw$Frame==111522)
      stopifnot(length(j)==1,all(df_raw$ID[j+c(-1,1)]==df_raw$ID[j]),all(df_raw$Frame[j+c(-1,1)]==111522+c(-1,1)))
      for(k in c("FollowerX","FollowerY")) df_raw[[k]][j] <- mean(df_raw[[k]][j+c(-1,1)])
    }
    df_raw <- as.data.frame(df_raw)[df_raw$Frame%%(30/hz)==0,]
    swap <- df_raw$ID=="168-170518-1"
    if(!cop) stopifnot(any(swap))
    df_new <- with(df_raw,data.frame(name=as.character(ID),time=Frame/30,x0=ifelse(swap,FollowerX,LeaderX),y0=ifelse(swap,FollowerY,LeaderY),x1=ifelse(swap,LeaderX,FollowerX),y1=ifelse(swap,LeaderY,FollowerY)))
    bl <- if(cop) 8.89 else 5.5
    df_lengths <- data.frame(name=unique(df_new$name),bodyLength0=bl,bodyLength1=bl)
  } else if(grepl("2021",basename(path))) {
    input <- file.path(raw,"Florida/data_fmt/data_trajectory_Mizumoto-etal-2021_PRSB.rda")
    load(input)
    df_new <- as.data.frame(df_tra)
    df_lengths <- as.data.frame(df_ind)
  } else {
    input <- if(solo) file.path(raw,"solo",paste0(sp,"_df.feather")) else file.path(raw,"Mizumoto-Reiter-2025",paste0("pos_",sp,"_df.feather"))
    parts <- if(solo) c("Head","Tip") else c("fHead","fBody","fTip","mHead","mBody","mTip")
    fields <- c("video","frame",as.vector(outer(parts,c("_x","_y"),paste0)))
    df_raw <- as.data.frame(arrow::read_feather(input,col_select=tidyselect::all_of(fields)))
    if(!solo) {
      f <- with(df_raw,norm2(fHead_x-fBody_x,fHead_y-fBody_y)+norm2(fBody_x-fTip_x,fBody_y-fTip_y))
      m <- with(df_raw,norm2(mHead_x-mBody_x,mHead_y-mBody_y)+norm2(mBody_x-mTip_x,mBody_y-mTip_y))
      df_lengths <- aggregate(list(bodyLength0=f,bodyLength1=m),list(name=df_raw$video),mean,na.rm=TRUE)
    }
    df_raw <- df_raw[df_raw$frame%%(30/hz)==0,]
    if(solo) {
      df_new <- with(df_raw,data.frame(name=video,time=frame/30,x0=Head_x,y0=Head_y,x1=Tip_x,y1=Tip_y))
      bl <- with(df_new,norm2(x0-x1,y0-y1))
      df_lengths <- aggregate(list(bodyLength0=bl,bodyLength1=bl),list(name=df_new$name),mean)
    } else df_new <- with(df_raw,data.frame(name=video,time=frame/30,x0=fBody_x,y0=fBody_y,x1=mBody_x,y1=mBody_y))
  }
  load(path)
  df_ind <- as.data.frame(df_ind)
  df_tra <- as.data.frame(df_tra)
  cols <- c("time","x0","y0","x1","y1")
  fields <- c("bodyLength0","bodyLength1")
  df_new <- df_new[order(df_new$name,df_new$time),]
  df_tra <- df_tra[order(df_tra$name,df_tra$time),]
  df_lengths <- df_lengths[match(df_ind$name,df_lengths$name),]
  stopifnot(identical(as.character(df_tra$name),as.character(df_new$name)),!anyNA(df_lengths$name))
  delta <- max(abs(as.matrix(df_tra[cols])-as.matrix(df_new[cols])))
  d_bl <- max(abs(as.matrix(df_ind[fields])-as.matrix(df_lengths[fields])))
  stopifnot(delta<1e-7,d_bl<1e-7)
  data.frame(file=basename(path),source=basename(input),md5=unname(tools::md5sum(input)),frames=nrow(df_new),max_coordinate_or_time_difference=delta,max_length_difference=d_bl)
}
files <- study_files(repo)
out <- list()
for(path in files) {
  message(basename(path))
  out[[basename(path)]] <- verify_raw(path)
  gc()
}
write_table(rows(out),"provenance")
