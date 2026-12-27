norm2 <- function(x,y) sqrt(x*x+y*y)
wrap <- function(a) atan2(sin(a),cos(a))
rows <- function(z) do.call(rbind,unname(z))
prior <- function(x) c(FALSE,head(x,-1))
write_table <- function(df_value,name) write.csv(df_value,file.path(dest,paste0(name,".csv")),row.names=FALSE)
study_files <- function(repo) {
  files <- list.files(file.path(repo,"data_fmt","stan_traj"),pattern="(SciAd_2019|etal-2021_PRSB|2025-JRSI_).*[.]rda$",full.names=TRUE)
  files <- files[!grepl("_(leader|follower)[.]rda$",files)]
  stopifnot(length(files)==7)
  files
}
read_study <- function(path,fun) {
  load(path)
  df_ind <- subset(as.data.frame(df_ind),species %in% c("Cop_for","Ret_spe"))
  df_tra <- subset(as.data.frame(df_tra),name %in% df_ind$name)
  stopifnot(!anyDuplicated(df_ind$name),setequal(df_ind$name,df_tra$name))
  lapply(split(df_tra,df_tra$name,drop=TRUE),function(df_one) {
    df_one <- df_one[order(df_one$time),]
    df_meta <- df_ind[df_ind$name==df_one$name[1],]
    bl <- mean(c(df_meta$bodyLength0,df_meta$bodyLength1))
    stopifnot(all(c(df_meta$bodyLength0,df_meta$bodyLength1)>0),is.finite(bl),all(abs(diff(df_one$time)-0.2)<1e-6))
    df_path <- data.frame(time=df_one$time,x=df_one$x0/bl,y=df_one$y0/bl,u=df_one$x1/bl,v=df_one$y1/bl)
    stopifnot(all(is.finite(as.matrix(df_path))))
    solo <- grepl("_solo_",basename(path))
    id <- as.character(df_meta$name)
    method <- if(solo) "mean head-tip" else if(grepl("2019",path)) "species constant" else if(grepl("2021",path)) "distributed lengths" else "mean head-center-tip"
    correction <- switch(id,"172-170703-4"="interpolate follower at frame 111522","168-170518-1"="swap roles","none in formatter")
    df_info <- data.frame(id,species=as.character(df_meta$species),study=as.character(df_meta$study),context=if(solo) "solo" else "pair",file=basename(path),front_bl=df_meta$bodyLength0,rear_bl=df_meta$bodyLength1,bl,method,correction,frames=nrow(df_path),start_s=min(df_path$time),end_s=max(df_path$time),span_s=diff(range(df_path$time)),sample_duration_s=nrow(df_path)*0.2)
    fun(df_path,df_info)
  })
}
masks <- function(df_path,solo,dt=0.2,warm=2,restart=FALSE) {
  valid <- solo | with(df_path,norm2(x-u,y-v)<2)
  start <- valid & !prior(valid)
  age <- seq_along(valid)-cummax(ifelse(start,seq_along(valid),0L))
  keep <- valid & age>=round(warm/dt)
  reset <- seq_along(valid)==1L | (restart & start)
  list(valid=valid,bout=cumsum(start)*valid,keep=keep,use=keep & prior(keep),reset=reset)
}
compile_grid <- function() {
  dll <- tempfile(fileext=.Platform$dynlib.ext)
  compiler <- Sys.getenv("CXX","g++")
  if(file.exists(compiler)) Sys.setenv(PATH=paste(dirname(compiler),Sys.getenv("PATH"),sep=.Platform$path.sep))
  flags <- if(.Platform$OS.type=="windows") "-static" else "-fPIC"
  stopifnot(system2(compiler,c("-std=c++17","-O3","-shared",flags,"-o",shQuote(dll),"grid.cpp"))==0)
  dyn.load(dll)
}
grid_scores <- function(df_path,m,dt) {
  stopifnot(any(m$use),length(m$keep)==nrow(df_path),length(m$reset)==nrow(df_path),m$reset[1])
  a <- .C("score_grid",as.integer(nrow(df_path)),as.double(df_path$x),as.double(df_path$y),as.double(df_path$u),as.double(df_path$v),as.integer(m$keep),as.integer(m$reset),as.double(dt),out=double(606))$out
  stopifnot(all(is.finite(a)),max(abs(a[c(101,102,203)]-a[101]))<1e-8)
  array(a,c(101,3,2),dimnames=list(NULL,c("filter","delay","link"),c("position","vector")))
}
scenarios <- c("primary","reset","all_intervals","half_rate","later_bouts")
process_track <- function(df_path,df_info) {
  solo <- df_info$context=="solo"
  m <- masks(df_path,solo)
  df_info$fraction <- mean(m$valid)
  df_info$bouts <- max(m$bout)
  df_info$scored <- sum(m$keep)
  df_info$intervals <- sum(m$use)
  df_info$strict <- solo | df_info$fraction>0.75
  grids <- lapply(scenarios,function(s) {
    dt <- if(s=="half_rate") 0.4 else 0.2
    df_part <- if(dt==0.4) df_path[seq(1,nrow(df_path),2),] else df_path
    mask <- masks(df_part,solo,dt,if(s=="all_intervals") 0 else 2,s=="reset")
    if(s=="later_bouts" && !solo) {
      mask$keep <- mask$keep & mask$bout>1
      mask$use <- mask$keep & prior(mask$keep)
    }
    if(!any(mask$use)) return(NULL)
    grid_scores(df_part,mask,dt)
  })
  names(grids) <- scenarios
  list(info=df_info,grids=grids)
}
