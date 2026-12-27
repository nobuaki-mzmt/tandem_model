source("source.R")
source("interaction_analysis.R")
source("model_fit.R")
args <- commandArgs(TRUE)
repo <- args[1]
dest <- args[2]
compile_grid()
df_meta <- subset(read.csv(file.path(dest,"recordings.csv")),grepl("2025",study))

turns <- function(df_path,id,sp,width=1) {
  m <- masks(df_path,FALSE)
  n <- nrow(df_path)
  centers <- 6:(n-5)
  centers <- centers[m$bout[centers-5]>0 & m$bout[centers-5]==m$bout[centers+5]]
  x <- df_path$x
  y <- df_path$y
  j <- centers
  before <- atan2(y[j]-y[j-2],x[j]-x[j-2])
  after <- atan2(y[j+2]-y[j],x[j+2]-x[j])
  angle <- wrap(after-before)
  moving <- norm2(x[j]-x[j-2],y[j]-y[j-2])>=0.2 & norm2(x[j+2]-x[j],y[j+2]-y[j])>=0.2
  output <- list()
  for(kind in c("turn","straight")) {
    candidates <- which(moving & if(kind=="turn") abs(angle)>=pi/4 else abs(angle)<=pi/18)
    if(kind=="turn") candidates <- candidates[order(-abs(angle[candidates]))]
    chosen <- integer()
    blocked <- logical(n)
    for(k in candidates) if(!blocked[j[k]]) {
      chosen <- c(chosen,k)
      blocked[max(1,j[k]-10):min(n,j[k]+10)] <- TRUE
    }
    if(!length(chosen)) next
    for(part in c("female_center","female_tip","male_head","male_center")) {
      cols <- switch(part,female_center=c("x","y"),female_tip=c("tx","ty"),male_head=c("hx","hy"),male_center=c("u","v"))
      a <- df_path[[cols[1]]]
      b <- df_path[[cols[2]]]
      for(offset in -4:3) {
        i <- j[chosen]+offset
        h <- i+width
        dx <- a[h]-a[i]
        dy <- b[h]-b[i]
        da <- wrap(atan2(dy,dx)-before[chosen])
        sign_turn <- if(kind=="turn") sign(angle[chosen]) else 1
        length_bl <- norm2(dx,dy)
        output[[length(output)+1]] <- data.frame(id,species=sp,kind,part,width_s=width*0.2,mid_s=(offset+width/2)*0.2,n=length(chosen),step_bl=mean(length_bl),lateral_bl=mean(length_bl*sin(da)*sign_turn),forward_bl=mean(length_bl*cos(da)),heading_deg=atan2(mean(sin(da)*sign_turn*length_bl),mean(cos(da)*length_bl))*180/pi)
      }
    }
  }
  rows(output)
}
tracks <- list()
profiles <- list()
paths <- list()
for(sp in unique(df_meta$species)) for(ctx in c("pair","solo")) {
  solo <- ctx=="solo"
  input <- if(solo) file.path(repo,"data_raw/solo",paste0(sp,"_df.feather")) else file.path(repo,"data_raw/Mizumoto-Reiter-2025",paste0("pos_",sp,"_df.feather"))
  parts <- if(solo) c("Head","Tip") else c("fBody","mBody","fTip","mHead")
  fields <- c("video","frame",as.vector(t(outer(parts,c("_x","_y"),paste0))))
  df_raw <- as.data.frame(arrow::read_feather(input,col_select=tidyselect::all_of(fields)))[fields]
  df_raw <- df_raw[df_raw$frame%%3==0,]
  names(df_raw) <- c("id","frame","x","y","u","v",if(!solo) c("tx","ty","hx","hy"))
  for(id in unique(df_raw$id)) {
    df_info <- df_meta[df_meta$id==id,]
    df_path <- df_raw[df_raw$id==id,]
    df_path <- df_path[order(df_path$frame),]
    stopifnot(nrow(df_info)==1,all(diff(df_path$frame)==3),all(is.finite(as.matrix(df_path[-1]))))
    df_path[-(1:2)] <- df_path[-(1:2)]/df_info$bl
    df_part <- df_path[df_path$frame%%6==0,]
    stopifnot(nrow(df_part)==df_info$frames)
    m <- masks(df_path,solo,0.1)
    m5 <- masks(df_part,solo)
    g10 <- grid_scores(df_path,m,0.1)
    g5 <- grid_scores(df_part,m5,0.2)
    tracks[[id]] <- list(info=df_info,grids=list(hz10=g10,hz5=g5))
    paths[[id]] <- df_path[c("x","y","u","v")]
    if(!solo) profiles[[id]] <- rbind(turns(df_part,id,sp),turns(df_part,id,sp,2))
  }
  rm(df_raw)
  gc()
}
stopifnot(length(tracks)==90,length(profiles)==30)
df_profiles <- rows(profiles)
stopifnot(length(unique(df_profiles$id))==30)
write_table(df_profiles,"landmarks")
write_table(aggregate(cbind(step_bl,lateral_bl,forward_bl)~species+kind+part+width_s+mid_s,df_profiles,mean),"landmark_means")
df_rates <- rbind(compare_models(tracks,"hz5"),compare_models(tracks,"hz10"))
write_table(df_rates,"rates")
write_table(aggregate(cbind(pos,vector,cross)~species+context+model+scenario,df_rates,median),"rate_medians")
df_filter <- subset(df_rates,scenario=="hz5" & model=="filter")
df_fixed <- rows(lapply(names(paths),function(id) {
  df_path <- paths[[id]]
  df_one <- df_filter[df_filter$id==id,]
  m <- masks(df_path,df_one$context=="solo",0.1)
  w <- 1-sqrt(1-df_one$cross)
  z <- reconstruct(df_path$x,df_path$y,"filter",w,0.1)
  ex <- z$a-df_path$u
  ey <- z$b-df_path$v
  data.frame(id,lambda=w,pos=sqrt(mean((ex^2+ey^2)[m$keep])),vector=sqrt(mean((diff(ex)^2+diff(ey)^2)[m$use[-1]])))
}))
write_table(df_fixed,"matched_10hz")
df_gap <- rows(lapply(names(paths),function(id) {
  df_path <- paths[[id]]
  df_path <- df_path[seq(1,nrow(df_path),2),]
  df_one <- df_filter[df_filter$id==id,]
  m <- masks(df_path,df_one$context=="solo",warm=0)
  j <- 5:nrow(df_path)
  j <- j[m$bout[j]>0 & m$bout[j]==m$bout[j-4]]
  dx <- diff(df_path$x)
  dy <- diff(df_path$y)
  speed <- norm2(dx,dy)/0.2
  theta <- atan2(dy,dx)
  for(k in 2:3) j <- j[abs(wrap(theta[j-k]-theta[j-k-1]))<pi/18 & speed[j-k]>0 & speed[j-k-1]>0]
  s <- (speed[j-2]+speed[j-3]+speed[j-4])/3
  gap <- with(df_path,norm2(x-u,y-v))[j]
  df_bins <- data.frame(speed=s,gap=gap,bin=pmin(floor(s/0.5),12)*0.5)
  if(!nrow(df_bins)) return(NULL)
  df_out <- aggregate(cbind(speed,gap)~bin,df_bins,mean)
  df_out$n <- as.integer(table(df_bins$bin))
  data.frame(id,species=df_one$species,context=df_one$context,df_out)
}))
write_table(df_gap,"straight_spacing")
pdf(file.path(dest,"posture.pdf"),width=10,height=7,useDingbats=FALSE)
par(mfrow=c(2,2),mar=c(4,4,3,1),las=1)
colors <- c("#17385a","#4199be","#d78122","#a33336")
parts <- c("female_center","female_tip","male_head","male_center")
for(sp in c("Cop_for","Ret_spe")) for(kind_now in c("turn","straight")) {
  df_mean <- aggregate(lateral_bl~mid_s+part,subset(df_profiles,species==sp & kind==kind_now & width_s==0.2),mean)
  plot(range(df_mean$mid_s),range(df_mean$lateral_bl,0),type="n",main=paste(sp,kind_now),xlab="Time from event (s)",ylab="Lateral displacement (BL)")
  abline(h=0,v=0,col="grey80")
  for(i in seq_along(parts)) lines(lateral_bl~mid_s,subset(df_mean,part==parts[i]),col=colors[i],lwd=2,type="b",pch=i+14)
  if(kind_now=="turn") legend("topleft",gsub("_"," ",parts),col=colors,lwd=2,cex=0.7,bty="n")
}
for(sp in c("Cop_for","Ret_spe")) for(ctx in c("solo","pair")) {
  df_one <- subset(df_gap,species==sp & context==ctx & n>=5)
  plot(gap~speed,df_one,main=paste(sp,ctx),xlab="Preceding speed (BL/s)",ylab="Separation (BL)",pch=16,col=adjustcolor(colors[1],0.25))
  df_line <- aggregate(cbind(speed,gap)~bin,df_one,mean)
  lines(gap~speed,df_line,lwd=2,col=colors[4])
}
invisible(dev.off())
writeLines(capture.output(sessionInfo()),file.path(dest,"posture_session.txt"))
