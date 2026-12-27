reconstruct <- function(x,y,model,p,dt=0.2) {
  if(model=="filter") {
    smooth <- function(z) c(z[1],as.numeric(stats::filter(p*z[-1],1-p,method="recursive",init=z[1])))
    return(list(a=smooth(x),b=smooth(y)))
  }
  if(model=="delay") {
    d <- p/dt
    j <- pmax(1,seq_along(x)-floor(d))
    delay <- function(z) (1-d%%1)*z[j]+(d%%1)*z[pmax(1,j-1)]
    return(list(a=delay(x),b=delay(y)))
  }
  stopifnot(model=="link")
  a <- x
  b <- y
  for(i in 2:length(x)) {
    dx <- x[i]-a[i-1]
    dy <- y[i]-b[i-1]
    d <- sqrt(dx*dx+dy*dy)
    if(d==0) {
      dx <- 1
      dy <- 0
      d <- 1
    }
    a[i] <- x[i]-p*dx/d
    b[i] <- y[i]-p*dy/d
  }
  list(a=a,b=b)
}
motion <- function(df_path,df_info,df_fit) {
  x <- df_path$x
  y <- df_path$y
  u <- df_path$u
  v <- df_path$v
  m <- masks(df_path,df_info$context=="solo")
  df_id <- df_info[c("id","species","study","context")]
  step <- function(a,b) c(NA_real_,norm2(diff(a),diff(b)))
  front <- step(x,y)
  rear <- step(u,v)
  axis <- atan2(y-v,x-u)
  rot <- c(NA_real_,abs(wrap(diff(axis)))*180/pi)
  spacing <- norm2(x-u,y-v)
  rot[spacing==0 | prior(spacing==0)] <- NA
  check <- function(a,b,model) {
    h <- m$keep
    j <- m$use
    r <- norm2(a-x,b-y)
    dir <- abs(wrap(atan2(y-b,x-a)-axis))*180/pi
    pos <- sqrt(mean(((a-u)^2+(b-v)^2)[h]))
    vector <- sqrt(mean((diff(a-u)^2+diff(b-v)^2)[j[-1]]))
    cbind(df_id,data.frame(model,pos,vector,bearing_deg=mean(dir[h & r>0 & spacing>0]),ratio=sum(step(a,b)[j])/sum(front[j]),spacing=mean(r[h]),sd_spacing=sd(r[h])))
  }
  df_motion <- check(u,v,"observed")
  for(i in seq_len(nrow(df_fit))) {
    z <- reconstruct(x,y,df_fit$model[i],df_fit$cross[i])
    df_model <- check(z$a,z$b,df_fit$model[i])
    stopifnot(abs(df_model$pos-df_fit$pos[i])<1e-8,abs(df_model$vector-df_fit$vector[i])<1e-8)
    df_motion <- rbind(df_motion,df_model)
  }
  df_half <- df_path[seq(1,nrow(df_path),2),]
  mh <- masks(df_half,df_info$context=="solo",0.4)
  w <- 1-(1-df_fit$cross[df_fit$model=="filter"])^2
  z <- reconstruct(df_half$x,df_half$y,"filter",w,0.4)
  ex <- z$a-df_half$u
  ey <- z$b-df_half$v
  df_matched <- cbind(df_id,data.frame(lambda=w,pos=sqrt(mean((ex^2+ey^2)[mh$keep])),vector=sqrt(mean((diff(ex)^2+diff(ey)^2)[mh$use[-1]]))))
  windows <- list(all=m$valid & prior(m$valid),primary=m$use)
  empirical <- list()
  angles <- list()
  for(window in names(windows)) for(cutoff in c(0.04,0.20)) {
    j <- windows[[window]]
    moving_f <- front>=cutoff & j
    moving_r <- rear>=cutoff & j
    state <- c("both_low","front_only","rear_only","both_moving")[1+moving_f+2*moving_r]
    front_only <- mean(state[j]=="front_only")
    rear_only <- mean(state[j]=="rear_only")
    turn <- function(a,b,moving) {
      h <- atan2(diff(b),diff(a))
      use <- (moving & prior(moving))[-c(1,2)]
      mean(abs(wrap(diff(h)))[use])*180/pi
    }
    f <- turn(x,y,moving_f)
    r <- turn(u,v,moving_r)
    tag <- cbind(df_id,data.frame(window,cutoff,strict=solo_or_strict(df_info,m)))
    empirical[[length(empirical)+1]] <- cbind(tag,data.frame(intervals=sum(j),ratio=sum(rear[j])/sum(front[j]),front_only,rear_only,contrast=front_only-rear_only,front_turn_deg=f,rear_turn_deg=r,turn_ratio=f/r))
    if(window=="all") for(label in unique(state[j])) {
      ii <- j & state==label & is.finite(rot)
      angles[[length(angles)+1]] <- cbind(tag,data.frame(state=label,n=sum(ii),rotation_deg=mean(rot[ii]),eligible=front_only+rear_only>=0.01))
    }
  }
  list(empirical=rows(empirical),angles=rows(angles),motion=df_motion,matched=df_matched)
}
solo_or_strict <- function(df_info,m) df_info$context=="solo" || mean(m$valid)>0.75
analyze <- function(files,df_fit) {
  measure <- function(df_path,df_info) motion(df_path,df_info,df_fit[df_fit$id==df_info$id,])
  tracks <- list()
  for(path in files) {
    message(basename(path))
    tracks <- c(tracks,read_study(path,measure))
    gc()
  }
  for(k in names(tracks[[1]])) write_table(rows(lapply(tracks,"[[",k)),k)
}
