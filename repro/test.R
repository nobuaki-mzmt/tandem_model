source("source.R")
source("interaction_analysis.R")
source("model_fit.R")
compile_grid()
for(kind in c("straight","turn","stop","stationary")) {
  x <- seq(0,10,0.1)
  y <- x*0
  if(kind=="turn") y <- pmax(0,x-4)
  if(kind!="straight") x <- pmin(x,4)
  if(kind=="stationary") x[] <- 0
  df_path <- data.frame(x,y,u=x-1,v=y)
  df_path$u[40:42] <- x[40:42]-2
  for(reset in c(TRUE,FALSE)) {
    m <- masks(df_path,FALSE,restart=reset)
    stopifnot(identical(which(m$keep),c(11:39,53:101)),identical(which(m$use),c(12:39,54:101)))
    grid <- grid_scores(df_path,m,0.2)
    for(model in c("filter","delay","link")) for(i in 1:101) {
      p <- (i-1)*if(model=="filter") 0.01 else 0.02
      segments <- split(seq_along(x),cumsum(m$reset))
      path <- lapply(segments,function(idx) reconstruct(x[idx],y[idx],model,p))
      ex <- unlist(lapply(path,"[[","a"),use.names=FALSE)-df_path$u
      ey <- unlist(lapply(path,"[[","b"),use.names=FALSE)-df_path$v
      obs <- c(sqrt(mean((ex^2+ey^2)[m$keep])),sqrt(mean((diff(ex)^2+diff(ey)^2)[m$use[-1]])))
      stopifnot(max(abs(grid[i,model,]-obs))<1e-8)
    }
  }
}
g <- matrix(c(0,5,3,0,1,9,1,2),nrow=2)
z <- select_grid(g,1:2,3:4,c(3,1,1,1))
stopifnot(all(z$cross==1),all(z$within==c(2,1)))
message("PASS: boundaries, 2424 R/C++ paths, and leave-all-copies-out calibration")
