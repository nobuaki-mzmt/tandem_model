source("source.R")
args <- commandArgs(TRUE)
dest <- args[2]
raw <- file.path(args[1],"data_raw","ant-termite")
df_bl <- read.table(file.path(raw,"body-length.txt"),header=TRUE)
df_bl$mm <- with(df_bl,PixelPerAnt/PixelPerMM)
print(aggregate(mm~Species,df_bl,function(x) c(n=length(x),mean=mean(x),sd=sd(x))))
print(subset(df_bl,grepl("170518|170703",TandemRun)))
write_table(df_bl,"source_lengths")
load(file.path(raw,"coptotermes.RData"))
df_one <- as.data.frame(df[df$ID=="172-170703-4",])
print(head(df_one,2))
print(subset(df_one,abs(Frame-111522)<=3))
print(subset(df_one,Frame%%6==0 & abs(Frame-111522)<=12))
print(range(df_one$Frame))
write_table(subset(df_one,abs(Frame-111522)<=30),"interpolation")
rm(df,df_one)
invisible(gc())
load(file.path(raw,"reticulitermes.RData"))
print(head(df,2))
df_part <- as.data.frame(df[df$Frame%%6==0,])
summarize <- function(z) {
  z <- z[order(z$Frame),]
  x <- z$LeaderX
  y <- z$LeaderY
  a <- z$FollowerX
  b <- z$FollowerY
  valid <- norm2(x-a,y-b)<11
  use <- valid[-1] & head(valid,-1)
  f <- norm2(diff(x),diff(y))
  r <- norm2(diff(a),diff(b))
  ahead <- ((head(x-a,-1)+tail(x-a,-1))*(diff(x)+diff(a))+(head(y-b,-1)+tail(y-b,-1))*(diff(y)+diff(b)))>0
  move <- use & norm2(diff(x+a),diff(y+b))/2>=0.55
  data.frame(id=z$ID[1],first=min(z$Frame),last=max(z$Frame),valid=mean(valid),moves=sum(move),leader_ahead=mean(ahead[move]),rear_front=sum(r[use])/sum(f[use]))
}
df_roles <- rows(lapply(split(df_part,df_part$ID,drop=TRUE),summarize))
print(df_roles)
write_table(df_roles,"roles")
df_one <- subset(df_part,ID=="168-170518-1")
df_bins <- rows(lapply(split(df_one,df_one$Frame%/%9000),summarize))
print(df_bins)
write_table(df_bins,"roles_by_5min")
