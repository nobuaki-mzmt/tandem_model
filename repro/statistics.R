source("source.R")
dest <- commandArgs(TRUE)[1]
read_table <- function(k) read.csv(file.path(dest,paste0(k,".csv")))
df_emp <- read_table("empirical")
df_angles <- read_table("angles")
df_scores <- read_table("scores")
df_motion <- read_table("motion")
stopifnot(nrow(df_emp)==548,nrow(df_motion)==548,!anyDuplicated(df_emp[c("id","window","cutoff")]))
df_turn <- subset(df_emp,window=="all")
write_table(df_turn,"turns")
by_group <- function(df_data,keys,fun) rows(lapply(split(df_data,df_data[keys],drop=TRUE),function(df_group) data.frame(df_group[rep(1,nrow(ans <- fun(df_group))),keys,drop=FALSE],ans,row.names=NULL)))
test <- function(x,mu) {
  t <- t.test(x,mu=mu)
  data.frame(n=length(x),mean=mean(x),lower=t$conf.int[1],upper=t$conf.int[2],null=mu,t=unname(t$statistic),p=t$p.value)
}
contrasts <- function(df_data) {
  keys <- c("species","context","window","cutoff")
  by_group(df_data,keys,function(z) rows(lapply(c("contrast","ratio","turn_ratio"),function(k) cbind(metric=k,test(z[[k]],as.numeric(k!="contrast"))))))
}
df_tests <- rbind(cbind(cohort="all",contrasts(df_emp)),cbind(cohort="strict",contrasts(subset(df_emp,strict))))
write_table(subset(df_tests,metric!="ratio" | cutoff==0.04),"paired_tests")
df_distance <- subset(df_emp,window=="all" & cutoff==0.04)
distance_fit <- function(df_data) {
  fit <- lme4::lmer(ratio ~ species + context + (1|study),data=df_data)
  z <- as.data.frame(car::Anova(fit))
  data.frame(term=rownames(z),n=nrow(df_data),singular=lme4::isSingular(fit),z,check.names=FALSE)
}
write_table(rbind(cbind(cohort="all",distance_fit(df_distance)),cbind(cohort="strict",distance_fit(subset(df_distance,strict)))),"distance_lmm")
angle_fit <- function(df_data) {
  fit <- lme4::lmer(rotation_deg ~ state + (1|id),data=df_data)
  z <- as.data.frame(car::Anova(fit))
  data.frame(n=length(unique(df_data$id)),singular=lme4::isSingular(fit),chisq=z[1,1],df=z[1,2],p=z[1,3],log_p=pchisq(z[1,1],z[1,2],lower.tail=FALSE,log.p=TRUE))
}
fit_states <- function(df_data) by_group(df_data,c("species","context","cutoff"),angle_fit)
write_table(rbind(cbind(cohort="all",fit_states(subset(df_angles,eligible))),cbind(cohort="strict",fit_states(subset(df_angles,eligible & strict)))),"angle_lmm")
df_pair <- merge(subset(df_scores,model=="link"),subset(df_scores,model=="filter"),by=c("id","scenario","context","species","study"),suffixes=c("_link","_filter"))
wins <- function(z) data.frame(n=nrow(z),position=sum(z$pos_link<z$pos_filter),vector=sum(z$vector_link<z$vector_filter))
write_table(by_group(df_pair,c("scenario","species","context","study"),wins),"wins_study")
write_table(by_group(df_pair,c("scenario","context"),wins),"wins")
df_plot <- subset(df_scores,scenario=="primary")
pdf(file.path(dest,"diagnostics.pdf"),width=10,height=7,useDingbats=FALSE)
par(mfrow=c(2,2),mar=c(4,4,3,1),las=1)
colors <- c("#147d76","#c35b2b","#455986")
for(sp in c("Cop_for","Ret_spe")) for(ctx in c("solo","pair")) {
  df_group <- subset(df_turn,species==sp & context==ctx)
  boxplot(turn_ratio~cutoff,data=df_group,main=paste(sp,ctx),ylab="Front / rear mean absolute turn",xlab="Displacement cutoff (BL per 0.2 s)",col=colors[1:2])
  abline(h=1,lty=2)
}
for(k in c("pos","vector","pos_loss","vector_loss")) for(sp in c("Cop_for","Ret_spe")) for(ctx in c("solo","pair")) {
  df_group <- subset(df_plot,species==sp & context==ctx)
  boxplot(df_group[[k]]~df_group$model,main=paste(sp,ctx),ylab=paste(k,"(BL)"),xlab="",col=colors)
  if(grepl("loss",k)) abline(h=0,lty=2)
}
invisible(dev.off())
writeLines(capture.output(sessionInfo()),file.path(dest,"stats_session.txt"))
