# R script to analyze dynamics between leader-follower distance and tandem running behavior
{
  rm(list = ls())
  
  library(ggplot2)
  library(patchwork)
  library(grid)
  library(viridis)
  library(survival)
  library(survminer)
  library(stringr)
  
  library(coxme)
  library(multcomp)
  library(car)
  library(lme4)
  library(MuMIn)
  library(dplyr)
  library(tidyr)
  
  load("data_fmt/df_antenna_length.rda")
  load("data_fmt/df_palp_length.rda")
}

df <- arrow::read_feather("data_fmt/pos_Cop_for_df.feather")

df$fTip_mHead_dis <- sqrt( (df$mHead_x-df$fTip_x)^2 + (df$mHead_y-df$fTip_y)^2)

ggplot(subset(df, video == "Cop_for_FM_220522_01"), aes(x = frame, y = fTip_mHead_dis)) +
  geom_path()
df <- df[df$frame %% (30/5) == 0, ] # down sample into 5 FPS

df$tandem <- df$fTip_mHead_dis < antenna_length[2]*1.1

df$f_step <- c(NA, sqrt(diff(df$fBody_x)^2 + diff(df$fBody_y)^2))
df$m_step <- c(NA, sqrt(diff(df$mBody_x)^2 + diff(df$mBody_y)^2))
df[df$frame == 0,]$f_step <- NA
df[df$frame == 0,]$m_step <- NA

tandem.smoothing <- function(vec, threshold) {
  r <- rle(vec)
  cs <- cumsum(r$lengths)
  starts <- c(1, head(cs, -1) + 1)
  for(i in seq_along(r$lengths)) {
    if(r$lengths[i] < threshold) {
      vec[starts[i]:cs[i]] <- !r$values[i]
    }
  }
  return(vec)
}


videos <- unique(df$video)
df_tandem <- NULL
for(i_video in videos){
  df_temp <- subset(df, video == i_video)
  tandem = df_temp$tandem
  #tandem <- tandem.smoothing(tandem, threshold = 5)
  #tandem <- !tandem.smoothing(!tandem, threshold = 5)
  
  if(sum(tandem)>0){
    tan.end <- which(tandem)[c(diff(which(tandem))>1,T)]
    tan.sta <- which(tandem)[c(T, diff(which(tandem))>1)]
    tan_duration <- tan.end - tan.sta + 1
    
    fstep_sum <- mapply(
      function(sta, end) {
        sum(df_temp$f_step[df_temp$frame >= sta & df_temp$frame <= end],
            na.rm = TRUE)
      },
      tan.sta,
      tan.end
    )
    
    mstep_sum <- mapply(
      function(sta, end) {
        sum(df_temp$m_step[df_temp$frame >= sta & df_temp$frame <= end],
            na.rm = TRUE)
      },
      tan.sta,
      tan.end
    )
    
    tan_cens <- rep(1, length(tan_duration))
    tan_cens[tan.sta == 1 | tan.end == max(df_temp$frame)] <- 0
    
    
    
    # data summarize  
    df_tandem_temp <- data.frame(
      video =  i_video,
      tan.sta,
      tan.end,
      tan_duration,
      fstep_sum,
      mstep_sum
      
    )
    df_tandem <- rbind(df_tandem, df_tandem_temp)
  }
}

ggplot(df_tandem, aes(x = tan_duration)) +
  geom_point(aes(y = fstep_sum), col = 2)+
  geom_point(aes(y = mstep_sum))

ggplot(df_tandem, aes(x = fstep_sum, y = mstep_sum)) +
  geom_point()

truehist((df_tandem$fstep_sum - df_tandem$mstep_sum)/df_tandem$tan_duration, binwidth = 0.01)
truehist(df_tandem$mstep_sum/df_tandem$fstep_sum)

ggplot(subset(df_tandem, tan_duration > 5), aes(x = mstep_sum/fstep_sum)) +
  geom_histogram(binwidth = 0.02) +
  xlim(c(0,2))

ggplot(subset(df, video == "Cop_for_FM_220522_09" & frame > 3374 & frame < 4500))+
  geom_path(aes(x = fBody_x, y = fBody_y), col = 2)+
  geom_path(aes(x = mBody_x, y = mBody_y))

tan_max <- df_tandem %>%
  group_by(video) %>%
  slice_max(tan_duration, n = 1, with_ties = FALSE) %>%
  ungroup()

df_sub <- df %>%
  inner_join(tan_max, by = "video") %>%
  filter(frame >= tan.sta, frame <= tan.end) %>%
  select(frame, fBody_x, fBody_y,mBody_x, mBody_y, video)

df_temp <- subset(df_sub, video == "Cop_for_FM_220522_09")
ggplot(df_temp)+
  geom_path(aes(x = fBody_x, y = fBody_y), col = 2)+
  geom_path(aes(x = mBody_x, y = mBody_y))


df_sum <- df %>% filter(tandem) %>%
  group_by(video) %>%
  summarise(f_dis_total = sum(f_step, na.rm = T),
            m_dis_total = sum(m_step, na.rm = T))
truehist(df_sum$m_dis_total/df_sum$f_dis_total)



# Let's look at other data
{
  bodylength = c(10.54032, 2.34, 8.89, 5.5)
  names(bodylength) = c("diacamma", "temnothorax", 
                        "coptotermes", "reticulitermes")
  load("data_raw/elife2020/coptotermes.RData")
  head(df)
  
  colnames(df)[colnames(df) == "Frame"] <- "frame"
  
  df <- df[df$frame %% (30/5) == 0, ] # down sample into 5 FPS
  
  df$dis <- sqrt( (df$LeaderX - df$FollowerX)^2 + (df$LeaderY - df$FollowerY)^2)
  
  df$tandem <- df$dis < bodylength["coptotermes"] * 2
  
  df$f_step <- c(NA, sqrt(diff(df$LeaderX)^2 + diff(df$LeaderY)^2))
  df$m_step <- c(NA, sqrt(diff(df$FollowerX)^2 + diff(df$FollowerY)^2))
  df[df$frame == 0,]$f_step <- NA
  df[df$frame == 0,]$m_step <- NA
  
  df_sum <- df %>% filter(tandem) %>%
    group_by(ID) %>%
    summarise(f_dis_total = sum(f_step, na.rm = T),
              m_dis_total = sum(m_step, na.rm = T))
  truehist(df_sum$m_dis_total/df_sum$f_dis_total)
  
  
  load("data_raw/elife2020/reticulitermes.RData")
  head(df)
  
  colnames(df)[colnames(df) == "Frame"] <- "frame"
  
  df <- df[df$frame %% (30/5) == 0, ] # down sample into 5 FPS
  
  df$dis <- sqrt( (df$LeaderX - df$FollowerX)^2 + (df$LeaderY - df$FollowerY)^2)
  
  df$tandem <- df$dis < bodylength["reticulitermes"] * 2
  
  df$f_step <- c(NA, sqrt(diff(df$LeaderX)^2 + diff(df$LeaderY)^2))
  df$m_step <- c(NA, sqrt(diff(df$FollowerX)^2 + diff(df$FollowerY)^2))
  df[df$frame == 0,]$f_step <- NA
  df[df$frame == 0,]$m_step <- NA
  
  df_sum <- df %>% filter(tandem) %>%
    group_by(ID) %>%
    summarise(f_dis_total = sum(f_step, na.rm = T),
              m_dis_total = sum(m_step, na.rm = T))
  truehist(df_sum$m_dis_total/df_sum$f_dis_total)
  
  
  
  load("data_raw/elife2020/temnothorax.RData")
  head(df)
  
  colnames(df)[colnames(df) == "Frame"] <- "frame"
  
  df <- df[df$frame %% (30/5) == 0, ] # down sample into 5 FPS
  
  df$dis <- sqrt( (df$LeaderX - df$FollowerX)^2 + (df$LeaderY - df$FollowerY)^2)
  
  df$tandem <- df$dis < bodylength["temnothorax"] * 2
  
  df$f_step <- c(NA, sqrt(diff(df$LeaderX)^2 + diff(df$LeaderY)^2))
  df$m_step <- c(NA, sqrt(diff(df$FollowerX)^2 + diff(df$FollowerY)^2))
  df[df$frame == 0,]$f_step <- NA
  df[df$frame == 0,]$m_step <- NA
  
  df_sum <- df %>% filter(tandem) %>%
    group_by(ID) %>%
    summarise(f_dis_total = sum(f_step, na.rm = T),
              m_dis_total = sum(m_step, na.rm = T))
  truehist(df_sum$m_dis_total/df_sum$f_dis_total)
  
  
  
  
  load("data_raw/elife2020/diacamma.rda")
  head(df)
  
  colnames(df)[colnames(df) == "Frame"] <- "frame"
  
  df <- df[df$frame %% (30/5) == 0, ] # down sample into 5 FPS
  
  df$dis <- sqrt( (df$LeaderX - df$FollowerX)^2 + (df$LeaderY - df$FollowerY)^2)
  
  df$tandem <- df$dis < bodylength["diacamma"] * 2
  
  df$f_step <- c(NA, sqrt(diff(df$LeaderX)^2 + diff(df$LeaderY)^2))
  df$m_step <- c(NA, sqrt(diff(df$FollowerX)^2 + diff(df$FollowerY)^2))
  df[df$frame == 0,]$f_step <- NA
  df[df$frame == 0,]$m_step <- NA
  
  df_sum <- df %>% filter(tandem) %>%
    group_by(ID) %>%
    summarise(f_dis_total = sum(f_step, na.rm = T),
              m_dis_total = sum(m_step, na.rm = T))
  truehist(df_sum$m_dis_total/df_sum$f_dis_total)
}

# 
