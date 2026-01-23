dt <- 0.2
step <- dt * 30


create_df_solo <- function(df, species){ 
  df <- df %>% filter(frame %% step == 0) %>%
    group_by(video) %>%
    mutate(
      head_step = if_else(
        frame == 0, NA_real_,
        sqrt((Head_x - lag(Head_x))^2 + (Head_y - lag(Head_y))^2)
      ),
      tip_step = if_else(
        frame == 0, NA_real_,
        sqrt((Tip_x - lag(Tip_x))^2 + (Tip_y - lag(Tip_y))^2)
      )
    ) %>%
    ungroup()
  
  df_sum <- df %>% 
    group_by(video) %>%
    summarise(
      head_dis_total = sum(head_step, na.rm = T),
      tip_dis_total = sum(tip_step, na.rm = T)
      )
  
  df_sum$species <- species
  df_sum
}

df_solo <- list()

df <- arrow::read_feather("data_raw/solo/Ret_spe_df.feather")
df_solo[[length(df_solo) + 1]] <- create_df_solo(df, "Ret_spe")

library(arrow)
df <- arrow::read_feather("data_raw/solo/Cop_for_df.feather")
df_solo[[length(df_solo) + 1]] <- create_df_solo(df, "Cop_for")

df_solo <- bind_rows(df_solo)


ggplot(df_solo, 
       aes(tip_dis_total/head_dis_total)) +
  geom_histogram(
    aes(y = after_stat(ncount)),
    binwidth = 0.01,
    boundary = 0) +
  #scale_x_continuous(limits = c(0.85, 1.15)) +
  scale_x_continuous(limits = c(0.75, 1.25)) +
  #scale_x_continuous(limits = c(0.5, 1.5)) +
  geom_vline(xintercept = 1, col = "red", alpha = .6) + 
  theme_minimal()+
  theme(aspect.ratio = 3/5) +
  labs(x = "Tip dis / Head dis",
       y = "ncount") + 
  facet_wrap(species~., ncol= 1)



head(df)
df_temp <- df %>% filter(frame %% step == 0 & video == "Cop_for_F_220522_01") 
r_min <- 1000
r_max <- 1054

r_min <- 2000
r_max <- 2054

ggplot() +
  geom_path(data = df_temp[r_min:r_max,],
            aes(x = Head_x, y = Head_y), col = "red") +
  geom_path(data = df_temp[r_min:r_max,],
            aes(x = Tip_x, y = Tip_y), col = "blue") +
  geom_point(data = df_temp[r_max,],
             aes(x = Head_x, y = Head_y), col = "red") +
  geom_point(data = df_temp[r_max,],
             aes(x = Tip_x, y = Tip_y), col = "blue") +
  theme_classic() +
  coord_fixed() + 
  theme(aspect.ratio = 1)



#

theta <- seq(0, 2*pi, length.out = 500)

c_x <- 45 + 45 * cos(theta)
c_y <- 45 + 45 * sin(theta)


draw_frame <- function(i, df_temp,
                       trail = 10,
                       xlim = c(0, 90),
                       ylim = c(0, 90)) {
  
  plot(NA,
       xlim = xlim, ylim = ylim,
       xlab = "x", ylab = "y",
       asp = 1)
  
  lines(c_x, c_y, lwd = 1, col = "gray80")
  
  idx <- max(1, i - trail):i
  
  lines(df_temp$Head_x[idx], df_temp$Head_y[idx], col = "red", lwd = 2)
  lines(df_temp$Tip_x[idx], df_temp$Tip_y[idx], col = "blue", lwd = 2)
  
 
  points(df_temp$Head_x[i], df_temp$Head_y[i], col = "red", pch = 16, cex = 1.2)
  points(df_temp$Tip_x[i], df_temp$Tip_y[i], col = "blue", pch = 16, cex = 1.2)
  
}

#install.packages("av")
library(av)

av_capture_graphics(
  expr = {
    for (i in 1000:1054) {
      draw_frame(i, df_temp)
    }
  },
  output = "body.mp4",
  width = 600,
  height = 600,
  framerate = 10
)

