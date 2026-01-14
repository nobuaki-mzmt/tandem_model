bodylength = c(10.54032, 2.34, 8.89, 5.5)
names(bodylength) = c("Dia_sp", "Tem_rut", "Cop_for", "Ret_spe")
make_df_tra <- function(df){
  df %>% filter(Frame %% step == 0) %>%
    transmute(
      name = ID,
      time = Frame / 30,
      x0 = LeaderX,
      y0 = LeaderY,
      x1 = FollowerX,
      y1 = FollowerY
    )
}
make_df_ind <- function(df_tra, species_name, study_name) {
  bl <- as.numeric(bodylength[species_name])
  tibble(
    name = unique(df_tra$name),
    bodyLength0 = bl,
    bodyLength1 = bl,
    species = species_name,
    study = study_name
  )
}
dt <- 0.2
step <- dt * 30

load("data_raw/ant-termite/coptotermes.RData")
df_tra <- make_df_tra(df)
df_ind <- make_df_ind(df_tra, "Cop_for", "Mizumoto_SciAd_2019")

df_temp <- subset(df_tra, name == "172-170627-1")

r_min <- 980
r_max <- 1065
ggplot() +
  geom_path(data = df_temp[r_min:r_max,],
            aes(x = x0, y = y0), col = "red") +
  geom_path(data = df_temp[r_min:r_max,],
            aes(x = x1, y = y1), col = "blue") +
  geom_point(data = df_temp[r_max,],
            aes(x = x0, y = y0), col = "red") +
  geom_point(data = df_temp[r_max,],
            aes(x = x1, y = y1), col = "blue") +
  theme_classic() +
  coord_fixed() + 
  theme(aspect.ratio = 1)


#
# Data from Mizumoto and Reiter 2025
make_df_tra <- function(df){
  df %>% filter(frame %% step == 0) %>%
    transmute(
      name = video,
      time = frame / 30,
      x0 = fBody_x,
      y0 = fBody_y,
      x1 = mBody_x,
      y1 = mBody_y
    )
}

make_df_ind <- function(df, species_name, study_name) {
  euclid <- function(x1, y1, x2, y2) sqrt((x1 - x2)^2 + (y1 - y2)^2)
  
  df %>%
    mutate(
      name = video,
      bodyLength0 = euclid(fHead_x, fHead_y, fBody_x, fBody_y) +
        euclid(fBody_x, fBody_y, fTip_x, fTip_y),
      bodyLength1 = euclid(mHead_x, mHead_y, mBody_x, mBody_y) +
        euclid(mBody_x, mBody_y, mTip_x, mTip_y)
    ) %>%
    group_by(name) %>%
    summarise(
      bodyLength0 = mean(bodyLength0, na.rm = TRUE),
      bodyLength1 = mean(bodyLength1, na.rm = TRUE),
      species = species_name,
      study = study_name,
      .groups = "drop"
    )
}

df <- arrow::read_feather("data_raw/Mizumoto-Reiter-2025/pos_Cop_for_df.feather")
df_tra <- make_df_tra(df)

df_temp <- df_tra %>% filter(name == "Cop_for_FM_220522_01")

r_min <- 1990
r_max <- 2044
ggplot() +
  geom_path(data = df_temp[r_min:r_max,],
            aes(x = x0, y = y0), col = "red") +
  geom_path(data = df_temp[r_min:r_max,],
            aes(x = x1, y = y1), col = "blue") +
  geom_point(data = df_temp[r_max,],
             aes(x = x0, y = y0), col = "red") +
  geom_point(data = df_temp[r_max,],
             aes(x = x1, y = y1), col = "blue") +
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
  
  lines(df_temp$x0[idx], df_temp$y0[idx], col = "red", lwd = 2)
  lines(df_temp$x1[idx], df_temp$y1[idx], col = "blue", lwd = 2)
  
  points(df_temp$x0[i], df_temp$y0[i], col = "red", pch = 16, cex = 1.2)
  points(df_temp$x1[i], df_temp$y1[i], col = "blue", pch = 16, cex = 1.2)
  
}

#install.packages("av")
library(av)

av_capture_graphics(
  expr = {
    for (i in r_min:r_max) {
      draw_frame(i, df_temp)
    }
  },
  output = "pair.mp4",
  width = 600,
  height = 600,
  framerate = 10
)
