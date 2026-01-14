## Mizumoto and Bourguignon 2022 Ecol Entomol
load("data_raw/LDtandem/tandem.all.rda")

df_tra <- map2_df( # provide .x and .y and then run ~ to combine together
  df.all$meta[[2]], 1:length(df.all$meta[[2]]),  # treatment & index
  ~{
    if(.x == "Dark") return(NULL)
    v <- .y
    d <- df.all[[2]][[v]]
    
    name <- paste(df.all$meta[[1]][v], df.all$meta[[3]][v], 
                  df.all$meta[[4]][v], sep = "_")
    
    tibble(
      name = name, time = d[,1,1],
      x0 = d[,2,1], y0 = d[,3,1],
      x1 = d[,2,2], y1 = d[,3,2]
    )
  }
)

df_ind <- tibble( name = unique(df_tra$name)) %>%
  mutate(
    species = classify_species(name),
    study = "Mizumoto_EcolEnt_2022",
    bodyLength0 = bodylength[species],
    bodyLength1 = bodylength[species]
  ) %>%
  select(name, bodyLength0, bodyLength1, species, study)


df_temp <- subset(df_tra, name == "Cf_d0510_01")
df_body <- subset(df_ind, name == "Cf_d0510_01")

leader_pos <- cbind(df_temp$x0, df_temp$y0)
leader_vel <- rbind(
  c(0, 0), cbind(diff(df_temp$x0), diff(df_temp$y0))
)

n <- 3000

follower_pos <- matrix(0, nrow = n + 1, ncol = 2)
follower_vel <- matrix(0, nrow = n + 1, ncol = 2)

follower_pos[2, ] <- leader_pos[1, ]

boid_step <- function(rel_vec, leader_vel, repul_rad, align_rad, attra_rad) {
  dis <- sqrt(sum(rel_vec^2))
  
  if (dis < repul_rad) {
    return(-rel_vec / dis)
  }
  
  if (dis < align_rad) {
    return(leader_vel / dis)
  }
  
  if (dis < attra_rad) {
    return(rel_vec / dis)
  }
  
  c(0, 0)
}

cap_speed <- function(v, max_speed) {
  v[1] <- max(min(v[1],  max_speed), -max_speed)
  v[2] <- max(min(v[2],  max_speed), -max_speed)
  v
}

bound_position <- function(pos, center, R) {
  rel <- pos - center
  d <- sqrt(sum(rel^2))
  
  if (d > R) {
    return(center + rel / d * R)
  }
  
  pos
}
reflect_velocity <- function(pos, vel, center, R) {
  rel <- pos - center
  d <- sqrt(sum(rel^2))
  
  if (d <= R) {
    return(vel)
  }
  
  n <- rel / d
  vel - 2 * sum(vel * n) * n
}

repul_rad = 5
align_rad = 20
attra_rad = 40
max_speed = 8
center = c(0,0)

#for(i in 2:dim(df_leader)[1]){
#for(i in 2:1000){
for (i in 2:n) {
  rel_vec <- leader_pos[i, ] - follower_pos[i, ]
  
  move_vec <- boid_step(
    rel_vec,
    leader_vel[i, ],
    repul_rad, align_rad, attra_rad
  )
  
  next_vel <- follower_vel[i, ] + move_vec
  next_vel <- cap_speed(next_vel, max_speed)
  
  follower_vel[i + 1, ] <- next_vel
  follower_pos[i + 1, ] <- follower_pos[i, ] + next_vel
  
  if (sqrt(sum((follower_pos[i + 1, ] - center)^2)) > 42) {
    follower_pos[i + 1, ] <- bound_position(follower_pos[i + 1, ], center, 42)
    follower_vel[i + 1, ] <- reflect_velocity(
      follower_pos[i + 1, ],
      next_vel,
      center,
      42
    )
  } else {
    follower_vel[i + 1, ] <- next_vel
  }
}

plot(leader_pos[,2]~leader_pos[,1], xlim = c(-50, 50),
     ylim = c(-50, 50), type ="l", col = "red")
points(follower_pos[,2]~follower_pos[,1], type ="l", col = "blue")



plot(y0~x0, data = df_leader[1:1000,], xlim = c(-50, 50),
     ylim = c(-50, 50), type ="l", size = 3, col = "red")
points(y~x, data = df_follower[1:1000,], type ="l", size = 3, col = "blue")

windows()
for(i in 50:1000){
  plot(leader_pos[(i-9):i,2]~leader_pos[(i-9):i,1], xlim = c(-50, 50),
       ylim = c(-50, 50), type ="l", col = "red")
  points(follower_pos[(i-9):i,2]~follower_pos[(i-9):i,1], type ="l", col = "blue")
  points(leader_pos[i,2]~leader_pos[i,1], col = "red", cex = 1, type = "p")
  points(follower_pos[i,2]~follower_pos[i,1], col = "blue", cex = 1, type = "p")
  
  Sys.sleep(0.3)
}

dis <- sqrt((leader_pos[2:n,1] - follower_pos[2:n,1])^2 + 
              (leader_pos[2:n,2] - follower_pos[2:n,2])^2)
sum(sqrt(apply(leader_vel[dis < 20,]^2, 1, sum)))
sum(sqrt(apply(follower_vel[dis < 20,]^2, 1, sum)))

draw_frame <- function(i, leader_pos, follower_pos,
                       trail = 10,
                       xlim = c(-50, 50),
                       ylim = c(-50, 50)) {
  
  plot(NA,
       xlim = xlim, ylim = ylim,
       xlab = "x", ylab = "y",
       asp = 1)
  
  idx <- max(1, i - trail):i
  
  lines(leader_pos[idx, 1], leader_pos[idx, 2], col = "red", lwd = 2)
  lines(follower_pos[idx, 1], follower_pos[idx, 2], col = "blue", lwd = 2)
  
  points(leader_pos[i, 1], leader_pos[i, 2], col = "red", pch = 16, cex = 1.2)
  points(follower_pos[i, 1], follower_pos[i, 2], col = "blue", pch = 16, cex = 1.2)
}

#install.packages("av")
library(av)

av_capture_graphics(
  expr = {
    for (i in 50:300) {
      draw_frame(i, leader_pos, follower_pos)
    }
  },
  output = "boid.mp4",
  width = 600,
  height = 600,
  framerate = 10
)

