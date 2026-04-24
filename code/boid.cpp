#include <Rcpp.h>
using namespace Rcpp;

// [[Rcpp::export]]
List run_boid_cpp(NumericMatrix df_L,
                           double w_att,
                           double r_rep,
                           double max_speed) {
  
  int n = df_L.nrow();
  
  NumericMatrix df_F(n, 4);
  
  // initialize: all zeros
  for (int j = 0; j < 4; j++) {
    df_F(0, j) = 0.0;
  }
  
  // initial position = leader initial position
  df_F(0, 0) = df_L(0, 0);
  df_F(0, 1) = df_L(0, 1);
  
  double total_distance = 0.0;
  double sum_distance_FL = 0.0;
  
  for (int i = 1; i < n; i++) {
    
    double lp_x = df_L(i, 0);
    double lp_y = df_L(i, 1);
    double lv_x = df_L(i, 2);
    double lv_y = df_L(i, 3);
    
    double fp_x = df_F(i - 1, 0);
    double fp_y = df_F(i - 1, 1);
    double fv_x = df_F(i - 1, 2);
    double fv_y = df_F(i - 1, 3);
    
    double dx = lp_x - fp_x;
    double dy = lp_y - fp_y;
    
    double dis = sqrt(dx * dx + dy * dy);
    
    sum_distance_FL += dis;
    
    double f_att_x = 0.0, f_att_y = 0.0;
    double f_rep_x = 0.0, f_rep_y = 0.0;
    double f_ali_x = 0.0, f_ali_y = 0.0;
    
    if(dis > 0){
      if (dis < r_rep) {
        f_rep_x = - dx / dis;
        f_rep_y = - dy / dis;
      } else {
        f_att_x = w_att * dx / dis;
        f_att_y = w_att * dy / dis;
        double lv_norm = sqrt(lv_x * lv_x + lv_y * lv_y);
        if(lv_norm > 0){
          f_ali_x = (1-w_att) * lv_x / lv_norm;
          f_ali_y = (1-w_att) * lv_y / lv_norm;
        }
      }
    }
    
    double locom_x = f_att_x + f_ali_x + f_rep_x;
    double locom_y = f_att_y + f_ali_y + f_rep_y;
    
    double fv_new_x = fv_x + locom_x;
    double fv_new_y = fv_y + locom_y;
    
    double speed = sqrt(fv_new_x * fv_new_x + fv_new_y * fv_new_y);
    
    if (speed > max_speed && speed > 0) {
      fv_new_x = fv_new_x / speed * max_speed;
      fv_new_y = fv_new_y / speed * max_speed;
      speed = max_speed;
    }
    
    total_distance += speed;
    
    df_F(i, 0) = fp_x + fv_new_x;
    df_F(i, 1) = fp_y + fv_new_y;
    df_F(i, 2) = fv_new_x;
    df_F(i, 3) = fv_new_y;
  }
  
  double mean_distance_FL = sum_distance_FL / (n - 1);
  
  return List::create(
    Named("df_F") = df_F,
    Named("total_distance_F") = total_distance,
    Named("mean_distance") = mean_distance_FL
  );
}

// [[Rcpp::export]]
List run_zone_cpp(NumericMatrix df_L,
                  double r_ali,
                  double r_rep,
                  double max_speed) {
  
  int n = df_L.nrow();
  
  NumericMatrix df_F(n, 4);
  
  // initialize: all zeros
  for (int j = 0; j < 4; j++) {
    df_F(0, j) = 0.0;
  }
  
  // initial position = leader initial position
  df_F(0, 0) = df_L(0, 0);
  df_F(0, 1) = df_L(0, 1);
  
  double total_distance = 0.0;
  double sum_distance_FL = 0.0;
  
  for (int i = 1; i < n; i++) {
    
    double lp_x = df_L(i, 0);
    double lp_y = df_L(i, 1);
    double lv_x = df_L(i, 2);
    double lv_y = df_L(i, 3);
    
    double fp_x = df_F(i - 1, 0);
    double fp_y = df_F(i - 1, 1);
    double fv_x = df_F(i - 1, 2);
    double fv_y = df_F(i - 1, 3);
    
    double dx = lp_x - fp_x;
    double dy = lp_y - fp_y;
    
    double dis = sqrt(dx * dx + dy * dy);
    
    sum_distance_FL += dis;
    
    double f_att_x = 0.0, f_att_y = 0.0;
    double f_rep_x = 0.0, f_rep_y = 0.0;
    double f_ali_x = 0.0, f_ali_y = 0.0;
    
    if (dis < r_rep) {
      f_rep_x = - dx / dis;
      f_rep_y = - dy / dis;
    } else if (dis < r_ali){
      double lv_norm = sqrt(lv_x * lv_x + lv_y * lv_y);
      if (lv_norm > 0) {
        f_ali_x = lv_x / lv_norm;
        f_ali_y = lv_y / lv_norm;
      }
    } else{
      f_att_x = dx / dis;
      f_att_y = dy / dis;
    }
      
    double locom_x = f_att_x + f_ali_x + f_rep_x;
    double locom_y = f_att_y + f_ali_y + f_rep_y;
    
    double fv_new_x = fv_x + locom_x;
    double fv_new_y = fv_y + locom_y;
    
    double speed = sqrt(fv_new_x * fv_new_x + fv_new_y * fv_new_y);
    
    if (speed > max_speed && speed > 0) {
      fv_new_x = fv_new_x / speed * max_speed;
      fv_new_y = fv_new_y / speed * max_speed;
      speed = max_speed;
    }
    
    total_distance += speed;
    
    df_F(i, 0) = fp_x + fv_new_x;
    df_F(i, 1) = fp_y + fv_new_y;
    df_F(i, 2) = fv_new_x;
    df_F(i, 3) = fv_new_y;
  }
  
  double mean_distance_FL = sum_distance_FL / (n - 1);
  
  return List::create(
    Named("df_F") = df_F,
    Named("total_distance_F") = total_distance,
    Named("mean_distance") = mean_distance_FL
  );
}

// [[Rcpp::export]]
List run_vicsek_cpp(NumericMatrix df_L,
                  double f_weight) {
  
  int n = df_L.nrow();
  
  NumericMatrix df_F(n, 4);
  
  // initialize: all zeros
  for (int j = 0; j < 4; j++) {
    df_F(0, j) = 0.0;
  }
  
  // initial position = leader initial position
  df_F(0, 0) = df_L(0, 0);
  df_F(0, 1) = df_L(0, 1);
  
  double total_distance = 0.0;
  double sum_distance_FL = 0.0;
  
  for (int i = 1; i < n; i++) {
    
    double lp_x = df_L(i, 0);
    double lp_y = df_L(i, 1);
    double lv_x = df_L(i, 2);
    double lv_y = df_L(i, 3);
    
    double fp_x = df_F(i - 1, 0);
    double fp_y = df_F(i - 1, 1);
    double fv_x = df_F(i - 1, 2);
    double fv_y = df_F(i - 1, 3);
    
    double dx = lp_x - fp_x;
    double dy = lp_y - fp_y;
    
    double dis = sqrt(dx * dx + dy * dy);
    
    sum_distance_FL += dis;
    
    // angular mean direction
    double lv_norm = sqrt(lv_x * lv_x + lv_y * lv_y);
    double fv_norm = sqrt(fv_x * fv_x + fv_y * fv_y);
    
    double locom_x = 0.0;
    double locom_y = 0.0;
    
    double lv_u_x = 0.0, lv_u_y = 0.0;
    double fv_u_x = 0.0, fv_u_y = 0.0;
    
    double vx = (1.0 - f_weight) * lv_x + f_weight * fv_x;
    double vy = (1.0 - f_weight) * lv_y + f_weight * fv_y;
    
    double speed = sqrt(vx * vx + vy * vy);
    
    double fv_new_x = vx;
    double fv_new_y = vy;

    total_distance += speed;
    
    df_F(i, 0) = fp_x + fv_new_x;
    df_F(i, 1) = fp_y + fv_new_y;
    df_F(i, 2) = fv_new_x;
    df_F(i, 3) = fv_new_y;
  }
  
  double mean_distance_FL = sum_distance_FL / (n - 1);
  
  return List::create(
    Named("df_F") = df_F,
    Named("total_distance_F") = total_distance,
    Named("mean_distance") = mean_distance_FL
  );
}