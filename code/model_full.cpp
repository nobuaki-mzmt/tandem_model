#include <Rcpp.h>
#include <array>

using namespace Rcpp;

// [[Rcpp::export]]
List tandem_sim(NumericMatrix xL,
            NumericMatrix param_grid,
            double thresh_max, 
            double thresh_min) {
  
  int param_n = param_grid.nrow();
  int frames  = xL.nrow();
  NumericMatrix xF = clone(xL); 
  
  NumericVector tandem_prop(param_n);
  NumericVector follower_dis_res(param_n);
  NumericVector ave_dis_res(param_n);
  
  for(int i_p = 0; i_p < param_n; ++i_p){
    //print(i_p)
    double alpha  = param_grid(i_p, 0);
    double alpha2 = param_grid(i_p, 1);
    double lambda = param_grid(i_p, 2);
    double mu     = param_grid(i_p, 3);
    double mu2    = param_grid(i_p, 4);
    
    std::array<double, 2> xP = { xL(0, 0), xL(0, 1) };
    std::array<double, 2> e  = { 0, 0 };
    std::array<double, 2> y  = { 0, 0 };
    std::array<double, 2> vF  = { 0, 0 };
    
    int tandem_count = 0;
    double follower_dis = 0.0;
    double dist_sum = 0.0;
    
    int not_follow = 0;
    
    for(int i_t = 1; i_t < frames; i_t++){
      // (1) proxy: Leader position cue
      //  xP(t) = (1-λ)xP(t-1) + λxL(t)
      xP[0] = (1 - lambda) * xP[0] + lambda * xL(i_t, 0);
      xP[1] = (1 - lambda) * xP[1] + lambda * xL(i_t, 1);
      
      //(2)  Follower's perception of cue
      //e(t) = xP(t) - xF(t-1)
      e[0]  = xP[0] - xF(i_t-1, 0);
      e[1]  = xP[1] - xF(i_t-1, 1);
      
      // (3) Follower's internal processing of the information
      // y(t) = (1 - μ)y(t-1) + μe(t);
      y[0] = mu2 * y[0] + mu * e[0] * 0.8;
      y[1] = mu2 * y[1] + mu * e[1] * 0.8;
      
      // (4) Incorporate internal processing to locomotion
      // vF(t) = (1-α)vF(t-1) + αy(t)
      vF[0] = alpha2 * vF[0] + alpha * y[0]; 
      vF[1] = alpha2 * vF[1] + alpha * y[1];
      //vF[0] += alpha * y[0] - vF[0];
      //vF[1] += alpha * y[1] - vF[1];
      
      
      // (5) follower locomotion
      // xF(t) = vF(t) + xF(t-1)
      xF(i_t, 0) = xF(i_t-1, 0) + vF[0]; 
      xF(i_t, 1) = xF(i_t-1, 1) + vF[1]; 
      
      // tandem check
      double dx = xL(i_t, 0) - xF(i_t, 0);
      double dy = xL(i_t, 1) - xF(i_t, 1);
      double dist = std::sqrt(dx*dx + dy*dy);
      dist_sum = dist_sum + dist;
      if (dist < thresh_max && dist > thresh_min) {
        tandem_count++;
      }
      
      // if follower does not follow well, skip this iter
      if(dist > 10){
        not_follow = 1;
        break;
      }
      /*
      if (i_t % 100 == 0) { // Print every 100th iteration to avoid flooding
        Rcpp::Rcout << "Dist: " << dist << " Max: " << thresh_max << " Min: " << thresh_min << std::endl;
      }
      */
      
      // follower moved dis
      dx = xF(i_t, 0) - xF(i_t - 1, 0);
      dy = xF(i_t, 1) - xF(i_t - 1, 1);
      follower_dis += std::sqrt(dx*dx + dy*dy);
    }
    
    if(not_follow == 0){
      tandem_prop[i_p] = (double)tandem_count / (frames - 1);
      follower_dis_res[i_p] = follower_dis;
      ave_dis_res[i_p] = dist_sum / (frames - 1);
    } else {
      tandem_prop[i_p] = 0;
      follower_dis_res[i_p] = 0;
      ave_dis_res[i_p] = 0;
    }
    
  }
  return List::create(
    Named("tandem_prop") = tandem_prop,
    Named("follower_dis") = follower_dis_res,
    Named("ave_dis") = ave_dis_res
  );
}


// [[Rcpp::export]]
List get_xF(NumericMatrix xL,
            double alpha,
            double alpha2,
            double lambda,
            double mu,
            double mu2
            ) {
  
  int frames  = xL.nrow();
  NumericMatrix xF = clone(xL); 
  NumericMatrix xP = clone(xL); 
  
  std::array<double, 2> e  = { 0, 0 };
  std::array<double, 2> y  = { 0, 0 };
  std::array<double, 2> vF  = { 0, 0 };
  
  int tandem_count = 0;
  double follower_dis = 0.0;
  
  for(int i_t = 1; i_t < frames; i_t++){
    // (1) proxy: Leader position cue
    //  xP(t) = (1-λ)xP(t-1) + λxL(t)
    xP[0] = (1 - lambda) * xP[0] + lambda * xL(i_t, 0);
    xP[1] = (1 - lambda) * xP[1] + lambda * xL(i_t, 1);
    
    //(2)  Follower's perception of cue
    //e(t) = xP(t) - xF(t-1)
    e[0]  = xP[0] - xF(i_t-1, 0);
    e[1]  = xP[1] - xF(i_t-1, 1);
    
    // (3) Follower's internal processing of the information
    // y(t) = (1 - μ)y(t-1) + μe(t);
    y[0] = mu2 * y[0] + mu * e[0] * 0.8;
    y[1] = mu2 * y[1] + mu * e[1] * 0.8;
    
    // (4) Incorporate internal processing to locomotion
    // vF(t) = (1-α)vF(t-1) + αy(t)
    vF[0] = alpha2 * vF[0] + alpha * y[0]; 
    vF[1] = alpha2 * vF[1] + alpha * y[1];
    //vF[0] += alpha * y[0] - vF[0];
    //vF[1] += alpha * y[1] - vF[1];
    
    // (5) follower locomotion
    // xF(t) = vF(t) + xF(t-1)
    xF(i_t, 0) = xF(i_t-1, 0) + vF[0]; 
    xF(i_t, 1) = xF(i_t-1, 1) + vF[1]; 
  }
  return List::create(
    Named("xF") = xF,
    Named("xP") = xP
  );
}

