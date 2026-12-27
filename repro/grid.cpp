#include <cmath>
#include <algorithm>
extern "C" void score_grid(int *n, double *x, double *y, double *u, double *v, int *keep, int *reset, double *dt, double *out) {
    for(int model=0; model<3; ++model) for(int j=0; j<=100; ++j) {
        double p=j/100., a=x[0], b=y[0], s=0, t=0;
        int start=0, count=0, steps=0;
        double lag=2*p/ *dt;
        int k=int(lag);
        double f=lag-k;
        for(int i=0; i<*n; ++i) {
            double old_a=a, old_b=b;
            if(reset[i]) {
                start=i;
                a=x[i]; b=y[i];
            } else if(model==0) {
                a=(1-p)*a+p*x[i];
                b=(1-p)*b+p*y[i];
            } else if(model==1) {
                int h=std::max(start,i-k), l=std::max(start,i-k-1);
                a=(1-f)*x[h]+f*x[l];
                b=(1-f)*y[h]+f*y[l];
            } else {
                double dx=x[i]-a, dy=y[i]-b, d=std::sqrt(dx*dx+dy*dy);
                if(d==0) {dx=1; dy=0; d=1;}
                a=x[i]-2*p*dx/d;
                b=y[i]-2*p*dy/d;
            }
            if(!keep[i]) continue;
            s+=(a-u[i])*(a-u[i])+(b-v[i])*(b-v[i]);
            ++count;
            if(i>0 && keep[i-1] && !reset[i]) {
                double dx=(a-old_a)-(u[i]-u[i-1]), dy=(b-old_b)-(v[i]-v[i-1]);
                t+=dx*dx+dy*dy;
                ++steps;
            }
        }
        out[101*model+j]=std::sqrt(s/count);
        out[303+101*model+j]=std::sqrt(t/steps);
    }
}
