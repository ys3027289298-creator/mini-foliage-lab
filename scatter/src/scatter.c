/* scatter */
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#include <stdio.h>
#include <math.h>
static int failures=0;
static void check(const char*n,int ok){printf("%s=%d\n",n,ok?1:0);if(!ok)failures++;}

/* scatter: poisson-disk style rejection sampling */
static double dist2(double ax,double ay,double bx,double by){
    double dx=ax-bx, dy=ay-by; return dx*dx+dy*dy;
}
static int accept(const double* xs,const double* ys,int n,double x,double y,double r){
    if(!xs||!ys||n<0||r<=0.0) return -1;
    for(int i=0;i<n;i++) if(dist2(x,y,xs[i],ys[i]) < r*r) return 0;
    return 1;
}
/* expected trials grow as the area ratio */
static double trials(double r, double area) {
    if(r<=0.0||area<=0.0) return -1.0;
    return area / (r*r);
}
int main(void) {
    double xs[2]={0,10}, ys[2]={0,10};
    check("accept", accept(xs,ys,2, 5,5, 1.0)==1);
    check("reject", accept(xs,ys,2, 0.5,0, 1.0)==0);
    check("bad", accept(NULL,ys,2,0,0,1.0)==-1);
    check("trials", trials(1.0, 100.0)==100.0);
    check("t_bad", trials(0.0,1.0)<0.0);

    printf("all_ok=%d\n", failures==0);
    return failures==0?0:1;
}
