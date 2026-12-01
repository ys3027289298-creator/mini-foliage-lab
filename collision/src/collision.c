/* collision */
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#include <stdio.h>
#include <math.h>
static int failures=0;
static void check(const char*n,int ok){printf("%s=%d\n",n,ok?1:0);if(!ok)failures++;}

/* collision: a blade bends around the player instead of intersecting */
static double penetration(double bx,double by,double px,double py,double radius){
    double dx=bx-px, dy=by-py;
    double d=sqrt(dx*dx+dy*dy);
    if(radius<=0.0) return -1.0;
    return d < radius ? radius - d : 0.0;
}
/* push the blade out along the radial direction */
static int push(double* x,double* y,double px,double py,double pen){
    if(!x||!y||pen<0.0) return -1;
    double dx=*x-px, dy=*y-py;
    double d=sqrt(dx*dx+dy*dy);
    if(d<1e-9) return -2;
    *x += dx/d*pen; *y += dy/d*pen;
    return 0;
}
int main(void) {
    check("inside", penetration(0.5,0, 0,0, 1.0) > 0.0);
    check("outside", penetration(2,0, 0,0, 1.0) == 0.0);
    check("p_bad", penetration(0,0,0,0,0.0) < 0.0);
    double x=0.5,y=0;
    check("push", push(&x,&y,0,0,0.5)==0);
    check("pushed_out", fabs(sqrt(x*x+y*y) - 1.0) < 1e-6);
    check("degenerate", push(&(double){0},&(double){0},0,0,0.5)==-2);

    printf("all_ok=%d\n", failures==0);
    return failures==0?0:1;
}
