/* sway */
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#include <stdio.h>
#include <math.h>
static int failures=0;
static void check(const char*n,int ok){printf("%s=%d\n",n,ok?1:0);if(!ok)failures++;}

/* sway: wind bends a blade; stiffness limits the tip offset */
static double bend(double force, double stiffness) {
    if (stiffness <= 0.0) return -1.0;
    return force / stiffness;
}
/* the tip offset must stay under a fraction of the blade height */
static int stable(double offset, double height, double frac) {
    if (height <= 0.0 || frac <= 0.0) return -1;
    return offset <= height * frac ? 1 : 0;
}
int main(void) {
    check("bend", fabs(bend(2.0, 4.0) - 0.5) < 1e-9);
    check("stiffer_less", bend(2.0, 8.0) < bend(2.0, 4.0));
    check("b_bad", bend(1.0, 0.0) < 0.0);
    check("ok", stable(0.1, 1.0, 0.5) == 1);
    check("too_far", stable(0.9, 1.0, 0.5) == 0);
    check("s_bad", stable(0.1, 0.0, 0.5) == -1);

    printf("all_ok=%d\n", failures==0);
    return failures==0?0:1;
}
