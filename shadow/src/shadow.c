/* shadow */
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#include <stdio.h>
#include <math.h>
static int failures=0;
static void check(const char*n,int ok){printf("%s=%d\n",n,ok?1:0);if(!ok)failures++;}

/* foliage shadow: only nearby blades cast */
static double pixel_size(double width, double focal, double dist) {
    if (width <= 0.0 || focal <= 0.0 || dist <= 0.0) return -1.0;
    return width * focal / dist;
}
/* a blade matters while its shadow is at least a pixel */
static int casts(double px) { return px >= 1.0 ? 1 : 0; }
static double max_dist(double width, double focal) {
    if (width <= 0.0 || focal <= 0.0) return -1.0;
    return width * focal;
}
int main(void) {
    check("near", pixel_size(0.05, 500.0, 1.0) > 1.0);
    check("far", pixel_size(0.05, 500.0, 100.0) < 1.0);
    check("casts", casts(2.0) == 1);
    check("no_cast", casts(0.5) == 0);
    check("maxd", max_dist(0.05, 500.0) == 25.0);
    check("bad", pixel_size(0.0, 500.0, 1.0) < 0.0);

    printf("all_ok=%d\n", failures==0);
    return failures==0?0:1;
}
