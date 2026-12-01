/* lod */
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#include <stdio.h>
#include <math.h>
static int failures=0;
static void check(const char*n,int ok){printf("%s=%d\n",n,ok?1:0);if(!ok)failures++;}

/* foliage lod: instance count from screen density */
static double density(double spacing, double dist, double focal) {
    if (spacing <= 0.0 || dist <= 0.0 || focal <= 0.0) return -1.0;
    double px = spacing * focal / dist;
    return px > 0.0 ? 1.0 / (px * px) : 1e9;
}
static int keep(int total, double ratio) {
    if (total <= 0 || ratio < 0.0) return -1;
    int k = (int)(total * ratio);
    return k < 1 ? 1 : k;
}
int main(void) {
    check("far_denser", density(0.1, 10.0, 500.0) > density(0.1, 1.0, 500.0));
    check("ratio_pos", density(0.1, 5.0, 500.0) > 0.0);
    check("d_bad", density(0.0, 1.0, 500.0) < 0.0);
    check("keep", keep(1000, 0.5) == 500);
    check("keep_min", keep(1, 0.001) == 1);
    check("k_bad", keep(0, 0.5) == -1);

    printf("all_ok=%d\n", failures==0);
    return failures==0?0:1;
}
