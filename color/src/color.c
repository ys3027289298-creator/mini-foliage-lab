/* color */
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#include <stdio.h>
#include <math.h>
static int failures=0;
static void check(const char*n,int ok){printf("%s=%d\n",n,ok?1:0);if(!ok)failures++;}

/* color: two-sided blade shading, front and back differ */
static int front_facing(double dot_view_normal) {
    return dot_view_normal >= 0.0 ? 1 : 0;
}
static double pick(double front, double back, int is_front) {
    return is_front ? front : back;
}
/* translucency adds light passing through when back-lit */
static double translucency(double dot_light, double strength) {
    if (strength < 0.0) return -1.0;
    double t = -dot_light;
    return t > 0.0 ? t * strength : 0.0;
}
int main(void) {
    check("front", front_facing(1.0) == 1);
    check("back", front_facing(-1.0) == 0);
    check("pick", pick(1.0, 2.0, 0) == 2.0);
    check("transl", translucency(-1.0, 0.5) > 0.0);
    check("no_transl", translucency(1.0, 0.5) == 0.0);
    check("t_bad", translucency(0.0, -1.0) < 0.0);

    printf("all_ok=%d\n", failures==0);
    return failures==0?0:1;
}
