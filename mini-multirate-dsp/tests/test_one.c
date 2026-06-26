#include "multirate_core.h"
#include <stdio.h>
#include <stdlib.h>
int main(void) {
    printf("Test start\n"); fflush(stdout);
    double x[] = {1,2,3,4,5,6};
    size_t ol;
    double *y = downsample_direct(x, 6, 2, &ol);
    printf("ol=%zu y[0]=%g\n", ol, y ? y[0] : -1.0);
    free(y);
    printf("Test done\n");
    return 0;
}
