#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include <time.h>
#include <posit.h>

double gen_random() {
  double x = drand48();
  return exp(40.0 * x - 20.0);
}

int main(void) {
  srand48(time(NULL));
  
  for (int iter = 0; iter < 20; iter++) {
    double x = gen_random();
    double y = gen_random();
    double z = x + y;

    posit32_t xx = p32_from_double(x);
    posit32_t yy = p32_from_double(y);
    posit32_t zz = p32_add(xx, yy);
    
    double zzz = p32_to_double(zz);
    double diff = z - zzz;

    printf("%24.12f %24.12f %24.12f\n", x, y, diff);
  }
  return 0;
}

