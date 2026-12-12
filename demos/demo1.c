#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include <time.h>
#include <posit.h>

float gen_random() {
  float x = drand48();
  return expf(20.0 * x - 10.0);
}

int main(void) {
  srand48(time(NULL));
  
  for (int iter = 0; iter < 20; iter++) {
    float x = gen_random();
    float y = gen_random();
    float z = x + y;

    posit16_t xx = ftop16(x);
    posit16_t yy = ftop16(y);
    posit16_t zz = padd16(xx, yy);
    
    float zzz = ptof16(zz);
    float diff = z - zzz;

    printf("%20.12f %20.12f %20.12f\n", x, y, diff);
  }
  return 0;
}

