/* Scan all 2^32 input pairs of a two-argument posit16 function for results
   near a rounding midpoint.  Used by tools/gen_elementary.py --generate.

   Usage: scan_hard2 pow|atan2|atan2pi FIRST LAST
   Scans first arguments FIRST..LAST (hex, inclusive) against all second
   arguments.  Prints "a b" (hex) for every pair whose double approximation
   (the same formula posit.c uses) lies within a relative distance of 2^-36
   of a midpoint.  The exact results are then checked with MPFR.  The margin
   of 2^-36 is far wider than the double's error, so every pair whose exact
   result is within 2^-40 of a midpoint is listed.  */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "posit.h"

#define PI_D 0x1.921fb54442d18p+1

static double val[0x8000]; /* positive posit values */
static double mid[0x8000]; /* mid[u]: midpoint between u and u + 1 */

/* Value of an n-bit posit, n <= 32, from Section 3.3.  */
static double posit_value(unsigned long bits, int n)
{
  int k = 0, i, r, e = 0, m = 0;
  double f = 0.0;
  int s = (int)((bits >> (n - 1)) & 1);
  int first = (int)((bits >> (n - 2)) & 1);

  while (k < n - 1 && (int)((bits >> (n - 2 - k)) & 1) == first)
    k++;
  r = first ? k - 1 : -k;
  i = k + 1;
  for (int j = 0; j < 2; j++, i++)
    e = 2 * e + (i < n - 1 ? (int)((bits >> (n - 2 - i)) & 1) : 0);
  for (; i < n - 1; i++)
    f += (double)((bits >> (n - 2 - i)) & 1) * ldexp(1.0, -++m);
  return ((1 - 3 * s) + f) * ldexp(1.0, (1 - 2 * s) * (4 * r + e + s));
}

static int near_midpoint(double y)
{
  double a = fabs(y);
  unsigned u;

  if (!(a > val[1] && a < val[0x7FFF])) /* saturates, zero, inf or NaN */
    return 0;
  u = p16_from_double(a).v;
  if (val[u] > a)
    u--;
  if (val[u] == a)
    return 0; /* exactly a posit */
  return fabs(a - mid[u]) < ldexp(mid[u], -36);
}

int main(int argc, char **argv)
{
  unsigned long first, last;
  int fn;

  if (argc != 4) {
    fprintf(stderr, "usage: %s pow|atan2|atan2pi FIRST LAST\n", argv[0]);
    return 2;
  }
  fn = strcmp(argv[1], "pow") == 0     ? 0
       : strcmp(argv[1], "atan2") == 0 ? 1
       : strcmp(argv[1], "atan2pi") == 0 ? 2
                                         : -1;
  if (fn < 0)
    return 2;
  first = strtoul(argv[2], NULL, 16);
  last = strtoul(argv[3], NULL, 16);

  for (unsigned u = 1; u < 0x8000; u++)
    val[u] = posit_value(u, 16);
  for (unsigned u = 1; u < 0x7FFF; u++)
    mid[u] = posit_value((u << 1) | 1, 17);

  for (unsigned long a = first; a <= last; a++) {
    posit16_t pa = { .v = (unsigned short)a };
    double da = p16_to_double(pa);
    if (a == 0x8000)
      continue;
    for (unsigned long b = 0; b < 0x10000; b++) {
      posit16_t pb = { .v = (unsigned short)b };
      double db = p16_to_double(pb), y;
      if (b == 0x8000)
        continue;
      if (fn == 0) {
        if (da == 0.0 || db == 0.0)
          continue;
        if (da < 0 && db != floor(db))
          continue;
        y = pow(fabs(da), db);
      } else {
        if (da == 0.0 && db == 0.0)
          continue;
        /* posit.c handles small angles exactly; see div_below16.  */
        if (fn == 1 && da > 0 && db != 0.0 && ilogb(db) - ilogb(da) <= -14)
          continue;
        y = atan2(db, da); /* standard order: angle of a + ib */
        if (fn == 2)
          y /= PI_D;
      }
      if (near_midpoint(y))
        printf("%04lX %04lX\n", a, b);
    }
  }
  return 0;
}
