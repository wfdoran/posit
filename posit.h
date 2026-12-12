#ifndef POSIT_H
#define POSIT_H

/* A C11 implementation of posit arithmetic (2022 standard).  */

#include <stdint.h>
#include <stdbool.h>

typedef struct {
  uint16_t v;
} posit16_t;

#define POSIT16_NAR_BITS    (UINT16_C(0x8000))
#define POSIT16_ZERO_BITS   (UINT16_C(0x0000))
#define POSIT16_ONE_BITS    (UINT16_C(0x4000))
#define POSIT16_MAXPOS_BITS (UINT16_C(0x7FFF))
#define POSIT16_MINPOS_BITS (UINT16_C(0x0001))

#define POSIT16_NAR    ((posit16_t) {.v = POSIT16_NAR_BITS})
#define POSIT16_ZERO   ((posit16_t) {.v = POSIT16_ZERO_BITS})
#define POSIT16_ONE    ((posit16_t) {.v = POSIT16_ONE_BITS})
#define POSIT16_MAXPOS ((posit16_t) {.v = POSIT16_MAXPOS_BITS})
#define POSIT16_MINPOS ((posit16_t) {.v = POSIT16_MINPOS_BITS})

/* 5.2 Basic functions of one posit value argument. */

posit16_t pneg16(posit16_t x);

posit16_t pabs16(posit16_t x);

posit16_t psign16(posit16_t x);

posit16_t pnearest16(posit16_t x);

posit16_t pceil16(posit16_t x);

posit16_t pfloor16(posit16_t x);

posit16_t pnext16(posit16_t x);

posit16_t pprior16(posit16_t x);

/* 5.3 Comparison functions of two posit value arguments. */

bool pcmpeq16(posit16_t a, posit16_t b);

bool pcmpneq16(posit16_t a, posit16_t b);

bool pcmpgt16(posit16_t a, posit16_t b);

bool pcmpge16(posit16_t a, posit16_t b);

bool pcmplt16(posit16_t a, posit16_t b);

bool pcmple16(posit16_t a, posit16_t b);


/* 5.4 Arithmetic functions of two posit value arguments. */

posit16_t padd16(posit16_t a, posit16_t b);

posit16_t psub16(posit16_t a, posit16_t b);

posit16_t pmul16(posit16_t a, posit16_t b);

posit16_t pdiv16(posit16_t a, posit16_t b);

/* Conversions between posit16 and IEEE 754 float/double (Section 6.5).

   float and double must be IEEE 754 binary32 and binary64; posit.c checks
   this at compile time.  The conversions work on bit patterns, so they do
   not depend on the floating-point environment (rounding mode,
   flush-to-zero or denormals-are-zero) and raise no floating-point
   exceptions.

   ptof16, ptod16: every posit16 value is exactly representable as a float
   and as a double, so these never round.  Zero gives +0.0.  NaR gives the
   positive quiet NaN with an all-zero payload (0x7FC00000 and
   0x7FF8000000000000).

   ftop16, dtop16: +0.0 and -0.0 give zero.  Infinities and every NaN
   (quiet or signaling, any sign or payload) give NaR.  Other values are
   rounded per Section 4.1.  Values beyond maxPos saturate to +-maxPos and
   nonzero values below minPos (including all subnormals) to +-minPos;
   they never become NaR or zero.  */
float ptof16(posit16_t a);

double ptod16(posit16_t a);

posit16_t ftop16(float x);

posit16_t dtop16(double x);


#endif
