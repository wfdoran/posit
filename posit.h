#ifndef POSIT_H
#define POSIT_H

/* A C11 implementation of posit arithmetic (2022 standard).  */

#include <stdint.h>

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

posit16_t padd16(posit16_t a, posit16_t b);

posit16_t psub16(posit16_t a, posit16_t b);

posit16_t pmul16(posit16_t a, posit16_t b);

posit16_t pdiv16(posit16_t a, posit16_t b);


#endif
