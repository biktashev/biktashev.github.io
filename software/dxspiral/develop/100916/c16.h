/* Complex number arithmetics */

#ifndef __C16_H__
#define __C16_H__
#include "extern.h"

typedef struct {
  double re, im;
} Complex16;

EXTERN inline double re_prod (double r1, double i1, double r2, double i2);
EXTERN inline double im_prod (double r1, double i1, double r2, double i2);
EXTERN inline void   c16_add (Complex16 *a, Complex16 *b, Complex16 *c);
EXTERN inline void   c16_mul (Complex16 *a, Complex16 *b, Complex16 *c);
EXTERN inline void   c16_div (Complex16 *a, Complex16 *b, Complex16 *c);
EXTERN inline void   c16_copy (Complex16 *dst, Complex16 *src);
EXTERN inline void   c16_sub (Complex16 *a, Complex16 *b, Complex16 *c);
EXTERN inline double c16_mod2 (Complex16 *a);

#endif /* __C16_H__ */
