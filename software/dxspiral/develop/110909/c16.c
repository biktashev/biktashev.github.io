/* ====================================================================== */
/* This file is part of DXSpiral, version 1.1 last updated Fri  9 Sep 2011 16:43:30 BST */
/*                                                                        */
/* DXSpiral is free software: you can redistribute it and/or modify       */
/* it under the terms of the GNU General Public License as published by   */
/* the Free Software Foundation, either version 3 of the License, or      */
/* (at your option) any later version.                                    */
/*                                                                        */
/* DXSpiral is distributed in the hope that it will be useful,            */
/* but WITHOUT ANY WARRANTY; without even the implied warranty of         */
/* MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the          */
/* GNU General Public License for more details.                           */
/*                                                                        */
/* You should have received a copy of the GNU General Public License      */
/* along with DXSpiral.  If not, see <http://www.gnu.org/licenses/>.      */
/* ====================================================================== */
/* Complex number arithmetics */

#include "string.h"
#include "c16.h"

/* Complex arithmetic */

/* Re part of product */
inline double re_prod (double r1, double i1, double r2, double i2) {
  return r1*r2 - i1*i2;
}

/* Im part of product */
inline double im_prod (double r1, double i1, double r2, double i2) {
  return r1*i2 + r2*i1;
}

/* Complex addition c = a+b */
inline void c16_add (Complex16 *a, Complex16 *b, Complex16 *c) {
  c->re = a->re + b->re;
  c->im = a->im + b->im;
}

/* Complex multiplication c = a*b */
inline void c16_mul (Complex16 *a, Complex16 *b, Complex16 *c) {
  Complex16 x, y;

  x.re = a->re; x.im = a->im;
  y.re = b->re; y.im = b->im;

  c->re = x.re * y.re - x.im * y.im;
  c->im = x.re * y.im + y.re * x.im;
}

/* Complex division c = a/b */
/* NB division by zero is not intercepted */
inline void c16_div (Complex16 *a, Complex16 *b, Complex16 *c) {
  Complex16 x, y, z;
  double s;

  x.re = a->re; x.im = a->im;
  y.re = b->re; y.im =-b->im;

  c16_mul (&x, &y, &z);

  s = b->re*b->re + b->im*b->im;

  c->re = z.re / s;
  c->im = z.im / s;
}

/* Copy src to dst */
inline void c16_copy (Complex16 *dst, Complex16 *src) {
  memcpy(dst,src,sizeof(Complex16));
}

/* Complex subtraction c = a-b */
inline void c16_sub (Complex16 *a, Complex16 *b, Complex16 *c) {
  c->re = a->re - b->re;
  c->im = a->im - b->im;
}

/* Square of the module */
inline double c16_mod2 (Complex16 *a) {
  double r=a->re;
  double i=a->im;
  return r*r+i*i;
}
