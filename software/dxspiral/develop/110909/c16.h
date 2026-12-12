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
