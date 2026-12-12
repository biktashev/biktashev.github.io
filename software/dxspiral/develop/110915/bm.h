/* ====================================================================== */
/* This file is part of DXSpiral, version 1.1 last updated Thu 15 Sep 2011 21:16:24 BST */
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
/* Banded matrix handling routines */

#ifndef __BM_H__
#define __BM_H__
#include "extern.h"

EXTERN void *bm_alloc   (int n, int kl, int ku);
EXTERN void *bm_alloc_c (int n, int kl, int ku);
EXTERN void  bm_mult_c  (int n, Complex16 *x, Complex16 *y);
EXTERN void  bm_lu      (double *ab, int n, int kl, int ku, int *ipiv);
EXTERN void  bm_lu_c    (Complex16 *ab, int n, int kl, int ku, int *ipiv);
EXTERN inline int  bm_index (int i, int j, int n, int kl, int ku);

#endif /* __BM_H__ */
