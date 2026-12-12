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
