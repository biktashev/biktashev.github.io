/* ====================================================================== */
/* This file is part of DXSpiral, version 1.1 last updated Fri 16 Sep 2011 11:57:44 BST */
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

#include <stdio.h>
#include <stdlib.h>

#include "dx.h"
#include "arlapack.h"
#include "bm.h"
#include "io.h"
#include "myalloc.h"

/* ========================================================================= */
/* allocates real banded matrix of size n with kl subdiagonals and ku superdiagonals */
void *bm_alloc (int n, int kl, int ku) {
  int ldab=2*kl+ku+1; /* leading dimension of matrix, see LAPACK manual */
  return CALLOC(ldab*n, sizeof(double));
}
/* ========================================================================= */

/* allocates complex banded matrix of size n with kl subdiagonals and ku superdiagonals */
void *bm_alloc_c (int n, int kl, int ku) {
  int ldab=2*kl+ku+1; /* leading dimension of matrix, see LAPACK manual */
  return CALLOC(ldab*n, sizeof(Complex16));
}
/* ========================================================================= */

/* computes y = bm * x */
void bm_mult_c (int n, Complex16 *x, Complex16 *y) {
  int i, j, min_j, max_j;
  double re;

  for (i=0; i<n; i++) {
    min_j = i-kl;
    if (min_j < 0) min_j = 0;
    max_j = i + ku + 1;
    if (max_j > n) max_j = n;
    y[i].re = y[i].im = 0.0;
    for (j = min_j; j < max_j; j++) {
      re = bm[bm_index(i, j, ntot, kl, ku)];	      
      y[i].re += re * x[j].re;
      y[i].im += re * x[j].im;
    }
  }
}
/* ========================================================================= */

/* Index to banded matrix such that */
/* A[bm_index(i, j, n, kl, ku)] points at the right position in A. */
/* Here the indices i and j are assumed to be in C-style, i.e. 0, ..., N-1 */
inline int bm_index(int i, int j, int n, int kl, int ku) {
  int ldab=2*kl+ku+1;
  int diff;

  diff = i-j;

  if (diff < -ku) {
    printf ("trying to address banded matrix above the upper diagonals, i = %d, j = %d, kl = %d, ku = %d, exiting\n", i, j, kl, ku);
    exit (-1);
  }

  if (diff > kl) {
    printf ("trying to address banded matrix below the lower diagonals, i = %d, j = %d, kl = %d, ku = %d, exiting\n", i, j, kl, ku);
    exit (-1);
  }

  return j*ldab + kl + ku + diff;
}
/* ========================================================================= */

/* LU decomposition of real banded matrix ab. */
/* Stores the pivoting information in ipiv */
/* n: size of the matrix, kl and ku: number of nonzero sub- and superdiagonals */
void bm_lu (double *ab, int n, int kl, int ku, int *ipiv) {
  int ldab=2*kl+ku+1;
  int m_rows, n_cols, info;

  m_rows = n_cols = n;

  dgbtrf_ (&m_rows, &n_cols, &kl, &ku, ab, &ldab, ipiv, &info);
  if (info != 0) COMMENT(3,"info = %d after dgbtrf in bm_lu\n", info);
}
/* ========================================================================= */

/* Same, for complex banded matrix ab */
void bm_lu_c (Complex16 *ab, int n, int kl, int ku, int *ipiv) {
  int ldab=2*kl+ku+1;
  int m_rows, n_cols, info;

  m_rows = n_cols = n;

  zgbtrf_ (&m_rows, &n_cols, &kl, &ku, ab, &ldab, ipiv, &info);
  if (info != 0) COMMENT(3,"info = %d after zgbtrf in bm_lu_c\n", info);
}
/* ========================================================================= */
