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
/* Newton iteration for the nonlinear problem */

#include <stdio.h>
#include <stdlib.h>

#include "dx.h"
#include "arlapack.h"
#include "bm.h"
#include "sol.h"
#include "csol.h"
#include "comp.h"
#include "io.h"
#include "myalloc.h"
#define OWN
#include "newton.h"

/* A Newton step with solution S and Jacobi matrix bm.                    */
/* Parameters istar,jstar,kstar indicate the location of the pinned point */
/* and ustar its value                                                    */
double newton (Sol *s, double *bm, int istar, int jstar, int kstar, double ustar) {
  char trans = 'N';
  /* See description of LAPACK funtion dgbtrs () for the meaning of */
  /* m_rows, n_cols, ldab, ldb, nrhs, info, ipiv, kl, ku            */
  int j, min_j, max_j, j_fix, m_rows, n_cols, ldab, ldb, nrhs, info;
  int *ipiv, kl, ku, nr, nv, nt, ntot;

  double *bvec, *sol0, *sol1;
  double coef, domega, norm;

  nv   = s->nv;
  nt   = s->nt;
  nr   = s->nr;
  ntot = s->ntot;

  /* Parameters of banded matrix */
  kl     = nv*nt; /* number of nonzero subdiagonals */
  ku     = nv*nt; /* number of nonzero superdiagonals */
  ldab   = 2*kl+ku+1;
  ldb    = ntot; /* size of the right-hand side vector */
  nrhs   = 2;    /* number of right-hand sides to solve for - by Sherman and Morrison */
  m_rows = ntot; /* number of rows */
  n_cols = ntot; /* number of columns */

  ipiv = (int    *) CALLOC (ntot * 1, sizeof (int));
  bvec = (double *) CALLOC (ntot * 2, sizeof (double));
  sol0 = (double *) CALLOC (ntot * 1, sizeof (double));
  sol1 = (double *) CALLOC (ntot * 1, sizeof (double));

  /* Compute two right-hand sides */
  comp_rhs              (s, &bvec[0]);      /* first right-hand side F(x)      */
  comp_theta_derivative (s, &bvec[ldb], 1); /* second right-hand side u_\theta */
  for (j=0;j<ldb;j++) bvec[ldb+j]*=CCW;

  /* Index of the pinned variable in the big matrix */
  j_fix = nv*(nt*istar + jstar + 1) + kstar;
  COMMENT(5,"newton: index of the pinned variable in the big matrix is %d\n",j_fix);

  min_j = j_fix-kl;
  if (min_j<0) min_j = 0;
  
  max_j = j_fix+ku+1;
  if (max_j > ntot) max_j = ntot;
  
  /* We use Sherman-Morrison formula to enjoy bandness of the matrix */
  for (j = min_j; j < max_j; j++) {
    bm  [bm_index (j,j_fix,ntot,kl,ku)] = 1.0; /* pad with 1 over the bandwidth...         */
    bvec[j + ldb]                      -= 1.0; /* ... an compensate on the right-hand side */
  }

  /* LU-decompose... */
  bm_lu (bm, ntot, kl, ku, ipiv);
  /* ... and then solve for two different right-hand sides */
  dgbtrs_ (&trans, &n_cols, &kl, &ku, &nrhs, bm, &ldab, ipiv, 
	   bvec, &ldb, &info);

  if (info != 0) COMMENT(3,"info = %d != 0 after dgbtrs\n", info);

  for (j=0; j<ntot; j++) sol1[j] = bvec[j];

  /* Sherman-Morrison correction */
  coef = bvec[j_fix] / (1.0 + bvec[ldb + j_fix]);
  for (j=0; j<ntot; j++) sol1[j] -= coef*bvec[ldb+j];

  domega = sol1[j_fix];
  sol1[j_fix] = 0.0;

  /* add correction to omega */
  s->omega = s->omega - domega;

  /* add correction to solution */
  sol_to_vector (s, sol0);
  for (j = 0; j < ntot; j++)
    sol0[j] = sol0[j] - sol1[j]; 
  sol_from_vector (sol0, s);
  
  /* we don't need sol1 anymore so recycle it */
  norm = comp_rhs (s, sol1);

  /* cleanup */
  free (ipiv);
  free (bvec);
  free (sol0);
  free (sol1);

  return norm;
}
