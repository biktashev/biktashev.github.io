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
/* Computations involving complex solutions */

#include <assert.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "dx.h"
#include "dxlin.h"
#include "arlapack.h"
#include "bm.h"
#include "c16.h"
#include "comp.h"
#include "fornberg.h"
#include "io.h"
#include "myalloc.h"

/* ========================================================================= */
/* Computes the translational "Goldstone Mode" and returns it in c, */
/* as defined in Biktasheva etal 2009 PRE 79, 056702; n=1 or -1     */
void comp_trans_gm (Sol *s, CSol *c, int n) {
  int nv = s->nv;
  int nt  = s->nt;
  int nr  = s->nr;
  int ntot = s->ntot;
  int i, j, k, I;
  double *u_r, *u_t;
  double rm, r, u1, u2, u_x, u_y, theta, sint, cost;
  Complex16 *z;

  if (n*n != 1) {
    COMMENT(0,"n=%d != 1 nor -1 in sol_get_translational_em (), exiting\n",n);
    exit (0);
  }

  if (nv != c->nv || nt != c->nt || nr != c->nr) {
    COMMENT(0,"grid mismatch in comp_trans_gm (), exiting\n");
    exit (0);
  }

  if (((nt/4)*4)!=nt) {
    COMMENT(0,"ntheta in comp_trans_gm() is %d, must be divisible by 4, exiting\n",s->nt);
    exit (0);
  }

  /* compute radial and angular derivatives */
  u_r = (double *) CALLOC (ntot, sizeof (double));
  u_t = (double *) CALLOC (ntot, sizeof (double));
  comp_theta_derivative  (s, u_t, 1);
  comp_radius_derivative (s, u_r, 1, 1);

  /* only to transfer the r-grid */
  csol_set_re_sol (c, s);

  rm = s->circles[0].r; /* same as s->rm ? */

  /* Compute u_x \mp i u_y in the origin as in Cartesian coord 	*/
  /* Here we need nt divisible by 4 */
  /* NB: rewrite it to use all inner circle points ? */
  for (k=0; k<nv; k++) {
    u2 = s->circles[0].uu[0   ][k]; /* x=rm, y=0 */
    u1 = s->circles[0].uu[nt/2][k]; /* x=-rm, y=0 */
    u_x = (u2 - u1)/(2.0*rm);
    c->c0[k].re = -0.5*u_x; /* lost -1/2 found ... */

    u2 = s->circles[0].uu[nt/4  ][k]; /* x=0, y=rm */
    u1 = s->circles[0].uu[3*nt/4][k]; /* x=0, y=-rm */
    u_y = (u2 - u1)/(2.0*rm);
    c->c0[k].im = -0.5*(-n)*u_y; /* lost -1/2 found and sign corrected ... */
  }

  /* Compute it everywhere else as a combination of u_r and u_\theta */
  for (i=0; i<nr; i++) {
    r = s->circles[i].r;
    for (j=0; j<nt; j++) {
      theta = twopi * (double)j  / (double)nt;
      sint = sin (theta);
      cost = cos (theta);
      for (k = 0; k < nv; k++) {
	I = nv*(i*nt + j  + 1) + k;
	z = &c->ccircles[i].cc[j][k];
	z->re = -0.5*   (cost*u_r[I] - sint*u_t[I]/r); /* lost -2 found ... */
	z->im = -0.5*(-n)*(sint*u_r[I] + cost*u_t[I]/r); /* lost -2 found and sign corrected ... */
      }
    }
  }
  free (u_r);
  free (u_t);
}
/* ========================================================================= */

/* Computes the rotational "Goldstone Mode" and returns it in c, */
/* as defined in Biktasheva etal 2009 PRE 79, 056702; n=0     */
extern void comp_rot_gm (Sol *s, CSol *c) {
  int nr  = s->nr;
  int nt  = s->nt;
  int nv = s->nv;
  int ntot = s->ntot;
  int i, j, k, I;
  double *u_t;

  if (nv != c->nv || nt != c->nt || nr != c->nr) {
    COMMENT(0,"grid mismatch in comp_ro_gm (), exiting\n");
    exit (0);
  }

  u_t = (double *) CALLOC (ntot, sizeof (double));

  csol_set_re_sol (c, s);

  comp_theta_derivative (s, u_t, 1);

  for (k=0; k<nv; k++) {
    c->c0[k].re = 0.0;
    c->c0[k].im = 0.0;
  }

  for (i = 0; i < nr; i++) {
    for (j = 0; j < nt; j++) {
      for (k = 0; k < nv; k++) {
	I = nv*(nt*i + j + 1) + k;
	c->ccircles[i].cc[j][k].re = - u_t[I]; /* lost -1 found */
	c->ccircles[i].cc[j][k].im = 0.0;
      }
    }
  }

  free (u_t);
}
/* ========================================================================= */


/* Perform Cayley or Shift-Inverse transformation:                       */
/* compute such y that (L + I(\xi+i\kappa)) y = (L + I (\eta+i\kappa)) x */
/* or                  (L + I(    i\kappa)) y =  x                       */
double comp_trans (int n, Complex16 *x, Complex16 *y) {
  char trans = 'N';
  int i, j, min_j, max_j, info, n_cols, nrhs, ldb, ldab;
  double re, im;

  /* "The numerator of the opertor fraction" */
  if (Cayley) {
    /* z = (L + I \eta) x -> y*/
    for (i=0; i<n; i++) {
      min_j = i-kl;
      if (min_j<0) min_j=0;
      
      max_j = i+ku+1;
      if (max_j>n) max_j=n;
      
      y[i].re = y[i].im = 0.0;
      for (j = min_j; j < max_j; j++) {
	if (i == j) { /* we've got nonzero Im parts only on the main diagonal */
	  re = mat_eta[bm_index(i, j, ntot, kl, ku)].re;	      
	  im = mat_eta[bm_index(i, j, ntot, kl, ku)].im;
	  y[i].re += re_prod(x[j].re, x[j].im, re, im);
	  y[i].im += im_prod(x[j].re, x[j].im, re, im);
	} else { /* everywhere else it's real */
	  re = mat_eta[bm_index(i, j, ntot, kl, ku)].re;	      
	  y[i].re += re * x[j].re;
	  y[i].im += re * x[j].im;
	}
      }
    }
  } else {
    /* z=x -> y */
    memcpy(y,x,n*sizeof(Complex16));    
  }

  /* set other required input parameters */
  n_cols = n;
  nrhs   = 1;
  ldb    = n;
  ldab   = 2*kl + ku + 1;

  /* The operator division: solve the linear system  (L + I\xi) y = z for y */
  zgbtrs_ (&trans, &n_cols, &kl, &ku, &nrhs, mat_xi, &ldab, ipiv_c, y, &ldb, &info);

  if (info != 0)
    COMMENT(0,"after zgbtrs() in comp_trans(): info=%d\n", info);

  return 0;
}
/* ========================================================================= */
