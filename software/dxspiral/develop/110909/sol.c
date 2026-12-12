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
/* Generic operations with Sol data structure */

#include <assert.h>
#include <math.h>
#include <stdlib.h>

#include "dx.h"
#include "io.h"
#include "myalloc.h"

/* Allocates and returns a Sol object */
/* nv - number of variables in reaction-diffusion system */
/* nt - number of angular points */
/* nr - number of radial points */
Sol *sol_alloc (int nv, int nt, int nr) {
  int i, j;
  Sol *s;

  assert(nv>0);
  assert(nt>1);
  assert(nr>0);
  s = (Sol *) MALLOC (sizeof (Sol));
  s->nv = nv;
  s->nt = nt;
  s->nr = nr;
  s->circles = (Circle *) MALLOC (sizeof (Circle) * nr);
  s->u0 = (double *) CALLOC (nv, sizeof (double));
  for (i=0; i<nr; i++) {
    s->circles[i].uu    = (double **) MALLOC (nt * sizeof (double *));
    s->circles[i].uu[0] = (double * ) CALLOC (nv*nt, sizeof (double));
    for (j=1; j<nt; j++)
      s->circles[i].uu[j] = s->circles[i].uu[0] + j*nv;
  }
  sol_complete(s);
  return s;
}
/* ========================================================================= */

/* free Sol object */
void sol_free (Sol *s) {
  int i;

  if (s == NULL) {
    COMMENT(0,"sol_free () called with NULL argument\n");
    return;
  }
  for (i = 0; i < s->nr; i++) {
    free (s->circles[i].uu[0]);
    free (s->circles[i].uu);
  }
  free (s->circles);
  free (s->u0);
  free (s);
}
/* ========================================================================= */

/* Complete Sol object by fixing dependent fields */
void sol_complete (Sol *s) {
  int nr = s->nr;
  int nt = s->nt;
  int nv = s->nv;
  s->ntot = nv*(nr*nt+1);
  s->rm = s->circles[0].r;
  s->rp = s->circles[nr-1].r;
}
/* ========================================================================= */

/* Make a copy of a Sol object */
Sol *sol_copy (Sol *s) {
  int nv = s->nv;
  int nt = s->nt;
  int nr = s->nr;
  int i, j, k;
  Sol *S = sol_alloc (nv, nt, nr);

  S->omega = s->omega;
  for (i=0; i<nv; i++) S->u0[i] = s->u0[i];

  for (i=0; i<nr; i++) {
    S->circles[i].r = s->circles[i].r;
    for (j=0; j<nt; j++)
      for (k=0; k<nv; k++)
	S->circles[i].uu[j][k] = s->circles[i].uu[j][k];
  }

  sol_complete(S);
  return S;
}

/* ========================================================================= */

/* Take Sol field values from a double-valued vector u of length s->ntot */
void sol_to_vector (Sol *s, double *u) {
  int nr = s->nr;
  int nt = s->nt;
  int nv = s->nv;
  int i, j, k;

  for (i=0; i<nv; i++) u[i] = s->u0[i];

  for (i=0; i<nr; i++)
    for (j=0; j<nt; j++)
      for (k=0; k<nv; k++)
	u[nv*(nt*i+j+1)+k]= s->circles[i].uu[j][k];
}
/* ========================================================================= */

void sol_from_vector (double *u, Sol *s) {
  int nr = s->nr;
  int nt = s->nt;
  int nv = s->nv;
  int i, j, k;

  for (i=0; i<nv; i++) s->u0[i] = u[i];

  for (i=0; i<nr; i++)
    for (j=0; j<nt; j++)
      for (k=0; k<nv; k++)
	s->circles[i].uu[j][k] = u[nv*(nt*i+j+1)+k];
}
/* ========================================================================= */

void sol_dot_product (Sol *A, Sol *B, double *result) {
  int nr = A->nr;
  int nt = A->nt;
  int nv = A->nv;
  int i, j, k;
  double rA, rB, r0, r1, r2, dtheta, ds;
  double a, b;

  /* Check grid compatibility assuming they are regular - do that everywhere? */
  if (nr!=B->nr || nt!=B->nt || nv!=B->nv) {
    COMMENT(0,"different grids in sol_dot_product: (%d,%d,%d) != (%d,%d,%d)\n",nv,nt,nr,B->nv,B->nt,B->nr);
    return;
  }

  rA = A->circles[A->nr-1].r;
  rB = B->circles[B->nr-1].r;

  if (rA != rB) {
    COMMENT(0,"different disk radii in sol_dot_product: %g != %g\n",rA,rB);
    return;
  }

  *result = 0.0;

  /* Contribution of the origin */
  r0 = A->circles[0].r;
  ds = pi*r0*r0/4.0;
  for (k = 0; k < nv; k++) {
    a = A->u0[k];
    b = B->u0[k];
    *result += a*b*ds;
  }

  /* Contribution of the circles */
  dtheta = twopi/(double)nt;
  for (i=0; i<nr; i++) {
    r0 = i ? A->circles[i-1].r : 0.0;
    r1 = A->circles[i].r;
    r2 = (i<nr-1) ? A->circles[i+1].r : r1;
    ds = dtheta * r1 * (r2-r0) * 0.5;
    for (j = 0; j < nt; j++) {
      for (k = 0; k < nv; k++) {
	a = A->circles[i].uu[j][k];
	b = B->circles[i].uu[j][k];
	*result += a*b*ds;
      }
    }
  }
}
/* ========================================================================= */

/* Returns a new Sol object with homogeneous r grid */
/* and interpolates the solution to it from s       */
/* to_nr - new number of radial grid points         */
/* to_nt - new number of angular grid points        */
Sol *sol_regrid (Sol *s, int to_nt, int to_nr) {
  int i, j, k, fr0, fr1, ft0, ft1;
  double r, r0, r1, t0, t1, t, p, q;
  double *u00, *u01, *u10, *u11, *u;
  int nv=s->nv;
  Sol *S = sol_alloc (nv, to_nt, to_nr);

  S->omega = s->omega;
  for (k=0; k<nv; k++) S->u0[k] = s->u0[k];

  for (i=0; i<to_nr; i++) {

    /* The new r (make sure the outer radius = s->rp) */
    S->circles[i].r = r = ((double)(i+1))/((double)to_nr)*(s->rp);

    /* r is between old circles fr0 and fr1  */
    /* (the old r-grid is assumed monotonic) */
    for (fr1=0; fr1<s->nr-1; fr1++) if (s->circles[fr1].r > r) break;
    fr0 = fr1-1;

    r0 = fr1 ? (s->circles[fr0].r) : 0;
    r1 = s->circles[fr1].r;
    p = (r-r0)/(r1-r0);

    for (j=0; j<to_nt; j++) {

      /* the new point is between these two old rays ft0 and ft1 */
      ft0 = floor( ((double)j)  / ((double)to_nt) * ((double)(s->nt)) ); 
      ft1 = ft0 + 1;
      if (ft1 >= s->nt) ft1 -= s->nt;

      t0 = ((double)ft0)/((double)(s->nt))*twopi; 
      t1 = ((double)ft1)/((double)(s->nt))*twopi; 
      t =  ((double)j  )/((double)to_nt  )*twopi;
      q = (t-t0)/(t1-t0);

      u00 = fr1 ? (s->circles[fr0].uu[ft0]) : s->u0;
      u01 = fr1 ? (s->circles[fr0].uu[ft1]) : s->u0;
      u10 = s->circles[fr1].uu[ft0];
      u11 = s->circles[fr1].uu[ft1];
      u = S->circles[i].uu[j];
      /* bilinear interpolation */
      for (k=0; k<s->nv; k++) 
	 u[k] = u00[k]*(1-p)*(1-q) + u01[k]*(1-p)*q + u10[k]*p*(1-q) + u11[k]*p*q;

    }
  }

  /* the old one will not be needed any more */
  sol_free (s);

  /* set the exremal radii etc */
  sol_complete(S);
  return S;
}
/* ========================================================================= */

/* Rescale given Sol object with regular r-grid to new outer radius */
void sol_rescale (Sol *s, double R) {
  int i;
  int nr = s->nr;
  for (i=0; i<nr-1; i++)
    s->circles[i].r = ((double)(i+1)/(double)nr)*R;
  s->circles[nr-1].r = R; /* we want this one to be exact */
  sol_complete(s);
}

/* ========================================================================= */

/* Find a pinning point in the given circle */
int sol_pinpoint (Sol *s,int istar,int kstar,double ustar) {
  int j;

  for (j=0; j<(s->nt - 1); j++)
    if (s->circles[istar].uu[j+0][kstar] <= ustar &&  s->circles[istar].uu[j+1][kstar] >  ustar )  
      return j; /* success */

  return -1; /* failure */
}
/* ========================================================================= */


/* Returns value of k-th component of s at (x,y) by bilinear interpolation   */
/* In (x,y) coords, our disk is inscribed in the square size x size          */
double sol_get_u_xy (Sol *s, double x, double y, double size, int k) {
  int nr = s->nr;
  int nt = s->nt;
  int nv = s->nv;

  int fr0, fr1, ft0, ft1;
  double rp, r, t;
  double r0, r1, t0, t1, u00, u01, u10, u11, p, q;

  if (x>size || y>size || x<0 || y<0) return UNDEF_VAL;
  if (k<0 || k>=nv) return UNDEF_VAL;

  x -= size/2;
  y -= size/2;

  rp = s->circles[nr-1].r; /* could have used s->rp ? */
  r = rp*hypot(x,y)/(0.5*size);
  if (r > rp) return UNDEF_VAL;
  if (r == 0) return s->u0[k];
  for (fr1=0; fr1<nr-1; fr1++) if (s->circles[fr1].r >= r) break;
  fr0=fr1-1;
  r0 = fr1 ? (s->circles[fr0].r) : 0;
  r1 = s->circles[fr1].r;
  p = (r-r0)/(r1-r0);

  t=atan2(y,x);
  while (t<0) t+=twopi;
  ft0 = floor((double)nt * t / twopi );
  ft1 = (ft0<nt-1) ?  (ft0 +1) : 0;
  t0 = twopi*(double)(ft0)/(double)nt; 
  t1 = twopi*(double)(ft0+1)/(double)nt; 
  q = (t-t0)/(t1-t0);

  u00 = fr1 ? (s->circles[fr0].uu[ft0][k]) : s->u0[k];
  u01 = fr1 ? (s->circles[fr0].uu[ft1][k]) : s->u0[k];
  u10 = s->circles[fr1].uu[ft0][k];
  u11 = s->circles[fr1].uu[ft1][k];

  /* bilinear interpolation */
  return u00*(1-p)*(1-q) + u01*(1-p)*q + u10*p*(1-q) + u11*p*q;

}
/* ========================================================================= */

/* Returns a new solution which is a weighted average of the given two:      */
/* s0 for f=0 and s1 for f=1.  						     */
/* Fraction f is expected to be between 0 and 1 but this is not checked.     */
/* Formats of s0 and s1 are presumed to be the same but this is not checked. */
Sol *sol_wavg(Sol *s0, Sol *s1, double f) {
  int i, j, k;
  int nr = s0->nr;
  int nt = s0->nt;
  int nv = s0->nv;
  Sol *S=sol_copy(s0);

  S->omega = (1-f)*(s0->omega) + f*(s1->omega);

  for (k=0; k<nv; k++) 
    S->u0[k] = (1-f)*(s0->u0[k]) + f*(s1->u0[k]);

  for (i=0; i<nr; i++)
    for (j=0; j<nt; j++)
      for (k=0; k<nv; k++)
	  S->circles[i].uu[j][k] = (1-f)*(s0->circles[i].uu[j][k]) + f*(s1->circles[i].uu[j][k]);

  return S;
}
/* ========================================================================= */
