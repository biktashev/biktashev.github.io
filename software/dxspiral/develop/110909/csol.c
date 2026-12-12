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
/* Generic operations with CSol data structure */

#include <assert.h>
#include <math.h>
#include <stdlib.h>

#include "dx.h"
#include "io.h"
#include "myalloc.h"

/* Allocates and returns a CSol object */
/* nv - number of variables in reaction-diffusion equation */
/* nt - number of angular points */
/* nr - number of radial points */
CSol *csol_alloc (int nv, int nt, int nr) {
  int i, j;
  CSol *cs;

  assert(nv>0);
  assert(nt>0);
  assert(nr>0);
  cs = (CSol *) MALLOC (sizeof (CSol));
  cs->nv = nv;
  cs->nt  = nt;
  cs->nr  = nr;
  cs->ccircles = (CCircle *) MALLOC (sizeof (CCircle) * nr);
  cs->c0 = (Complex16 *) CALLOC (nv, sizeof (Complex16));
  for (i=0; i<nr; i++)  {
    cs->ccircles[i].cc = (Complex16 **) MALLOC (nt * sizeof (Complex16 *));
    cs->ccircles[i].cc[0] = (Complex16 *) CALLOC (nv*nt, sizeof (Complex16));
    for (j=1; j<nt; j++)
      cs->ccircles[i].cc[j] = cs->ccircles[i].cc[0] + j*nv;
  }
  csol_complete(cs);
  return cs;
}
/* ========================================================================= */

/* free CSol object */
void csol_free (CSol *cs) {
  int i;

  if (cs == NULL) {
    COMMENT(0,"sol_free () called with NULL argument\n");
    return;
  }
  for (i = 0; i < cs->nr; i++) {
    free (cs->ccircles[i].cc[0]);
    free (cs->ccircles[i].cc);
  }
  free (cs->ccircles);
  free (cs->c0);
  free (cs);
}
/* ========================================================================= */

/* Complete CSol object by fixing dependent fields */
void csol_complete (CSol *cs) {
  int nr = cs->nr;
  int nt = cs->nt;
  int nv = cs->nv;
  cs->ntot = nv*(nr*nt+1);
  cs->rm = cs->ccircles[0].r;
  cs->rp = cs->ccircles[nr-1].r;
}
/* ========================================================================= */

/* Make a copy of a Sol object */
CSol *csol_copy (CSol *cs) {
  int nv = cs->nv;
  int nt = cs->nt;
  int nr = cs->nr;
  int i, j, k;
  CSol *CS = csol_alloc (nv, nt, nr);

  CS->omega = cs->omega;
  for (k=0; k<nv; k++) {
    CS->c0[k].re = cs->c0[k].re;
    CS->c0[k].im = cs->c0[k].im;
  }

  for (i=0; i<nr; i++) {
    CS->ccircles[i].r = cs->ccircles[i].r;
    for (j=0; j<nt; j++)
      for (k=0; k<nv; k++) {
	CS->ccircles[i].cc[j][k].re = cs->ccircles[i].cc[j][k].re;
	CS->ccircles[i].cc[j][k].im = cs->ccircles[i].cc[j][k].im;
      }
  }

  csol_complete(CS);
  return CS;
}

/* ========================================================================= */

/* Take CSol field values from a double-valued vector u of length 2*s->ntot */
void csol_from_vector (double *u, CSol *s) {
  int nv = s->nv;
  int nt =  s->nt;
  int nr =  s->nr;
  int i, j, k, index;

  for (i=0; i<s->nv; i++) {
    s->c0[i].re = u[2*i+0];
    s->c0[i].im = u[2*i+1];
  }

  for (i=0; i<nr; i++) {
    for (j=0; j<nt; j++) {
      for (k=0; k<nv; k++) {
	index = nv+k+j*nv+i*nv*nt;
	s->ccircles[i].cc[j][k].re = u[2*index+0];
	s->ccircles[i].cc[j][k].im = u[2*index+1];
      }
    }
  }
}
/* ========================================================================= */

/* Allocates and return Re part of cs as Sol object */
Sol *csol_get_re_sol (CSol *cs) {
  int nv = cs->nv;
  int nt =  cs->nt;
  int nr =  cs->nr;
  int i, j, k;
  Sol *s = sol_alloc (nv, nt, nr);

  s->omega = cs->omega;
  for (k=0; k<nv; k++)
    s->u0[k] = cs->c0[k].re;
  for (i=0; i<nr; i++) {
    s->circles[i].r = cs->ccircles[i].r;
    for (j=0; j<nt; j++)
      for (k=0; k<nv; k++)
	s->circles[i].uu[j][k] = cs->ccircles[i].cc[j][k].re;
  }
  sol_complete(s);
  return s;
}
/* ========================================================================= */

Sol *csol_get_im_sol  (CSol *cs) {
  int nv = cs->nv;
  int nt =  cs->nt;
  int nr =  cs->nr;
  int i, j, k;
  Sol *s = sol_alloc (nv, nt, nr);

  s->omega = cs->omega;
  for (k=0; k<nv; k++)
    s->u0[k] = cs->c0[k].im;
  for (i=0; i<nr; i++) {
    s->circles[i].r = cs->ccircles[i].r;
    for (j=0; j<nt; j++)
      for (k=0; k<nv; k++)
	s->circles[i].uu[j][k] = cs->ccircles[i].cc[j][k].im;
  }
  sol_complete(s);
  return s;
}
/* ========================================================================= */

/* Set Re part of cs to s; leave Im part unchanged */
void csol_set_re_sol (CSol *cs, Sol *s) {
  int nv = cs->nv;
  int nt =  cs->nt;
  int nr =  cs->nr;
  int i, j, k;
  assert(nv == s->nv);
  assert(nt == s->nt);
  assert(nr == s->nr);

  cs->omega = s->omega;
  for (k=0; k<nv; k++)
    cs->c0[k].re = s->u0[k];
  for (i=0; i<nr; i++) {
    cs->ccircles[i].r = s->circles[i].r;
    for (j=0; j<nt; j++)
      for (k=0; k<nv; k++)
	cs->ccircles[i].cc[j][k].re = s->circles[i].uu[j][k];
  }
  csol_complete(cs);
}
/* ========================================================================= */

/* Set Im part of cs to s; leave Re part unchanged */
void csol_set_im_sol (CSol *cs, Sol *s) {
  int nv = cs->nv;
  int nt =  cs->nt;
  int nr =  cs->nr;
  int i, j, k;
  assert(nv == s->nv);
  assert(nt == s->nt);
  assert(nr == s->nr);

  cs->omega = s->omega;
  for (k=0; k<nv; k++)
    cs->c0[k].im = s->u0[k];
  for (i=0; i<nr; i++) {
    cs->ccircles[i].r = s->circles[i].r;
    for (j=0; j<nt; j++)
      for (k=0; k<nv; k++)
	cs->ccircles[i].cc[j][k].im = s->circles[i].uu[j][k];
  }
  csol_complete(cs);
}
/* ========================================================================= */

void csol_dot_product (CSol *A, CSol *B, Complex16 *result) {
  int nr = A->nr;
  int nt = A->nt;
  int nv = A->nv;
  int i, j, k;
  double rA, rB, r0, r1, r2, dtheta, ds;
  double re1, re2, im1, im2;

  /* Check grid compatibility assuming they are regular - do that everywhere? */
  if (nr!=B->nr || nt!=B->nt || nv!=B->nv) {
    COMMENT(0,"different grids in csol_dot_product: (%d,%d,%d) != (%d,%d,%d)\n",nv,nt,nr,B->nv,B->nt,B->nr);
    return;
  }

  rA = A->ccircles[A->nr-1].r;
  rB = B->ccircles[B->nr-1].r;

  if (rA != rB) {
    COMMENT(0,"different disk radii in csol_dot_product: %g != %g\n",rA,rB);
    return;
  }


  result->re = 0.0;
  result->im = 0.0;

  /* Contribution of the origin */
  r0 = A->ccircles[0].r;
  ds = pi*r0*r0/4.0;
  for (k = 0; k < nv; k++)    {	    
    re1 = A->c0[k].re;
    /* NB: first multiplier taken complex conjugate */
    im1 =-A->c0[k].im; 
    re2 = B->c0[k].re;
    im2 = B->c0[k].im;
    result->re += (re1*re2 - im1*im2) * ds;
    result->im += (re1*im2 + re2*im1) * ds;
  }

  /* Contribution of the circles */
  dtheta = twopi/(double)nt;
  for (i=0; i<nr; i++) {
    r0 = i ? A->ccircles[i-1].r : 0.0;
    r1 = A->ccircles[i].r;
    r2 = (i<nr-1) ? A->ccircles[i+1].r : r1;
    ds = dtheta * r1 * (r2-r0) * 0.5;
    for (j = 0; j < nt; j++) {
      for (k = 0; k < nv; k++) {
	re1 = A->ccircles[i].cc[j][k].re;
	/* NB: first multiplier taken complex conjugate */
	im1 =-A->ccircles[i].cc[j][k].im; 
	re2 = B->ccircles[i].cc[j][k].re;
	im2 = B->ccircles[i].cc[j][k].im;
	result->re += (re1*re2 - im1*im2) * ds;
	result->im += (re1*im2 + re2*im1) * ds;
      }
    }
  }
}

/* ========================================================================= */

/* Divide s by complex scalar c */
void csol_div (CSol *cs, Complex16 *c) {
  int nv = cs->nv;
  int nt =  cs->nt;
  int nr =  cs->nr;
  int i, j, k;

  for (k=0; k<nv; k++)
    c16_div (&cs->c0[k], c, &cs->c0[k]);

  for (i=0; i<nr; i++)
    for (j=0; j<nt; j++)
      for (k=0; k<nv; k++)
	c16_div (&cs->ccircles[i].cc[j][k], c, &cs->ccircles[i].cc[j][k]);
}
/* ========================================================================= */

/* Multiply by the diffusion matrix */
void csol_byD (CSol *src, double *D, CSol *tgt) {
  int nv = src->nv;
  int nt =  src->nt;
  int nr =  src->nr;
  int i, j, k;

  assert(nv == tgt->nv);
  assert(nt == tgt->nt);
  assert(nr == tgt->nr);
  tgt->omega = src->omega;

  for (k=0; k<nv; k++) {
    (tgt->c0[k].re) = D[k] * (src->c0[k].re) ;
    (tgt->c0[k].im) = D[k] * (src->c0[k].im);
  }

  for (i=0; i<nr; i++) {
    tgt->ccircles[i].r = src->ccircles[i].r;
    for (j=0; j<nt; j++)
      for (k=0; k<nv; k++) {
	(tgt->ccircles[i].cc[j][k].re) = D[k] * (src->ccircles[i].cc[j][k].re) ;
	(tgt->ccircles[i].cc[j][k].im) = D[k] * (src->ccircles[i].cc[j][k].im);
      }
  }

  csol_complete(tgt);
}
/* ========================================================================= */

/* Compare one solution to another, within a disk of a smaller radius "nrmax" to exclude boundary effects. */
static void csol_dist_onepoint(
  Complex16 *,Complex16 *,
  Complex16 *,Complex16 *,
  double *,double *,double
);
void csol_dist (CSol *A, CSol *B,double *l2n,double *c0n) {
  int nr = A->nr;
  int nt = A->nt;
  int nv = A->nv;
  int i, j, k;
  double rA, rB, r0, r1, r2, dtheta, ds;
  Complex16 a, b, amax, bmax;
/*   double amod2, bmod2, amod2max, bmod2max; */
/*   int jamax, jbmax; */


  /* Check grid compatibility assuming they are regular - do that everywhere? */
  if (nr!=B->nr || nt!=B->nt || nv!=B->nv) {
    COMMENT(0,"different grids in sol_dot_products\n");
    return;
  }

  rA = A->ccircles[A->nr-1].r;
  rB = B->ccircles[B->nr-1].r;

  if (rA != rB) {
    COMMENT(0,"different disk radii in sol_dot_products\n");
    return;
  }

/*   amod2max=bmod2max=0; */
/*   jamax=jbmax=0; */
/*   i=nrcheck; */
/*   for (j = 0; j < nt; j++) { */
/*     c16_copy(&a,&(A->ccircles[i].cc[j][0])); */
/*     c16_copy(&b,&(B->ccircles[i].cc[j][0])); */
/*     amod2=c16_mod2(&a); */
/*     bmod2=c16_mod2(&b); */
/*     if (amod2>amod2max) {jamax=j; amod2max=amod2;} */
/*     if (bmod2>bmod2max) {jbmax=j; bmod2max=bmod2;} */
/*   } */
/*   c16_copy(&amax,&(A->ccircles[i].cc[jamax][0])); */
/*   c16_copy(&bmax,&(B->ccircles[i].cc[jbmax][0])); */

  *l2n = 0.0;
  *c0n = 0.0;


  /* Contribution of the origin */
  r0 = A->ccircles[0].r;
  ds = pi*r0*r0/4.0;
  for (k = 0; k < nv; k++)    {	    
    c16_copy(&a,&(A->c0[k]));
    c16_copy(&b,&(B->c0[k]));
    csol_dist_onepoint(&a,&b,&amax,&bmax,l2n,c0n,ds);
  }

  /* Contribution of the circles */
  dtheta = twopi/(double)nt;
  for (i=0; i<nr; i++) {
    r0 = i ? A->ccircles[i-1].r : 0.0;
    r1 = A->ccircles[i].r;
    r2 = (i<nr-1) ? A->ccircles[i+1].r : r1;
    ds = dtheta * r1 * (r2-r0) * 0.5;
    for (j=0; j<nt; j++) {
      for (k=0; k<nv; k++) {
	c16_copy(&a,&(A->ccircles[i].cc[j][k]));
	c16_copy(&b,&(B->ccircles[i].cc[j][k]));
	csol_dist_onepoint(&a,&b,&amax,&bmax,l2n,c0n,ds);
      }
    }
  }
  *c0n=sqrt(*c0n); /* it was max of the modulus squared */
  r0=A->rp;
  *l2n=sqrt(*l2n)/(pi*r0*r0); /* normalized by disk area */
}

void csol_dist_onepoint (
 Complex16 *a, Complex16 *b,
 Complex16 *amax,Complex16 *bmax,
 double *l2n,double *c0n, double ds
) {
  Complex16 anorm, bnorm, diff;
  double diffmod2;
  c16_div(a,amax,&anorm);
  c16_div(b,bmax,&bnorm);
  c16_sub(&anorm,&bnorm,&diff);
  diffmod2=c16_mod2(&diff);
  *l2n += diffmod2 * ds;
  if (*c0n<diffmod2) *c0n=diffmod2;
}

/* ========================================================================= */

#define nrcheck (nr/2)
#define nrmax (nr/2)
void csol_dists (CSol *A, CSol *B,double *l2n,double *maxn,double *l2ns,double *maxns) {
  int i, j, k, nr, nv, nt;
  double r0, r1, dr, dtheta, ds; 
  Complex16 a, b, amax, bmax;
  Complex16 one={1.0,0.0};
  double amod2, bmod2, amod2max, bmod2max;
  int jamax, jbmax;

  /* first check if we have comparable grids */
  /* assuming regular grids for both A and B */
  if (A->nr != B->nr || A->nt != B->nt || A->nv != B->nv) {
    COMMENT(0,"different grid in csol_dist\n");
    return;
  }

  r0 = A->ccircles[A->nr-1].r;
  r1 = B->ccircles[B->nr-1].r;

  if (fabs (r0 - r1) / r1 > 0.01)
    {
      COMMENT(0,"very different r_max in csol_dist\n");
      return;
    }

  nr = A->nr;
  nt = A->nt;
  nv = A->nv;

  amod2max=bmod2max=0;
  jamax=jbmax=0;
  i=nrcheck;
  for (j = 0; j < nt; j++) {
    c16_copy(&a,&(A->ccircles[i].cc[j][0]));
    c16_copy(&b,&(B->ccircles[i].cc[j][0]));
    amod2=c16_mod2(&a);
    bmod2=c16_mod2(&b);
    if (amod2>amod2max) {jamax=j; amod2max=amod2;}
    if (bmod2>bmod2max) {jbmax=j; bmod2max=bmod2;}
  }
  c16_copy(&amax,&(A->ccircles[i].cc[jamax][0]));
  c16_copy(&bmax,&(B->ccircles[i].cc[jbmax][0]));

  *l2n = 0.0;
  *maxn = 0.0;
  *l2ns = 0.0;
  *maxns = 0.0;

  dr     = A->rp/(double)nr;
  dtheta = twopi/(double)nt;
  
  for (i = 0; i <= nrmax; i++) {
    r0 = A->ccircles[i].r;
    ds = r0 * dtheta * dr;
    if (i == nr - 1) ds *= 0.5;

    for (j = 0; j < nt; j++) for (k = 0; k < nv; k++) {
      c16_copy(&a,&(A->ccircles[i].cc[j][k]));
      c16_copy(&b,&(B->ccircles[i].cc[j][k]));
      csol_dist_onepoint(&a,&b,&amax,&bmax,l2n,maxn,ds);
      csol_dist_onepoint(&a,&b,&one,&one,l2ns,maxns,ds);
    }
  }

  /* the center point */
  r0 = A->ccircles[0].r;
  ds = pi*r0*r0/4.0;
  for (k = 0; k < nv; k++) {	    
    c16_copy(&a,&(A->c0[k]));
    c16_copy(&b,&(B->c0[k]));
    csol_dist_onepoint(&a,&b,&amax,&bmax,l2n,maxn,ds);
    csol_dist_onepoint(&a,&b,&one,&one,l2ns,maxns,ds);
  }

  *maxn=sqrt(*maxn);
  *maxns=sqrt(*maxns);
  r0=A->rp;
  *l2n=sqrt(*l2n)/(pi*r0*r0);
  *l2ns=sqrt(*l2ns)/(pi*r0*r0);
}
