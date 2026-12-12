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
/* Computations involving real solutions */

#include <math.h>
#include <stdlib.h>

#include "dx.h"
#include "arlapack.h"
#include "bm.h"
#include "comp.h"
#include "fornberg.h"
#include "io.h"
#include "model.h"
#include "myalloc.h"

void comp_kinetics (Sol *s, double *u);

/* Returns in u the right-hand side of the (non) linear problem evaluated at s. */
double comp_rhs (Sol *s, double *u) {
  int nv = s->nv;
  int nt  = s->nt;
  int nr  = s->nr;
  int ntot = s->ntot;
  int i, ir, one = 1;
  double *u_k, *u_r1, *u_r2, *u_t1, *u_t2, r;
  double norm;


  COMMENT(5,"comp_rhs: nv=%d nt=%d nr=%d ntot=%d\n",nv,nt,nr,ntot);

  /* allocate data */
  u_k  = (double *) CALLOC (ntot, sizeof (double));
  u_r1 = (double *) CALLOC (ntot, sizeof (double));
  u_r2 = (double *) CALLOC (ntot, sizeof (double));
  u_t1 = (double *) CALLOC (ntot, sizeof (double));
  u_t2 = (double *) CALLOC (ntot, sizeof (double));

  /* compute kinetics */
  comp_kinetics     (s, u_k);
  /* compute radial derivatives */
  comp_radius_derivatives (s, u_r1, u_r2, 1);
  /* compute angular derivatives */
  comp_theta_derivatives  (s, u_t1, u_t2);

  /* sum up the origin */
  for (i=0; i<nv; i++)
    u[i] = u_k[i] + u_r2[i]*diffusion[i]; /* at origin, u_r2 contains Laplacian */

  /* and everything else */
  for (i = nv; i < ntot; i++) {
    ir = (i-nv)/(nt*nv);
    r = s->circles[ir].r;
    /* BBBBF09 (3) */
    u[i] = u_k[i] + CCW*s->omega*u_t1[i] + diffusion[i%nv]*(u_r2[i] + u_r1[i]/r + u_t2[i]/(r*r));
  }

  norm=dnrm2_ (&ntot, u, &one); /* LAPACK's dnrm2 computes the norm */

  free (u_k);
  free (u_r1);
  free (u_r2);
  free (u_t1);
  free (u_t2);

  COMMENT(5,"comp_rhs: norm=%g\n",norm);
  return norm; 
}
/* ========================================================================= */

/* Same as comp_rhs, but discard the rhs and return their norm only. */
double comp_rhs_norm (Sol *s) {
  double *u = (double *) CALLOC (s->ntot, sizeof (double));
  double norm = comp_rhs (s, u); 
  free (u);
  return norm; 
}
/* ========================================================================= */

/* Same as comp_rhs, but ignore theta-derivatives completely. */
double comp_rhs_except_theta (Sol *s, double *u) {
  int nv = s->nv;
  int nt  = s->nt;
  int nr  = s->nr;
  int ntot = s->ntot;
  int i, ir, one = 1;
  double *u_k, *u_r1, *u_r2, r;
  double norm;


  COMMENT(5,"comp_rhs_except_theta: nv=%d nt=%d nr=%d ntot=%d\n",nv,nt,nr,ntot);

  /* allocate data */
  u_k  = (double *) CALLOC (ntot, sizeof (double));
  u_r1 = (double *) CALLOC (ntot, sizeof (double));
  u_r2 = (double *) CALLOC (ntot, sizeof (double));

  /* compute kinetics */
  comp_kinetics     (s, u_k);
  /* compute radial derivatives */
  comp_radius_derivatives (s, u_r1, u_r2, 1);

  /* sum up the origin */
  for (i=0; i<nv; i++)
    u[i] = u_k[i] + u_r2[i]*diffusion[i]; /* at origin, u_r2 contains Laplacian */

  /* and everything else */
  for (i = nv; i < ntot; i++) {
    ir = (i-nv)/(nt*nv);
    r = s->circles[ir].r;
    u[i] = u_k[i] + diffusion[i%nv]*(u_r2[i] + u_r1[i]/r);
  }

  norm=dnrm2_ (&ntot, u, &one); /* LAPACK's dnrm2 computes the norm */

  free (u_k);
  free (u_r1);
  free (u_r2);

  COMMENT(5,"comp_rhs: norm=%g\n",norm);
  return norm; 
}
/* ========================================================================= */

/* Compute the 1st and 2nd radial derivatives of s into u1, u2. */
/* The first nv values of u2 are padded with Laplacian values at the origin. */
/* Nbc != 0: Neumann BC , otherwise Dirichlet (not used, actually..) */
void comp_radius_derivatives (Sol *s, double *u1, double *u2, int nbc) {
  int nr  = s->nr;
  int nt  = s->nt;
  int nv = s->nv;
  double rm = s->circles[0].r;
  int i, j, k;
  double x[3], c[9], uo[3];
  double *v1, *v2;
  double sum;

  /* Laplacian at origin for the 2d derivative */
  for (i=0; i<nv; i++) {
    for (sum=0, j=0; j<nt; j++) sum+=s->circles[0].uu[j][i];
    u2[0*nv+i] = 4.0/(rm*rm)*(sum/(double)nt - s->u0[i]);
  }

  /* Proper finite differences outside origin */
  v1 = u1 + nv;
  v2 = u2 + nv;

  for (i=0; i<nr; i++) {
    x[0] = i 
      ? (s->circles[i-1].r)
      : 0.0; /* origin */
    x[1] = s->circles[i].r;
    x[2] = (i+1<nr) 
      ? (s->circles[i + 1].r) 
      : (s->circles[nr-1].r + (s->circles[nr-1].r - s->circles[nr-2].r)); /* imaginary extra circle */

    /* Compute weights */
    weights1 (x[1], x, 3, 3, c);

    /* compute derivatives using the calculated weights c */
    for (j = 0; j < nt; j++) {
      for (k = 0; k < nv; k++) {

	uo[0] = i 
	  ? (s->circles[i-1].uu[j][k])
	  : (s->u0[k]);		       /* origin */
	uo[1] = s->circles[i].uu[j][k];
	uo[2] = (i+1<nr) 
	  ? (s->circles[i+1].uu[j][k]) 
	  : nbc
	  ? (s->circles[i-1].uu[j][k]) /* imaginary circle is mirror reflection of the last but one */
	  : 0.0;		       /* imaginary circle has zero values */
	v1[nv*(nt*i+j)+k] = c[1*3+0]*uo[0]+c[1*3+1]*uo[1]+c[1*3+2]*uo[2];
	v2[nv*(nt*i+j)+k] = c[2*3+0]*uo[0]+c[2*3+1]*uo[1]+c[2*3+2]*uo[2];
	
      }
    }
  }
}
/* ========================================================================= */

/* Same as above, only compute ord'th derivative */
/* (only ever used for ord=1? */
void comp_radius_derivative (Sol *s, double *u, int ord, int nbc) {
  int nr  = s->nr;
  int nt  = s->nt;
  int nv = s->nv;
  double rm = s->circles[0].r;
  int i, j, k;
  double x[3], c[9], uo[3];
  double *v;
  double sum;

  /* Laplacian at origin for the 2d derivative */
  switch (ord) {
  case 1: 
    for (i=0;i<nv;i++) u[0*nv+i]=0;
    break;
  case 2:
    for (i=0; i<nv; i++) {
      for (sum=0, j=0; j<nt; j++) sum+=s->circles[0].uu[j][i];
      u[0*nv+i] = 4.0/(rm*rm)*(sum/(double)nt - s->u0[i]);
    };
    break;
  default:
    COMMENT(0,"comp_radius_derivative called with ord=%d, only know 1 or 2\n",ord);
    exit(0);
  }

  /* Proper finite differences outside origin */
  v = u + nv;

  for (i=0; i<nr; i++) {
    x[0] = i 
      ? (s->circles[i-1].r)
      : 0.0; /* origin */
    x[1] = s->circles[i].r;
    x[2] = (i+1<nr) 
      ? (s->circles[i + 1].r) 
      : (s->circles[nr-1].r + (s->circles[nr-1].r - s->circles[nr-2].r)); /* imaginary extra circle */

    /* Compute weights */
    weights1 (x[1], x, 3, 3, c);

    /* compute derivatives using the calculated weights c */
    for (j = 0; j < nt; j++) {
      for (k = 0; k < nv; k++) {

	uo[0] = i 
	  ? (s->circles[i-1].uu[j][k])
	  : (s->u0[k]);		       /* origin */
	uo[1] = s->circles[i].uu[j][k];
	uo[2] = (i+1<nr) 
	  ? (s->circles[i+1].uu[j][k]) 
	  : nbc
	  ? (s->circles[i-1].uu[j][k]) /* imaginary circle is mirror reflection of the last but one */
	  : 0.0;		       /* imaginary circle has zero values */
	v[nv*(nt*i+j)+k] = c[ord*3+0]*uo[0]+c[ord*3+1]*uo[1]+c[ord*3+2]*uo[2];
      }
    }
  }
}
/* ========================================================================= */

/* Compute 1st and 2nd angular derivatives of s into u1, u2 */
void comp_theta_derivatives (Sol *s, double *u1, double *u2) {
  int nr  = s->nr;
  int nt  = s->nt;
  int nv = s->nv;
  int middle=(nt-1)/2;
  double dtheta = twopi / (double)nt;
  double *x = (double *) CALLOC (nt,    sizeof (double));
  double *c = (double *) CALLOC (nt*nt, sizeof (double));
  int i, j, k, l, m, n;
  
  for (i=0; i<nt; i++) x[i] = (double)i * dtheta;
  
  /* Fornberg subroutine */
  weights1 (x[middle], x, nt, nt, c);

  /* Both are zeros in the origin - ? */
  for (i = 0; i < nv; i++) {
    u1[0*nv+i] = 0.0;
    u2[0*nv+i] = 0.0;
  }

  /* Fornberg nt'th order difference elsewhere */
  for (i = 0; i < nr; i++) {
    for (j = 0; j < nt; j++) {
      for (k = 0; k < nv; k++) {
	u1[nv*(nt*i+j+1)+k]=0.0;
	u2[nv*(nt*i+j+1)+k]=0.0;
	for (n=j-middle, m = 0; n<=j+middle; n++, m++) {
	  l = n;
	  while (l >= nt) l -= nt;
	  while (l < 0) l += nt;
	  /* sum up all neighbours with computed weights c */
	  u1[nv*(nt*i+j+1)+k] += c[1*nt+m]*s->circles[i].uu[l][k];
	  u2[nv*(nt*i+j+1)+k] += c[2*nt+m]*s->circles[i].uu[l][k];
	}
      }
    }
  }
  free (x);
  free (c);
}
/* ========================================================================= */

/* Same as above, only compute ord'th derivative */
void comp_theta_derivative (Sol *s, double *u, int ord) {
  int nr  = s->nr;
  int nt  = s->nt;
  int nv = s->nv;
  int middle=(nt-1)/2;
  double dtheta = twopi / (double)nt;
  double *x = (double *) CALLOC (nt,    sizeof (double));
  double *c = (double *) CALLOC (nt*nt, sizeof (double));
  int i, j, k, l, m, n;
  
  if (ord<1 || ord>2) {
    COMMENT(0,"comp_radius_derivative called with ord=%d, only know 1 or 2\n",ord);
    exit(0);
  }
  
  for (i=0; i<nt; i++) x[i] = (double)i * dtheta;
  
  /* Fornberg subroutine */
  weights1 (x[middle], x, nt, nt, c);

  /* Either one is zero in the origin - ? */
  for (i = 0; i < nv; i++) {
    u[0*nv+i] = 0.0;
  }

  /* Fornberg nt'th order difference elsewhere */
  for (i = 0; i < nr; i++) {
    for (j = 0; j < nt; j++) {
      for (k = 0; k < nv; k++) {
	u[nv*(nt*i+j+1)+k]=0.0;
	for (n=j-middle, m = 0; n<=j+middle; n++, m++) {
	  l = n;
	  while (l >= nt) l -= nt;
	  while (l < 0) l += nt;
	  /* sum up all neighbours with computed weights c */
	  u[nv*(nt*i+j+1)+k] += c[ord*nt+m]*s->circles[i].uu[l][k];
	}
      }
    }
  }
  free (x);
  free (c);
}
/* ========================================================================= */

/* returns nonlinear kinetics evaluated at s in u */
void comp_kinetics (Sol *s, double *u) {
  int nv=s->nv;
  int ntot=s->ntot;
  int i, j, l;
  double *v = (double *) CALLOC (ntot, sizeof (double));

  /* s grid data as a nv x ntot vector */
  sol_to_vector (s, v);
  for (i=0; i<ntot; i++) {
    l = i%nv;	/* # of the component to be calculated */
    j = i-l;	/* beginning of the var vector in the s grid data */
    u[i] = f[l]( &v[j] );
  }
  free (v);
}
/* ========================================================================= */

/* Same as comp_rhs, but the diffusion term only                */
void comp_diffusion (Sol *s, double *u) {
  int nv = s->nv;
  int nt  = s->nt;
  int nr  = s->nr;
  int ntot = s->ntot;
  int i, ir;
  double *u_r1, *u_r2, *u_t1, *u_t2, r;

  COMMENT(5,"comp_rhs_except_theta: nv=%d nt=%d nr=%d ntot=%d\n",nv,nt,nr,ntot);

  /* allocate data */
  u_r1 = (double *) CALLOC (ntot, sizeof (double));
  u_r2 = (double *) CALLOC (ntot, sizeof (double));
  u_t1 = (double *) CALLOC (ntot, sizeof (double));
  u_t2 = (double *) CALLOC (ntot, sizeof (double));

  /* compute radial derivatives */
  comp_radius_derivatives (s, u_r1, u_r2, 1);
  /* compute angular derivatives */
  comp_theta_derivatives  (s, u_t1, u_t2);

  /* sum up the origin */
  for (i=0; i<nv; i++)
    u[i] = u_r2[i]*diffusion[i]; /* at origin, u_r2 contains Laplacian */

  /* and everything else */
  for (i = nv; i < ntot; i++) {
    ir = (i-nv)/(nt*nv);
    r = s->circles[ir].r;
    u[i] = diffusion[i%nv]*(u_r2[i] + u_r1[i]/r + u_t2[i]/(r*r));
  }

  free (u_r1);
  free (u_r2);
  free (u_t1);
  free (u_t2);
}
/* ========================================================================= */
