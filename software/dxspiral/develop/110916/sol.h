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
/* Generic operations with Sol data structure */

#ifndef __SOL_H__
#define __SOL_H__
#include "extern.h"

typedef struct {
  double r; 	/* radius */ 
  double **uu;	/* array of values [angle_index][component_index] */
} Circle;

/* Structure to hold spiral wave solution */
typedef struct {
  int nv;		/* number of components per grid point (2 for FHN) */
  int nt; 		/* number of angular grid points */
  int nr; 		/* number of radial points minus origin */
  int ntot;		/* total number of variables - dependent on nv, nt, nr !? */
    
  double rm, rp;	/* radii of the inner and outer circles - NB: duplicates circles[0,nr-1].r !? */
  double omega;
  double *u0; 		/* solution in the origin */
  Circle *circles;	/* solution on the circles outside origin */
} Sol;


EXTERN Sol *sol_alloc (int nv, int ntheta, int nr);
EXTERN void sol_free (Sol *s);
EXTERN void sol_complete (Sol *s);
EXTERN Sol *sol_copy (Sol *s);
EXTERN void sol_to_vector   (Sol *s, double *u);
EXTERN void sol_from_vector (double *u, Sol *s);
EXTERN void sol_dot_product (Sol *A, Sol *B, double *result);
EXTERN Sol *sol_regrid (Sol *s, int to_nt, int to_nr);
EXTERN void sol_rescale (Sol *s, double R);
EXTERN int  sol_pinpoint (Sol *s,int istar,int kstar,double ustar);

#define UNDEF_VAL __DBL_MAX__
EXTERN double sol_get_u_xy (Sol *s, double x, double y, double size, int k);
EXTERN Sol *sol_wavg(Sol *s0, Sol *s1, double f);


#endif /* __SOL_H__ */
