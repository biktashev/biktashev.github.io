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

#ifndef __CSOL_H__
#define __CSOL_H__
#include "extern.h"

#include "sol.h"
#include "c16.h"

typedef struct {
  double r; 
  Complex16 **cc;
} CCircle;

typedef struct {
  int nv;		/* number of components per grid point (2 for FHN) */
  int nt; 		/* number of angular grid points */
  int nr; 		/* number of radial points minus origin */
  int ntot;		/* total number of variables */
    
  double rm, rp;	/* radii of the inner and outer circles - NB: duplicates ccircles[0].r and ccircles[nr-1].r !! */
  double omega;
  Complex16 *c0;	/* solution in the origin */
  CCircle *ccircles;
} CSol;

/* (In some cases?) we assume here that matrices are on the same grid */
EXTERN CSol *csol_alloc       (int nv, int ntheta, int nr);
EXTERN void  csol_free        (CSol *cs);
EXTERN void  csol_complete    (CSol *cs);
EXTERN CSol *csol_copy	      (CSol *cs);
EXTERN void  csol_from_vector (double *u, CSol *cs);
EXTERN Sol  *csol_get_re_sol  (CSol *cs);
EXTERN Sol  *csol_get_im_sol  (CSol *cs);
EXTERN void  csol_set_re_sol  (CSol *cs, Sol *s);
EXTERN void  csol_set_im_sol  (CSol *cs, Sol *s);
EXTERN void  csol_dot_product (CSol *A, CSol *B, Complex16 *result);
EXTERN void  csol_div         (CSol *cs, Complex16 *c);
EXTERN void  csol_byD         (CSol *src, double *D, CSol *tgt);
EXTERN void  csol_dist        (CSol *A, CSol *B,double *l2dist,double *c0dist);
EXTERN void  csol_dists	      (CSol *A, CSol *B,double *l2n,double *maxn,double *l2ns,double *maxns);

#endif /* __CSOL_H__ */
