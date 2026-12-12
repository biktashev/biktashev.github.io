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
