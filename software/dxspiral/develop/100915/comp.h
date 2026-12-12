/* Computations involving real solutions */

#ifndef __COMP_H__
#define __COMP_H__
#include "extern.h"

EXTERN double comp_rhs                (Sol *s, double *u);
EXTERN double comp_rhs_norm           (Sol *s);
EXTERN double comp_rhs_except_theta   (Sol *s, double *u);
EXTERN void   comp_radius_derivatives (Sol*, double*, double*, int);
EXTERN void   comp_radius_derivative  (Sol*, double*, int, int);
EXTERN void   comp_theta_derivatives  (Sol*, double*, double *);
EXTERN void   comp_theta_derivative   (Sol*, double*, int);
EXTERN void   comp_kinetics           (Sol *, double *);
EXTERN void   comp_diffusion          (Sol *, double *);


#endif
