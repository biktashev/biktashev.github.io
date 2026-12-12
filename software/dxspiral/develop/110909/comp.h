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
