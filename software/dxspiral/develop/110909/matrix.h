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
/* Main matrix manipulation routines                            */
/* References to GVB's report (to go to Programmer's Guide) - ? */

#ifndef __MATRIX_H__
#define __MATRIX_H__
#include "extern.h"

EXTERN void populate_header      (Sol *s, double **header);
EXTERN void populate_T_matrices  (Sol *s, double **tp1, double **tp2);
EXTERN void populate_R_matrices  (Sol *s, double **rp1, double **rp2, int nbc); 
EXTERN void populate_main_matrix (Sol *s, double *RP1, double *RP2,double *TP1, double *TP2,double *head,double **bmm,int adjoint);
EXTERN void new_build_aux_matrices   (double *bm, Complex16 *mat_xi,Complex16 *mat_eta,int *ipiv_c,double xi, double eta, double kappa,int ntot, int kl, int ku);


/******************************************************************/
  EXTERN void sol_populate_header         (Sol *s, double **header);

  EXTERN void sol_populate_T_matrices     (Sol*, int, double**, double**);
  EXTERN void sol_populate_R_matrices     (Sol*, double**, double**, int);
  EXTERN void sol_populate_main_matrix    (Sol *s, 
					   double *RP1_matrix, 
					   double *RP2_matrix, 
					   double *TP1_matrix, 
					   double *TP2_matrix, 
					   double *head,
					   double **bmm, int adjoint);

  EXTERN void build_aux_matrices (double *bm, Complex16 *mat_xi, Complex16 *mat_eta,
			 double xi, double eta, double kappa,
				      int ntot, int kl, int ku);

#endif /* __MATRIX_H__ */
