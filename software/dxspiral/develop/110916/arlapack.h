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
/* Interface to the Fortran subroutines of LAPACK and ARPACK */

#ifndef __ARLAPACK_H__
#define __ARLAPACK_H__

#include "c16.h"

extern int znaupd_ (int *ido, char *bmat, int *n, char *which, int *nev,
		    double *tol, Complex16* resid, int *ncv, Complex16 *v, int *ldv,
		    int *iparam, int *ipntr, Complex16 *workd, Complex16 *workl,
		    int *lworkl, double *rwork, int *info);

extern int zneupd_ (int *rvec, char *Atmp, int *select, Complex16 *d, Complex16 *z,
		    int *ldz, Complex16 *sigma,
		    Complex16 *workev, char *bmat, int *n, char *which, int *nev,
		    double *tol, Complex16 *resid, int *ncv, Complex16 *v, int *ldv,
		    int *iparam, int *ipntr, Complex16 *workd, Complex16 *workl,
		    int *lworkl, double *rwork, int *ierr);

extern double dnrm2_ (int*, double*, int*);

extern double dznrm2_ (int*, Complex16*, int*);

extern int    zaxpy_ (int *n, Complex16 *za, Complex16 *zx, int *incx, Complex16 *zy, 
		      int *incy); 

extern void dgbtrf_ (int *m_rows, int *n_cols, int *kl, int *ku, double *AB,
		     int *ldab, int *ipiv, int *info);

extern void dgbtrs_ (char *trans, int *n_cols, int *kl, int *ku, int *nrhs,
		     double *AB, int *ldab, int *ipiv, double *bvec,
		     int *ldb, int *info);

extern void zgbtrf_ (int *m_rows, int *n_cols, int *kl, int *ku, Complex16 *AB,
		       int *ldab, int *ipiv, int *info);

extern void zgbtrs_ (char *trans, int *n_cols, int *kl, int *ku, int *nrhs,
		     Complex16 *AB, int *ldab, int *ipiv, Complex16 *bvec,
		     int *ldb, int *info);

#endif /* __ARLAPACK_H__ */
