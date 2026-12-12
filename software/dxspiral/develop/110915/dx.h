/* ====================================================================== */
/* This file is part of DXSpiral, version 1.1 last updated Thu 15 Sep 2011 21:16:24 BST */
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
/* DXSpiral:  the main global objects */

#ifndef __DX_H__
#define __DX_H__
#include "extern.h"

#include <stdio.h>
#include <time.h>

#include "sol.h"
#include "csol.h"

/* Define it +1 if omega>0 corresponds to counterclockwise spiral. */
/* The choice in BBBBF09 is clockwise, (-1) */
/* #define CCW (1) */
#define CCW (-1)



/* The name of the program */
EXTERN char *argv0;

/* The grid */
EXTERN int nv;			/* number of equations in the system; assumed 2 in some code */
EXTERN int nr;			/* (target) number of radial grid points */
EXTERN int nt;			/* (target) number of angular grid points */
EXTERN int ntot;		/* (target) total # of unknowns in the discretized problem */


/* Continuation and generic task details */
EXTERN int  NP;                 /* number of parameters, model-specific */
EXTERN int  NV;                 /* number of variables, model-specific */
EXTERN double *kinparini;	/* [NP] starting parameters, as in initial approximation */
EXTERN double *diffini;         /* [NV] */
EXTERN double Rini;
EXTERN double upinini;
EXTERN double *kinparfin;	/* [NP] target parameters, as in the task */
EXTERN double *difffin;		/* [NV] */
EXTERN double Rfin;
EXTERN double upinfin;
EXTERN int upinauto;		/* signal that the final value should be taken equal to initial value */
EXTERN int jpinauto;		/* signal that the pinning point should be found in the given circle */
EXTERN double R;		/* current disk radius */
EXTERN double upin;		/* current pinning value */
#define NC (NP+NV+2)		/* all continuable parameters */
EXTERN double **contpar;	/* [NC] ptrs to current values of continuable parameters */
EXTERN double **contini;	/* [NC] ptrs to initial values of continuable parameters */
EXTERN double **contfin;	/* [NC] ptrs to final values of continuable parameters */
EXTERN int nsteps;		/* # of continuation steps, or do final pars right away if 0, or skip Newton if -1 */
EXTERN int verbose;		/* 0: only error messages, 1: comment main steps, etc */
EXTERN int binary_write;	/* whether to write fc.dat in binary */ 
EXTERN int binary_read;		/* whether input data file was binary */ 

/* Nonlinear task parameters */
EXTERN double newton_necc;	/* do not stop newton iter unless norm of residual is below this */
EXTERN double newton_suff;	/* stop newton iter when norm of residual is smaller than this */
EXTERN int newton_maxit;	/* give up if this number of newton iterations is not enough */

/* Particularly: pinning parameters */
EXTERN int ipin;		/* r-grid point, 0..nr-1 */
EXTERN int jpin;		/* theta-grid point; to be found by theta_fix, 0..nt-1 */
EXTERN int kpin;		/* number of component, 0..nv-1 */
/* EXTERN double upin;		the pinning value - continuable parameter */


/* Linear task parameters */
EXTERN int krylov_dim;		/* dimensionality of the Krylov subspaces in Arnoldi iterations */

/* Particularly: spectral transform parameters */
EXTERN int Cayley;              /* If nonzero, Cayley; otherwise shift-inverse. Requires eta != 0. */
EXTERN double xi;		/* Cayley transform parameter */
EXTERN double eta;		/* Cayley transform parameter */

/* The solutions */
EXTERN Sol *spiral;		/* the current spiral wave solution */
EXTERN CSol *rf[3];		/* left eigenfunctions as computed by ARPACK */
EXTERN CSol *ef[3];		/* right eigenfunctions as computed by ARPACK */
EXTERN CSol *gm[3];		/* "analytic" right eigenfunctions by num differentiation of spiral */
EXTERN Complex16 lambda[3];	/* The eigenvalues found */
EXTERN Complex16 mu[3]; 	/* The eigenvalues found */

/* Banded matrices */
EXTERN double *bm; 		/* linearization matrix in banded storage format */
EXTERN int kl;			/* # of nonzero subdiagonals 			 */
EXTERN int ku;			/* # of nonzero superdiagonals 			 */
EXTERN Complex16 *mat_xi;	/* "operator denominator" matrix, used in both variants */
EXTERN Complex16 *mat_eta;	/* "operator numerator" matrix, used only in Cayley */
EXTERN double kappa;		/* complex shift (along Im-axis) */

EXTERN int *ipiv_c;		/* auxiliary matrix for LU-decomposition */

/* Output */
EXTERN char *out_dir;		/* where to place all output files   */
EXTERN FILE *logfile;		/* hardcopy of stdout                */
EXTERN int rlayer;		/* which component is shown in red   */
EXTERN int glayer;		/* which component is shown in green */
EXTERN int blayer;		/* which component is shown in blue  */
EXTERN int xgraphics;		/* we want to show images in X11     */

#define BUFLEN 8192
EXTERN char buf[BUFLEN];	/* all purpose auxiliary buffer */
EXTERN clock_t started;		/* cpu clock when the program has started */

/* Miscellaneous */
EXTERN double pi, twopi;
static inline double sq(double x) {return x*x;}
static inline double cub(double x) {return x*x*x;}

#endif /* __DX_H__ */
