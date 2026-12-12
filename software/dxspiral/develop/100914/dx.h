#ifndef __ARRW_H__
#define __ARRW_H__

#include <stdio.h>
#include <time.h>

#include "extern.h"
#include "sol.h"
#include "csol.h"

/* Define it +1 if omega>0 corresponds to counterclockwise spiral. */
/* The choice in BBBBF09 is clockwise, (-1) */
/* #define CCW (1) */
#define CCW (-1)

/* If nonzero, know Beeler-Reuter model */

/* The name of the program */
EXTERN char *argv0;

/* Continuation and task details */
EXTERN double *kinparini;	/* [NP] starting parameters, as in initial approximation */
EXTERN double *diffini;         /* [NV] */
EXTERN double Rini;
EXTERN double *kinparfin;	/* [NP] target parameters, as in the task */
EXTERN double *difffin;		/* [NV] */
EXTERN double Rfin;
EXTERN double R;		/* current disk radius */
#define NC (NP+NV+1)		/* all continuable parameters */
EXTERN double **contpar;	/* [NC] ptrs to current values of continuable parameters */
EXTERN double **contini;	/* [NC] ptrs to initial values of continuable parameters */
EXTERN double **contfin;	/* [NC] ptrs to final values of continuable parameters */
EXTERN int nsteps;		/* # of continuation steps, or do final pars right away if 0, or skip Newton if -1 */
EXTERN int verbose;		/* 0: only error messages, 1: comment main steps, etc */
EXTERN int binary_write;	/* whether to write fc.dat in binary */ 
EXTERN double newton_necc;	/* do not stop newton iter unless norm of residual is below this */
EXTERN double newton_suff;	/* stop newton iter when norm of residual is smaller than this */
EXTERN int newton_maxit;	/* give up if this number of newton iterations is not enough */
EXTERN int krylov_dim;		/* dimensionality of the Krylov subspaces in Arnoldi iterations */

/* The grid */
EXTERN int nv;			/* number of equations in the system; assumed 2 in some code */
EXTERN int nr;			/* (target) number of radial grid points */
EXTERN int nt;			/* (target) number of angular grid points */
EXTERN int ntot;		/* (target) total # of unknowns in the discretized problem */


/* Pinning */
EXTERN int istar;		/* r-grid point, 0..nr-1 */
EXTERN int jstar;		/* theta-grid point; to be found by theta_fix, 0..nt-1 */
EXTERN int kstar;		/* number of component, 0..nv-1 */
EXTERN double ustar;		/* the pinning value */

/* The solutions */
EXTERN Sol *spiral;		/* the current spiral wave solution */
EXTERN CSol *rf[3];		/* left eigenfunctions as computed by ARPACK */
EXTERN CSol *ef[3];		/* right eigenfunctions as computed by ARPACK */
EXTERN CSol *gm[3];		/* "analytic" right eigenfunctions by num differentiation of spiral */
EXTERN Complex16 lambda[3];	/* The eigenvalues found */
EXTERN Complex16 mu[3]; 	/* The eigenvalues found */

/* Cayley transform stuff */
EXTERN double xi;
EXTERN double eta;
EXTERN double kappa;
EXTERN Complex16 *mat_xi;
EXTERN Complex16 *mat_eta;

/* Matrix miscellania */
EXTERN double *bm; /* linearization matrix in banded storage format */
EXTERN int kl;     /* # of nonzero subdiagonals */
EXTERN int ku;     /* # of nonzero superdiagonals */

//EXTERN int *ipiv;   /* auxiliary matrix for LU-decomposition */
EXTERN int *ipiv_c; /* auxiliary matrix for LU-decomposition */


/* Output */
EXTERN char *out_dir;		/* where to place all output files */
EXTERN FILE *logfile;		/* hardcopy of stdout */
EXTERN int xgraphics;		/* if nonzero, show images in X11    */
EXTERN int rlayer;		/* which component is shown in red   */
EXTERN int glayer;		/* which component is shown in green */
EXTERN int blayer;		/* which component is shown in blue  */
EXTERN int xon;			/* if nonzero, show images in X11    */

#define BUFLEN 8192
EXTERN char buf[BUFLEN];	/* all purpose auxiliary buffer */
EXTERN clock_t started;		/* cpu clock when the program has started */

/* Miscellaneous */
EXTERN double pi, twopi;
static inline double sq(double x) {return x*x;}
static inline double cub(double x) {return x*x*x;}

#endif /* __ARRW_H__ */
