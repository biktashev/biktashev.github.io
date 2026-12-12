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
/* dxlin: solve the linear problems.                                        */
/*									    */
/*   Calculations described in Biktasheva et al PRE 79:056702, 2009         */
/*   (quoted as BBBBF09 in the text).                                       */
/*   This module calculates three sets of eignenfunctions of a previously   */
/*   found spiral wave solution. The three sets are:                        */
/*   - GM for Goldstone Modes, by differentiating spiral solution;          */
/*   - EF for EigenFunctions of the linearized operator;                    */
/*   - RF for Response Functions, e-funs of the adjoint lin. op.;           */
/*   the last two calculated using ARPACK.                                  */
/*   In particular, the three sets are enumerated i=0,1,2,                  */
/*   where i=n+1, and n (alongside with j and k) is the index               */
/*   of e-functions used in BBBBF09.                                        */
/*                                                                          */
/*   The spiral wave solution is read from a disk file, and the results     */
/*   are written to disk.                                                   */
/*                                                                          */
/*   Tunable parameters are to be specified in a "task file".               */
/****************************************************************************/
/* dxlin: solving linear problem */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <unistd.h>
#include <sys/stat.h>

/*******************************************************************/
/* Global variables and definitions used across modules.           */
/* To be allocated in this module.                                 */
/* Includes headers needed for global vars definitions             */
#define OWN
#include "dx.h"
#undef OWN
#include "arnoldi.h"
#include "bm.h"
#include "ccomp.h"
#include "cio.h"
#include "comp.h"
#include "io.h"
#include "matrix.h"
#include "model.h"
#include "myalloc.h"
#include "newton.h"
#include "raster.h"

/* Initial values for some of them */
double     xi      = 0.0;	/* Cayley trasform parameter */
double     eta     = 1.0;	/* Cayley transform parameter */
Complex16 *mat_xi  = NULL;	/* Cayley transform + complex shift matrix */
Complex16 *mat_eta = NULL;	/* Cayley transform + complex shift matrix */
double    *bm      = NULL;	/* linearization matrix in banded storage format */
int       *ipiv_c  = NULL;	/* auxiliary matrix for LU-decomposition */

int        verbose = 1;		/* To be reset by task file */
char      *out_dir = NULL;	/* where to place all output files */
FILE      *logfile = NULL;	/* hardcopy of stdout */

/*******************************************************/
/* Global variables used in this module onlye          */

/* matrices of radial and angular derivatives */
/* and header matrix for Laplace operator in the origin */
double *tp1    = NULL, *tp2 = NULL;
double *rp1    = NULL, *rp2 = NULL;
double *header = NULL;


/***********************************************************/
/* Constants for now, may be worth turning into parameters */

/* max # of Newton iterations */
#define MAXIT 50
double norm_prev;	/* norm of the residual - needed for comparison elsewhere so make it global */

/*************************************************/
/* Prototypes of functions defined below main () */

/* things to be done before computations */
int Initialize (char *task_file);

/* including reading the task file */
int read_lintask(char *task_file);

/* the linear problems */
int Lin_solve (void);

/* posprocess, write results and clean up */
int Finish_up (void);

/* ================================================================================== */
/* Start from given initial conditions, continue to parameters given in the task file */
/* and solve the evalue problem for the resulting spiral wave solution  */
int main(int argc, char **argv) {
  char *task_file; 
  char *curdir, *ptr;

  pi = atan (1.0) * 4.0;
  twopi = atan (1.0) * 8.0;
  verbose = 1; /* until it is set by the task file */


  /* Will time the major steps of calculations */
  started=clock();

  /* Parse the args if any and define the i/o file names */
  argv0 = (ptr=strrchr(argv[0],'/'))?(ptr+1):(argv[0]);

  if ( ((argc>1) &&  (0!=strchr(argv[1],'?')))
       || ((argc>1) && (0==strncmp(argv[1],"-h",2)))
       || ((argc>1) && (0==strncmp(argv[1],"--h",3)))
       || (argc>4)
       ) { 
    fprintf(stderr,"Usage: %s [ task_file(ltask.dat) [ io_dir(dat)]]\n",argv[0]);
    exit(1);
  }

  task_file	= (argc>1) ? argv[1] : "ltask.dat";
  out_dir	= (argc>2) ? argv[2] : "dat";

  /* Check the i/o directory */
  curdir	= getcwd(buf,BUFLEN);	
  if (0==chdir(out_dir)) {
    chdir(curdir);
  } else { 
    fprintf(stderr,"directory %s does not exist\n",out_dir);	 
    exit(2);
  }

  COMMENT(1,"%s is called with task_file='%s', io_dir='%s'\n",
	  argv[0],task_file,out_dir);

  COMMENT(1,"Start initialization procedures...\n");
  if (0==Initialize(task_file)) exit(3);
  COMMENT(1,"Initialized.\n");

  if (0==Lin_solve()) exit(4);
  COMMENT(1,"Linear problems solved.\n");


  if (0==Finish_up()) exit(5);
  COMMENT(1,"All finished\n");

  return 0;
} /* main */
/* ========================================================================= */

/* Read the spiral solution, open output files and initialize parameters  */
int Initialize (char *task_file) {
  double normfor, normback;
  char *ic_file;
  int i;

  /* Read the required parameters into global vars */
  if (0==read_lintask(task_file)) return 0;

  /* Read the spiral solution */
  sprintf(buf,"%s/spiral.dat",out_dir);
  ic_file=strdup(buf);
  if (NULL==(spiral=sol_read (ic_file))) return 0;

  /* No continuation so initial parameters = final parameters */
  for (i=0;i<NP;i++) {
    kinpar[i]=kinparini[i];
    contpar[i]=&(kinpar[i]);
  }
  for (i=0;i<NV;i++) {
    diffusion[i]=diffini[i];
    contpar[NP+i]=&(diffusion[i]);
  }

  /* Summ up the parameters task to the log */
  if (verbose>1) {
    COMMENT(2,"%-12s","Parameters:");
    for(i=0;i<NP;i++) COMMENT(2,"%10s ",kinparname[i]);
    for(i=0;i<NV;i++) COMMENT(2,"%10s ",diffname[i]);
    COMMENT(2,"%10s ","R");
    COMMENT(2,"\n");

    COMMENT(2,"%-12s","Values:");
    for(i=0;i<NC;i++) COMMENT(2,"%10g ",*(contpar[i]));
    COMMENT(2,"\n");
  }
  nv     = spiral->nv; 
  nt	  = spiral->nt;
		       
  ntot    = spiral->ntot; 
  kl = ku = spiral->nv*nt;

  /* Get an idea how bad starting solution is and choose the sign of omega */
  normfor=comp_rhs_norm(spiral);
  COMMENT(2,"Initial residual = %e     for given omega = %e\n",normfor,spiral->omega);
  spiral->omega *= -1;
  normback=comp_rhs_norm(spiral);
  COMMENT(2,"             and = %e with inverted omega = %e\n",normback,spiral->omega);
  spiral->omega *= -1;
  if (normback < normfor)  spiral->omega *= -1;
  COMMENT(2,"Choose omega = %e\n", spiral->omega);

  return 1;
}
/* ========================================================================= */

/* taskfile format, linewise: */
/* binary_write               */
/* verbose                    */
/* krylov_dim                 */
/* ...                        */
int read_lintask(char *task_file) {
  FILE *fp;

  COMMENT(2,"reading linear task from %s\n",task_file);
  if((fp=fopen(task_file,"r"))==NULL) {
    COMMENT(0,"Cannot open task file: %s \n",task_file);
    return 0;
  }
  if (0==next_int   (fp,task_file,&binary_write,"binary_write")) binary_write=1;
  if (0==next_int   (fp,task_file,&verbose     ,"verbose"     )) verbose=1;
  if (0==next_int   (fp,task_file,&krylov_dim  ,"krylov_dim"  )) krylov_dim=10;
  if (0==next_double(fp,task_file,&xi          ,"xi"          )) xi=0.0;
  if (0==next_double(fp,task_file,&eta         ,"eta"         )) eta=1.0;
  Cayley = (eta != 0.0);
  fclose(fp);
  return 1;
}
/* ========================================================================= */

/* Solve the e-problems and output the results */
int Lin_solve (void) {
  int i;		/* a loop counter */

  /********* SOLVING THE LINEAR PROBLEMS ***********/

  /* Build linearization matrix for the last solution */
  sol_populate_R_matrices  (spiral, &rp1, &rp2, 1);
  sol_populate_T_matrices  (spiral, spiral->nt, &tp1, &tp2);
  sol_populate_header      (spiral, &header);
  sol_populate_main_matrix (spiral, rp1, rp2, tp1, tp2, header, &bm, 0);
  COMMENT(2,"linearization matrix created\n");

  /* Allocate auxiliary matrices for Cayley transform */
  mat_xi  = (Complex16 *) bm_alloc_c (ntot, kl, ku);
  mat_eta = (Complex16 *) bm_alloc_c (ntot, kl, ku);
  ipiv_c  = (int *   )    MALLOC     (sizeof (int) * ntot);

  /* Allocate eigenfunction structures */
  for (i=0; i<3; i++) {
    rf[i] = csol_alloc (spiral->nv, spiral->nt, spiral->nr); /* left EF */
    ef[i] = csol_alloc (spiral->nv, spiral->nt, spiral->nr); /* right EF */
    gm[i] = csol_alloc (spiral->nv, spiral->nt, spiral->nr); /* Goldstone modes */

    /* to initialize their r-grids */
    csol_set_re_sol    (rf[i], spiral);
    csol_set_re_sol    (ef[i], spiral);
    csol_set_re_sol    (gm[i], spiral);
  }
  COMMENT(2,"other objects allocated\n");

  /* Get "analytic" right EFs */
  if (CCW>0) {
    comp_trans_gm (spiral, gm[0],  1.0);
    comp_rot_gm   (spiral, gm[1]);
    comp_trans_gm (spiral, gm[2], -1.0);
  } else {
    /* BBBBF09, page 4, mid left column */
    comp_trans_gm (spiral, gm[0], -1.0);
    comp_rot_gm   (spiral, gm[1]);
    comp_trans_gm (spiral, gm[2],  1.0);
  }


  COMMENT(2,"Pictures of GMs == analytical EFs\n");
  csol_raster (gm[0], "gm0", "");
  csol_raster (gm[1], "gm1", "");
  csol_raster (gm[2], "gm2", "");

  /* Compute right EFs using ARPACK */
  for (i=0; i<3; i++) {
    COMMENT(2,"calculating right eigenfunction for i=%d\n",i);
    if (CCW>0) {
      kappa = - spiral->omega * (double) (i - 1); /* complex shift */
    } else {
      /* complex shift parameter kappa = -n*omega for n=0,-+1, */
      /* see top left of page 4 in BBBBF09                     */
      kappa = - spiral->omega * (double) (i - 1);
    }
    build_aux_matrices (bm, mat_xi, mat_eta, ipiv_c, xi, eta, kappa, ntot, kl, ku);
    COMMENT(2,"aux matrices built\n",i);
    arnoldi (spiral, 1, krylov_dim, kappa, ef[i], &(lambda[i]));
    COMMENT(2,"arnoldi iterations finished\n");
  }

  /* Compute adjoint matrix */
  sol_populate_R_matrices  (spiral, &rp1, &rp2, 1); /* last par = 0 for Dirichlet BC for adjoint */
  sol_populate_main_matrix (spiral, rp1, rp2, tp1, tp2, header, &bm, 1); /* last par=1: adjoint mx */
  COMMENT(2,"adjoint linearization matrix created\n");

  /* Compute left EFs using ARPACK */
  for (i=0; i<3; i++) {
    COMMENT(2,"calculating left eigenfunction for i=%d\n",i);
    if (CCW>0) {
      kappa = spiral->omega * (double) (i - 1); /* complex shift */
    } else {
      /* complex shift parameter kappa = n*omega for n=0,-+1, */
      /* see top left of page 4 in BBBBF09                    */
      kappa = spiral->omega * (double) (i - 1); /* complex shift */
    }
    build_aux_matrices (bm, mat_xi, mat_eta, ipiv_c, xi, eta, kappa, ntot, kl, ku);
    COMMENT(2,"aux matrices built\n",i);
    arnoldi (spiral, 1, krylov_dim, kappa, rf[i], &(mu[i]));
    COMMENT(2,"arnoldi iterations finished\n");
  }


  return 1;
}
/* ========================================================================= */

/* Postprocesing and output the results */
int Finish_up (void) {
  int i;		/* a loop counter */
  Complex16 c16;	/* a complex number */

  /********* POSTPROCESSING ***********/

  COMMENT(2,"Postprocessing...");

  /* Normalize RFs with respect to "analytic" EF */
  for (i=0; i<3; i++) {
    csol_dot_product (gm[i], rf[i], &c16);
    csol_div(rf[i],&c16);
  }

  /* Normalize "numeric" EFs with respect to RFs */
  for (i=0; i<3; i++) {
    csol_dot_product (rf[i], ef[i],  &c16);
    csol_div(ef[i],&c16);
  }

  COMMENT(2,"Writing the results\n");

  COMMENT(2,"Saving analytical GMs\n");
  csol_write (gm[0], "GM0.dat");
  csol_write (gm[1], "GM1.dat");
  csol_write (gm[2], "GM2.dat");
  csol_raster (gm[0], "gm0", "");
  csol_raster (gm[1], "gm1", "");
  csol_raster (gm[2], "gm2", "");

  COMMENT(2,"Saving numerical right EFs\n");
  csol_write (ef[0], "EF0.dat");
  csol_write (ef[1], "EF1.dat");
  csol_write (ef[2], "EF2.dat");
  csol_raster (ef[0], "ef0", "");
  csol_raster (ef[1], "ef1", "");
  csol_raster (ef[2], "ef2", "");

  COMMENT(2,"Saving RFs\n");
  csol_write(rf[0], "RF0.dat");
  csol_write(rf[1], "RF1.dat");
  csol_write(rf[2], "RF2.dat");
  csol_raster (rf[0], "rf0", "");
  csol_raster (rf[1], "rf1", "");
  csol_raster (rf[2], "rf2", "");

  /********* FREE THE ALLOCATED MEMORY ***********/
  for (i = 0; i < 3; i ++, "") {
    csol_free (rf[i]);
    csol_free (ef[i]);
    csol_free (gm[i]);
  }
  sol_free (spiral);
  #define FREE(m) if(m) free (m);
  FREE (tp1);
  FREE (tp2);
  FREE (rp1);
  FREE (rp2);
  FREE (header);
  FREE (bm);    
  FREE (ipiv_c);
  FREE (mat_xi);
  FREE (mat_eta);
  #undef FREE

  return 1;
}
/* ========================================================================= */
