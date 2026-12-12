/********************************************************************/
/* Disk Spiral: nonlinear problem, with parametric continuation     */
/* VNB (front-end rewrite) based on GVB (basic computational scheme */
/********************************************************************/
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
#include "bm.h"
#include "comp.h"
#include "io.h"
#include "matrix.h"
#include "model.h"
#include "myalloc.h"
#include "newton.h"
#include "raster.h"
/* #include "integrals.h" */

/* Initial values for some of them */
/* double     xi      = 0.0;	/\* Cayley trasform parameter *\/ */
/* double     eta     = 1.0;	/\* Cayley transform parameter *\/ */
/* Complex16 *mat_xi  = NULL;	/\* Cayley transform matrix *\/ */
/* Complex16 *mat_eta = NULL;	/\* Cayley transform matrix *\/ */
/* double    *bm      = NULL;	/\* linearization matrix in banded storage format *\/ */
/* int       *ipiv_c  = NULL;	/\* auxiliary matrix for LU-decomposition *\/ */

int        verbose = 1;		/* To be reset by task file */
char      *out_dir = NULL;	/* where to place all output files */
FILE      *logfile = NULL;	/* hardcopy of stdout */

/*******************************************************/
/* Global variables used in this module only           */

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

/* things to be done before continuation */
int Initialize (char *ic_file, char *task_file);

/* one step of continuation */
int Step (double p);

/* write results and clean up */
int Finish_up (void);

/* ================================================================================== */
/* Start from given initial conditions, continue to parameters given in the task file */
/* and solve the evalue problem for the resulting spiral wave solution  */
int main(int argc, char **argv) {
  char *task_file; // = (argc>1)?argv[1]:"task.dat";
  char *ic_file; //   = (argc>2)?argv[2]:"ic.dat";
  char *curdir, *ptr;
  int istep, jpar;
  double p;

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
    fprintf(stderr,"Usage: %s [ task_file(ntask.dat) [ ic_file(ic.dat) [out_dir(dat)]]]\n",argv[0]); 
    exit(1);
  }
  task_file = (argc>1) ? argv[1] : "ntask.dat";
  ic_file   = (argc>2) ? argv[2] : "ic.dat";
  out_dir   = (argc>3) ? argv[3] : "dat";

  /* Check the output directory */
  curdir	= getcwd(buf,BUFLEN);	
  if (0==chdir(out_dir)) {
    chdir(curdir);
  } else if (0!=mkdir(out_dir,0755)) { 
    fprintf(stderr,"directory %s does not exist and could not be created\n",out_dir);	 
    exit(2);
  }

  COMMENT(1,"%s is called with task_file='%s', ic_file='%s', out_dir='%s'\n",
	  argv[0],task_file,ic_file,out_dir);

  COMMENT(1,"Start initialization procedures...\n");
  if (0==Initialize(ic_file,task_file)) exit(3);
  COMMENT(1,"Initialization done. Start continuation...\n");

  for(istep=0; istep<=nsteps; istep++) {
    p = nsteps ? ((double)istep/(double)nsteps) : 1.0;
    COMMENT(1,"Step %d, p=%g:",istep,p); COMMENT(3,"\n");
    for(jpar=0;jpar<NC;jpar++) 
      *(contpar[jpar])=(*(contini[jpar]))*(1-p)+(*(contfin[jpar]))*p;
    if (0==Step(p)) exit(4);
  }

  if (0==Finish_up()) exit(5);
  COMMENT(1,"All finished\n");

  xquit();
  return 0;
} /* main */
/* ========================================================================= */


/* Read task file, initial condition, open output files, and initialize parameter stepping  */
int Initialize (char *ic_file, char *task_file) {
  double normfor, normback;
  int i;

  /* Read the required parameters into global vars */
  if (0==read_nontask(task_file)) return 0;

  if (nsteps<0) {
    COMMENT(0,"negative number of steps requested; do nothing\n");
    return 0;
  } 

  /* Read initial approximation of the spiral */
  if (NULL==(spiral=sol_read (ic_file))) return 0;

  /* Summ up the continuation task to the log */
  if (verbose>1) {
    COMMENT(2,"%-12s","Parameters:");
    for(i=0;i<NP;i++) COMMENT(2,"%10s ",kinparname[i]);
    for(i=0;i<NV;i++) COMMENT(2,"%10s ",diffname[i]);
    COMMENT(2,"%10s ","R");
    COMMENT(2,"\n");

    COMMENT(2,"%-12s","From:");
    for(i=0;i<NC;i++) COMMENT(2,"%10g ",*(contini[i]));
    COMMENT(2,"\n");

    COMMENT(2,"%-12s","To:");
    for(i=0;i<NC;i++) COMMENT(2,"%10g ",*(contfin[i]));
    COMMENT(2,"\n");
  }

  for (i=0;i<NC;i++) *(contpar[i])=*(contini[i]);

  /* Get an idea how bad starting solution is and choose the sign of omega */
  normfor=comp_rhs_norm(spiral);
  COMMENT(2,"Initial residual = %e     for given omega = %e\n",normfor,spiral->omega);
  spiral->omega *= -1;
  normback=comp_rhs_norm(spiral);
  COMMENT(2,"             and = %e with inverted omega = %e\n",normback,spiral->omega);
  if (normfor < normback)  spiral->omega *= -1;
  COMMENT(2,"Choose omega = %e\n", spiral->omega);

  sol_raster(spiral, "read", "", 0);

  /* Interpolate the given solution to the required grid */
  if (nt != spiral->nt || nr != spiral->nr) {
    COMMENT(2,"(nt,nr): (%d,%d) -> (%d,%d)\n", spiral->nt, spiral->nr, nt, nr);
    spiral = sol_regrid (spiral, nt, nr);
    COMMENT(2,"After interpolation: norm = %e\n", comp_rhs_norm(spiral));
    sol_raster(spiral, "interpolated", "", 0);
  } else {
    COMMENT(2,"nt = %d, nr = %d, no interpolation required\n", nt, nr);
  }
  nv     = spiral->nv; 
  ntot    = spiral->ntot; 
  kl = ku = spiral->nv*nt;


  /* Fix the pinning point - turn constants into parameters? */
  istar=spiral->nr-2; /* second outer circle */
  kstar=1;	      /* v-component is smoother => fixing to ustar makes smaller error */
  ustar=0.1;	      /* no particular reason */
  jstar = sol_pinpoint(spiral,istar,kstar,ustar);
  if (jstar < 0) { /* none found */
    COMMENT(0,"could not find pinning point, exiting ... \n");
    return 0;
  }
  COMMENT(2,"Pinning point: u(%d,%d,%d) = %g -> %g\n", 
	  istar, jstar, kstar, spiral->circles[istar].uu[jstar][kstar], ustar);

  /* It was only "approximately equal"; make it exact now */
  /* Here it helps if the chosen component has small theta derivative at the pinning point */
  spiral->circles[istar].uu[jstar][kstar] = ustar;

  /* To do: rotate it into a fixed position? */

  norm_prev = comp_rhs_norm(spiral);
  COMMENT(2,"After pinning: norm = %e\n", norm_prev);

  sol_raster(spiral, "initial", "", 0);
  return 1;
}
/* ========================================================================= */

/* Continue the spiral solution by parameter */
int Step (double p) {
  Sol *sprev=NULL;
  Sol *spart=NULL;
  double norm, part;
  //  double norm, norm_prev;
  int i;
  char fn[BUFLEN];
  char msg[BUFLEN];
  //  #define MAXIT 50
  // double *u = (double *) CALLOC (ntot, sizeof (double));
  // #define MINPART (1.e-15) - use defacto machine epsilon instead

  //COMMENT(3,"\n"); /* prev comment of level 2 did not finish the line */

/*   COMMENT(3,"nr,nt,nv,ntot=%d, %d, %d, %d, %d; pars=",nr,nt,nv,ntot); */
/*   #define _(var,name) COMMENT(3,"%g ",par[var##_ind]); */
/*   #include "params.h" */
/*   #undef _ */
/*   COMMENT(3,"\n"); */

  /* Needed for continuation if s->rp changes */
  if (R != spiral->rp) {
    COMMENT(3,"rescaling R=%g -> %g needed ... ", spiral->rp, R);
    sol_rescale(spiral,R);
    COMMENT(3,"done\n");
  }

  // norm=norm_prev=comp_rhs (spiral, u); 
  norm=norm_prev=comp_rhs_norm (spiral); 

  for (i=0;i<newton_maxit;i++) {	/* If that is not enough, it is probably hopeless */
    if (norm<newton_suff) break;	/* stop if residual norm is already small enough  */
    if (i>0 && norm<newton_necc && norm>norm_prev) { /* of it does not decrease any more */
      sol_free(spiral);			/* the new one is actually worse than the previous */
      spiral=sprev;			/* the previous one was the best so far */
      sprev=NULL;
      norm=norm_prev;
      break;	
    }
    norm_prev=norm;			/* remember the current solution */
    if (i>0) sol_free(sprev);		/* to compare to it after the iteration */
    sprev=sol_copy(spiral);

    COMMENT(3,"newton iteration %2d: residual="DBLFMT" omega="DBLFMT" ",i, norm, spiral->omega); COMMENT(4,"...\n");

    /* Build the linearization matrix */
    COMMENT(4,"Step: building big matrix ..."); COMMENT(5,"\n");
    sol_populate_R_matrices  (spiral, &rp1	, &rp2, 1);
    sol_populate_T_matrices  (spiral, spiral->nt, &tp1, &tp2);
    sol_populate_header      (spiral, &header);
    sol_populate_main_matrix (spiral, rp1, rp2, tp1, tp2, header, &bm, 0);
    COMMENT(4,"big matrix built\n");

    /* The actual Newton step */
    norm = newton (spiral, bm, istar, jstar, kstar, ustar);
    /* Have to consider possibility that norm=nan */
    if ( !(norm<norm_prev) && !(norm<newton_necc)) {
      COMMENT(3,"\nresidual raised to "DBLFMT", try fractional steps\n",norm);
      for (part=0.5; !(norm<norm_prev) && (1.0+part)>1.0;part/=2) {
	COMMENT(3,"fractional newton iteration: f=%e ",part); COMMENT(4,"...\n");
	if (spart) sol_free(spart);
	spart=sol_wavg(sprev,spiral,part);
	norm=comp_rhs_norm(spart);
	COMMENT(3,"=> residual="DBLFMT"\n",norm);
      }
      if (norm>=norm_prev) {
	COMMENT(0,"\nno decrease in residual for partial newton step part=%e at continuation step %e newton iteration %d\n",part,p,i);
	return 0;
      } else {
	sol_free(spiral);
	spiral=spart;
	spart=NULL;
      }
    }

    /* Now spiral holds new solution */
    if (verbose>2) {
      if (verbose>4) {
	sprintf(fn,"newton-%.4lf-%d",p,i);
	strcpy(msg,"");
      } else {
	strcpy(fn,"newton");
	sprintf(msg," p=%g i=%d",p,i);
      }
      sol_raster (spiral, fn, msg, 0);
      sol_write (spiral, "newton.dat");
      COMMENT(3,"=> residual="DBLFMT", omega="DBLFMT"\n", norm, spiral->omega);
    }

  }


  COMMENT(2,"... residual norm = %e, omega = %e\n", norm, spiral->omega);
  if (norm<newton_necc) { /* might be interesting to see results of the last successful step */
    sprintf(msg," p=%.4lf",p);
    sol_raster (spiral, "converged", msg, 0);
    sol_write (spiral, "converged.dat");
  }

  if ((i<newton_maxit)||(norm<newton_necc)) {
    return 1;
  } else {
    COMMENT(0,"no convergence after %d steps, residual=%g > %g\n",i,norm,newton_necc);
    return 0;
  }
}
/* ========================================================================= */

/* Output the results (and clean up?) */
int Finish_up (void) {
  if (0==sol_write (spiral, "spiral.dat")) return 0;
  if (0==sol_raster (spiral, "spiral", "", 0)) return 0;
  if (0==sol_export_r_avg  (spiral,"spiral-ravg.dat")) return 0;
  return 1;
}
