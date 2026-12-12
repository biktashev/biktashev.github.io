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
/* dxtime: solve the Cauchy problem.				    */
/* Method similar to that of Nikolaev et al CSF 9:363-376, 1998     */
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

int        nout    = 1;         /* default output period in time steps */
int        verbose = 1;		/* To be reset by task file */
char      *out_dir = NULL;	/* where to place all output files */
FILE      *logfile = NULL;	/* hardcopy of stdout */

/*******************************************************/
/* Global variables used in this module onlye          */

double ts;

/*************************************************/
/* Prototypes of functions defined below main () */

/* things to be done before continuation */
int Initialize (char *ic_file, char *task_file);

/* in particular, read the task file */
int read_timetask(char *task_file);

/* one step of continuation */
int Step (int istep);

/* write results and clean up */
int Finish_up (void);

/* ================================================================================== */
/* Start from given initial conditions, continue to parameters given in the task file */
/* and solve the evalue problem for the resulting spiral wave solution                */
int main(int argc, char **argv) {
  char *task_file; 
  char *ic_file; 
  char *curdir;
  double p;		/* continuation parameter 0..1 */
  int istep, jpar;      /* counters */
  char *ptr;
  char fn[BUFLEN];
  char msg[BUFLEN];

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
    fprintf(stderr,"Usage: %s [ task_file(ttask.dat) [ ic_file(ic.dat) [out_dir(dat)]]]\n",argv0); 
    exit(1);
  }
  task_file = (argc>1) ? argv[1] : "ttask.dat";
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

  COMMENT(1,"%s is called with task_file='%s', out_dir='%s'\n",
	  argv[0],task_file,out_dir);

  COMMENT(1,"Start initialization procedures...\n");
  if (0==Initialize(ic_file,task_file)) exit(3);
  COMMENT(1,"Initialization done. Start time marching...\n");

  for(istep=0; istep<=nsteps; istep++) {
    p = nsteps ? ((double)istep/(double)nsteps) : 1.0;
    COMMENT(3,"Step %d, t=%g p=%g\n",istep,istep*ts,p); 
    for(jpar=0;jpar<NC;jpar++) {
      double begval=*(contini[jpar]);
      double endval=*(contfin[jpar]);
      /* this simplistic formula may give changed answer when old and new are equal */
      /* *(contpar[jpar])=(*(contini[jpar]))*(1-p)+(*(contfin[jpar]))*p; */
      *(contpar[jpar])=begval+p*(endval-begval);
    }
    if (0==Step(istep)) exit(4);
    
    if (nout) {
      if (istep%nout==0) {
	if (verbose>4) {
	  sprintf(fn,"time-%05d",istep);
	  sprintf(msg," t=%g p=%g",istep*ts,p);
	} else {
	  strcpy(fn,"time");
	  sprintf(msg," i=%d t=%g p=%g",istep,istep*ts,p);
	}
	sol_raster (spiral, fn, msg, 0);
	sol_write (spiral, "time.dat");
	if (verbose==2) COMMENT(2,"Step %d, t=%g, p=%g\n",istep,istep*ts, p); 
      }
    } /* if nout */

  } /* for istep */

  if (0==Finish_up()) exit(5);
  COMMENT(1,"All finished\n");

  return 0;
} /* main */
/* ========================================================================= */


/* Read task file, initial condition, open output files, and initialize parameter stepping  */
int Initialize (char *ic_file, char *task_file) {
  double normfor, normback;
  int i;

  /* Read the required parameters into global vars */
  if (0==read_timetask(task_file)) return 0;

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

  /* Check the residual for starting, for information only */
  normfor=comp_rhs_norm(spiral);
  spiral->omega *= -1;
  normback=comp_rhs_norm(spiral);
  COMMENT(2,"Initial approximation read: residual norm = %e     for given omega = %e\n",normfor,spiral->omega);
  COMMENT(2,"                                 and norm = %e with inverted omega = %e\n",normback,spiral->omega);
  spiral->omega=0;
  COMMENT(2,"However omega is not used and set to zero.\n");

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

  
  /* sol_raster(spiral, "time-00000", ""); - nothing new? */
  return 1;
}
/* ========================================================================= */

/* Time task:                 */
/* - first the model          */
/* model name                 */
/* number of kin pars npar    */
/* kinpar[0]                  */
/* ...                        */
/* kinpar[npar-1]             */
/* number of variables nv    */
/* diffusion[0]               */
/* ...                        */
/* diffusion[nv-1]           */
/* ntheta                     */
/* nr                         */
/* R                          */
/* - then time parameters     */
/* nstep                      */
/* ts                         */
/* - followed by optional parameters, ie */
/* binary_write               */
/* verbose                    */
int read_timetask(char *task_file) {
  FILE *fp;
  int np;
  int i;

  COMMENT(2,"reading time task from %s\n",task_file);
  if((fp=fopen(task_file,"r"))==NULL) {
    COMMENT(0,"Cannot open task file: %s \n",task_file);
    return 0;
  }

  /* Common parameters */
  fgets(buf,BUFLEN,fp);                                 
  strtok(buf,"\n"); 
  if (0==select_model(buf)) return 0;
  if (0==next_int(fp,task_file,&np,"npar")) return 0;
  if (np!=NP) {
    COMMENT(0,"wrong number of parameters in %s: %d but it should be %d for model %s\n",
	    task_file,np,NP,model_name);
    return 0;
  }
  for (i=0;i<NP;i++) 
    if (0==next_double(fp,task_file,&(kinparfin[i]),kinparname[i])) return 0;

  if (0==next_int(fp,task_file,&nv,"nv")) return 0;
  if (nv!=NV) {
    COMMENT(0,"wrong number of variables in %s: %d but it should be %d for model %s\n",
	    task_file,nv,NV,model_name);
    return 0;
  }
  for (i=0;i<NV;i++) 
    if (0==next_double(fp,task_file,&(difffin[i]),diffname[i])) return 0;
  if (0==next_int   (fp,task_file,&nt          ,"ntheta"      )) return 0;
  if (0==next_int   (fp,task_file,&nr          ,"nr"          )) return 0;
  if (0==next_double(fp,task_file,&Rfin        ,"R"           )) return 0;

  /* Time parameters */
  if (0==next_int   (fp,task_file,&nsteps      ,"nsteps"      )) nsteps=1000;
  if (0==next_double(fp,task_file,&ts          ,"ts"          )) ts=0.1;

  /* Optional parameters */
  if (0==next_int   (fp,task_file,&nout        ,"nout"        )) nout=1;
  if (0==next_int   (fp,task_file,&binary_write,"binary_write")) binary_write=1;
  if (0==next_int   (fp,task_file,&verbose     ,"verbose"     )) verbose=1;

  xgraphics=(nout!=0);
  fclose(fp);
  return 1;
}
/* ========================================================================= */

/* Continue the spiral solution in time */
/* Partly explicit scheme: implicit in angular direction */
int Step (int istep) {
  Sol *ds=NULL;
  double *du;
  double norm;
  int i,j,k;
  double dt=twopi/nt;
  double *alp=(double *)CALLOC(nt+2,sizeof(double));
  double *bet=(double *)CALLOC(nt+2,sizeof(double));
  double *gam=(double *)CALLOC(nt+2,sizeof(double));
  double *P=(double *)CALLOC(nt,sizeof(double));
  double *Q=(double *)CALLOC(nt,sizeof(double));

  /* Needed for continuation if s->rp changes */
  if (R != spiral->rp) {
    COMMENT(3,"rescaling R=%g -> %g by %g needed ... ", spiral->rp, R, R-spiral->rp);
    sol_rescale(spiral,R);
    COMMENT(3,"done\n");
  }

  /* Explicit Euler step for everything except theta derivatives */
  du=(double *) CALLOC(ntot, sizeof (double));
  ds=sol_copy(spiral);
  norm=comp_rhs_except_theta(spiral,du);
  /* COMMENT(2,"t=%lg norm=%lg",istep*ts,norm); */
  sol_from_vector(du,ds);

  for (k=0; k<nv; k++) spiral->u0[k] += ts*ds->u0[k];
  for (i=0; i<nr; i++)
    for (j=0; j<nt; j++)
      for (k=0; k<nv; k++)
	spiral->circles[i].uu[j][k] += ts*ds->circles[i].uu[j][k];
  sol_free(ds);
  free(du);

  /* Implicit Euler step for theta derivatives. */
#define D_EPSM (1.e-15)
  for (k=0; k<nv; k++) {
    if (diffusion[k]==0) continue; 
    for (i=0; i<nr; i++) {
      /* Cyclic progonka implementation as in:                              */
      /* A.A.Samarskii, "Introduction to the theory of difference schemes"  */
      /* "Nauka", Moscow, 1971 (in Russian), p. 536.                        */
      /* The indices are reduced by one, i.e. C style inst'd Fortran of AAS */
      double D=diffusion[k]*ts/sq(dt*spiral->circles[i].r);
      double a=D;
      double b=D;
      double c=1.0+2.0*D;
      double r, us;
#define u(j) (spiral->circles[i].uu[j][k])
      /* decomposition and forward substitution */
      alp[0] = 0.0;               
      bet[0] = 0.0;
      gam[0] = 1.0;
      for (j=0;j<nt;j++) {
	r = c - a*alp[j];
	/* can normal values of variables be that small? */
	if (fabs(r) <= D_EPSM) {
	  COMMENT(0,"theta double-sweep failed: r=%lg\n",r);
	  return 0;
	}
	alp[j+1] = b/r;
	bet[j+1] = ( u(j) + a*bet[j] )/r;
	gam[j+1] = a*gam[j]/r;
      }
      /* backsubstitution */
      P[nt-1]=0.0;
      Q[nt-1]=1.0;
      for (j=nt-2;j>=0;j--) {
	P[j] = alp[j+1]*P[j+1] + bet[j+1];
	Q[j] = alp[j+1]*Q[j+1] + gam[j+1];
      }
      us = (bet[nt] + alp[nt]*P[0]) /
           (1.0 - alp[nt]*Q[0] - gam[nt]);
      for (j=0; j<=nt-1; j++)
	u(j) = P[j] + us*Q[j];
#undef u
    }
  }
  /* Now spiral holds new solution */


  free(Q);
  free(P);
  free(gam);
  free(bet);
  free(alp);
  
  return 1;
}
/* ========================================================================= */

/* Output the results (and clean up?) */
int Finish_up (void) {
  if (0==sol_write (spiral, "time.dat")) return 0;
  if (0==sol_raster (spiral, "time", "", 0)) return 0;
  /* if (0==sol_export_r_avg  (spiral,"time-ravg.dat")) return 0; */
  return 1;
}
