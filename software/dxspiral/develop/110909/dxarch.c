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
/* dxarch: Archimedean phase initial condition. */
/************************************************/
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

int        verbose = 1;		/* To be reset by task file */
char      *out_dir = NULL;	/* where to place all output files */
FILE      *logfile = NULL;	/* hardcopy of stdout */

/* ==================================================================================== */
/* Generate initial condition using given 1D profile and Archimedean phase distribution */
int main(int argc, char **argv) {
  char *task_file; 	/* task file */
  char *prof_file; 	/* profile file */
  char *curdir;		/* current directory */
  FILE *fp;		/* current input file pointer */
  int np;		/* number of parameters */
  int i, j, k, m;	/* array counters: r, theta, layer, profile entry */
  double  lam1;		/* inverse asymptotic wavelength */
  double r;		/* current radius */
  int dj;		/* rad-dependent ang index shift */
  double *prof;		/* 1D ic values array (profile) */
  int nprof;		/* its length */
  char *ptr;		/* char pointer for prof file lines parsing */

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
    fprintf(stderr,"Usage: %s [task_file(atask.dat) [prof_file(prof.dat) [out_dir(dat)]]]\n",argv0); 
    exit(1);
  }
  task_file = (argc>1) ? argv[1] : "atask.dat";
  prof_file = (argc>2) ? argv[2] : "prof.dat";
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

  /* Cross task:                */
  /* - first the model          */
  /* model name                 */
  /* number of kin pars np      */
  /* kinpar[0]                  */
  /* ...                        */
  /* kinpar[np-1]               */
  /* number of variables nv     */
  /* diffusion[0]               */
  /* ...                        */
  /* diffusion[nv-1]            */
  /* ntheta                     */
  /* nr                         */
  /* R                          */
  /* - then optional parameters */
  /* 1 / asymp wavelength       */
  /* binary write               */
  /* verbose                    */
  COMMENT(2,"reading time task from %s\n",task_file);
  if((fp=fopen(task_file,"r"))==NULL) {
    COMMENT(0,"Cannot open task file: %s \n",task_file);
    return 0;
  }
  fgets(buf,BUFLEN,fp);                                 
  strtok(buf,"\n"); 
  if (0==select_model(buf)) return 0;
  if (0==next_int(fp,task_file,&np,"np")) return 0;
  if (np!=NP) {
    COMMENT(0,"wrong number of parameters in %s: %d but it should be %d for model %s\n",
	    task_file,np,NP,model_name);
    return 0;
  }
  for (i=0;i<NP;i++) 
    if (0==next_double(fp,task_file,&(kinparini[i]),kinparname[i])) return 0;

  if (0==next_int(fp,task_file,&nv,"nv")) return 0;
  if (nv!=NV) {
    COMMENT(0,"wrong number of variables in %s: %d but it should be %d for model %s\n",
	    task_file,nv,NV,model_name);
    return 0;
  }
  for (i=0;i<NV;i++) 
    if (0==next_double(fp,task_file,&(diffini[i]),diffname[i])) return 0;
  if (0==next_int   (fp,task_file,&nt          ,"ntheta"      )) return 0;
  if (0==next_int   (fp,task_file,&nr          ,"nr"          )) return 0;
  if (0==next_double(fp,task_file,&Rini        ,"R"           )) return 0;

  /* Optional parameters now */
  if (0==next_double(fp,task_file,&lam1        ,"1/lam"       )) lam1=0.0;
  if (0==next_int   (fp,task_file,&binary_write,"binary_write")) binary_write=1;
  if (0==next_int   (fp,task_file,&verbose     ,"verbose"     )) verbose=1;
  fclose(fp);

  /* Initial conditions */
  if((fp=fopen(prof_file,"r"))==NULL) {
    COMMENT(0,"Cannot open profile file: %s \n",prof_file);
    return 0;
  }
  for (nprof=0;!feof(fp) && fgets(buf,BUFLEN,fp);nprof++) {
    COMMENT(6,"%d: '%s'\n",nprof,buf);
    if(0==strtok(buf," \b\n\t\t")) break;
  }
  /* COMMENT(3,"counted %d lines in file %s\n",nprof,prof_file); */
  prof=(double *)CALLOC(nprof*NV,sizeof(double));
  rewind(fp);
  for (m=0;m<nprof;m++) {
    if (0==fgets(buf,BUFLEN,fp)) {
      COMMENT(0,"could not read line %d from file %s on the second round\n",m,prof_file);
      exit(8);
    }
    for (k=0;k<NV && (ptr=strtok(k?NULL:buf," \b\n\r\t"));k++)
      if (0==sscanf(ptr,"%lg",&(prof[m*NV+k]))) break;
  }

  /* Summ up the task to the log */
  if (verbose>1) {
    COMMENT(2,"%-12s","Parameters:");
    for(i=0;i<NP;i++) COMMENT(2,"%10s ",kinparname[i]);
    for(i=0;i<NV;i++) COMMENT(2,"%10s ",diffname[i]);
    COMMENT(2,"%10s ","R");
    COMMENT(2,"\n");

    COMMENT(2,"%-12s","Values:");
    for(i=0;i<NC;i++) COMMENT(2,"%10g ",*(contini[i]));
    COMMENT(2,"\n");

    COMMENT(2,"Read %d lines of initial conditions from %s\n",nprof,prof_file);
  }

  /* Do the job */
  for (i=0;i<NC;i++) *(contpar[i])=*(contini[i]);
  
  spiral = sol_alloc (NV,nt,nr);
  spiral->omega=0;
  for (k=0; k<nv; k++) {
    spiral->u0[k]=0;
    for (m=0;m<nprof;m++) spiral->u0[k]+=prof[m*NV+k];
    spiral->u0[k] /= nprof;
  }
  for (i=0; i<nr; i++) {
    r = ((double)(i+1)/(double)nr)*R;
    spiral->circles[i].r = r;
    dj = r*lam1*nt/twopi;
    for (j=0; j<nt; j++) {
      m=floor((j+dj)*nprof*1.0/nt); 
      while (m<0) m+=nprof; 
      while (m>=nprof) m-=nprof;
      for (k=0; k<nv; k++)  spiral->circles[i].uu[j][k] = prof[m*NV+k];
    }
  }
  sol_complete(spiral);

  /* Finish up */
  if (0==sol_write (spiral, "arch.dat")) return 0;
  if (0==sol_raster (spiral, "arch", "", 0)) return 0;
  if (verbose>2) {
    printf("press enter to finish\n");
    getchar();
  }

  sol_free(spiral);
  free(prof); 
  free_model();  

  COMMENT(1,"All finished\n");

  return 0;
} /* main */
/* ========================================================================= */

