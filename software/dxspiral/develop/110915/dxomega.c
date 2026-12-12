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
/* dxomega: Estimate omega for the given spiral solution */
/* (say obtained by dstime or converted from EZSPIRAL)   */
/*********************************************************/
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

int        verbose = 4;		/* is not reset here               */
char      *out_dir = NULL;	/* where to place all output files */
FILE      *logfile = NULL;	/* hardcopy of stdout              */

Sol *st, *stheta;

/* ================================================================ */
/* Start from given initial conditions,                             */   
/* estimate omega as weighed average of local esimates              */
/* and record the result                                            */
int main(int argc, char **argv) {
  char *ic_file; 
  char *curdir;
  char *ptr;
  double *du;
  int i;
  double num, den;

  pi = atan (1.0) * 4.0;
  twopi = atan (1.0) * 8.0;

  /* Will time the major steps of calculations */
  started=clock();

  /* Parse the args if any and define the i/o file names */
  argv0 = (ptr=strrchr(argv[0],'/'))?(ptr+1):(argv[0]);

  if ( ((argc>1) &&  (0!=strchr(argv[1],'?')))
       || ((argc>1) && (0==strncmp(argv[1],"-h",2)))
       || ((argc>1) && (0==strncmp(argv[1],"--h",3)))
       || (argc>4)
       ) { 
    fprintf(stderr,"Usage: %s [ ic_file(ic.dat) [out_dir(dat)]]\n",argv[0]); 
    exit(1);
  }
  ic_file   = (argc>1) ? argv[1] : "ic.dat";
  out_dir   = (argc>2) ? argv[2] : "dat";

  /* Check the output directory */
  curdir	= getcwd(buf,BUFLEN);	
  if (0==chdir(out_dir)) {
    chdir(curdir);
  } else if (0!=mkdir(out_dir,0755)) { 
    fprintf(stderr,"directory %s does not exist and could not be created\n",out_dir);	 
    exit(2);
  }

  COMMENT(1,"%s is called with ic_file='%s', out_dir='%s'\n",
	  argv[0],ic_file,out_dir);

  COMMENT(3,"reading input file ...\n");
  if (NULL==(spiral=sol_read (ic_file))) return 0;
  for (i=0;i<NC;i++) *(contpar[i])=*(contini[i]);
  /* Summ up the continuation task to the log */
  if (verbose>1) {
    COMMENT(2,"%-12s","Parameters:");
    for(i=0;i<NP;i++) COMMENT(2,"%10s ",kinparname[i]);
    for(i=0;i<NV;i++) COMMENT(2,"%10s ",diffname[i]);
    COMMENT(2,"%10s ","R");
    COMMENT(2,"\n");

    COMMENT(2,"%-12s","Value:");
    for(i=0;i<NC;i++) COMMENT(2,"%10g ",*(contpar[i]));
    COMMENT(2,"\n");

  }
  COMMENT(3,"and omega=%lg\n",spiral->omega);

  du=(double *) CALLOC(spiral->ntot, sizeof (double));

  /* time derivative - can neglect spatial derivatives! */
  COMMENT(3,"calculating kinetics ...");
  comp_kinetics(spiral,du);
  st=sol_copy(spiral);
  sol_from_vector(du,st);
  COMMENT(3,"done\n");

  /* angular derivative */
  COMMENT(3,"calculating angular derivative ...");
  comp_theta_derivative(spiral, du, 1);
  stheta=sol_copy(spiral);
  sol_from_vector(du,stheta);
  COMMENT(3,"done\n");

  /* numerator */
  sol_dot_product(st,stheta,&num);
  COMMENT(2,"numerator=%lg\n",num);

  /* denominator */
  sol_dot_product(stheta,stheta,&den);
  COMMENT(2,"denominator=%lg\n",den);

  if (den==0.0) {
    COMMENT(0,"Zero denominator: solution contained in %s appears to be axisymmetric\n",ic_file);
    exit(3);
  }

  /* omega estimate */
  spiral->omega = - CCW*num/den;

  COMMENT(2,"omega=%lg\n",spiral->omega);

  binary_write=binary_read;
  if (0==sol_write (spiral, "spiral-omega.dat")) exit(5);
  COMMENT(1,"All finished\n");

  return 0;
}
/* ========================================================================= */
