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
/* dxreport: visualize and report on parameters of given solution   */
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

int        verbose = 3;		/* is not reset here               */
char      *out_dir = NULL;      /* where to place all output files */
FILE      *logfile = NULL;	/* hardcopy of stdout              */

typedef double real;
#define FMT "%lg"


/* ================================================================ */
/* Print out key parameters of the given spiral solution            */   
int main(int argc, char **argv) {
  char *ic_file;      /* given solution file */
  char *ptr, *curdir; /* aux char ptrs */
  int i;	      /* loop counters */

  pi = atan (1.0) * 4.0;
  twopi = atan (1.0) * 8.0;

  /* Will time the major steps of calculations */
  started=clock();

  /* Parse the args if any and define the i/o file names */
  argv0 = (ptr=strrchr(argv[0],'/'))?(ptr+1):(argv[0]);

  if (    ((argc>1) && (0!=strchr(argv[1],'?')))
       || ((argc>1) && (0==strncmp(argv[1],"-h",2)))
       || ((argc>1) && (0==strncmp(argv[1],"--h",3)))
       || (argc>6)
       ) { 
    fprintf(stderr,"Usage: %s [ic_file(ic.dat) [out_dir(dat)]]]\n",argv[0]); 
    exit(1);
  }
  ic_file   = (argc>1) ? argv[1] : "ic.dat";
  out_dir   = (argc>2) ? argv[2] : "report";

  /* Check the output directory */
  curdir	= getcwd(buf,BUFLEN);	
  if (0==chdir(out_dir)) {
    chdir(curdir);
  } else if (0!=mkdir(out_dir,0755)) { 
    fprintf(stderr,"directory %s does not exist and could not be created\n",out_dir);	 
    exit(2);
  }

  COMMENT(2,"%s is called with ic_file='%s'\n",
	  argv[0],ic_file);

  COMMENT(2,"reading input file ...\n");
  if (NULL==(spiral=sol_read (ic_file))) return 0;
  nr=spiral->nr;
  nt=spiral->nt;
  nv=spiral->nv;

  COMMENT(2,"%-12s","Parameters:");
  for(i=0;i<NP;i++) COMMENT(2,"%10s ",kinparname[i]);
  for(i=0;i<NV;i++) COMMENT(2,"%10s ",diffname[i]);
  COMMENT(2,"%10s ","R");
  COMMENT(2,"\n");

  COMMENT(2,"%-12s","Value:");
  for(i=0;i<NC;i++) COMMENT(2,"%10g ",*(contini[i]));
  COMMENT(2,"\n");

  COMMENT(2,"omega="DBLFMT"\n",spiral->omega);
  COMMENT(2,"R="DBLFMT"\n",spiral->rp);


  /* if (0==sol_write (spiral, "report.dat")) return 0; */
  if (0==sol_raster (spiral, "report", "", 0)) return 0;

  if (verbose>2) {
    printf("press enter to finish\n");
    getchar();
  }

  return 0;
} /* main */
/* ========================================================================= */
