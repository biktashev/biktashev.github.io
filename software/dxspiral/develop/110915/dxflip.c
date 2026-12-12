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
/* dxflip: invert sw solution about the x-axis                      */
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
#include "io.h"
#include "raster.h"

int        verbose = 1;		/* is not reset here               */
char      *out_dir = NULL;	/* where to place all output files */
FILE      *logfile = NULL;	/* hardcopy of stdout */

/* ================================================================================== */
/* Start from given initial conditions, continue to parameters given in the task file */
/* and solve the evalue problem for the resulting spiral wave solution  */
int main(int argc, char **argv) {
  char *ic_file; /*   = (argc>2)?argv[2]:"ic.dat"; */
  char *curdir;
  char *ptr;
  int i, j, jfrom, k;
  Sol *flipped;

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
    fprintf(stderr,"Usage: %s [ic_file(ic.dat) [out_dir(dat)]]]\n",argv[0]); 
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


  if (NULL==(spiral=sol_read (ic_file))) return 0;
  for (i=0;i<NC;i++) *(contpar[i])=*(contini[i]);

  flipped=sol_copy(spiral);
  for (i=0;i<spiral->nr;i++) {
    /* for theta -> -theta mapping, theta=0 stays in place */
    for (j=0;j<spiral->nt;j++) {
      jfrom=j?spiral->nt-j:0;
      for (k=0;k<spiral->nv;k++) {
	flipped->circles[i].uu[j][k]=spiral->circles[i].uu[jfrom][k];
      }
    }
  }
  flipped->omega *= -1;

  binary_write=binary_read;
  if (0==sol_write (flipped, "flipped.dat")) return 0;
  if (0==sol_raster (flipped, "flipped", "", 0)) return 0;
  printf("press enter to finish\n");
  getchar();

  return 0;
} /* main */
/* ========================================================================= */

