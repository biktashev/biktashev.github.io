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
/* dxint:  calculate the integrals involving the RFs */
/*****************************************************/
#include <assert.h>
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
#include "cio.h"
#include "comp.h"
#include "csol.h"
#include "io.h"
#include "matrix.h"
#include "model.h"
#include "myalloc.h"
#include "newton.h"
/* #include "raster.h" */
#include "sol.h"

int        verbose = 3;		/* Nothing to reset it? */
char      *out_dir = NULL;	/* where to place all output files */
FILE      *logfile = NULL;	/* hardcopy of stdout */

#define SFMT "%-20s"

static void lingr_pt(double *u, Complex16 *c, double r, double t, int l) {
  double rct=r*cos(t);
  double rst=r*sin(t);
  double dfdp;
  int k;
  assert(l>=0);
  assert(l<NP);
  for (k=0;k<NV;k++) {
    dfdp=fp[k*NP+l](u);
    c[k].re= 0.5*dfdp*rct; 
    c[k].im=-0.5*dfdp*rst;
  }
}

void integrals (Sol *spiral, CSol *W0, CSol *W1, CSol *V0, CSol *V1) {
  int nr  = spiral->nr;
  int nt  = spiral->nt;
  int nv = spiral->nv;
  int ntot = spiral->ntot;
  CSol *Z=csol_copy(W0);
  Sol *X=sol_copy(spiral);
  Sol *Y=sol_copy(spiral);
  double *x = (double *) CALLOC (ntot, sizeof (double));
  double *y = (double *) CALLOC (ntot, sizeof (double));
  
  double *diag=CALLOC(NV,sizeof(double));
  Complex16 z;
  double r;
  int i, j, k, l;

  assert(nv==NV);

  COMMENT(2,"\n==============================\n");

  /***************************/
  COMMENT(2,"Test\n");
  for (i=0;i<NV;i++) diag[i]=1.0;

  csol_byD(V1,diag,Z);
  csol_dot_product(W1,Z,&z);
  COMMENT(2,"<W1| I | V1> = ("DBLFMT") + i* ("DBLFMT")\n",z.re,z.im);

  /***********************************/
  COMMENT(2,"\nKeener's/Dierckx's coefficients\n");
  COMMENT(2,"Keener: Physica D 31:269-276, 1988\n");
  COMMENT(2,"Dierckxs: PhD thesis, 2010 (with corrections)\n");

  /*********/
  /*  b2c3 */
  COMMENT(2,"D=diag(");
  for (i=0;i<NV;i++) COMMENT(2,"%g",diffusion[i]);
  COMMENT(2,")\n");
  csol_byD(V1,diffusion,Z);
  csol_dot_product(W1,Z,&z);
  COMMENT(2,"K. b2 + i c3 = D. gamma1 + i gamma2 =< W1 | D | V1 > = ("DBLFMT") + i* ("DBLFMT")\n",z.re,z.im);

  /********/
  /*  a1  */
  comp_theta_derivative(spiral,x,2);
  sol_from_vector(x,X);
  csol_set_re_sol(Z,X);

  for(i=0;i<ntot;i++) y[i]=0.0;
  sol_from_vector(y,Y);
  csol_set_im_sol(Z,Y);

  csol_byD(Z,diffusion,Z);
  csol_dot_product(W0,Z,&z);
  COMMENT(2,"K. a1 = D. a0 =< W0 | D | d^2_theta U > = ("DBLFMT") + i* ("DBLFMT")\n",z.re,z.im);

  /********/
  /*  b1  */
  csol_byD(V0,diffusion,Z);
  csol_dot_product(W0,Z,&z);
  COMMENT(2,"K. b1 = D. d0 = < W0 | D | V0 > ("DBLFMT") + i* ("DBLFMT")\n",z.re,z.im);

  /******************/
  /*  Dierckx's b0  */
  comp_radius_derivative(spiral,x,1,1);
  sol_from_vector(x,X);
  for (l=0;l<NV;l++) {
    for (k=0; k<NV; k++) {
      X->u0[k]=0.0;
      for (i=0; i<nr; i++) {
	r=X->circles[i].r;
	for (j=0; j<nt; j++) {
	  X->circles[i].uu[j][k]*=0.5*r;
	}
      }
    }
  }
  csol_set_re_sol(Z,X);
  for(i=0;i<ntot;i++) y[i]=0.0;
  sol_from_vector(y,Y);
  csol_set_im_sol(Z,Y);
  csol_byD(Z,diffusion,Z);
  csol_dot_product(W0,Z,&z);

/*   csol_byD(V0,diffusion,Z); */
/*   csol_dot_product(W0,Z,&z); */
  COMMENT(2,"K. n/a = D. b0 = 1/2 < W0 | D rho U_rho  > = ("DBLFMT") + i* ("DBLFMT")\n",z.re,z.im);



  /*****************************/
  COMMENT(2,"\nElectrophoretic\n");
  for (l=0;l<NV;l++) {
    for (k=0; k<NV; k++) diag[k]=(k==l)?1.0:0.0;
    csol_byD(V1,diag,Z);
    csol_dot_product(W1,Z,&z);
    COMMENT(2,"<W1| delta_(k,%d) | V1> = ("DBLFMT") + i* ("DBLFMT")\n",l,z.re,z.im);
  }

  /*****************************/
  COMMENT(2,"\nResonant\n");

  for (l=0;l<NV;l++) {
    for (k=0; k<NV; k++) diag[k]=(k==l)?1.0:0.0;
    for (k=0; k<NV; k++) {
      Z->c0[k].re=diag[k];
      Z->c0[k].im=0.0;
      for (i=0; i<nr; i++) {
	for (j=0; j<nt; j++) {
	  Z->ccircles[i].cc[j][k].re=diag[k];
	  Z->ccircles[i].cc[j][k].im=0.0;
	}
      }
    }
    csol_dot_product(W0,Z,&z);
    COMMENT(2,"< W0 | e_%d > = ("DBLFMT") + i* ("DBLFMT"), abs="DBLFMT"\n",
	    l,z.re,z.im,hypot(z.re,z.im));
    csol_dot_product(W1,Z,&z);
    COMMENT(2,"< W1 | e_%d > = ("DBLFMT") + i* ("DBLFMT"), abs="DBLFMT"\n",
	    l,z.re,z.im,hypot(z.re,z.im));
  }

  /*****************************/
  COMMENT(2,"\nLinear gradient\n");
  for (l=0;l<NP;l++) {
    lingr_pt(spiral->u0,Z->c0,0,0,l);
    for (i=0; i<nr; i++) {
      for (j=0; j<nt; j++) {
	lingr_pt(
          spiral->circles[i].uu[j],
	  Z->ccircles[i].cc[j],
	  Z->ccircles[i].r,
	  j*twopi/nt,
	  l
	);
      }
    }
    csol_dot_product(W1,Z,&z);
    COMMENT(2,"< W1 | U_p%d > = < W1 | U_%s > = ("DBLFMT") + i* ("DBLFMT"), abs="DBLFMT"\n",
	    l,kinparname[l],z.re,z.im,hypot(z.re,z.im));
  }

  COMMENT(2,"==============================\n\n");
  
  free(diag);
  free(x);
  free(y);
  sol_free(X);
  sol_free(Y);
  csol_free(Z);
}

/* ================================================================================== */
/* Read the dsnon and dslin results and calculate the integrals                       */
int main(int argc, char **argv) {
  char filename[4096];
  char *curdir, *ptr;
  int i;		/* loop counter */

  pi = atan (1.0) * 4.0;
  twopi = atan (1.0) * 8.0;
  verbose = 3; /* no task file to set this ? */

  /* Will time the major steps of calculations */
  started=clock();

  /* Parse the args if any and define the i/o file names */
  argv0 = (ptr=strrchr(argv[0],'/'))?(ptr+1):(argv[0]);

  if ( ((argc>1) &&  (0!=strchr(argv[1],'?')))
       || ((argc>1) && (0==strncmp(argv[1],"-h",2)))
       || ((argc>1) && (0==strncmp(argv[1],"--h",3)))
       || (argc>4)
       ) { 
    fprintf(stderr,"Usage: %s [out_dir(dat)]\n",argv[0]); 
    exit(1);
  }
  out_dir   = (argc>1) ? argv[1] : "dat";

  /* Check the output directory */
  curdir	= getcwd(buf,BUFLEN);	
  if (0==chdir(out_dir)) {
    chdir(curdir);
  } else if (0!=mkdir(out_dir,0755)) { 
    fprintf(stderr,"directory %s does not exist and could not be created\n",out_dir);	 
    exit(2);
  }

  COMMENT(1,"%s is called with out_dir='%s'\n",
	  argv[0],out_dir);

  /* Read the spiral solution */
  sprintf(filename,"%s/spiral.dat",out_dir);
  if (NULL==(spiral=sol_read (filename))) exit(3);
  nv=spiral->nv;
  nr=spiral->nr;
  nt=spiral->nt;
  ntot=spiral->ntot;

  /* No continuation so initial parameters = final parameters */
  for (i=0;i<NP;i++) {
    kinpar[i]=kinparini[i];
    contpar[i]=&(kinpar[i]);
  }
  for (i=0;i<NV;i++) {
    diffusion[i]=diffini[i];
    contpar[NP+i]=&(diffusion[i]);
  }

  /* Read the eigenfunctions  */
  sprintf(filename,"%s/GM0.dat",out_dir);
  if (NULL==(gm[0]=csol_read(filename))) exit(4);
  sprintf(filename,"%s/GM1.dat",out_dir);
  if (NULL==(gm[1]=csol_read(filename))) exit(4);
  sprintf(filename,"%s/GM2.dat",out_dir);
  if (NULL==(gm[2]=csol_read(filename))) exit(5);

  sprintf(filename,"%s/EF0.dat",out_dir);
  if (NULL==(ef[0]=csol_read(filename))) exit(6);
  sprintf(filename,"%s/EF1.dat",out_dir);
  if (NULL==(ef[1]=csol_read(filename))) exit(6);
  sprintf(filename,"%s/EF2.dat",out_dir);
  if (NULL==(ef[2]=csol_read(filename))) exit(7);

  sprintf(filename,"%s/RF0.dat",out_dir);
  if (NULL==(rf[0]=csol_read(filename))) exit(8);
  sprintf(filename,"%s/RF1.dat",out_dir);
  if (NULL==(rf[1]=csol_read(filename))) exit(8);
  sprintf(filename,"%s/RF2.dat",out_dir);
  if (NULL==(rf[2]=csol_read(filename))) exit(9);


  /* Calculate and record the integrals */
  COMMENT(1,"Writing the results\n");

  COMMENT(2,"Integrals: using analytical GM\n");
  integrals (spiral, rf[1], rf[2], gm[1], gm[2]);

  COMMENT(2,"Integrals: using numerical GM\n");
  integrals (spiral, rf[1], rf[2], ef[1], ef[2]);

  for (i = 0; i < 3; i ++) {
    csol_free (rf[i]);
    csol_free (ef[i]);
    csol_free (gm[i]);
  }
  sol_free (spiral);

  COMMENT(1,"All finished\n");

  return 0;
} /* main */
/* ========================================================================= */
