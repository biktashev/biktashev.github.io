/**********************************************************/
/* Disk Spiral: calculate the integrals using the RFs     */
/* VNB                                                    */
/**********************************************************/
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
  int i, j, k, l;

  double r, t;

  assert(nv==NV);

  COMMENT(2,"\n==============================\n");

  /***************************/
  COMMENT(2,"Test\n");
  for (i=0;i<NV;i++) diag[i]=1.0;

  csol_byD(V1,diag,Z);
  csol_dot_product(W1,Z,&z);
  COMMENT(2,"<W1| I | V1> = ("DBLFMT") + i* ("DBLFMT")\n",z.re,z.im);

  /***********************************/
  COMMENT(2,"\nKeener's coefficients\n");

  /*********/
  /*  b2c3 */
  COMMENT(2,"D=diag(");
  for (i=0;i<NV;i++) COMMENT(2,"%g",diffusion[i]);
  COMMENT(2,")\n");
  csol_byD(V1,diffusion,Z);
  csol_dot_product(W1,Z,&z);
  COMMENT(2,"b2 + i c3 = < W1 | D | V1 > = ("DBLFMT") + i* ("DBLFMT")\n",z.re,z.im);

  /********/
  /*  a1  */
  X=csol_get_re_sol(V0);
  comp_theta_derivative(X,x,1);
  sol_from_vector(x,X);
  csol_set_re_sol(Z,X);

  for(i=0;i<ntot;i++) y[i]=0.0;
  sol_from_vector(y,Y);
  csol_set_im_sol(Z,Y);

  csol_byD(Z,diffusion,Z);
  csol_dot_product(W0,Z,&z);
  COMMENT(2,"a1 = < W0 | D d_theta | V0 > = ("DBLFMT") + i* ("DBLFMT")\n",z.re,z.im);

  /********/
  /*  b1  */
  csol_byD(V0,diffusion,Z);
  csol_dot_product(W0,Z,&z);
  COMMENT(2,"b1 = < W0 | D | V0 > ("DBLFMT") + i* ("DBLFMT")\n",z.re,z.im);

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
    for (k=0; k<NV; k++) diag[k]=(k==l)?0.5:0.0;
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
    COMMENT(2,"0.5 < W0 | e_%d > = ("DBLFMT") + i* ("DBLFMT"), abs="DBLFMT"\n",
	    l,z.re,z.im,hypot(z.re,z.im));
    csol_dot_product(W1,Z,&z);
    COMMENT(2,"0.5 < W1 | e_%d > = ("DBLFMT") + i* ("DBLFMT"), abs="DBLFMT"\n",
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

  /*****************************/
  COMMENT(2,"\nDiffusion gradient correction\n");
  comp_diffusion(spiral,x);
  sol_from_vector(x,X);
  csol_set_re_sol(Z,X);

  for (k=0;k<NV;k++) {
    Z->c0[k].re=Z->c0[k].im=0.0;
    for (i=0; i<nr; i++) {
      r=Z->ccircles[i].r;
      for (j=0; j<nt; j++) {
	t=j*twopi/nt;
	Z->ccircles[i].cc[j][k].re=0.5*     (X->circles[i].uu[j][k])*r*cos(t);
	Z->ccircles[i].cc[j][k].im=0.5*(-1)*(X->circles[i].uu[j][k])*r*sin(t);
      }
    }
  }

  csol_dot_product(W1,Z,&z);
  COMMENT(2,"dD = < W1 | x D nabla^2 U > = ("DBLFMT") + i* ("DBLFMT")\n",z.re,z.im);

  COMMENT(2,"\nAnother one for comparison\n");
  comp_diffusion(spiral,x);
  sol_from_vector(x,X);
  csol_set_re_sol(Z,X);

  for (k=0;k<NV;k++) {
    Z->c0[k].re=Z->c0[k].im=0.0;
    for (i=0; i<nr; i++) {
      r=Z->ccircles[i].r;
      for (j=0; j<nt; j++) {
	t=j*twopi/nt;
	Z->ccircles[i].cc[j][k].re=0.5*     (X->circles[i].uu[j][k])*r*cos(t);
	Z->ccircles[i].cc[j][k].im=0.5*(-1)*(X->circles[i].uu[j][k])*r*sin(t);
      }
    }
  }

  csol_dot_product(W1,Z,&z);
  COMMENT(2,"dD2 = < W1 | x D nabla^2 U > = ("DBLFMT") + i* ("DBLFMT")\n",z.re,z.im);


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
  FILE *fp;
  char filename[4096];
  char *curdir, *ptr;
  /* norms of the difference between EFs and GMs */
  double distl2[3], distc0[3], distl2s[3], distc0s[3];  
  /* measure of orthogonality between rfs and efs/gms */
  double ortnuml2, ortanal2, ortnumc0, ortanac0; 
  Complex16 c16;	/* a complex number */
  double r8;		/* a real number */
  int i, j;		/* loop counters */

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

  /************/
  /* Distance */
  COMMENT(2,"Norm of difference between normalized EF and GM\n\n");
  fp = outfile ("dist.dat", "a");
  COMMENT(2, "%2s "  SFMT " "  SFMT " "  SFMT " "  SFMT "\n",
	  "n","distl2","distc0","distl2s","distc0s");
  fprintf(fp,"%2s "  SFMT " "  SFMT " "  SFMT " "  SFMT "\n",
	  "n","distl2","distc0","distl2s","distc0s");
  for (i=0; i<3; i++) {
    csol_dists(ef[i],gm[i],&(distl2[i]),&(distc0[i]),&(distl2s[i]),&(distc0s[i]));
    COMMENT(2, "%2d " DBLFMT " " DBLFMT " " DBLFMT " " DBLFMT "\n",
	    (i-1),(distl2[i]),(distc0[i]),(distl2s[i]),(distc0s[i]));
    fprintf(fp,"%2d " DBLFMT " " DBLFMT " " DBLFMT " " DBLFMT "\n",
	    (i-1),(distl2[i]),(distc0[i]),(distl2s[i]),(distc0s[i]));
  }
  COMMENT(2,"\n");
  fclose (fp);


  /*****************/
  /* Orthogonality */
  COMMENT(2,"Check orthogonality | < RF_i | EF_j > - delta_ij | \n");
  fp = outfile ("ortnum.dat", "a");
  COMMENT(2, " i\\j " SFMT "  " SFMT "  " SFMT "\n", "-1", "0", "1"); /* it adds its own blanks! */
  fprintf(fp," i\\j " SFMT " " SFMT " " SFMT "\n", "-1", "0", "1");
  ortnumc0=ortnuml2=0;
  for (i=0; i<3; i++) {
    COMMENT(2, "%2d ",(i-1)); /* it adds its own blanks! */
    fprintf(fp,"%2d   ",(i-1));
    for (j=0; j<3; j++) {
      csol_dot_product (rf[i], ef[j],  &c16);
      r8=hypot (c16.re-(i==j)*1.0, c16.im);
      COMMENT(2, DBLFMT , r8); /* it adds its own blanks! */
      fprintf(fp,DBLFMT " ", r8);
      ortnuml2+=r8*r8;
      if (ortnumc0 < r8) ortnumc0=r8;
    }
    COMMENT(2, "\n");
    fprintf(fp,"\n");
  }
  ortnuml2=sqrt(ortnuml2);
  COMMENT(2,"l2norm=" DBLFMT " c0norm=" DBLFMT "\n\n",ortnuml2,ortnumc0);
  fprintf (fp,"l2norm=" DBLFMT " c0norm=" DBLFMT "\n",ortnuml2,ortnumc0);

  COMMENT(2,"Check orthogonality | < RF_i | GM_j > - delta_ij | \n");
  fp = outfile ("ortana.dat", "a");
  COMMENT(2, " i\\j " SFMT "  " SFMT "  " SFMT "\n", "-1", "0", "1"); /* it adds its own blanks! */
  fprintf(fp," i\\j " SFMT " " SFMT " " SFMT "\n", "-1", "0", "1");
  ortanac0=ortanal2=0;
  for (i=0; i<3; i++) {
    COMMENT(2, "%2d ",(i-1)); /* it adds its own blanks! */
    fprintf(fp,"%2d   ",(i-1));
    for (j=0; j<3; j++) {
      csol_dot_product (rf[i], gm[j],  &c16);
      r8=hypot (c16.re-(i==j)*1.0, c16.im);
      COMMENT(2, DBLFMT , r8); /* it adds its own blanks! */
      fprintf(fp,DBLFMT " ", r8);
      ortanal2+=r8*r8;
      if (ortanac0 < r8) ortanac0=r8;
    }
    COMMENT(2, "\n");
    fprintf(fp,"\n");
  }
  ortanal2=sqrt(ortnuml2);
  COMMENT(2,"l2norm=" DBLFMT " c0norm=" DBLFMT "\n\n",ortanal2,ortanac0);
  fprintf (fp,"l2norm=" DBLFMT " c0norm=" DBLFMT "\n",ortanal2,ortanac0);
  fclose (fp);

  COMMENT(2,"Write convergence data for the paper #1\n");
  fp = outfile("convergence.dat","a");
  fprintf(fp, "%15.10g\t",spiral->rp);                                         /* 1 */
  fprintf(fp, "%15.10g\t",spiral->rp/spiral->nr);                              /* 2 */
  fprintf(fp, "%15.10g\t",twopi/spiral->nt);                                   /* 3 */
  fprintf(fp, "%15.10g\t",hypot(lambda[1].re,lambda[1].im));                   /* 4 */
  fprintf(fp, "%15.10g\t",hypot(lambda[2].re,lambda[2].im-spiral->omega));     /* 5 */
  fprintf(fp, "%15.10g\t",hypot(mu[1].re,mu[1].im));                           /* 6 */
  fprintf(fp, "%15.10g\t",hypot(mu[2].re,mu[2].im+spiral->omega));             /* 7 */
  fprintf(fp, "%15.10g\t",distl2[1]);                                          /* 8 */
  fprintf(fp, "%15.10g\t",distc0[1]);                                          /* 9 */
  fprintf(fp, "%15.10g\t",distl2[2]);                                          /* 10 */
  fprintf(fp, "%15.10g\t",distc0[2]);                                          /* 11 */
  fprintf(fp, "%15.10g\t",ortnuml2);                                           /* 12 */
  fprintf(fp, "%15.10g\t",ortnumc0);                                           /* 13 */
  fprintf(fp, "%15.10g\t",ortanal2);                                           /* 14 */
  fprintf(fp, "%15.10g\t",ortanac0);                                           /* 15 */
  fprintf(fp, "%25.20g\t",spiral->omega);                                      /* 16 */
  fprintf(fp, "%15.10g\t",distl2s[1]);                                          /* 17 */
  fprintf(fp, "%15.10g\t",distc0s[1]);                                          /* 18*/
  fprintf(fp, "%15.10g\t",distl2s[2]);                                          /* 19 */
  fprintf(fp, "%15.10g\n",distc0s[2]);                                          /* 20 */

  COMMENT(2,"Angular averages of the all\n");
  csol_export_r_avg (ef[0], "ef0-ravg.dat");
  csol_export_r_avg (ef[1], "ef1-ravg.dat");
  csol_export_r_avg (ef[2], "ef2-ravg.dat");
  csol_export_r_avg (rf[0], "rf0-ravg.dat");
  csol_export_r_avg (rf[1], "rf1-ravg.dat");
  csol_export_r_avg (rf[2], "rf2-ravg.dat");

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


