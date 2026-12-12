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
/* ez2dx: get an initil approximation from EZSPIRAL/EZRide data file */
/*********************************************************************/
#include <ctype.h>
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
#include "model.h"
#include "myalloc.h"
#include "newton.h"
#include "raster.h"

/* This wasn't available on my Sun so write my own */
void upcase(char *str) {
  char *p;
  for (p=str;*p;p++) { *p=toupper(*p); }
}
char *Strcasestr(const char *s1, const char *s2) {
  char *us1=strdup(s1);
  char *us2=strdup(s2);
  int shift;
  char *ret;
  upcase(us1);
  upcase(us2);
  ret=strstr(us1,us2);
  if (ret) {
    shift=ret-us1;
    ret=s1+shift;
  }
  free(us1);
  free(us2);
  return ret;
}


int        verbose = 1;		/* To be reset by task file */
char      *out_dir = NULL;	/* where to place all output files */
FILE      *logfile = NULL;	/* hardcopy of stdout */

/* EZSPIRAL/EZRide Cartesian grid */
static double fieldval(double x,double y,int k);
double *ufield, *vfield;
double hx, hy;	/* space steps */
int nx, ny, npts;	/* box grid sizes */

/* Fatal error message with error code */
#define errexit(rc,...) (COMMENT(0,__VA_ARGS__),exit(rc))

/* minimum of two doubles */
static inline double min(double x,double y) {
  if (x<y) return x; else return y;
}

/* ================================================================================== */
/* Convert EZSPIRAL or EZRide data file to polar grid and save as DX data file        */
int main(int argc, char **argv) {
  char *task_file; 	/* task file */
  char *ez_file; 	/* EZSPIRAL/EZride data file */
  char *ez_quot; 	/* EZride quotient file */
  char *curdir;		/* current directory */
  FILE *fp;		/* current input file pointer */
  int i, j, k;		/* array counters: r, theta, layer */
  int line;		/* line counter in ez_file */
  double par1, par2, par3; /* temp storage of read-in parameters */
  double Lx, Ly;	/* box sizes */
  int index;		/* box index counter */
  double uval, vval;	/* temp storage for read-in values */
  double t, cx, cy, omega; /* quotient data */
  double rx, ry;	/* disc centre coordinates wrt bottom left */
  double Rcore;		/* core radius */
  double r, theta;	/* polar coords in the disk */
  double x, y;		/* Cartesian coords in the box */
  double macheps;	/* machine epsilon */
  char *p;		/* general purpose text pointer */
  char f_type;		/* ez_file type: ASCII/Binary */

  pi = atan (1.0) * 4.0;
  twopi = atan (1.0) * 8.0;
  /* printf("calculating macheps...\n"); */
  for (macheps=1.0;(1.0+macheps)!=1.0;macheps*=0.5);
  /* printf("macheps=%g\n",macheps); */
  verbose = 1; /* until it is set by the task file */

  /* Will time the major steps of calculations */
  started=clock();

  /************************************************/
  /* Parse the args and define the i/o file names */
  /************************************************/

  argv0 = (p=strrchr(argv[0],'/'))?(p+1):(argv[0]);
  if ( ((argc>1) &&  (0!=strchr(argv[1],'?')))
       || ((argc>1) && (0==strncmp(argv[1],"-h",2)))
       || ((argc>1) && (0==strncmp(argv[1],"--h",3)))
       || ((argc!=4) && (argc!=5))
       ) { 
    fprintf(stderr,"argc=%d\n",argc);
    errexit(1,"Usage: %s <task_file> <ezride.fc> <ezride.tip> <ezride.quot> <out_dir>\n"
	      "   or: %s <task_file> <ezspiral.fc> <out_dir>\n",argv0,argv0);
  };
  switch (argc) {
  case 4:
    task_file = argv[1];
    ez_file   = argv[2];
    ez_quot   = NULL;
    out_dir   = argv[3];
    break;
  case 5:
    task_file = argv[1];
    ez_file   = argv[2];
    ez_quot   = argv[3];
    out_dir   = argv[4];
    break;
  default:
    errexit(2,"this should not happen\n");
  }

  /* Check the output directory */
  curdir = getcwd(buf,BUFLEN);	
  if (0==chdir(out_dir)) {
    chdir(curdir);
  } else if (0!=mkdir(out_dir,0755)) { 
    errexit(3,"directory %s does not exist and could not be created\n",out_dir);	 
  }

  if (ez_quot) {
    COMMENT(1,"%s is called with task_file='%s', ezride.fc='%s' ezride.quot='%s' out_dir='%s'\n",
	    argv[0],task_file,ez_file,ez_quot,out_dir);
  } else {
    COMMENT(1,"%s is called with task_file='%s', ezspiral.fc='%s' out_dir='%s'\n",
	    argv[0],task_file,ez_file,out_dir);
  }

  COMMENT(1,"Start initialization procedures...\n");

  /**********************/
  /* Read the task file */
  /**********************/

  /* ez2dx task:                */
  /* ntheta                     */
  /* nr                         */
  /* - then optional parameters */
  /* binary write               */
  /* verbose                    */

  /* NB all other parameters to be taken/deduced from EZ file including disk radius */

  COMMENT(2,"reading time task from %s\n",task_file);
  if((fp=fopen(task_file,"r"))==NULL) {
    errexit(4,"Cannot open task file: %s \n",task_file);
  }

  if (0==next_int   (fp,task_file,&nt          ,"ntheta"      )) errexit(5,"could not read ntheta\n");
  if (0==next_int   (fp,task_file,&nr          ,"nr"          )) errexit(6,"could not read nr\n");
  if (0==next_int   (fp,task_file,&binary_write,"binary_write")) binary_write=1;
  if (0==next_int   (fp,task_file,&verbose     ,"verbose"     )) verbose=1;
  fclose(fp);

  /* FHN and Barkley are the only known models and they both have two dynamic variables */
  nv=2;

  /************************************************************/
  /* Read the EZ file, both for the parameters and the fields */
  /************************************************************/

  if ((fp=fopen(ez_file,"r"))==NULL) errexit(7,"could not open %s\n",ez_file);

  for (line=1;line<=10;line++) {
    /* to avoid inteference with the global buffer */
    char buf[BUFLEN];
    if (NULL==fgets(buf,BUFLEN,fp)) 
      errexit(8,"could not read line %d from %s\n",line,ez_file);
    switch (line) {
    case 1:
      /* EZSPIRAL/EZRide only know two models for now */
      if (Strcasestr(buf,"FHN") || Strcasestr(buf,"FitzHugh-Nagumo"))
	select_model("FitzHugh-Nagumo");
      else /* EZSPIRAL fc.dat does not declare which model was used */
	select_model("Barkley");
      if (NULL==(p=strchr(buf,'='))) 
	errexit(9,"no '=' in first line of %s\n",ez_file);
      if (6!=sscanf(p+1,"%lg,%lg,%lg,%lg,%lg,%lg",&par1,&par2,&par3,&Lx,&Ly,&(diffusion[1])))
	errexit(10,"expected at least 6 comma-separated parameters after '=' in first line of %s\n",ez_file);
      /* in both models, the third parameter appears in denominators */
      if (par3==0.0) 
	errexit(11,"zero third parameter in first line of %s\n",ez_file);
      if (0==strcmp(model_name,FHN_NAME)) {
	beta=par1;
	gamma=par2;
	alpha=par3;
      } else { /* Barkley model assumed */
	apar=par1;
	bpar=par2;
	cpar=1/par3;
      }
      break;

    case 2:
      if (NULL==(p=strchr(buf,'='))) 
	errexit(12,"no '=' in the second line of %s\n",ez_file);
      if (2!=sscanf(p+1,"%d,%d",&nx,&ny))
	errexit(13,"expected at least 2 comma-separated parameters after '=' in second line of %s\n",ez_file);
      if (nx<=0 || ny<=0) 
	errexit(14,"nx=%d ny=%d - both must be positive\n",nx,ny);
      break;
    case 3:
    case 4:
    case 5:
    case 6:
    case 7:
    case 8:
    case 9:
      break;
    case 10:
      f_type=buf[0];
      if ( (f_type !='B') && (f_type !='A') ) 
	errexit(15,"line 10 of %s does not start with 'A' or 'B'\n",ez_file);
      break;
    } /* switch (line) */
  } /* for (line...) */

  diffusion[0]=1.0; /* such is activator diffusivity in EZSPIRAL/EZScroll always */

  /* Grids with different steps in hx and hy would require special consideration */
  hx = Lx/(nx-1);
  hy = Ly/(ny-1);
  if (abs(hx-hy)/hx>macheps)
    errexit(16,"hx=%g hy=%g - must coincide\n");

  if (verbose>1) {
    COMMENT(2,"%-12s","Parameters:");
    for(i=0;i<NP;i++) COMMENT(2,"%10s ",kinparname[i]);
    for(i=0;i<NV;i++) COMMENT(2,"%10s ",diffname[i]);
    COMMENT(2,"\n");

    COMMENT(2,"%-12s","Values:");
    for(i=0;i<NP;i++) COMMENT(2,"%10g ",kinpar[i]);
    for(i=0;i<NV;i++) COMMENT(2,"%10g ",diffusion[i]);
    COMMENT(2,"\n");

    COMMENT(2,"Box size %g x %g\n",Lx,Ly);
  }
  COMMENT(1,"Reading %s fields %d x %d from %s\n",f_type=='A'?"ASCII":"binary",nx,ny,ez_file);

  /******************************************/
  /* Allocate fieldval arrays and read them in */
  /******************************************/

  /* From here on we rely on nv==2 */
  npts = nx*ny;  
  ufield = (double *) CALLOC(npts,sizeof(double));
  vfield = (double *) CALLOC(npts,sizeof(double));

  if(f_type =='B') {    
    /* Binary data file */
    long curr_pos, end_pos, rem_size;
    curr_pos=ftell(fp);
    fseek(fp,0,SEEK_END);
    end_pos=ftell(fp);
    fseek(fp,curr_pos,SEEK_SET);
    rem_size=end_pos-curr_pos;
    if (rem_size == npts*2*sizeof(double)) {
      if (npts!=fread(ufield, sizeof(double), npts, fp))
	errexit(17,"could not read binary double ufield\n");
      if (npts!=fread(vfield, sizeof(double), npts, fp))
	errexit(18,"could not read binary double vfield\n");
    } else if (rem_size == npts*2*sizeof(float)) {
      float *ufloat, *vfloat;
      COMMENT(1,"converting floating to double binary values in %s\n", ez_file);
      ufloat = (float *) CALLOC(npts,sizeof(float));
      vfloat = (float *) CALLOC(npts,sizeof(float));
      if (ufloat==NULL || vfloat==NULL)
	errexit(18,"not enough memory");
      if (npts!=fread(ufloat, sizeof(float), npts, fp))
	errexit(19,"could not read binary ufloat\n");
      if (npts!=fread(vfloat, sizeof(float), npts, fp))
	errexit(20,"could not read binary vfloat\n");
      for(index=0;index<npts;index++) {
        ufield[index]=(double)ufloat[index];
        vfield[index]=(double)vfloat[index];
      }
      free(ufloat);
      free(vfloat);
    } else {
      errexit(21,
	      "In file %s, %d bytes remained for %d binary values: %f bytes/value is unknown size\n",
	      ez_file, rem_size, npts*2, ((double)rem_size)/(2.0*npts));
    }
  } else {          
    /* Ascii data file */
    for(index=0;index<npts;index++) {
      if (2!=fscanf (fp, "%lg %lg\n", &uval, &vval))
	errexit(19,"could not read ASCII pair with index %d\n",index);
      ufield[index] = uval; vfield[index] = vval;
    }
  }
  fclose(fp);

  /********************************/
  /* Inscribe the disk in the box */
  /********************************/

  if (argc==5) {
    /* If reading from EZRide, should also get quotient data */
    /* and use them to calculate the rotation centre.  */
    if ((fp=fopen(ez_quot,"r"))==NULL) errexit(20,"could not open %s\n",ez_quot);
    while (fgets(buf,BUFLEN,fp)); /* only need the last line */
    sscanf(buf,"%lg %lg %lg %lg",&t,&cx,&cy,&omega);
    COMMENT(2,"Quotient data read: cx=%g cy=%g omega=%g\n",cx,cy,omega);
    if (omega==0.0)
      errexit(20,"Cannot work with omega=%g read from last line of %s\n",omega,ez_quot);
    /* NB we rely on EZRide putting the tip at the box centre */
    rx = hx*0.5*(nx-1) - cx/omega;
    ry = hy*0.5*(ny-1) + cy/omega;
  } else {
    /* If reading from EZSPIRAL data, assume rotation centre in the box centre */
    /* for want of any better guess */
    rx = hx*0.5*(nx-1);
    ry = hy*0.5*(ny-1);
    omega = 0;
  }

  COMMENT(1,"Disk centre at (%g,%g) from the bottom left corner of the box\n",rx,ry);
  if (rx<=0 ) errexit(21,"rx=%g must be positive");
  if (rx>=Lx) errexit(22,"rx=%g must be smaller than Lx=%g",Lx);
  if (ry<=0 ) errexit(23,"ry=%g must be positive");
  if (ry>=Ly) errexit(24,"ry=%g must be smaller than Ly=%g",Ly);
  R = rx;
  R = min(R,Lx-rx);
  R = min(R,ry);
  R = min(R,Ly-ry);
  if (omega) {
    Rcore=fabs(hypot(cx,cy)/omega);
    if (Rcore>R) 
      COMMENT(0,"Warning: core radius Rcore=%g > disk radius R=%g\n",Rcore,R);
    else
      COMMENT(1,"Inscribed circle of radius R="DBLFMT" core radius Rcore="DBLFMT"\n",R,Rcore);
  } else {
    COMMENT(1,"Inscribed circle of radius R="DBLFMT"\n",R);
  }

  /* to do: would also be nice to draw the circle */

  /*************************************/
  /* Allocate and fill in the solution */
  /*************************************/

  spiral=sol_alloc(2,nt,nr);
  spiral->omega = CCW*omega;
  for (k=0; k<nv; k++) 
    spiral->u0[k] = fieldval(rx,ry,k);

  for (i=0; i<nr; i++) {
    COMMENT(5,"doing circle %d\n",i);
    spiral->circles[i].r = r = ((double)(i+1)/(double)nr)*R;
    for (j=0; j<nt; j++) {
      theta=j*twopi/nt;
      x = rx + r*cos(theta);
      y = ry + r*sin(theta);
      for (k=0; k<nv; k++)
	spiral->circles[i].uu[j][k] = fieldval(x,y,k);
    } /* for (j...) */
  } /* for (i...) */
  sol_complete(spiral);

  /*************/
  /* Finish up */
  /*************/

  if (0==sol_write (spiral, "ez2dx.dat")) return 0;
  if (0==sol_raster (spiral, "ez2dx", "", 0)) return 0;
  if (verbose>2) {
    printf("press enter to finish\n");
    getchar();
  }

  sol_free(spiral);
  free(vfield);
  free(ufield);
  free_model();  

  COMMENT(1,"All finished\n");

  return 0;
} /* main */
/* ========================================================================= */

/* This relies on x,y being in the proper ranges; may be should check that */
#define ind(i,j) ((i)+nx*(j))
static double fieldval(double x,double y,int k) {
  int  i=floor(x/hx);
  int  j=floor(y/hy);
  double p=x/hx-i;
  double q=y/hy-j;
  double *thefield=k?vfield:ufield;
  double w00=thefield[ind(i,j)];
  double w10=thefield[ind(i+1,j)];
  double w01=thefield[ind(i,j+1)];
  double w11=thefield[ind(i+1,j+1)];
  return w00*(1-p)*(1-q) + w10*p*(1-q) + w01*(1-p)*q + w11*p*q;
}
/* ========================================================================= */
