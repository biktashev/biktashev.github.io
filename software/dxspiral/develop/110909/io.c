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
/* Generic i/o routines */

#include <stdarg.h>
#include <stdio.h>
#include <string.h>

#include "dx.h"
#include "model.h"
#include "myalloc.h"
#define OWN
#include "io.h"

inline double sqr(double x) {return x*x;}
/* ========================================================================= */

/* open file in the output directory */
FILE *outfile(char *name, char *mode) {
  FILE *f;
  char *p;
  if (out_dir==NULL) return NULL;
  sprintf(buf,"%s/%s",out_dir,name);
  p=strdup(buf);
  if (NULL!=(f=fopen(p,mode))) {free(p); return f;}
  fprintf(stderr,"could not open %s in mode %s\n",p,mode);
  free(p);
  return NULL;
}
/* ========================================================================= */

void nocomment(void) {};

/* message indent according to its level */
void comment(char *filename, int line, int level, char *fmt, ...) {
  char *p;
  va_list argptr;
  int i;
  if (logfile==NULL) {
    sprintf(buf,"%s.log",argv0);
    p=strdup(buf);
    logfile=outfile(p,"wt");
    free(p);
  }
  if (level>verbose) return;
  p=buf;
  if (level<2) p+=sprintf(p,"%.2f: ",(1.0*(clock()-started))/(1.0*CLOCKS_PER_SEC));
  i=0;
  while (i<(level-1)*2) {i++; *(p++)=' ';}
  va_start(argptr, fmt);
  vsprintf(p, fmt, argptr);
  va_end(argptr);
  fputs(buf,stdout);
  fflush(stdout);
  if (logfile) {
    fputs(buf,logfile);
    fflush(logfile);
  }
}
/* ========================================================================= */

/* Nonlinear task:            */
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
/* upin                       */
/* ipin                       */
/* jpin                       */
/* kpin                       */
/* - followed by optional comp parameters, ie */
/* nsteps                     */
/* binary_write               */
/* verbose                    */
/* newton_necc                */
/* newton_suff                */
/* newton_maxit               */
int read_nontask(char *task_file) {
  FILE *fp;
  int task_npar, task_nv;
  int i;

  COMMENT(2,"reading nonlinear task from %s\n",task_file);
  if((fp=fopen(task_file,"r"))==NULL) {
    COMMENT(0,"Cannot open task file: %s \n",task_file);
    return 0;
  }
  fgets(buf,BUFLEN,fp);                                 
  strtok(buf,"\n"); 
  if (0==select_model(buf)) return 0;
  if (0==next_int(fp,task_file,&task_npar,"npar")) return 0;
  if (task_npar!=NP) {
    COMMENT(0,"wrong number of parameters in %s: %d but it should be %d for model %s\n",task_file,task_npar,NP,model_name);
    return 0;
  }
  for (i=0;i<NP;i++) 
    if (0==next_double(fp,task_file,&(kinparfin[i]),kinparname[i])) return 0;

  if (0==next_int(fp,task_file,&task_nv,"nv")) return 0;
  if (task_nv!=NV) {
    COMMENT(0,"wrong number of variables in %s: %d but it should be %d for model %s\n",
	    task_file,task_nv,NV,model_name);
    return 0;
  }
  for (i=0;i<NV;i++) 
    if (0==next_double(fp,task_file,&(difffin[i]),diffname[i])) return 0;
  if (0==next_int   (fp,task_file,&nt          ,"ntheta"      )) return 0;
  if (0==next_int   (fp,task_file,&nr          ,"nr"          )) return 0;
  if (0==next_double(fp,task_file,&Rfin        ,"R"           )) return 0;
  if (0==next_double(fp,task_file,&upinfin     ,"upin"        )) return 0;
  if (0==next_int   (fp,task_file,&ipin        ,"ipin"        )) return 0;
  if (0==next_int   (fp,task_file,&jpin        ,"jpin"        )) return 0;
  if (0==next_int   (fp,task_file,&kpin        ,"kpin"        )) return 0;
  /* Optional parameters now */
  if (0==next_int   (fp,task_file,&nsteps      ,"nsteps"      )) nsteps=0;
  if (0==next_int   (fp,task_file,&binary_write,"binary_write")) binary_write=1;
  if (0==next_int   (fp,task_file,&verbose     ,"verbose"     )) verbose=1;
  if (0==next_double(fp,task_file,&newton_necc ,"newton_necc" )) newton_necc=1e-3;
  if (0==next_double(fp,task_file,&newton_suff ,"newton_suff" )) newton_suff=1e-11;
  if (0==next_int(fp,task_file,&newton_maxit   ,"newton_maxit")) newton_maxit=25;
  fclose(fp);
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
  fclose(fp);
  return 1;
}
/* ========================================================================= */

/* Initial approximation format:                                                          */
/* Same as nonlinear task format until and including R, then                              */
/* a line starting with A or B, followed by resp. ascii or binary values:                 */
/* omega                                                                                  */
/* nv values at the origin								  */
/* circles: circle radius, then field values, variable index fastest, theta index slowest */
/* NB outer circle radius duplicates the disk radius                                      */
Sol *sol_read (char *ic_file) {
  FILE *fp;
  Sol *s;
  int ic_npar, ic_nv, ic_nt, ic_nr;
  char *task_model_name;
  int i,j,k;
  double rnext, rprev;

  COMMENT(2,"reading initial approximation from %s\n",ic_file);
  if((fp=fopen(ic_file,"r"))==NULL) {
    COMMENT(0,"Cannot open initial approximation file: %s \n",ic_file);
    return NULL;
  }
  fgets(buf,BUFLEN,fp);
  strtok(buf,"\n");
  task_model_name=strdup(buf); 
  if (model_name==NULL || 0==strcmp(model_name,"")) {
    if (0==select_model(task_model_name)) return NULL;
  } else if (0!=strcmp(task_model_name,model_name)) {
    COMMENT(0,"wrong model name in %s: '%s' but the task file specified '%s'\n",
	    ic_file,task_model_name,model_name); 
    return NULL;
  }
  if (0==next_int(fp,ic_file,&ic_npar,"np")) return NULL;
  if (ic_npar!=NP) {
    COMMENT(0,"wrong number of parameters in %s: %d but this model requires %d\n",ic_file,ic_npar,NP);
    return NULL;
  }
  for (i=0;i<NP;i++) if (0==next_double(fp,ic_file,&(kinparini[i]),kinparname[i])) return NULL;

  if (0==next_int(fp,ic_file,&ic_nv,"nv")) return NULL;
  if (ic_nv!=NV) {
    COMMENT(0,"wrong number of variables in %s: %d but this model requires %d\n",ic_file,ic_nv,NV);
    return NULL;
  }
  for (i=0;i<NV;i++) if (0==next_double(fp,ic_file,&(diffini[i]),diffname[i])) return NULL;
  if (0==next_int (fp,ic_file,&ic_nt ,"nt")) return NULL;
  if (0==next_int (fp,ic_file,&ic_nr ,"nr")) return NULL;

  s = sol_alloc (NV, ic_nt, ic_nr);

  fgets(buf,BUFLEN,fp);
  switch (buf[0]) {
  case 'A': case 'a': /* ASCII data */
    binary_read=0;
    #define aread(var) if (1!=fscanf(fp,"%lg ",&(var))) { \
	COMMENT(0,"could not ascii read %s from %s\n",#var,ic_file); \
      return NULL; \
    }
    aread (s->omega);
    for (i=0; i<s->nv; i++) aread (s->u0[i]);	/* nv components at the origin */
    for (i=0; i<s->nr; i++) {			/* nr circles */ 
      aread (s->circles[i].r);			/* circle radius */
      for (j=0; j<s->nt; j++)			/* nt points on circle */
	for (k=0; k<s->nv; k++)		/* nv components at each point */
	  aread (s->circles[i].uu[j][k]); 
    }
    #undef aread
    fclose (fp);
    break;

  case 'B': case 'b': /* Binary data */
    binary_read=1;
    #define bread(var,num) if (num!=fread(&(var),sizeof(double),num,fp)) { \
      COMMENT(0,"could not binary read %s x %d from %s\n",#var,num,ic_file); \
      return NULL; \
    }
    bread (s->omega,1);
    bread(s->u0[0],s->nv);			/* nv components at the origin */
    for (i=0; i<s->nr; i++) {			/* nr circles */ 
      bread(s->circles[i].r,1);			/* circle radius */
      for (j=0; j<s->nt; j++)			/* nt points on circle */
	bread(s->circles[i].uu[j][0],s->nv);	/* nv components at each point */
    }
    #undef bread
    fclose (fp);
    break;
    
  default:
    COMMENT(0,"\n %s exists but not recognized as either Binary or Ascii \n",ic_file); 
    return NULL;
  } /* switch */

  /* Check that the r-grid in the solution just read is monotonic */
  rprev=0.0;
  for (i=0; i<s->nr; i++) {
    rnext=s->circles[i].r;
    if (rnext<=rprev) {
      COMMENT(0,"non-monotonic rgrid in %s: r[%d]=%g >= r[%d]=%g\n", ic_file, i-1, rprev, i, rnext);
      return NULL;
    }
    rprev=rnext;
  }

  sol_complete(s);
  Rini=s->rp;
  /* upinini=s->circles[ipin].uu[jpin][kpin]; - can't be done here as the grid may change afterwards  */

  COMMENT(2,"nv=%d, nt=%d, nr=%d, ntot=%d, rm=%g, rp=%g, omega=%g\n",
	     s->nv, s->nt, s->nr, s->ntot, s->rm, s->rp, s->omega);
  return s;
}
/* ========================================================================= */

/* Write given solution s in that same format as it is read */
int sol_write (Sol *s,char *fc_file) {
  FILE *fp;
  int i,j,k;

  COMMENT(5,"writing real solution to %s\n",fc_file);
  if((fp=outfile(fc_file,"w"))==NULL) {
    COMMENT(0,"Cannot open final approximation file for writing: %s \n",fc_file);
    return 0;
  }
  fprintf(fp,"%s\n",model_name);
  fprintf(fp,INTFMT "\t\t%s\n",NP,"np");
  for (i=0;i<NP;i++) fprintf(fp,DBLFMT "\t\t%s\n", kinpar[i],kinparname[i]);
  fprintf(fp,INTFMT "\t\t%s\n",NV,"nv");
  for (i=0;i<NV;i++) fprintf(fp,DBLFMT "\t\t%s\n", diffusion[i],diffname[i]);
  fprintf(fp,INTFMT "\t\t%s\n",s->nt,"nt");
  fprintf(fp,INTFMT "\t\t%s\n",s->nr,"nr");
  if (binary_write) {
    fprintf(fp,"Binary values follow\n");
    #define bwrite(var,num) if (num!=fwrite(&(var),sizeof(double),num,fp)) { \
      if (verbose) COMMENT(0,"could not binary write %s x %d to %s\n",#var,num,fc_file); \
      return 0; \
    }
    bwrite (s->omega,1);
    bwrite (s->u0[0],s->nv);				/* nv components at the origin */
    for (i=0; i<s->nr; i++) {			/* nr circles */ 
      bwrite (s->circles[i].r,1);			/* circle radius */
      for (j=0; j<s->nt; j++)			/* nt points on circle */
	bwrite (s->circles[i].uu[j][0],s->nv);		/* nv components at each point */
    }
  } else {
    fprintf(fp,"ASCII values follow\n");
    #define awrite(var) fprintf(fp,DBLFMT" ",(var));
    awrite (s->omega);
    for (i=0; i<s->nv; i++) awrite (s->u0[i]);		/* nv components at the origin */
    for (i=0; i<s->nr; i++) {				/* nr circles */ 
      awrite (s->circles[i].r);				/* circle radius */
      for (j=0; j<s->nt; j++)				/* nt points on circle */
	for (k=0; k<s->nv; k++)				/* nv components at each point */
	  awrite (s->circles[i].uu[j][k]); 
    }
  }
  fclose (fp);
  return 1;
}
/* ========================================================================= */

/* export in "filename" the average (||^2) values of s over all angles */
int sol_export_r_avg (Sol *s, char *filename) {
  int i, j, k;
  FILE *fp;
  double S;

  if (!(fp = outfile (filename, "w"))) return 0;

  fprintf (fp, "%e", 0.0);
  for (k=0; k<s->nv; k++) fprintf (fp,"\t%e",sqr(s->u0[k]));
  fprintf (fp, "\n");

  for (i=0; i<s->nr;i++) {
    fprintf(fp,"%e",s->circles[i].r);
    for (k=0; k<s->nv; k++) {
      S=0;
      for (j=0; j<s->nt; j++) S+=sqr(s->circles[i].uu[j][k]);
      fprintf(fp,"\t%e",S/(s->nt)); 
    }
    fprintf(fp,"\n");
  }
  fclose (fp);
  return 1;
}
/* ========================================================================= */

int next_int(FILE *fp, char *filename, int *addr, char *varname) {
  if ((NULL==fgets(buf,BUFLEN,fp)) || (1!=sscanf(buf,"%d",addr))) {
    COMMENT(0,"cannot read int %s from file %s; skipping\n",varname,filename);
    return 0;
  }
  /* COMMENT(6,"%s: %s=%d\n",filename,varname,*addr); */
  return 1;
}
/* ========================================================================= */

int next_double(FILE *fp, char *filename, double *addr, char *varname) {
  if ((NULL==fgets(buf,BUFLEN,fp)) || (1!=sscanf(buf,"%lg",addr))) {
    COMMENT(0,"cannot read double %s from file %s; skipping\n",varname,filename);
    return 0;
  }
  /* COMMENT(6,stderr,"%s: %s=%g\n",filename,varname,*addr); */
  return 1;
}
/* ========================================================================= */

int next_four(FILE *fp, char *filename,
	      double *addr0, double *addr1, double *addr2, double *addr3, 
	      char *varnames) {
  if ((NULL==fgets(buf,BUFLEN,fp)) || 
      (4!=sscanf(buf,"%lg %lg %lg %lg",addr0,addr1,addr2,addr3))) {
    COMMENT(0,"cannot read doubles %s from file %s; skipping\n",varnames,filename);
    return 0;
  }
  return 1;
}
/* ========================================================================= */

