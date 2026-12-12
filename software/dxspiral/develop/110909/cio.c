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
/* I/o routines involving complex solutions */

#include <stdarg.h>
#include <stdio.h>
#include <string.h>

#include "dx.h"
#include "model.h"
#include "myalloc.h"
#include "io.h"
#define OWN
#include "cio.h"

/* Same as sol_read, for complex solution. Each field component is now duplicated (re+im) */
CSol *csol_read (char *cs_file) {
  FILE *fp;
  CSol *c;
  int cs_npar, cs_nv, cs_nt, cs_nr;
  char *task_model_name;
  int i,j,k;
  double rnext, rprev;

  COMMENT(2,"reading complex solution from %s\n",cs_file);
  if((fp=fopen(cs_file,"r"))==NULL) {
    COMMENT(0,"Cannot open complex solution file: %s \n",cs_file);
    return NULL;
  }
  fgets(buf,BUFLEN,fp);
  strtok(buf,"\n");
  task_model_name=strdup(buf); 
  if (model_name==NULL || 0==strcmp(model_name,"")) {
    if (0==select_model(task_model_name)) return NULL;
  } else if (0!=strcmp(task_model_name,model_name)) {
    COMMENT(0,"wrong model name in %s: '%s' but the task file specified '%s'\n",
	    cs_file,task_model_name,model_name); 
    return NULL;
  }
  if (0==next_int(fp,cs_file,&cs_npar,"np")) return NULL;
  if (cs_npar!=NP) {
    COMMENT(0,"wrong number of parameters in %s: %d but this model requires %d\n",cs_file,cs_npar,NP);
    return NULL;
  }
  for (i=0;i<NP;i++) if (0==next_double(fp,cs_file,&(kinparini[i]),kinparname[i])) return NULL;

  if (0==next_int(fp,cs_file,&cs_nv,"nv")) return NULL;
  if (cs_nv!=NV) {
    COMMENT(0,"wrong number of variables in %s: %d but this model requires %d\n",cs_file,cs_nv,NV);
    return NULL;
  }
  for (i=0;i<NV;i++) if (0==next_double(fp,cs_file,&(diffini[i]),diffname[i])) return NULL;
  if (0==next_int (fp,cs_file,&cs_nt ,"nt")) return NULL;
  if (0==next_int (fp,cs_file,&cs_nr ,"nr")) return NULL;

  c = csol_alloc (NV, cs_nt, cs_nr);

  fgets(buf,BUFLEN,fp);
  switch (buf[0]) {
  case 'A': case 'a': /* ASCII data */
    binary_read=0;
    #define aread(var) if (1!=fscanf(fp,"%lg ",&(var))) { \
	COMMENT(0,"could not ascii read %s from %s\n",#var,cs_file); \
      return NULL; \
    }
    #define cread(var) if (2!=fscanf(fp,"%lg %lg ",&((var).re),&((var).im))) { \
	COMMENT(0,"could not ascii read 2x%s from %s\n",#var,cs_file); \
      return NULL; \
    }
    aread (c->omega);
    for (i=0; i<c->nv; i++) cread (c->c0[i]);	/* nv components at the origin */
    for (i=0; i<c->nr; i++) {			/* nr circles */ 
      aread (c->ccircles[i].r);			/* circle radius */
      for (j=0; j<c->nt; j++)			/* nt points on circle */
	for (k=0; k<c->nv; k++) 		/* nv components at each point */
	  cread (c->ccircles[i].cc[j][k]); 
    }
    #undef cread
    #undef aread
    fclose (fp);
    break;

  case 'B': case 'b': /* Binary data */
    binary_read=1;
    #define bread(var,num) if (num!=fread(&(var),sizeof(double),num,fp)) { \
      COMMENT(0,"could not binary read %s x %d from %s\n",#var,num,cs_file); \
      return NULL; \
    }
    #define cread(var,num) if (2*num!=fread(&(var),sizeof(double),2*num,fp)) {	\
      COMMENT(0,"could not binary read %s x 2x%d from %s\n",#var,num,cs_file); \
      return NULL;								\
    }
    bread (c->omega,1);
    cread(c->c0[0],c->nv);			/* nv components at the origin */
    for (i=0; i<c->nr; i++) {			/* nr circles */ 
      bread(c->ccircles[i].r,1);		/* circle radius */
      for (j=0; j<c->nt; j++)			/* nt points on circle */
	cread(c->ccircles[i].cc[j][0],c->nv);	/* nv components at each point */
    }
    #undef cread
    #undef bread
    fclose (fp);
    break;
    
  default:
    COMMENT(0,"\n %s exists but not recognized as either Binary or Ascii \n",cs_file); 
    return NULL;
  } /* switch */

  /* Check that the r-grid in the solution just read is monotonic */
  rprev=0.0;
  for (i=0; i<c->nr; i++) {
    rnext=c->ccircles[i].r;
    if (rnext<=rprev) {
      for (j=0;j<c->nr;j++) COMMENT(0,"i=%d r=%g\n",j,c->ccircles[j].r);
      COMMENT(0,"non-monotonic rgrid in %s: r[%d]=%g >= r[%d]=%g\n", cs_file, i-1, rprev, i, rnext);
      return NULL;
    }
    rprev=rnext;
  }

  csol_complete(c);
  COMMENT(2,"nv=%d, nt=%d, nr=%d, ntot=%d, rm=%g, rp=%g, omega=%g\n",
	     c->nv, c->nt, c->nr, c->ntot, c->rm, c->rp, c->omega);
  return c;
}
/* ========================================================================= */

/* Same as sol_write, for complex solution. Each field component is now duplicated (re+im) */
int csol_write (CSol *c,char *fc_file) {
  FILE *fp;
  int i,j,k;

  COMMENT(2,"writing complex solution to %s\n",fc_file);
  if((fp=outfile(fc_file,"w"))==NULL) {
    COMMENT(0,"Cannot open final approximation file for writing: %s \n",fc_file);
    return 0;
  }
  fprintf(fp,"%s\n",model_name);
  fprintf(fp,INTFMT "\t\t%s\n",NP,"np");
  for (i=0;i<NP;i++) fprintf(fp,DBLFMT "\t\t%s\n", kinpar[i],kinparname[i]);
  fprintf(fp,INTFMT "\t\t%s\n",NV,"nv");
  for (i=0;i<NV;i++) fprintf(fp,DBLFMT "\t\t%s\n", diffusion[i],diffname[i]);
  fprintf(fp,INTFMT "\t\t%s\n",c->nt,"nt");
  fprintf(fp,INTFMT "\t\t%s\n",c->nr,"nr");
  if (binary_write) {
    fprintf(fp,"Binary values follow\n");
    #define bwrite(var,num) if (num!=fwrite(&(var),sizeof(double),num,fp)) {	\
      if (verbose) COMMENT(0,"could not binary write %s x %d to %s\n",#var,num,fc_file); \
      return 0;								\
    }
    #define cwrite(var,num) if (2*num!=fwrite(&(var),sizeof(double),2*num,fp)) {	\
	if (verbose) COMMENT(0,"could not binary write %s x 2x%d to %s\n",#var,num,fc_file); \
      return 0;								\
    }
    bwrite (c->omega,1);
    cwrite (c->c0[0],c->nv);				/* nov components at the origin */
    for (i=0; i<c->nr; i++) {				/* nr circles */ 
      bwrite (c->ccircles[i].r,1);			/* circle radius */
      for (j=0; j<c->nt; j++)				/* nt points on circle */
	cwrite (c->ccircles[i].cc[j][0],c->nv);		/* nov components at each point */
    }
    #undef cwrite
    #undef bwrite
  } else {
    fprintf(fp,"ASCII values follow\n");
    #define awrite(var) fprintf(fp,DBLFMT" ",(var));
    #define cwrite(var) fprintf(fp,DBLFMT" "DBLFMT" ",(var).re,(var).im);
    awrite (c->omega);
    for (i=0; i<c->nv; i++) cwrite (c->c0[i]);		/* nv components at the origin */
    for (i=0; i<c->nr; i++) {				/* nr circles */ 
      awrite (c->ccircles[i].r);			/* circle radius */
      for (j=0; j<c->nt; j++)				/* nt points on circle */
	for (k=0; k<c->nv; k++)				/* nv components at each point */
	  cwrite (c->ccircles[i].cc[j][k]); 
    }
    #undef cwrite
    #undef awrite
  }
  fclose (fp);
  return 1;
}
/* ========================================================================= */

/* export in "filename" the average (mod^2) values of cs over all angles */
/* useful to check radial decay of cs */
int csol_export_r_avg (CSol *cs, char *filename) {
  int i, j, k;
  FILE *fp;
  double S;

  if (!(fp = outfile (filename, "w"))) return 0;

  fprintf (fp, "%e", 0.0);
  for (k=0; k<cs->nv; k++) fprintf (fp,"\t%e",c16_mod2(&(cs->c0[k])));
  fprintf (fp, "\n");

  for (i=0; i<cs->nr;i++) {
    fprintf(fp,"%e",cs->ccircles[i].r);
    for (k=0; k<cs->nv; k++) {
      S=0;
      for (j=0; j<cs->nt; j++) S+=c16_mod2(&(cs->ccircles[i].cc[j][k]));
      fprintf(fp,"\t%e",S/(cs->nt)); 
    }
    fprintf(fp,"\n");
  }
  fclose (fp);
  return 1;
}
/* ========================================================================= */
