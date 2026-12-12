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
/* Handle the kinetics model */

#include <math.h>
#include <string.h>
#include "dx.h"
#include "myalloc.h"
#include "io.h"
#define OWN
#include "model.h"

#include "fhn.c"
#include "bkl.c"

int select_model(char *name) {
  int i;

  /* Recognize the model by name and set various pointers correspondingly */
  if (0==strcasecmp(name,"FitzHugh-Nagumo") || 0==strcasecmp(name,"FHN")) {
    model_name= FHN_NAME;
    NP        = FHN_NP;
    NV        = FHN_NV;
    kinpar    = fhn_par;
    kinparname= fhn_parname;
    f         = fhn_f; 
    fu        = fhn_fu;
    fp        = fhn_fp;
    color     = fhn_color;
    limits    = fhn_limits;
  } else 
  if (0==strcasecmp(name,"Barkley") || 0==strcasecmp(name,"bkl")) {
    model_name= BKL_NAME;
    NP        = BKL_NP;
    NV        = BKL_NV;
    kinpar    = bkl_par;
    kinparname= bkl_parname;
    f         = bkl_f; 
    fu        = bkl_fu;
    fp        = bkl_fp;
    color     = bkl_color;
    limits    = bkl_limits;
  } else 
  {
    COMMENT(0,"model %s is unknown\n",strdup(name));
    return 0;
  }

  /* Allocate model-dependent arrays */
  kinparini=(double *)CALLOC(NP,sizeof(double));
  kinparfin=(double *)CALLOC(NP,sizeof(double));
  diffusion=(double *)CALLOC(NV,sizeof(double));
  diffini  =(double *)CALLOC(NV,sizeof(double));
  difffin  =(double *)CALLOC(NV,sizeof(double));
  diffname=(char **)CALLOC(NV,sizeof(char *));
  for (i=0;i<NV;i++) {
    sprintf(buf,"D%d",i+1);
    diffname[i]=strdup(buf);
  }
  contpar=(double **)CALLOC(NC,sizeof(double *));
  contini=(double **)CALLOC(NC,sizeof(double *));
  contfin=(double **)CALLOC(NC,sizeof(double *));

  /* Set up pointers to continuable parametrs */
  for (i=0;i<NP;i++) {
    contpar[i]=&(kinpar[i]);
    contini[i]=&(kinparini[i]);
    contfin[i]=&(kinparfin[i]);
  }
  for (i=0;i<NV;i++) {
    contpar[NP+i]=&(diffusion[i]);
    contini[NP+i]=&(diffini[i]);
    contfin[NP+i]=&(difffin[i]);
  }
  contpar[NP+NV]=&(R);
  contini[NP+NV]=&(Rini);
  contfin[NP+NV]=&(Rfin);
  contpar[NP+NV+1]=&(upin);
  contini[NP+NV+1]=&(upinini);
  contfin[NP+NV+1]=&(upinfin);

  COMMENT(1,"selected model: %s\n",model_name);
  return 1;
}

/* Free up the memory allocated by select_model */
void free_model(void) {
  int i;

  free(kinparini);
  free(kinparfin);
  free(diffusion);
  free(diffini);
  free(difffin);
  for (i=0;i<NV;i++) free(diffname[i]);
  free(diffname);
  free(contpar);
  free(contini);
  free(contfin);

  return;
}
