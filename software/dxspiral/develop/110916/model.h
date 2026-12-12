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
/* Handle the kinetics model */

#ifndef __MODEL_H__
#define __MODEL_H__
#include "extern.h"

typedef double (*fun)(double *);
typedef struct {double min; double max;} range;

EXTERN char *model_name;

EXTERN double *kinpar;     /* [NP] */
EXTERN char   **kinparname;/* [NP] */

EXTERN double *diffusion;  /* [NV] */
EXTERN char   **diffname;  /* [NV] */

EXTERN fun *f;             /* [NV]    */
EXTERN fun *fu;            /* [NV*NV] */
EXTERN fun *fp;            /* [NV*NP] */

EXTERN int *color; /* [3] */
EXTERN range *limits; /* [NV] */

int select_model(char *name);
void free_model(void);

#include "fhn.h"
#include "bkl.h"

#endif /* __MODEL_H__ */
