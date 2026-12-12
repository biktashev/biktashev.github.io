/* Handle the kinetics model */

#ifndef __MODEL_H__
#define __MODEL_H__
#include "extern.h"

typedef double (*fun)(double *);
typedef struct {double min; double max;} range;

EXTERN char *model_name;
EXTERN int  NP;
EXTERN int  NV;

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
