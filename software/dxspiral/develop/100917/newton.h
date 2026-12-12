/* Newton iteration for the nonlinear problem */

#ifndef __NEWTON_H__
#define __NEWTON_H__
#include "extern.h"

EXTERN double newton (Sol *s, double *bm, int istar, int jstar, int kstar, double ustar);

#endif /* __NEWTON_H__ */
