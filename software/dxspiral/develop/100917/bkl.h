/* Barkley's (1991) model */

#ifndef __BKL_H__
#define __BKL_H__

#define BKL_NAME "Barkley"
#define BKL_NP (3)
#define BKL_NV (2)

double bkl_par[BKL_NP];
#define apar  (bkl_par[0])
#define bpar  (bkl_par[1])
#define cpar  (bkl_par[2]) /* this was epsilon in Barkley's paper */

EXTERN char *bkl_parname[BKL_NP];
EXTERN fun bkl_f[BKL_NV];
EXTERN fun bkl_fu[BKL_NV*BKL_NV];
EXTERN fun bkl_fp[BKL_NV*BKL_NP];

#endif /* __BKL_H__ */
