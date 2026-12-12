/* Winfree's (1991) "Kinetics A" */

#ifndef __FHN_H__
#define __FHN_H__

#define FHN_NAME "FitzHugh-Nagumo"
#define FHN_NP (3)
#define FHN_NV (2)

double fhn_par[FHN_NP];
#define alpha  (fhn_par[0]) /* this was epsilon in Winfree's paper */
#define beta   (fhn_par[1])
#define gamma  (fhn_par[2])

EXTERN char *fhn_parname[FHN_NP];
EXTERN fun fhn_f[FHN_NV];
EXTERN fun fhn_fu[FHN_NV*FHN_NV];
EXTERN fun fhn_fp[FHN_NV*FHN_NP];

#endif /* __FHN_H__ */
