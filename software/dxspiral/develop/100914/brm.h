/* Beeler-Reuter (1977) model, with m-gate adiabatically eliminated */

#define BRM_NAME "Beeler-Reuter-M"
#define BRM_NP (5)
#define BRM_NV (7)

double brm_par[BRM_NP];
#define gna   (brm_par[0])
#define gnac  (brm_par[1])
#define ena   (brm_par[2])
#define gs    (brm_par[3])
#define gk1   (brm_par[4])

EXTERN char *brm_parname[BRM_NP];
EXTERN fun brm_f[BRM_NV];
EXTERN fun brm_fu[BRM_NV*BRM_NV];
EXTERN fun brm_fp[BRM_NV*BRM_NP];
