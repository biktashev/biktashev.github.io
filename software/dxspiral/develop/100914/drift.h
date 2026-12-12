#ifndef __DRIFT_H__
#define __DRIFT_H__

#include "sol.h"
#include "csol.h"

/* Drift functions, first argument: Sol object with spiral */
/* then rotation and translation response functions. */

/* Resonant drift */
extern void drift_res (Sol *s, CSol *rf_rot, CSol *rf_trans);

/* Drift in inhomogeneities  */
extern void drift_inh (Sol *s, CSol *rf_rot, CSol *rf_trans, CSol *af_rotat, CSol *af_trans);

/* Drift due to electrophoresis */
extern void drift_adv (Sol *s, CSol *rf_rot, CSol *rf_trans, CSol *af_rotat, CSol *af_trans, int fac);


#endif // __DRIFT_H__
