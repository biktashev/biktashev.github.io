#ifndef __ARNOLDI_H__
#define __ARNOLDI_H__

#include "sol.h"
#include "csol.h"


/* compute a few eigenvalues of a complex-valued matrix */
void arnoldi (Sol *s, int nev, int ncv, double kappa, CSol *rf, Complex16 *evalue);

/* original version */
void compute_spectrum_arpack_complex (Sol *s, int nev, int ncv, 
				      double kappa, CSol *rf, Complex16 *evalue);


#endif /* __ARNOLDI_H__ */
