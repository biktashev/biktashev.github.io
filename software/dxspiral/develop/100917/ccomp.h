/* Computations involving complex solutions */

#ifndef __CCOMP_H__
#define __CCOMP_H__
#include "extern.h"

EXTERN void   comp_trans_gm           (Sol *s, CSol *c, int n); /* n=1 or -1 */
EXTERN void   comp_rot_gm             (Sol *s, CSol *c);
EXTERN double comp_cayley             (int n, Complex16 *x, Complex16 *y); /* computes such y that (L + I\xi) y = (L + I \eta) x */

#endif /* __CCOMP_H__ */

