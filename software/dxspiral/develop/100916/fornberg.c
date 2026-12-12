/* C-wrapper for Fornberg's weight1.f subroutine */

#include "fornberg.h"

extern int weights1_(double*, double*, int*, int*, double*);

void weights_wrapper(double xi, double *x, int length, int order, double *c) {
  int l, o;
  l = length-1;
  o = order -1;
  weights1_(&xi, x, &l, &o, c);
}

