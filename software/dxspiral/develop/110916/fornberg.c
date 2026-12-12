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
/* a C implementation of B. Fornberg's 'weight1.f' algorithm described in */
/* 'A Practical Guide to Pseudospectral Methods', CUP, New York, 1996     */


#include "fornberg.h"

void weights1(double xi, double *x, int length, int order, double *c) {
  double C1, C2, C3, C4, C5, MN;
  int i, j, k;
  #define C(i,j) (c[(i)+(length)*(j)])

  C1 = 1.0;
  C4 = x[0]-xi;
  c[0]=1.0;
  for (i=1; i<length*order; i++)
    c[i]=0.0;
  for (i=1; i<length; i++) {
    MN = order-1;
    if (i<MN) MN=i;
    C2 = 1.0;
    C5 = C4;
    C4 = x[i]-xi;
    for (j=0; j<i; j++) {
      C3 = x[i]-x[j];
      C2 = C2*C3;
      if (j==i-1) {
	for (k=MN; k>0; k--)
	  C(i,k) = C1*(k*C(i-1,k-1)-C5*C(i-1,k))/C2;
	C(i,0) = -C1*C5*C(i-1,0)/C2;
      }
      for (k=MN; k>0; k--) 
	C(j,k) = (C4*C(j,k)-k*C(j,k-1))/C3;
      C(j,0) = C4*C(j,0)/C3;
    }
    C1 = C2;
  }
}
