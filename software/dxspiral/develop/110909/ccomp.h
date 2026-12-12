/* ====================================================================== */
/* This file is part of DXSpiral, version 1.1 last updated Fri  9 Sep 2011 16:43:30 BST */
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
/* Computations involving complex solutions */

#ifndef __CCOMP_H__
#define __CCOMP_H__
#include "extern.h"

EXTERN void   comp_trans_gm           (Sol *s, CSol *c, int n); /* n=1 or -1 */
EXTERN void   comp_rot_gm             (Sol *s, CSol *c);
EXTERN double comp_cayley             (int n, Complex16 *x, Complex16 *y); /* computes such y that (L + I\xi) y = (L + I \eta) x */

#endif /* __CCOMP_H__ */

