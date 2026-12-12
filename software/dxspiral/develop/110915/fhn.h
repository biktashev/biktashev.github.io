/* ====================================================================== */
/* This file is part of DXSpiral, version 1.1 last updated Thu 15 Sep 2011 21:16:24 BST */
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
