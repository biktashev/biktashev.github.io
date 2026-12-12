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
