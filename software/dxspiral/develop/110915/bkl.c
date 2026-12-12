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
/* Barkley's (1991) model */

/* three parameter names */
char *bkl_parname[BKL_NP]={
  "a", 
  "b",
  "c"  /* this was epsilon in Winfree's paper */
};

/* two dynamic variables */
#define u (U[0])
#define v (U[1])

/* always three colours */
static int bkl_color[3]={0,1,1};

/* visualization ranges of two dynamic variables */
static range bkl_limits[BKL_NV]={ 
  {0,1},
  {0,0.7}
};

#define uth ((v+bpar)/apar) 

/* two nonlinear kinetics */
double bkl_du  (double *U) {return u*(1.0-u)*(u-uth)/cpar;}
double bkl_dv  (double *U) {return u-v;}
fun bkl_f[BKL_NV] = {bkl_du, bkl_dv};

/* four Jacobi matrix elements */
double bkl_duu (double *U) {return (u*(2.0-3.0*u) + (2.0*u-1.0)*uth)/cpar;}
double bkl_duv (double *U) {return u*(u-1.0)/(apar*cpar);}
double bkl_dvu (double *U) {return 1.0;}
double bkl_dvv (double *U) {return -1.0;}
fun bkl_fu[BKL_NV*BKL_NV] = {bkl_duu, bkl_duv,  bkl_dvu, bkl_dvv};

/* six parameter derivatives */
double bkl_dua (double *U) {return u*(1.0-u)*(v+bpar)/(cpar*apar*apar);}
double bkl_dub (double *U) {return -u*(1.0-u)/(cpar*apar);}
double bkl_duc (double *U) {return -u*(1.0-u)*(u-(v+bpar)/apar)/(cpar*cpar);}
double bkl_dva (double *U) {return 0;}
double bkl_dvb (double *U) {return 0;}
double bkl_dvc (double *U) {return 0;}
fun bkl_fp[BKL_NV*BKL_NP] = {bkl_dua, bkl_dub, bkl_duc, bkl_dva, bkl_dvb, bkl_dvc};
