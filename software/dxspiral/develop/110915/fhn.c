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

/* three parameter names */
char *fhn_parname[FHN_NP]={
  "alpha", /* this was epsilon in Winfree's paper */
  "beta",
  "gamma"
};

#define u (U[0])
#define v (U[1])

static int fhn_color[3]={0,1,1};
static range fhn_limits[FHN_NV]={ 
  {-2,2},
  {-0.6667,0.6667}
};

/* two nonlinear kinetics */
double fhn_du    (double *U) {return (u - u*u*u/3.0 - v)/alpha;}
double fhn_dv    (double *U) {return alpha*(u - gamma*v + beta);}
fun fhn_f[FHN_NV] = {fhn_du, fhn_dv};

/* four Jacobi matrix elements */
double fhn_duu   (double *U) {return (1.0 - u*u)/alpha;}
double fhn_duv   (double *U) {return -1.0/alpha;}
double fhn_dvu   (double *U) {return alpha;}
double fhn_dvv   (double *U) {return -alpha*gamma;}
fun fhn_fu[FHN_NV*FHN_NV] = {fhn_duu, fhn_duv,  fhn_dvu, fhn_dvv};

/* Six parameter derivatives */
double fhn_dualp (double *U) {return -(u - u*u*u/3.0 - v)/(alpha*alpha);}
double fhn_dubet (double *U) {return 0;}
double fhn_dugam (double *U) {return 0;}
double fhn_dvalp (double *U) {return (u + beta - gamma*v);}
double fhn_dvbet (double *U) {return alpha;}
double fhn_dvgam (double *U) {return -alpha*v;}
fun fhn_fp[FHN_NV*FHN_NP] = {fhn_dualp, fhn_dubet, fhn_dugam, fhn_dvalp, fhn_dvbet, fhn_dvgam};
