/* Beeler-Reuter (1977) model, with m-gate adiabatically eliminated */

/* five parameter names */
char *brm_parname[BRM_NP]={
  "gna", 
  "gnac",
  "ena",
  "gs",
  "gk1",
};

#define V  (U[0])
#define x1 (U[1])
#define h  (U[2])
#define j  (U[3])
#define d  (U[4])
#define fgate (U[5])
#define ca (U[6])

static int brm_color[3]={0,5,2};

static range brm_limits[BRM_NV]={ 
  {-80,20},	/* V */
  {0.05,0.25},	/* x1 */
  {0,0.7},	/* h */
  {0,0.7},	/* j */
  {0,1},	/* d */
  {0.4,1},	/* f */
  {1e-7,3.2e-6}	/* ca */
};

/* Alphas and betas */
#define ax1() (0.0005*exp(0.083*((V)+50))/(exp(0.057*((V)+50))+1.0))
#define bx1() (0.0013*exp(-0.06*((V)+20))/(exp(-0.04*((V)+20))+1.0))
#define am()  (-((V)+47)/(exp(-0.1*((V)+47))-1.0))
#define bm()  (40*exp(-0.056*((V)+72)))
#define ah()  (0.126*exp(-0.25*((V)+77)))
#define bh()  (1.7/(exp(-0.082*((V)+22.5))+1.0))
#define aj()  (0.055*exp(-0.25*((V)+78))/(exp(-0.2*((V)+78))+1.0))
#define bj()  (0.3/(exp(-0.1*((V)+32))+1.0))
#define ad()  (0.095*exp(-0.01*((V)-5))/(exp(-0.072*((V)-5))+1.0))
#define bd()  (0.07*exp(-0.017*((V)+44))/(exp(0.05*((V)+44))+1.0))
#define af()  (0.012*exp(-0.008*((V)+28))/(exp(0.15*((V)+28))+1.0))
#define bf()  (0.0065*exp(-0.02*((V)+30))/(exp(-0.2*((V)+30))+1.0))

/* their derivatives */

#define ax1V() (0.415e-4*exp(0.83e-1*V+0.4150e1)/(exp(0.57e-1*V+0.2850e1)\
  +0.10e1)-0.285e-4*exp(0.83e-1*V+0.4150e1)/sq(exp(0.57e-1*V+0.2850e1)\
  +0.10e1)*exp(0.57e-1*V+0.2850e1))
#define bx1V() (-0.78e-4*exp(-0.6e-1*V-0.120e1)/(exp(-0.4e-1*V-0.80e0)\
  +0.10e1)+0.52e-4*exp(-0.6e-1*V-0.120e1)/sq(exp(-0.4e-1*V-0.80e0)\
  +0.10e1)*exp(-0.4e-1*V-0.80e0))
#define amV()  (-0.1e1/(exp(-0.1e0*V-0.47e1)-0.10e1)-0.1e0*(V+0.47e2)\
  /sq(exp(-0.1e0*V-0.47e1)-0.10e1)*exp(-0.1e0*V-0.47e1))
#define bmV()  (-0.2240e1*exp(-0.56e-1*V-0.4032e1))
#define ahV()  (-0.3150e-1*exp(-0.25e0*V-0.1925e2))
#define bhV()  (0.1394e0/sq(exp(-0.82e-1*V-0.18450e1)+0.10e1)\
  *exp(-0.82e-1*V-0.18450e1))
#define ajV()  (-0.1375e-1*exp(-0.25e0*V-0.1950e2)/(exp(-0.2e0*V-0.156e2)\
  +0.10e1)+0.110e-1*exp(-0.25e0*V-0.1950e2)/sq(exp(-0.2e0*V-0.156e2)+0.10e1)\
  *exp(-0.2e0*V-0.156e2))
#define bjV()  (0.3e-1/sq(exp(-0.1e0 * V - 0.32e1) + 0.10e1)*exp(-0.1e0*V-0.32e1))
#define adV()  (-0.95e-3*exp(-0.1e-1*V+0.5e-1)/(exp(-0.72e-1*V+0.360e0)+0.10e1)\
  +0.6840e-2*exp(-0.1e-1*V+0.5e-1)/sq(exp(-0.72e-1*V+0.360e0)+0.10e1)\
  *exp(-0.72e-1*V+0.360e0))
#define bdV()  (-0.119e-2*exp(-0.17e-1*V-0.748e0)/(exp(0.5e-1*V+0.220e1)+0.10e1)\
  -0.35e-2*exp(-0.17e-1*V-0.748e0)/sq(exp(0.5e-1*V+0.220e1)+0.10e1)\
  *exp(0.5e-1*V+0.220e1))
#define afV()  (-0.96e-4*exp(-0.8e-2*V-0.224e0)/(exp(0.15e0*V+0.420e1)+0.10e1)\
  -0.180e-2*exp(-0.8e-2*V-0.224e0)/sq(exp(0.15e0*V+0.420e1)+0.10e1)\
  *exp(0.15e0*V+0.420e1))
#define bfV()  (-0.130e-3*exp(-0.2e-1*V-0.60e0)/(exp(-0.2e0*V-0.60e1)+0.10e1)\
  +0.130e-2*exp(-0.2e-1*V-0.60e0)/sq(exp(-0.2e0*V-0.60e1)+0.10e1)\
  *exp(-0.2e0*V-0.60e1))

/* The eiminated gate */
double mbar3(double *U) {
  double alp=am();
  double bet=bm();
  double m=alp/(alp+bet);
  return m*m*m;
}
/* its derivative */
double mbar3V(double *U) {
  double alp=am();
  double bet=bm();
  double alp1=amV();
  double bet1=bmV();
  double m=alp/(alp+bet);
  double mV=(bet*alp1-alp*bet1)/sq(alp+bet);
  return 3*m*m*mV;
}

/* Ca++ reversal potential */
#define es()  (-82.3-13.0287*log(ca))

/* its derivative */
#define esc()  (-13.0287/ca)

/* Currents */
#define ik1b()   ((V==-23.0)?(2.8178):( \
  0.35*(4.0*(exp(0.04*(V+85.0))-1.0) / (exp(0.08*(V+53.0))+exp(0.04*(V+53.0))) \
  +0.2*(V+23.0)/(1.0-exp(-0.04*(V+23.0)))) \
  ))
#define ik1()   (gk1*ik1b())
#define gix1()  (0.8*(exp(0.04*(V+77))-1.0)/exp(0.04*(V+35.0)))
/* #define gix1()  (4.292444777-0.1972775711*exp(-0.04*V)) */
#define ix1()   (gix1()*x1)
#define ina()   ((gna*mbar3(U)*h*j+gnac)*(V-ena))
#define is()    (gs*d*fgate*(V-es()))

/* their derivatives */
#define ik1V() (gk1*((V==-23.0)?(0.6074743302e-2): (	    \
  0.056*exp(0.04*V+3.4)/(exp(0.08*V+4.24)+exp(0.04*V+2.12)) \
  -1.4*(exp(0.04*V+3.4)-1.0)*(0.08*exp(0.08*V+4.24)+0.04*exp(0.04*V+2.12)) \
    /sq(exp(0.08*V+4.24)+exp(0.04*V+2.12)) \
  +0.07/(1.0-exp(-0.04*V-0.92)) \
  -0.0028*(V+23.0)*exp(-0.04*V-0.92)/sq(1.0-exp(-0.04*V-0.92)) \
  )))
#define gix1V() (0.7891102844e-2*exp(-0.04*V))
#define ix1V()  (gix1V()*x1)
#define inaV()  ((gna*mbar3(U)*h*j+gnac) + gna*mbar3V(U)*h*j*(V-ena))
#define isV()   (gs*d*fgate)


/* seven nonlinear kinetics */
double brm_dV  (double *U) {return -(ik1()+ix1()+ina()+is());}
double brm_dx1 (double *U) {return ax1()*(1.0-x1)-bx1()*x1;}
double brm_dh  (double *U) {return ah()*(1.0-h)-bh()*h;}
double brm_dj  (double *U) {return aj()*(1.0-j)-bj()*j;}
double brm_dd  (double *U) {return ad()*(1.0-d)-bd()*d;}
double brm_df  (double *U) {return af()*(1.0-fgate)-bf()*fgate;}
double brm_dca (double *U) {return -(1.0e-7)*is()+0.07*((1.0e-7)-ca);}

fun brm_f[BRM_NV] = {
  brm_dV,
  brm_dx1,
  brm_dh,
  brm_dj,
  brm_dd,
  brm_df,
  brm_dca 
};

/* forty nine Jacobi matrix elements */
/* double brm_dV  (double *U) {return -(ik1()+ix1()+ina()+is());} */
double brm_dVV (double *U) {return -(ik1V()+ix1V()+inaV()+isV());}
double brm_dVx (double *U) {return -gix1();}
double brm_dVh (double *U) {return -((gna*mbar3(U)*j)*(V-ena));}
double brm_dVj (double *U) {return -((gna*mbar3(U)*h)*(V-ena));}
double brm_dVd (double *U) {return -(gs*fgate*(V-es()));}
double brm_dVf (double *U) {return -(gs*d*(V-es()));}
double brm_dVc (double *U) {return gs*d*fgate*esc();}

/* double brm_dx1 (double *U) {return ax1()*(1.0-x1)-bx1()*x1;} */
double brm_dxV (double *U) {return ax1V()*(1.0-x1)-bx1V()*x1;}
double brm_dxx (double *U) {return -(ax1()+bx1());}
double brm_dxh (double *U) {return 0;}
double brm_dxj (double *U) {return 0;}
double brm_dxd (double *U) {return 0;}
double brm_dxf (double *U) {return 0;}
double brm_dxc (double *U) {return 0;}

/* double brm_dh  (double *U) {return ah()*(1.0-h)-bh()*h;} */
double brm_dhV  (double *U) {return ahV()*(1.0-h)-bhV()*h;}
double brm_dhx  (double *U) {return 0;}
double brm_dhh  (double *U) {return -(ah()+bh());}
double brm_dhj  (double *U) {return 0;}
double brm_dhd  (double *U) {return 0;}
double brm_dhf  (double *U) {return 0;}
double brm_dhc  (double *U) {return 0;}

/* double brm_dj  (double *U) {return aj()*(1.0-j)-bj()*j;} */
double brm_djV  (double *U) {return ajV()*(1.0-j)-bjV()*j;}
double brm_djx  (double *U) {return 0;}
double brm_djh  (double *U) {return 0;}
double brm_djj  (double *U) {return -(aj()+bj());}
double brm_djd  (double *U) {return 0;}
double brm_djf  (double *U) {return 0;}
double brm_djc  (double *U) {return 0;}

/* double brm_dd  (double *U) {return ad()*(1.0-d)-bd()*d;} */
double brm_ddV  (double *U) {return adV()*(1.0-d)-bdV()*d;}
double brm_ddx  (double *U) {return 0;}
double brm_ddh  (double *U) {return 0;}
double brm_ddj  (double *U) {return 0;}
double brm_ddd  (double *U) {return -(ad()+bd());}
double brm_ddf  (double *U) {return 0;}
double brm_ddc  (double *U) {return 0;}

/* double brm_df  (double *U) {return af()*(1.0-fgate)-bf()*fgate;} */
double brm_dfV  (double *U) {return afV()*(1.0-fgate)-bfV()*fgate;}
double brm_dfx  (double *U) {return 0;}
double brm_dfh  (double *U) {return 0;}
double brm_dfj  (double *U) {return 0;}
double brm_dfd  (double *U) {return 0;}
double brm_dff  (double *U) {return -(af()+bf());}
double brm_dfc  (double *U) {return 0;}

/* #define is()    (gs*d*fgate*(V-es())) */
/* double brm_dca (double *U) {return -(1.0e-7)*is()+0.07*((1.0e-7)-ca);} */
/* double brm_dca (double *U) {return -(1.0e-7)*(gs*d*fgate*(V-es()))+0.07*((1.0e-7)-ca);} */
double brm_dcV  (double *U) {return -(1.0e-7)*(gs*d*fgate);}
double brm_dcx  (double *U) {return 0;}
double brm_dch  (double *U) {return 0;}
double brm_dcj  (double *U) {return 0;}
double brm_dcd  (double *U) {return -(1.0e-7)*(gs*fgate*(V-es()));}
double brm_dcf  (double *U) {return -(1.0e-7)*(gs*d*(V-es()));}
double brm_dcc  (double *U) {return (1.0e-7)*(gs*d*fgate*esc())-0.07;}

/* #define V  (U[0]) */
/* #define x1 (U[1]) */
/* #define h  (U[2]) */
/* #define j  (U[3]) */
/* #define d  (U[4]) */
/* #define fgate (U[5]) */
/* #define ca (U[6]) */

fun brm_fu[BRM_NV*BRM_NV] = {
  brm_dVV, brm_dVx, brm_dVh, brm_dVj, brm_dVd, brm_dVf, brm_dVc, 
  brm_dxV, brm_dxx, brm_dxh, brm_dxj, brm_dxd, brm_dxf, brm_dxc, 
  brm_dhV, brm_dhx, brm_dhh, brm_dhj, brm_dhd, brm_dhf, brm_dhc, 
  brm_djV, brm_djx, brm_djh, brm_djj, brm_djd, brm_djf, brm_djc, 
  brm_ddV, brm_ddx, brm_ddh, brm_ddj, brm_ddd, brm_ddf, brm_ddc, 
  brm_dfV, brm_dfx, brm_dfh, brm_dfj, brm_dfd, brm_dff, brm_dfc, 
  brm_dcV, brm_dcx, brm_dch, brm_dcj, brm_dcd, brm_dcf, brm_dcc
};

/* Thirty five parameter derivatives - mostly stubs for now */

/* double brm_dV  (double *U) {return -(ik1()+ix1()+ina()+is());} */
/* #define ina()   ((gna*mbar3(U)*h*j+gnac)*(V-ena)) */
/* #define is()    (gs*d*fgate*(V-es())) */

double brm_dV_gna  (double *U) {return (-mbar3(U)*h*j*(V-ena));}
double brm_dV_gnac (double *U) {return (-(V-ena));}
double brm_dV_ena  (double *U) {return (+(gna*mbar3(U)*h*j+gnac));}
double brm_dV_gs   (double *U) {return (-d*fgate*(V-es()));}
double brm_dV_gk1  (double *U) {return (-ik1b());}

/* double brm_dx1 (double *U) {return ax1()*(1.0-x1)-bx1()*x1;} */
double brm_dx_gna  (double *U) {return 0;}
double brm_dx_gnac (double *U) {return 0;}
double brm_dx_ena  (double *U) {return 0;}
double brm_dx_gs   (double *U) {return 0;}
double brm_dx_gk1  (double *U) {return 0;}

/* double brm_dh  (double *U) {return ah()*(1.0-h)-bh()*h;} */
double brm_dh_gna  (double *U) {return 0;}
double brm_dh_gnac (double *U) {return 0;}
double brm_dh_ena  (double *U) {return 0;}
double brm_dh_gs   (double *U) {return 0;}
double brm_dh_gk1  (double *U) {return 0;}

/* double brm_dj  (double *U) {return aj()*(1.0-j)-bj()*j;} */
double brm_dj_gna  (double *U) {return 0;}
double brm_dj_gnac (double *U) {return 0;}
double brm_dj_ena  (double *U) {return 0;}
double brm_dj_gs   (double *U) {return 0;}
double brm_dj_gk1  (double *U) {return 0;}

/* double brm_dd  (double *U) {return ad()*(1.0-d)-bd()*d;} */
double brm_dd_gna  (double *U) {return 0;}
double brm_dd_gnac (double *U) {return 0;}
double brm_dd_ena  (double *U) {return 0;}
double brm_dd_gs   (double *U) {return 0;}
double brm_dd_gk1  (double *U) {return 0;}

/* double brm_df  (double *U) {return af()*(1.0-fgate)-bf()*fgate;} */
double brm_df_gna  (double *U) {return 0;}
double brm_df_gnac (double *U) {return 0;}
double brm_df_ena  (double *U) {return 0;}
double brm_df_gs   (double *U) {return 0;}
double brm_df_gk1  (double *U) {return 0;}

/* double brm_dca (double *U) {return -(1.0e-7)*is()+0.07*((1.0e-7)-ca);} */
/* #define is()    (gs*d*fgate*(V-es())) */
/* #define es()  (-82.3-13.0287*log(ca)) */
double brm_dc_gna  (double *U) {return 0;}
double brm_dc_gnac (double *U) {return 0;}
double brm_dc_ena  (double *U) {return 0;}
double brm_dc_gs   (double *U) {return -(1.0e-7)*d*fgate*(V-es());}
double brm_dc_gk1  (double *U) {return 0;}


fun brm_fp[BRM_NV*BRM_NP] = {
  brm_dV_gna, brm_dV_gnac, brm_dV_ena, brm_dV_gs, brm_dV_gk1, 
  brm_dx_gna, brm_dx_gnac, brm_dx_ena, brm_dx_gs, brm_dx_gk1, 
  brm_dh_gna, brm_dh_gnac, brm_dh_ena, brm_dh_gs, brm_dh_gk1, 
  brm_dj_gna, brm_dj_gnac, brm_dj_ena, brm_dj_gs, brm_dj_gk1, 
  brm_dd_gna, brm_dd_gnac, brm_dd_ena, brm_dd_gs, brm_dd_gk1, 
  brm_df_gna, brm_df_gnac, brm_df_ena, brm_df_gs, brm_df_gk1, 
  brm_dc_gna, brm_dc_gnac, brm_dc_ena, brm_dc_gs, brm_dc_gk1
};
