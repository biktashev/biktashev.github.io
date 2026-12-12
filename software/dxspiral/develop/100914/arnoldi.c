#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#include "dx.h"
#include "arlapack.h"
#include "arnoldi.h"
#include "bm.h"
#include "ccomp.h"
#include "comp.h"
#include "io.h"
#include "myalloc.h"

char *infomsg (int info) {
  switch (info) {
  case 0: return "Normal";
  case 1: return "Max num of iters taken";
  case 2: return "this message shuld not happen";
  case 3: return "No shifts could be applied: try to size of NCV relative to NEV";
  case -1: return "Error: N must be positive";
  case -2: return "NEV must be positiv";
  case -3: return "NCV-NEV >= 2 and less than or equal to N";
  case -4: return "The maximum number of Arnoldi update iteration must be greater than zero";
  case -5: return "WHICH must be one of 'LM', 'SM', 'LR', 'SR', 'LI', 'SI'";
  case -6: return "BMAT must be one of 'I' or 'G'.";
  case -7: return "Length of private work array is not sufficient";
  case -8: return "Error return from LAPACK eigenvalue calculation";
  case -9: return "Starting vector is zero";
  case -10: return "IPARAM(7) must be 1,2,3";
  case -11: return "IPARAM(7) = 1 and BMAT = 'G' are incompatable";
  case -12: return "IPARAM(1) must be equal to 0 or 1";
  case -9999: return "Could not build an Arnoldi factorization";
  default : return "undocumented error";
  }
}

/* Main function to compute eigenvalues. */
/* nev - number of eigenvalues to compute (typically just one) */
/* ncv - dimension of Krylov subspace (typically 10) */
/* kappa - value of complex shift */
/* Eigenfunction(s) are stored in rf afterwards */
void arnoldi (Sol *s, int nev, int ncv, double kappa, CSol *rf, Complex16 *evalue) {
  int         ido;             // for reverse communication engine, 
  char       *bmat;            // "I" standard problem, "G" generalized
  int         n;               // size of the matrix
  char        *which;           // which eigenvalues to compute: "LM", "LR" etc.
  double      tol;             // tolerance
  Complex16  *resid;           // residuals
  Complex16  *v;               // right-hand side
  int         ldv;             // leading dimension of v
  int         iparam[11];      // numerical parameters
  int         ipntr [14];      // integer array, see znaupd ()
  Complex16  *workd;           // working space
  Complex16  *workl;           // working space
  double     *rwork;           // working space
  int         lworkl;          // size of workl
  int         info;            // info
  int         rvec;            // should eigenvectors be computed?
  char        Atmp[] = "A";    // all eigenvectors
  int        *select;          // select mask of eigenvectors to be computed
  Complex16  *d;               // array of eigenvalues
  Complex16   sigma;           // Re, Im of complex shift
  Complex16  *workev;          // for zneupd_
  Complex16   Ctmp;

  FILE       *fp;             // will print Cs on results
  
  double     *rd;
  int         one = 1;
  Complex16  *ax;              // temporary arrays to compute residuals
  double     *re, *im, *res, *norm, *res_bm;   // for post-processing

  int         i, j, ishifts, maxitr, mode1, nconv;
  double      dtmp, D, Dx, Dy;
  
  n       = s->ntot; // dimension of the matrix
  ldv     = n; // size of eigenvector v

  bmat    = "I"; // "I" standard EV problem vs. "G" generalized
  which   = "LM"; // EV largest magnitude
  tol     = 0.0; // use "machine precision"

  ishifts = 1; // internal shifts, see docs on znaupd ();
  maxitr  = n; // maximum number of iterations2
  mode1   = 1; // A*x = lambda*x EV problem type

  lworkl  = 3*ncv*ncv + 5*ncv; // size of working array for ARPACK
  ido     = 0;
  info    = 0;
	
  COMMENT(4,"arnoldi: N = %d, nev = %d, ncv = %d, maxitr = %d, kappa = %e\n", 
	  n, nev, ncv, maxitr, kappa);

  // allocate memory:
  select = (int*)       MALLOC (sizeof (int)       * ncv);

  rwork  = (double *)   MALLOC (sizeof (double)    * ncv);
  rd     = (double *)   MALLOC (sizeof (double)    * ncv*3);

  // for residual calculations
  ax     = (Complex16*) MALLOC (sizeof (Complex16) * n);
  // eigenvalues of transformed matrix
  d      = (Complex16*) MALLOC (sizeof (Complex16) * ncv);
  // eigevectors
  v      = (Complex16*) MALLOC (sizeof (Complex16) * ldv * ncv);
  // some working memory
  workd  = (Complex16*) MALLOC (sizeof (Complex16) * 3 * n);
  workev = (Complex16*) MALLOC (sizeof (Complex16) * 3 * ncv);
  // memory for residual vectors
  resid  = (Complex16*) MALLOC (sizeof (Complex16) * n);
  // working memory
  workl  = (Complex16*) MALLOC (sizeof (Complex16) * lworkl);

  iparam[0] = ishifts; // see above
  iparam[2] = maxitr;
  iparam[3] = 1;
  iparam[6] = mode1;
	
  int iterate_further = 1;
  do /* main loop of ARPACK iterations */
    {
      znaupd_ (&ido, bmat, &n, which, &nev, &tol, resid, &ncv, v, &ldv, 
	       iparam, ipntr, workd, workl, &lworkl, rwork, &info);
      
      if (ido == -1 || ido == 1) { /* Compute y = A*x , */
                                 /* where A is the Cayley-transformed matrix */
	COMMENT(5,"multiplication\n");
	dtmp = comp_cayley (n, &workd[ipntr[0] - 1], &workd[ipntr[1] - 1]);
      } else {
	iterate_further = 0;
      }
    } while (iterate_further);
  
  
  COMMENT(3,"after znaupd: info=%d '%s', %d iterations done, converged %d eigenvalues, \n", 
	  info, infomsg(info), iparam[3-1], iparam[5-1]);
  
  if (info < 0) {
      COMMENT(0,"Error with znaupd, info = %d\n", info);
      exit (-1);
  }
  
  /* postprocessing by zneupd, see ARPACK documentation on zneupd */
  rvec = 1;
  zneupd_ (&rvec, Atmp, select, d, v, &ldv, &sigma, 
	   workev, bmat, &n, which, &nev, &tol,
	   resid, &ncv, v, &ldv, iparam, ipntr, workd, workl, 
	   &lworkl, rwork, &info);
  
  if (info != 0) {
    COMMENT(0,"Error with zneupd (), info = %d\n", info);
  } else {
      /* number of converged eigenvalues */
      nconv = iparam[4]; 

      /* eigenvalues of matrix bm */
      re     = (double *) MALLOC (sizeof (double) * nconv);
      im     = (double *) MALLOC (sizeof (double) * nconv);
      /* residuals with respect to transformed matrix */
      res    = (double *) MALLOC (sizeof (double) * nconv);
      /* residuals with respect to bm */
      res_bm = (double *) MALLOC (sizeof (double) * nconv);
      /* norm of the eigenvectors */
      norm   = (double *) MALLOC (sizeof (double) * nconv);

      /* compute residuals with respect to the Cayley-transformed matrix */
      for (j = 1; j <= nconv; j++) 
	{
	  norm[j-1] = dznrm2_ (&n, &v[(j-1)*n], &one);

	  /* ax = A * v, where A is the Cayley-transformed matrix */
	  comp_cayley (n, &v[(j-1)*n], ax); 
	  
	  Ctmp.re =-d[j-1].re;
	  Ctmp.im =-d[j-1].im;
	  /* ax = ax - \lambda * v, must have small norm */
	  zaxpy_ (&n, &Ctmp, &v[(j-1)*n], &one, ax, &one);
	  
	  /* norm of residual vector divided by the modulus of EV */
	  res[j-1] = dznrm2_ (&n, ax, &one) / hypot (d[j-1].re, d[j-1].im); 

	  re [j-1] = d[j-1].re; /* residual */
	  im [j-1] = d[j-1].im;	  
	}

      /* invert eigenvalues by Cayley transform See Chapter 5.1 of Report */
      for (i = 0; i < nconv; i++) 
	{	  
	  D  = (re[i] - 1.0)    * (re[i] - 1.0) +    im[i] * im[i];
	  Dx = (eta - xi*re[i]) * (re[i] - 1.0) - xi*im[i] * im[i];
	  Dy = (re[i] - 1.0)    * (-xi * im[i]) -    im[i] * (eta - xi * re[i]);

	  re[i] = Dx/D;
	  im[i] = Dy/D - kappa; /* complex shift kappa */
	}

      for (j = 1; j <= nconv; j++) /* compute residuals with respect to bm */
	{
	  bm_mult_c (n, &v[(j-1)*n], ax); /* ax = bm*v */
	  
	  Ctmp.re =-re[j-1];
	  Ctmp.im =-im[j-1];
	  /* ax = ax - lambda * v, must have small norm if everything is OK */
	  zaxpy_ (&n, &Ctmp, &v[(j-1)*n], &one, ax, &one);
	  
	  res_bm[j-1] = dznrm2_ (&n, ax, &one); // compute norm of resid. vect.
	}

      /* store the first eigenfunction in rf and eigenvalue in evalue (typically, we compute only one) */
      if (nconv > 0) {
	csol_from_vector ((double *)v, rf);
	evalue->re=*re;
	evalue->im=*im;
      }

      fp = outfile ("evalues.dat", "a");
      for (i = 0; i < nconv; i++) fprintf (fp, "%+.15e\t%+.15e\t", re[i], im[i]);
      fprintf(fp,"\n");
      fclose (fp);

      fp = outfile ("residuals.dat", "a");
      for (i = 0; i < nconv; i++) fprintf (fp, "%e %e ", res[i], res_bm[i]);
      fprintf(fp,"\n");
      fclose (fp);

      free (re);
      free (im);
      free (res);
      free (res_bm);
      free (norm);
    }	

  /* cleanup */
  free (select);
  free (ax);
  free (d);
  free (resid);
  free (v);
  free (workd);
  free (workev);
  free (workl);
  free (rwork);
  free (rd);
}


/*****************************************************************/

// compute such y that (L + I\xi) y = (L + I \eta) x
// see Report for Cayley transform
double evcospi_av_c (int n, Complex16 *x, Complex16 *y)
{
  char trans = 'N';
  int i, j, min_j, max_j, info, n_cols, nrhs, ldb, ldab;
  double re, im;

  // first compute (L + I \eta) x
  for (i = 0; i < n; i++)
    {
      min_j = i - kl;
      if (min_j < 0)
	min_j = 0;

      max_j = i + ku + 1;
      if (max_j > n)
	max_j = n;

      y[i].re = y[i].im = 0.0;
      for (j = min_j; j < max_j; j++)
	if (i == j) // we've got Im parts only on the main diagonal
	  {
	    re = mat_eta[bm_index(i, j, ntot, kl, ku)].re;	      
	    im = mat_eta[bm_index(i, j, ntot, kl, ku)].im;
	    
	    y[i].re += re_prod(x[j].re, x[j].im, re, im);
	    y[i].im += im_prod(x[j].re, x[j].im, re, im);
	  }
	else // everywhere else it's real
	  {
	    re = mat_eta[bm_index(i, j, ntot, kl, ku)].re;	      
	    y[i].re += re * x[j].re;
	    y[i].im += re * x[j].im;
	  }
    }

  n_cols = ntot;
  nrhs   = 1;
  ldb    = ntot;
  ldab   = 2*kl + ku + 1;

  // solve the linear system  (L + I\xi) y = (L + I \eta) x for y
  zgbtrs_ (&trans, &n_cols, &kl, &ku, &nrhs, mat_xi, &ldab, 
	   ipiv_c, y, &ldb, &info); // since we use Cayley transform

  if (info != 0)
    COMMENT(0,"after zgbtrs () in evcospi_av () info = %d\n", info);

  return 0;
}


// computes y = bm * x
double bm_av_c (int n, Complex16 *x, Complex16 *y)
{
  int i, j, min_j, max_j;
  double re;

  for (i = 0; i < n; i++)
    {
      min_j = i - kl;
      if (min_j < 0)
	min_j = 0;

      max_j = i + ku + 1;
      if (max_j > n)
	max_j = n;

      y[i].re = y[i].im = 0.0;
      for (j = min_j; j < max_j; j++)
	{
	  re = bm[bm_index(i, j, ntot, kl, ku)];	      
	  y[i].re += re * x[j].re;
	  y[i].im += re * x[j].im;
	}
    }
  return 0;
}


// sets CSol to double-valued vector u of length 2*s->ntot
void csol_vector_to_csol (double *u, CSol *s)
{
  int i, j, k;
  int nr, nt, nv, index;

  nr = s->nr;
  nt = s->nt;
  nv = s->nv;

  for (i = 0; i < s->nv; i++)
    {
      s->c0[i].re = u[2*i + 0];
      s->c0[i].im = u[2*i + 1];
    }

  for (i = 0; i < s->nr; i++)
    for (j = 0; j < s->nt; j++)
      for (k = 0; k < s->nv; k++)
	{
	  index = nv + k + j*nv + i*nv*nt;
	  s->ccircles[i].cc[j][k].re = u[2*index + 0]; // ddone
	  s->ccircles[i].cc[j][k].im = u[2*index + 1]; // ddone
	}
}

//  main function to compute eigenvalues
//  for the description of the parameters, see Report, 
// "Details of implementation of ARPACK calls"
// nev - number of eigenvalues to compute (typically just one)
// ncv - dimension of Krylov subspace (typically 10)
// kappa - value of complex shift
// Eigenfunction(s) are stored in rf afterwards
// See Chapter 5 of Report for details
void compute_spectrum_arpack_complex (Sol *s, int nev, int ncv, 
					   double kappa, CSol *rf, Complex16 *evalue)
{
  int         ido;             // for reverse communication engine, 
  char       *bmat;            // "I" standard problem, "G" generalized
  int         n;               // size of the matrix
  char        *which;           // which eigenvalues to compute: "LM", "LR" etc.
  double      tol;             // tolerance
  Complex16  *resid;           // residuals
  Complex16  *v;               // right-hand side
  int         ldv;             // leading dimension of v
  int         iparam[11];      // numerical parameters
  int         ipntr [14];      // integer array, see znaupd ()
  Complex16  *workd;           // working space
  Complex16  *workl;           // working space
  double     *rwork;           // working space
  int         lworkl;          // size of workl
  int         info;            // info
  int         rvec;            // should eigenvectors be computed?
  char        Atmp[] = "A";    // all eigenvectors
  int        *select;          // select mask of eigenvectors to be computed
  Complex16  *d;               // array of eigenvalues
  Complex16   sigma;           // Re, Im of complex shift
  Complex16  *workev;          // for zneupd_
  Complex16   Ctmp;

  FILE       *fp;             // just like everywhere else
  
  double     *rd;
  int         one = 1;
  Complex16  *ax;              // temporary arrays to compute residuals
  double     *re, *im, *res, *norm, *res_bm;   // for post-processing

  int         i, j, ishifts, maxitr, mode1, nconv;
  double      dtmp, D, Dx, Dy;
  
  int itr;

  n       = s->ntot; // dimension of the matrix
  ldv     = n; // size of eigenvector v

  bmat    = "I"; // "I" standard EV problem vs. "G" generalized
  which   = "LM"; // EV largest magnitude
  tol     = 0.0; // use "machine precision"

  ishifts = 1; // internal shifts, see docs on znaupd ();
  maxitr  = n; // maximum number of iterations2
  mode1   = 1; // A*x = lambda*x EV problem type

  lworkl  = 3*ncv*ncv + 5*ncv; // size of working array for ARPACK
  ido     = 0;
  info    = 0;
	
  COMMENT(4,"ARPACK: N = %d, nev = %d, ncv = %d, maxitr = %d, kappa = %e\n", 
	  n, nev, ncv, maxitr, kappa);

  // allocate memory:
  select = (int*)       MALLOC (sizeof (int)       * ncv);

  rwork  = (double *)   MALLOC (sizeof (double)    * ncv);
  rd     = (double *)   MALLOC (sizeof (double)    * ncv*3);

  // for residual calculations
  ax     = (Complex16*) MALLOC (sizeof (Complex16) * n);
  // eigenvalues of transformed matrix
  d      = (Complex16*) MALLOC (sizeof (Complex16) * ncv);
  // eigevectors
  v      = (Complex16*) MALLOC (sizeof (Complex16) * ldv * ncv);
  // some working memory
  workd  = (Complex16*) MALLOC (sizeof (Complex16) * 3 * n);
  workev = (Complex16*) MALLOC (sizeof (Complex16) * 3 * ncv);
  // memory for residual vectors
  resid  = (Complex16*) MALLOC (sizeof (Complex16) * n);
  // working memory
  workl  = (Complex16*) MALLOC (sizeof (Complex16) * lworkl);

  iparam[0] = ishifts; // see above
  iparam[2] = maxitr;
  iparam[3] = 1;
  iparam[6] = mode1;
	
  int iterate_further = 1;
  itr=1;
  do /* main loop of ARPACK iterations */
    {
      COMMENT(1,"start ARPACK iteration %d\n",itr++);
      znaupd_ (&ido, bmat, &n, which, &nev, &tol, resid, &ncv, v, &ldv, 
	       iparam, ipntr, workd, workl, &lworkl, rwork, &info);
      COMMENT(1,"znaupd done: ido=%d info=%d\n",ido,info);
      
      if (ido == -1 || ido == 1) { /* Compute y = A*x , */
                                 /* where A is the Cayley-transformed matrix */
	dtmp = evcospi_av_c (n, &workd[ipntr[0] - 1], &workd[ipntr[1] - 1]);
        COMMENT(1,"multiplication done\n");
      } else {
	iterate_further = 0;
      }
    } while (iterate_further);
  
  
  COMMENT(2,"after znaupd: info = %d, iter = %d, nconv = %d\n", 
	  info, iparam[2], iparam[4]);
  
  if (info < 0) {
      COMMENT(0,"Error with znaupd, info = %d\n", info);
      exit (-1);
  }
  
  /* postprocessing by zneupd, see ARPACK documentation on zneupd */
  rvec = 1;
  zneupd_ (&rvec, Atmp, select, d, v, &ldv, &sigma, 
	   workev, bmat, &n, which, &nev, &tol,
	   resid, &ncv, v, &ldv, iparam, ipntr, workd, workl, 
	   &lworkl, rwork, &info);
  
  if (info != 0) {
    COMMENT(0,"Error with zneupd (), info = %d\n", info);
  } else {
      /* number of converged eigenvalues */
      nconv = iparam[4]; 

      /* eigenvalues of matrix bm */
      re     = (double *) MALLOC (sizeof (double) * nconv);
      im     = (double *) MALLOC (sizeof (double) * nconv);
      /* residuals with respect to transformed matrix */
      res    = (double *) MALLOC (sizeof (double) * nconv);
      /* residuals with respect to bm */
      res_bm = (double *) MALLOC (sizeof (double) * nconv);
      /* norm of the eigenvectors */
      norm   = (double *) MALLOC (sizeof (double) * nconv);

      /* compute residuals with respect to the Cayley-transformed matrix */
      for (j = 1; j <= nconv; j++) 
	{
	  norm[j-1] = dznrm2_ (&n, &v[(j-1)*n], &one);

	  /* ax = A * v, where A is the Cayley-transformed matrix */
	  evcospi_av_c (n, &v[(j-1)*n], ax); 
	  
	  Ctmp.re =-d[j-1].re;
	  Ctmp.im =-d[j-1].im;
	  /* ax = ax - \lambda * v, must have small norm */
	  zaxpy_ (&n, &Ctmp, &v[(j-1)*n], &one, ax, &one);
	  
	  /* norm of residual vector divided by the modulus of EV */
	  res[j-1] = dznrm2_ (&n, ax, &one) / hypot (d[j-1].re, d[j-1].im); 

	  re [j-1] = d[j-1].re; /* residual */
	  im [j-1] = d[j-1].im;	  
	}

      /* invert eigenvalues by Cayley transform See Chapter 5.1 of Report */
      for (i = 0; i < nconv; i++) 
	{	  
	  D  = (re[i] - 1.0)    * (re[i] - 1.0) +    im[i] * im[i];
	  Dx = (eta - xi*re[i]) * (re[i] - 1.0) - xi*im[i] * im[i];
	  Dy = (re[i] - 1.0)    * (-xi * im[i]) -    im[i] * (eta - xi * re[i]);

	  re[i] = Dx/D;
	  im[i] = Dy/D - kappa; /* complex shift kappa */
	}

      for (j = 1; j <= nconv; j++) /* compute residuals with respect to bm */
	{
	  bm_av_c (n, &v[(j-1)*n], ax); /* ax = bm*v */
	  
	  Ctmp.re =-re[j-1];
	  Ctmp.im =-im[j-1];
	  /* ax = ax - lambda * v, must have small norm if everything is OK */
	  zaxpy_ (&n, &Ctmp, &v[(j-1)*n], &one, ax, &one);
	  
	  res_bm[j-1] = dznrm2_ (&n, ax, &one); // compute norm of resid. vect.
	}

      /* store the first eigenfunction in rf and eigenvalue in evalue (typically, we compute only one) */
      if (nconv > 0) {
	csol_vector_to_csol ((double *)v, rf);
	evalue->re=*re;
	evalue->im=*im;
      }

      fp = outfile ("evalues.dat", "a");
      for (i = 0; i < nconv; i++) fprintf (fp, "%+.15e\t%+.15e\t", re[i], im[i]);
      fprintf(fp,"\n");
      fclose (fp);

      fp = outfile ("residuals.dat", "a");
      for (i = 0; i < nconv; i++) fprintf (fp, "%e %e ", res[i], res_bm[i]);
      fprintf(fp,"\n");
      fclose (fp);

      free (re);
      free (im);
      free (res);
      free (res_bm);
      free (norm);
    }	

  /* cleanup */
  free (select);
  free (ax);
  free (d);
  free (resid);
  free (v);
  free (workd);
  free (workev);
  free (workl);
  free (rwork);
  free (rd);
}
