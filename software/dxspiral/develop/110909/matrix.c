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
/* Main matrix manipulation routines                            */
/* References to GVB's report (to go to Programmer's Guide) - ? */

#include <stdlib.h>
#include <math.h>

#include "dx.h"
#include "bm.h"
#include "fornberg.h"
#include "io.h"
#include "matrix.h"
#include "model.h"
#include "myalloc.h"

/* macro for 2D array indexing - backward order as done by GVB */
#define INDEX(i,j,base) ((i)*(base)+(j))

/* Linearization matrix bm is used to fill matrices L + I \xi and L + I \eta for Cayley transform */
void new_build_aux_matrices   (double *bm, Complex16 *mat_xi,Complex16 *mat_eta,int *ipiv_c,double xi, double eta, double kappa,int ntot, int kl, int ku) {
  int i;

  /* copy matrix bm in mat_xi and mat_eta */
  for (i = 0; i < ntot * (2*kl + ku  + 1); i++) {
    mat_xi [i].re = bm[i];
    mat_xi [i].im = 0.0;

    mat_eta[i].re = bm[i];
    mat_eta[i].im = 0.0;
  }

  /* add complex numbers to diagonal */
  for (i = 0; i < ntot; i++) {
    mat_xi [bm_index (i, i, ntot, kl, ku)].re += xi;
    mat_eta[bm_index (i, i, ntot, kl, ku)].re += eta;

    /* apply complex shift by kappa */
    mat_xi [bm_index (i, i, ntot, kl, ku)].im += kappa;
    mat_eta[bm_index (i, i, ntot, kl, ku)].im += kappa;
  }

  /* LU decompose in order to invert afterwards, see also comp_cayley (...) */
  bm_lu_c (mat_xi, ntot, kl, ku, ipiv_c);
}


/**********************************************************/

/* first element of header holds -4 U0, then nt elements, whereas 4 are non-zero */
/* and one element for the first term of the derivative at r = r1. */
/* See Chapter 3.2 for details of derivatives approximation at the origin */
void sol_populate_header (Sol *s, double **header) {
  int i;
  double r, *h, x[3], c[9];

  h = *header;
  if (h) free (h);

  /* allocate header */
  h = (double *) CALLOC (s->nt + 2, sizeof (double));

  r = s->circles[0].r;

  h[0] = -4.0/r/r;

  for (i = 0; i < s->nt; i++)
    h[1 + i] = 4.0 / r / r / (double)s->nt; /* Formula (22) in the current */
                                            /* version of Report */

  /* compute how the points on the first circle depend on the origin */
  /* by finite differences */
  x[0] = 0.0;
  x[1] = s->circles[0].r;
  x[2] = s->circles[1].r;

  weights1(x[1], x, 3, 3, c);

  h[1 + s->nt] = c[1*3+0]/r + c[2*3+0];
  
  *header = h;
}

/* Produces two matrices with coefficients for r-derivative approximation */
/* rp1 - for the first derivative  */
/* rp2 - for the second derivative */
/* nbc != 0 --> Neumann BC are used, Dirichlet otherwise (never used actually?) */
void sol_populate_R_matrices (Sol *s, double **rp1, double **rp2, int nbc) {
  int i;
  double x[3], c[9];
  double *RP1_matrix, *RP2_matrix;

  RP1_matrix = *rp1;
  RP2_matrix = *rp2;

  if (RP1_matrix != NULL)
    free (RP1_matrix);
  if (RP2_matrix != NULL)
    free (RP2_matrix);

  /* allocate matrices */
  RP1_matrix = (double *) CALLOC (s->nr * s->nr, sizeof(double));
  RP2_matrix = (double *) CALLOC (s->nr * s->nr, sizeof(double));

  /* fill everthing without the first and the last line  */
  for (i=1; i<s->nr-1; i++) {
    x[0] = s->circles[i-1].r;
    x[1] = s->circles[i+0].r;
    x[2] = s->circles[i+1].r;
    
    /* compute weights, see Fornberg */
    weights1(x[1], x, 3, 3, c);
    
    RP1_matrix[INDEX(i, i-1, s->nr)] = c[3];
    RP1_matrix[INDEX(i, i-0, s->nr)] = c[4];
    RP1_matrix[INDEX(i, i+1, s->nr)] = c[5];
    
    RP2_matrix[INDEX(i, i-1, s->nr)] = c[6];
    RP2_matrix[INDEX(i, i-0, s->nr)] = c[7];
    RP2_matrix[INDEX(i, i+1, s->nr)] = c[8];
  }
  
  /* Populate the first line */
  x[0] = 0.0; /* is connected to the origin */
  x[1] = s->circles[0].r;
  x[2] = s->circles[1].r;

  /* compute weights, see Fornberg */
  weights1(x[1], x, 3, 3, c);

  /* c[3] is handled by header matrix      */
  RP1_matrix[INDEX(0, 0, s->nr)] = c[4];
  RP1_matrix[INDEX(0, 1, s->nr)] = c[5];

  /* c[6] is handled by header matrix      */
  RP2_matrix[INDEX(0, 0, s->nr)] = c[7];
  RP2_matrix[INDEX(0, 1, s->nr)] = c[8];
  
  /* Populate the last line */
  x[0] = s->circles[s->nr - 2].r;
  x[1] = s->circles[s->nr - 1].r;
  x[2] = s->circles[s->nr - 1].r + 
    (s->circles[s->nr - 1].r - s->circles[s->nr - 2].r);
  /* compute weights, see Fornberg */
  weights1(x[1], x, 3, 3, c);
  if (nbc) { /* Neumann boundaries */
    /* first derivative is zero */
    /* second derivative */
    RP2_matrix[INDEX(s->nr - 1, s->nr - 2, s->nr)] = c[6] + c[8];
    RP2_matrix[INDEX(s->nr - 1, s->nr - 1, s->nr)] = c[7];
  } else { /* Dirichlet boundaries */
    /* first derivative */
    RP1_matrix[INDEX(s->nr - 1, s->nr - 2, s->nr)] = c[3] + 0.0*c[5];
    RP1_matrix[INDEX(s->nr - 1, s->nr - 1, s->nr)] = c[4];
    
    /* second derivative */
    RP2_matrix[INDEX(s->nr - 1, s->nr - 2, s->nr)] = c[6] + 0.0*c[8];
    RP2_matrix[INDEX(s->nr - 1, s->nr - 1, s->nr)] = c[7];
  }

  *rp1 = RP1_matrix;
  *rp2 = RP2_matrix;
}


/* Produces two matrices with coefficients for \theta-derivative approximation */
/* tp1 - for the first derivative  */
/* tp2 - for the second derivative */
void sol_populate_T_matrices (Sol *s, int size, double **tp1, double **tp2) {
  int i, k, l;
  double *x, *c;
  double *TP1_matrix, *TP2_matrix;

  TP1_matrix = *tp1;
  TP2_matrix = *tp2;
  
  if (TP1_matrix != NULL)
    free (TP1_matrix);
  if (TP2_matrix != NULL)
    free (TP2_matrix);

  /* allocate matrices */
  TP1_matrix = (double *) CALLOC (s->nt * s->nt, sizeof(double));
  TP2_matrix = (double *) CALLOC (s->nt * s->nt, sizeof(double));
  
  /* \theta coordinates of the points */
  x = (double *) CALLOC (size     , sizeof (double));
  /* weights for derivatives approximation */
  c = (double *) CALLOC (size*size, sizeof (double));

  /* fill x[i] = i * d\theta */
  for (i=0; i<size; i++)
    x[i] = (double) i * 2.0 * M_PI/ (double) s->nt;

  /* compute weights, see Fornberg */
  weights1 (x[(size - 1)/2], x, size, size, c);

  for (i=0; i<s->nt; i++) {
    for (k=0; k<size; k++) {
      l = i + (k - (size - 1)/2);
      
      /* we assume here no multiple wraps in angle */
      while (l<0) l += s->nt;
      while (l >= s->nt) l -= s->nt;
      
      TP1_matrix[INDEX(i, l, s->nt)] = c[1*size+k];
      TP2_matrix[INDEX(i, l, s->nt)] = c[2*size+k];
    }
  }
  free (x);
  free (c);

  *tp1 = TP1_matrix;
  *tp2 = TP2_matrix;
}

/* dumps Sol object into a double-valued vector u of length ntot */
void sol_sol_to_vector (Sol *s, double *u) {
  int i, j, k;
  int nr, nt, nv;

  nr = s->nr;
  nt = s->nt;
  nv = s->nv;

  for (i=0; i<nv; i++)
    u[i] = s->u0[i];

  for (i=0; i<s->nr; i++)
    for (j=0; j<s->nt; j++)
      for (k=0; k<s->nv; k++)
	u[nv + k + j*nv + i*nv*nt] = s->circles[i].uu[j][k];
}


/* builds the main Jacobi matrix using the matrices computed above */
/* RP[1,2]_matrix holds the r-derivatives matrices */
/* TP[1,2]_matrix holds the \theta-derivatives matrices */
/* bmm - main Jacobi matrix */
/* if adjoint != 0, the adjoint is computed */

/* Draw the structure of the matrix on a sheet paper is highly  */
/* recommended for understanding this portion of code           */
/* the next 107 lines are the CENTRAL POINT of dxnon and dxlin. */
void sol_populate_main_matrix (Sol *s, double *RP1_matrix, double *RP2_matrix, 
			               double *TP1_matrix, double *TP2_matrix, 
        			       double *head,       double **bmm,
          			       int adjoint) {
  int i, j, k, kl, ku, nv, nt, nr, ntot, index;
  int RI, RJ, TI, TJ;

  double r, *bm, fac, *u;

  nv   = s->nv;
  nt   = s->nt;
  nr   = s->nr;
  ntot = s->ntot;

  kl = ku = nt*nv; /* number of nonzero sub- and superdiagonals of the matrix */

  fac = adjoint ? (-1) : (1); /* BBBBF09 (3,5,15) */

  bm = *bmm;
  if (bm) free (bm);

  /* allocate matrix */
  bm = (double *) bm_alloc (ntot, kl, ku);

  if (bm==NULL) {
    COMMENT(0,"could not alloc memory for the main matrix, exiting ...\n");
    exit (-1);
  }

  /* fill out linearized kinetics on nv diagonals */
  u = (double *) CALLOC (ntot, sizeof (double));
  sol_sol_to_vector (s, u);
  for (k=0; k<(nr*nt + 1); k++) { /* counting the blocks    */
    for (i=0; i<nv; i++) {	      /* going round            */
      for (j=0; j<nv; j++) {      /*             each block */
	index = bm_index ((k*nv) + i, (k*nv) + j, ntot, kl, ku);
	if (adjoint == 0)
	  bm[index] += fu[INDEX(i, j, nv)] (&u[k*nv]);
	else /*                 |  | */
	  bm[index] += fu[INDEX(j, i, nv)] (&u[k*nv]);
      }
    }
  }
  free (u); /* now kinetics contribution is done */

  /* Laplacian at the origin */
  for (i=0; i<nv; i++) 
    bm[bm_index (i, i, ntot, kl, ku)] += head[0]*diffusion[i];

  /* first nv rows of the main matrix from "header" */
  for (i=0; i<nt; i++) 
    for (j=0; j<nv; j++)
      bm[bm_index (j, (i + 1) * nv + j, ntot, kl, ku)] 
	+= head[1 + i]*diffusion[j];

  /* first nv columns of the main matrix from "header" */
  for (i=0; i<nt; i++) 
    for (j=0; j<nv; j++)
      bm[bm_index ((i + 1) * nv + j, j, ntot, kl, ku)] 
	+= head[1 + nt]*diffusion[j];
  
  /* fill bulk of matrix beyond first nv rows and first nv columns */
  for (i=0; i<nr*nt; i++) {
    TI = i % nt;
    RI = (i - TI)/nt;
    r = s->circles[RI].r;
    
    i++; /* we skip first nv rows and columns */
    for (j = 0; j < nr*nt; j++)	{
      TJ = j % nt;
      RJ = (j - TJ)/nt;
      
      /* (RI, RJ) specify the current position in the RP[12]_matrix */
      /* (TI, TJ) specify the current position in the TP[12]_matrix */
      
      j++; /* we skip first nv rows and columns */
      if (RI == RJ) { /* theta derivatives */
	for (k = 0; k < nv; k++)  {
	  if (TP1_matrix[INDEX (TI, TJ, nt)] != 0.0)
	    bm[bm_index(i*nv+k, j*nv+k, ntot, kl, ku)] 
	      /* BBBBF09 (3,5,15) */
	      += fac*TP1_matrix[INDEX (TI, TJ, nt)] * CCW*s->omega;
	  
	  if (TP2_matrix[INDEX (TI, TJ, nt)] != 0.0)
	    bm[bm_index(i*nv + k, j*nv + k, ntot, kl, ku)]
	      += TP2_matrix[INDEX (TI,TJ, nt)]/r/r*diffusion[k];
	}
      }
	
      if (TI == TJ) { /* r derivatives */
	for (k = 0; k < nv; k++) {
	  if (RP1_matrix[INDEX (RI, RJ, nr)] != 0.0)
	    bm[bm_index(i*nv + k, j*nv + k, ntot, kl, ku)]
	      += RP1_matrix[INDEX (RI, RJ, nr)] / r * diffusion[k];
	  
	  if (RP2_matrix[INDEX (RI, RJ, nr)] != 0.0)
	    bm[bm_index(i*nv + k, j*nv + k, ntot, kl, ku)]
	      += RP2_matrix[INDEX (RI, RJ, nr)] * diffusion[k];
	}
      } 

      j--; /* compensate the skipping, see above */
    } /* for (j...) */
    i--; /* compensate the skipping, see above */
  } /* for (i...) */
  *bmm = bm;
} /* sol_populate_main_matrix */


#include "arlapack.h"

/* performs LU decomposition of complex banded matrix ab          */
/* stores the pivoting information in ipiv                        */
/* n - size of the matrix, kl and ku - number of nonzero sub- and */
/* superdiagonals                                                 */
static void lu_decompose_c (Complex16 *ab, int n, int kl, int ku, int *ipiv) {
  int m_rows, n_cols, ldab, info;

  ldab = 2 * kl + ku + 1;
  m_rows = n_cols = n;

  zgbtrf_ (&m_rows, &n_cols, &kl, &ku, ab, &ldab, ipiv, &info);
  if (info != 0)
    COMMENT(3,"info = %d after zgbtrf in lu_decompose_c\n", info);
}


extern int *ipiv_c;

/* linearization matrix bm is used to fill matrices L + I \xi and L + I \eta */
/* for Cayley transform, see description in Report or Paul Wheeler's thesis  */
void build_aux_matrices (double *bm, Complex16 *mat_xi, Complex16 *mat_eta,
			 double xi, double eta, double kappa,
			 int ntot, int kl, int ku) {
  int i;

  /* copy matrix bm in mat_xi and mat_eta */
  for (i=0; i<ntot*(2*kl+ku+1); i++) {
    mat_xi [i].re = bm[i];
    mat_xi [i].im = 0.0;
    
    mat_eta[i].re = bm[i];
    mat_eta[i].im = 0.0;
  }

  /* add complex numbers to diagonal */
  for (i=0; i<ntot; i++) {
    mat_xi [bm_index (i, i, ntot, kl, ku)].re += xi;
    mat_eta[bm_index (i, i, ntot, kl, ku)].re += eta;
    
    /* apply complex shift by kappa */
    mat_xi [bm_index (i, i, ntot, kl, ku)].im += kappa;
    mat_eta[bm_index (i, i, ntot, kl, ku)].im += kappa;
  }

  /* LU decompose in order to invert afterwards, see also evcospi_av_c (...) */
  lu_decompose_c (mat_xi, ntot, kl, ku, ipiv_c);
}
