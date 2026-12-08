/* get the inverse of a matrix using LU decomposition */
#include <math.h>
#include <stdio.h>
#include <stddef.h>
#include <stdlib.h>

#include "NR.h"

#define TINY 1.0e-20

#if !defined(A) && !defined(A_T)
// evil 2D access macro
#define A(i,j) a[(i)*n + (j)]
#define A_T(i,j) a_T[(i)*n + (j)]
#endif

#ifdef __cplusplus
namespace neBEM {
#endif

void ludcmp(double *a, double *a_T, int n, int *index, double *d) {
  int i, j, k;
  int imax = 0;
  double big, sum, dum;
  double *vv; /* vv stores the implicit scaling of each row */

  vv = (double*)malloc((size_t)(n) * sizeof(*vv)); /* No looping yet. */
  *d = 1.0;           /* loop over rows to get implicit scaling info. */
#ifdef _OPENMP
#pragma omp parallel for private(j, big)
#endif
  for (i = 0; i < n; i++) {
    big = 0.0;
#ifdef _OPENMP
#pragma omp simd reduction(max:big)
#endif
    for (j = 0; j < n; j++) {
      double val = fabs(A(i,j)); // fabs before the SIMD lanes are split
      big = val > big ? val : big;
    }
    if (big == 0.0) nrerror("Singular matrix in routine LUDCMP");
    vv[i] = 1.0 / big;
  }

  for (j = 0; j < n; j++) /* outer loop of Crout's method */
  {
    for (i = 0; i < j; i++) {
      sum = A(i,j);
#ifdef _OPENMP
#pragma omp simd reduction(-:sum)
#endif
      for (k = 0; k < i; k++)
        sum = sum - A(i,k) * A_T(j,k);
      A(i,j) = sum;
      A_T(j,i) = sum;
    }

    big = 0.0; /* search for largest pivotal element. */
    for (i = j; i < n; i++) {
      sum = A(i,j);
#ifdef _OPENMP
#pragma omp simd reduction(-:sum)
#endif
      for (k = 0; k < j; k++)
        sum = sum - A(i,k) * A_T(j,k);
      A(i,j) = sum;
      A_T(j,i) = sum;

      dum = vv[i] * fabs(sum);
      if (dum >= big) { /* is the figure of merit better */
        big = dum;      /* than the best? */
        imax = i;
      }
    }

    if (j != imax) {
#ifdef _OPENMP
#pragma omp simd
#endif
      for (k = 0; k < n; k++) {
        double a_imax_k = A(imax,k);
        double a_j_k = A(j,k);

        A(imax,k) = a_j_k;
        A(j,k) = a_imax_k;
        A_T(k,imax) = a_j_k;
        A_T(k,j) = a_imax_k;
      }
      *d = -(*d);       /* change the parity of d. */
      vv[imax] = vv[j]; /* interchange the scale factor. */
    }
    index[j] = imax;
    if (A(j,j) == 0.0) { /* for some applications on singular */
      A(j,j) = TINY;     /* matrices, it is desirable to */
      A_T(j,j) = TINY;   /* substitute TINY for zero. */
    }

    if (j != n - 1) /* finally, divide by the pivot element. */
    {
      dum = 1.0 / A(j,j);
#ifdef _OPENMP
#pragma omp simd
#endif
      for (i = j + 1; i < n; i++) {
        double val = A_T(j,i) * dum;
        A_T(j,i) = val;
        A(i,j) = val;
      }
    }
  }

  free(vv);
}

void lubksb(double *a, int n, int *index, double *b) {
  int i, ii = -1, ip, j;
  double sum;

  for (i = 0; i < n; i++) /* forward substitution. */
  {
    ip = index[i];
    sum = b[ip];
    b[ip] = b[i];
    if (ii >= 0) {
#ifdef _OPENMP
#pragma omp simd reduction(-:sum)
#endif
      for (j = ii; j < i; j++) sum = sum - A(i,j) * b[j];
    } else if (sum)
      ii = i;
    b[i] = sum;
  }

  for (i = n - 1; i >= 0; i--) /* back substitution. */
  {
    sum = b[i];
#ifdef _OPENMP
#pragma omp simd reduction(-:sum)
#endif
    for (j = i + 1; j < n; j++) sum = sum - A(i,j) * b[j];
    b[i] = sum / A(i,i);
  }
}

#ifdef __cplusplus
}  // namespace
#endif

#undef A
#undef A_T
