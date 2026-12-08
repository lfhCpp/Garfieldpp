#ifndef _NR_UTILS_H_
#define _NR_UTILS_H_

#ifdef DEFINE_NRGLOBAL
#define NRGLOBAL
#else
#define NRGLOBAL extern
#endif

#ifdef __cplusplus
namespace neBEM {
#endif

NRGLOBAL void nrerror(const char error_text[]);

NRGLOBAL float *fvector(long nl, long nh);

NRGLOBAL int *ivector(long nl, long nh);

NRGLOBAL unsigned char *cvector(long nl, long nh);

NRGLOBAL double *dvector(long nl, long nh);

NRGLOBAL float **fmatrix(long nrl, long nrh, long ncl, long nch);

NRGLOBAL double **dmatrix(long nrl, long nrh, long ncl, long nch);

NRGLOBAL int **imatrix(long nrl, long nrh, long ncl, long nch);

NRGLOBAL float **submatrix(float **a, long oldrl, long oldrh, long oldcl,
                           long oldch, long newrl, long newcl);

NRGLOBAL float **convert_matrix(float *a, long nrl, long nrh, long ncl,
                                long nch);

NRGLOBAL float ***f3tensor(long nrl, long nrh, long ncl, long nch, long ndl,
                           long ndh);

NRGLOBAL double ***d3tensor(long nrl, long nrh, long ncl, long nch, long ndl,
                            long ndh);

NRGLOBAL double ****d4tensor(long nrl, long nrh, long ncl, long nch, long ndl,
                             long ndh, long nd4l, long nd4h);

NRGLOBAL void free_fvector(float *v, long nl, long nh);

NRGLOBAL void free_ivector(int *v, long nl, long nh);

NRGLOBAL void free_cvector(unsigned char *v, long nl, long nh);

NRGLOBAL void free_lvector(unsigned long *v, long nl, long nh);

NRGLOBAL void free_dvector(double *v, long nl, long nh);

NRGLOBAL void free_fmatrix(float **m, long nrl, long nrh, long ncl, long nch);

NRGLOBAL void free_dmatrix(double **m, long nrl, long nrh, long ncl, long nch);

NRGLOBAL void free_imatrix(int **m, long nrl, long nrh, long ncl, long nch);

NRGLOBAL void free_submatrix(float **b, long nrl, long nrh, long ncl, long nch);

NRGLOBAL void free_convert_matrix(float **b, long nrl, long nrh, long ncl,
                                  long nch);

NRGLOBAL void free_f3tensor(float ***t, long nrl, long nrh, long ncl, long nch,
                            long ndl, long ndh);

NRGLOBAL void free_d3tensor(double ***t, long nrl, long nrh, long ncl, long nch,
                            long ndl, long ndh);

NRGLOBAL void free_d4tensor(double ****t, long nrl, long nrh, long ncl,
                            long nch, long ndl, long ndh, long nd4l, long nd4h);

NRGLOBAL void ludcmp(double *a, double *a_T, int matsize, int *b, double *c);

NRGLOBAL void lubksb(double *a, int matsize, int *b, double *c);

NRGLOBAL void svdcmp(double **a, int matrow, int matcol, double *w, double **v);

#ifdef __cplusplus
}  // namespace
#endif

#endif /* NR */
