/* CAUTION: This is the ANSI C (only) version of the Numerical Recipes
   utility file nrutil.h.  Do not confuse this file with the same-named
   file nrutil.h that may be supplied in a 'misc' subdirectory.
   *That* file is the one from the book, and contains both ANSI and
   traditional K&R versions, along with #ifdef macros to select the
   correct version.  *This* file contains only ANSI C.               */

#ifndef _NR_UTILS_H_
#define _NR_UTILS_H_

static inline float nr_sqr(float a) { return a == 0.0f ? 0.0f : a * a; }
#define SQR(a) nr_sqr(a)

static inline double nr_dsqr(double a) { return a == 0.0 ? 0.0 : a * a; }
#define DSQR(a) nr_dsqr(a)

static inline double nr_dmax(double a, double b) { return a > b ? a : b; }
#define DMAX(a,b) nr_dmax((a), (b))

static inline double nr_dmin(double a, double b) { return a < b ? a : b; }
#define DMIN(a,b) nr_dmin((a), (b))

static inline float nr_fmax(float a, float b) { return a > b ? a : b; }
#define FMAX(a,b) nr_fmax((a), (b))

static inline float nr_fmin(float a, float b) { return a < b ? a : b; }
#define FMIN(a,b) nr_fmin((a), (b))

static inline long nr_lmax(long a, long b) { return a > b ? a : b; }
#define LMAX(a,b) nr_lmax((a), (b))

static inline long nr_lmin(long a, long b) { return a < b ? a : b; }
#define LMIN(a,b) nr_lmin((a), (b))

static inline int nr_imax(int a, int b) { return a > b ? a : b; }
#define IMAX(a,b) nr_imax((a), (b))

static inline int nr_imin(int a, int b) { return a < b ? a : b; }
#define IMIN(a,b) nr_imin((a), (b))

#define SIGN(a,b) ((b) >= 0.0 ? fabs(a) : -fabs(a))

void nrerror(char error_text[]);
float *vector(long nl, long nh);
int *ivector(long nl, long nh);
unsigned char *cvector(long nl, long nh);
unsigned long *lvector(long nl, long nh);
double *dvector(long nl, long nh);
float **matrix(long nrl, long nrh, long ncl, long nch);
double **dmatrix(long nrl, long nrh, long ncl, long nch);
int **imatrix(long nrl, long nrh, long ncl, long nch);
float **submatrix(float **a, long oldrl, long oldrh, long oldcl, long oldch,
	long newrl, long newcl);
float **convert_matrix(float *a, long nrl, long nrh, long ncl, long nch);
float ***f3tensor(long nrl, long nrh, long ncl, long nch, long ndl, long ndh);
void free_vector(float *v, long nl, long nh);
void free_ivector(int *v, long nl, long nh);
void free_cvector(unsigned char *v, long nl, long nh);
void free_lvector(unsigned long *v, long nl, long nh);
void free_dvector(double *v, long nl, long nh);
void free_matrix(float **m, long nrl, long nrh, long ncl, long nch);
void free_dmatrix(double **m, long nrl, long nrh, long ncl, long nch);
void free_imatrix(int **m, long nrl, long nrh, long ncl, long nch);
void free_submatrix(float **b, long nrl, long nrh, long ncl, long nch);
void free_convert_matrix(float **b, long nrl, long nrh, long ncl, long nch);
void free_f3tensor(float ***t, long nrl, long nrh, long ncl, long nch,
	long ndl, long ndh);


int  ***i3tensor(long nrl, long nrh, long ncl, long nch, long ndl, long ndh);
void free_i3tensor(int ***t, long nrl, long nrh, long ncl, long nch,     
	long ndl, long ndh);

unsigned char  ***b3tensor(long nrl, long nrh, long ncl, long nch, long ndl, long ndh);
void free_b3tensor(unsigned char ***t, long nrl, long nrh, long ncl, long nch,     
	long ndl, long ndh);



double ***d3tensor(long nrl, long nrh, long ncl, long nch, long ndl, long ndh);
void free_d3tensor(double ***t, long nrl, long nrh, long ncl, long nch,
	long ndl, long ndh);













unsigned char **cmatrix(long nrl, long nrh, long ncl, long nch);


#endif /* _NR_UTILS_H_ */
