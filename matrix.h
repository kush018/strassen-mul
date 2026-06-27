
#ifndef _MATRIX_H
#define _MATRIX_H

typedef int mtype;

struct matrix {
	mtype *arr;
	int size;
	int istart;
	int nrows, ncols;
	int rrun, crun;
	int zpup;
	int zpdown;
	int zpleft;
	int zpright;
};

struct matrix splitrows(struct matrix A, int rstart, int rstep, int rend);

struct matrix splitcols(struct matrix A, int cstart, int cstep, int cend);

struct matrix zeropad(struct matrix A, int zpup, int zpdown, int zpleft, int zpright);

mtype mget(struct matrix A, int row, int col);

mtype mset(struct matrix A, int row, int col, mtype x);

int getnrows(struct matrix A);

int getncols(struct matrix A);

struct matrix newmatrix(mtype *arr, int size, int nrows, int ncols);

#endif
