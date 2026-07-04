
#ifndef _MATRIX_H
#define _MATRIX_H

typedef int mtype;

typedef struct {
	mtype *arr;
	int start;
	int nrows, ncols;
	int rstride;
	int zpdown, zpright;
} matrix;

// indices are exlusive.
matrix matrix_slice(matrix A, int r0, int r1, int c0, int c1);

mtype matrix_get(matrix A, int row, int col);
void matrix_set(matrix A, int row, int col, mtype x);

int matrix_rows(matrix A);
int matrix_cols(matrix A);

matrix matrix_new(mtype *arr, int rows, int cols);

#endif
