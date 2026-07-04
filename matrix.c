
#include "matrix.h"

#include <sys/param.h>
#include <error.h>
#include <stdlib.h>

matrix
matrix_slice(matrix A, int r0, int r1, int c0, int c1) {
#ifdef DEBUG
	if (!(0 <= r0 && r0 < A.nrows && 0 <= c0 && c0 < A.ncols)) {
		error_at_line(0, 0, __FILE__, __LINE__, "%s: r0 and c0 must both be within matrix bounds, pointing to a real element in the array, not a zero padded one", __FUNCTION__);
		abort();
	}
#endif
	matrix Q = A;
	Q.start += c0 + r0 * Q.rstride;
	Q.zpdown = MAX(r1 - Q.nrows, 0);
	Q.zpright = MAX(c1 - Q.ncols, 0);
	Q.nrows = r1 - r0 - Q.zpdown;
	Q.ncols = c1 - c0 - Q.zpright;
#ifdef DEBUG
	if (Q.nrows <= 0 || Q.ncols <= 0) {
		error_at_line(0, 0, __FILE__, __LINE__, "%s: r1 > r0 and c1 > c0 must be true", __FUNCTION__);
		abort();
	}
#endif
	return Q;
}

mtype
matrix_get(matrix A, int row, int col) {
#ifdef DEBUG
	if (!(0 <= row && row < matrix_rows(A) && 0 <= col && col < matrix_cols(A))) {
		error_at_line(0, 0, __FILE__, __LINE__, "%s: Matrix index out of range", __FUNCTION__);
		abort();
	}
#endif
	if (A.nrows <= row || A.ncols <= col) 
		return 0;
	return A.arr[A.start + row * A.rstride + col];
}

void
matrix_set(matrix A, int row, int col, mtype x) {
#ifdef DEBUG
	if (!(0 <= row && row < matrix_rows(A) && 0 <= col && col < matrix_cols(A))) {
		error_at_line(0, 0, __FILE__, __LINE__, "%s: Matrix index out of range", __FUNCTION__);
		abort();
	}
#endif
	if (A.nrows <= row || A.ncols <= col) {
#ifdef DEBUG
		if (x == 0) {
			error_at_line(0, 0, __FILE__, __LINE__, "%s: Tried to set a nonzero value to a zero padded region", __FUNCTION__);
			abort();
		}
#endif
		return;
	}
	A.arr[A.start + row * A.rstride + col] = x;
}

int
matrix_rows(matrix A) {
	return A.nrows + A.zpdown;
}

int matrix_cols(matrix A) {
	return A.ncols + A.zpright;
}

matrix
matrix_new(mtype *arr, int rows, int cols) {
#ifdef DEBUG
	if (!(0 < rows && 0 < cols)) {
		error_at_line(0, 0, __FILE__, __LINE__, "%s: Must have non zero rows and columns", __FUNCTION__);
		abort();
	}
#endif
	matrix Q;
	Q.arr = arr;
	Q.start = 0;
	Q.nrows = rows;
	Q.ncols = cols;
	Q.rstride = cols;
	Q.zpdown = 0;
	Q.zpright = 0;
	return Q;
}
