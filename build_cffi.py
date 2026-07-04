#!/usr/bin/env python3

from cffi import FFI

ffi = FFI()

ffi.cdef(
	"""
typedef int mtype;

typedef struct {
	mtype *arr;
	int start;
	int nrows, ncols;
	int rstride;
	int zpdown, zpright;
} matrix;

matrix matrix_slice(matrix A, int r0, int r1, int c0, int c1);

mtype matrix_get(matrix A, int row, int col);
void matrix_set(matrix A, int row, int col, mtype x);

int matrix_rows(matrix A);
int matrix_cols(matrix A);

matrix matrix_new(mtype *arr, int rows, int cols);

void matrix_add(matrix D, matrix S0, matrix S1);
void matrix_sub(matrix D, matrix S0, matrix S1);
void matrix_copy(matrix D, matrix S);
void matrix_mul(matrix D, matrix S0, matrix S1);

void matrix_strassen(matrix D, matrix S0, matrix S1);
	"""
)

ffi.set_source(
	"_matrix_cffi",
	'#include "matrix.h"\n#include "matmul.h"',
	sources=["matrix.c", "matmul.c"],
	include_dirs=["."],
	extra_compile_args=["-DDEBUG", "-O0", "-g"]
)

if __name__ == "__main__":
    ffi.compile(verbose=True)