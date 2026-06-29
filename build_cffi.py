#!/usr/bin/env python3

from cffi import FFI

ffi = FFI()

ffi.cdef(
	"""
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
	void mset(struct matrix A, int row, int col, mtype x);
	int getnrows(struct matrix A);
	int getncols(struct matrix A);
	struct matrix newmatrix(mtype *arr, int size, int nrows, int ncols);

	void matrixadd(struct matrix A, struct matrix B, struct matrix C);
	void matrixsub(struct matrix A, struct matrix B, struct matrix C);
	void matrixmul(struct matrix A, struct matrix B, struct matrix C);
	void matrixscale(struct matrix A, struct matrix B, mtype x);

	void divideandconquer(struct matrix A, struct matrix B, struct matrix C);
	void strassenmul(struct matrix A, struct matrix B, struct matrix C);
	void strassenmul_padded(struct matrix A, struct matrix B, struct matrix C);

	struct matrix matrixalloc(int nrows, int ncols);
	void matrixfree(struct matrix A);
	"""
)

ffi.set_source(
	"_matrix_cffi",
	'#include "matrix.h"\n#include "matmul.h"',
	sources=["matrix.c", "matmul.c"],
	include_dirs=["."],
	extra_compile_args=["-O0", "-g"]
)

if __name__ == "__main__":
    ffi.compile(verbose=True)