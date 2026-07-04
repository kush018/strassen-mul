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

matrix matrix_new(mtype *arr, int rows, int cols);

void matrix_mul(matrix D, matrix S0, matrix S1);
void matrix_strassen(matrix D, matrix S0, matrix S1);

extern uint64_t profiler_cpu_time;
	"""
)

ffi.set_source(
	"_matrix_cffi",
	'#include "matrix.h"\n#include "matmul.h"\n#include "profiler.h"',
	sources=["matrix.c", "matmul.c", "profiler.c"],
	include_dirs=["."],
	extra_compile_args=["-DSTRASSEN_MINSIZE=128", "-DPROFILE", "-fno-omit-frame-pointer", "-g", "-O2"]
)

if __name__ == "__main__":
    ffi.compile(verbose=True)