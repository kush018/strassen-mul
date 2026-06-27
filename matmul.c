#include "matrix.h"
#include "matmul.h"

#include <stdlib.h>
#include <error.h>

void
matrixadd(struct matrix A, struct matrix B, struct matrix C) {
    if (!(getnrows(A) == getnrows(B) && getnrows(B) == getnrows(C) &&
        getncols(A) == getncols(B) && getncols(B) == getncols(C))) {
            error_at_line(0, 0, __FILE__, __LINE__, "Matrix dimensions do not match");
            abort();
        }
    // defined result for repeated arguments
    for (int i = 0; i < getnrows(A); i++) {
        for (int j = 0; j < getncols(A); j++) {
            mtype a = mget(A, i, j);
            mtype b = mget(B, i, j);
            mset(C, i, j, a + b);
        }
    }
}

void
matrixscale(struct matrix A, mtype x) {
    for (int i = 0; i < getnrows(A); i++) {
        for (int j = 0; j < getncols(A); j++) {
            mtype a = mget(A, i, j);
            mset(A, i, j, a*x);
        }
    }
}

void
matrixmul(struct matrix A, struct matrix B, struct matrix C) {
    if (!(getncols(A) == getnrows(B) && getnrows(C) == getnrows(A) && getncols(C) == getncols(B))) {
        error_at_line(0, 0, __FILE__, __LINE__, "Matrix dimensions do not match");
        abort();
    }
    // undefined result for repeated arguments
    for (int i = 0; i < getnrows(A); i++) {
        for (int j = 0; j < getncols(B); j++) {
            mtype sum = 0;
            for (int k = 0; k < getncols(A); k++) {
                sum += mget(A, i, k) * mget(B, k, j);
            }
            mset(C, i, j, sum);
        }
    }
}

struct matrix
matrixalloc(int nrows, int ncols) {
	if (nrows < 1 || ncols < 1) {
		error_at_line(0, 0, __FILE__, __LINE__, "ncols and nrows must be positive non zero values");
		abort();
	}
    int size = nrows*ncols;
    mtype *arr = malloc(sizeof(mtype) * size);
    if (arr == NULL) {
		error_at_line(0, 0, __FILE__, __LINE__, "unable to allocate memory through malloc");
		abort();
    }
    return newmatrix(arr, size, nrows, ncols);
}

void
matrixfree(struct matrix A) {
    free(A.arr);
}

void
divideandconquer(struct matrix A, struct matrix B, struct matrix C) {
    if (!(getncols(A) == getnrows(B) && getnrows(C) == getnrows(A) && getncols(C) == getncols(B))) {
        error_at_line(0, 0, __FILE__, __LINE__, "Matrix dimensions do not match");
        abort();
    }
    // assert that everything is an even number

    int ar = getnrows(A);
    int ac = getncols(A);
    int br = getnrows(B);
    int bc = getncols(B);

#define MINSIZE 1
    if (ar <= MINSIZE || ac <= MINSIZE || br <= MINSIZE || bc <= MINSIZE) {
        // base case of recursion
        matrixmul(A, B, C);
        return;
    }

    struct matrix A1 = splitrows(A, 0, 1, ar/2-1);
    struct matrix A2 = splitrows(A, ar/2, 1, ar-1);

    struct matrix A11 = splitcols(A1, 0, 1, ac/2-1);
    struct matrix A12 = splitcols(A1, ac/2, 1, ac-1);
    struct matrix A21 = splitcols(A2, 0, 1, ac/2-1);
    struct matrix A22 = splitcols(A2, ac/2, 1, ac-1);

    struct matrix B1 = splitrows(B, 0, 1, br/2-1);
    struct matrix B2 = splitrows(B, br/2, 1, br-1);

    struct matrix B11 = splitcols(B1, 0, 1, bc/2-1);
    struct matrix B12 = splitcols(B1, bc/2, 1, bc-1);
    struct matrix B21 = splitcols(B2, 0, 1, bc/2-1);
    struct matrix B22 = splitcols(B2, bc/2, 1, bc-1);

    int cr = getnrows(C);
    int cc = getncols(C);

    struct matrix C1 = splitrows(C, 0, 1, cr/2-1);
    struct matrix C2 = splitrows(C, cr/2, 1, cr-1);

    struct matrix C11 = splitcols(C1, 0, 1, cc/2-1);
    struct matrix C12 = splitcols(C1, cc/2, 1, cc-1);
    struct matrix C21 = splitcols(C2, 0, 1, cc/2-1);
    struct matrix C22 = splitcols(C2, cc/2, 1, cc-1);

    struct matrix tC11 = matrixalloc(getnrows(C11), getncols(C11));
    divideandconquer(A11, B11, tC11);
    divideandconquer(A12, B21, C11);
    matrixadd(tC11, C11, C11);
    matrixfree(tC11);

    struct matrix tC12 = matrixalloc(getnrows(C12), getncols(C12));
    divideandconquer(A11, B12, tC12);
    divideandconquer(A12, B22, C12);
    matrixadd(tC12, C12, C12);
    matrixfree(tC12);

    struct matrix tC21 = matrixalloc(getnrows(C21), getncols(C21));
    divideandconquer(A21, B11, tC21);
    divideandconquer(A22, B21, C21);
    matrixadd(tC21, C21, C21);
    matrixfree(tC21);

    struct matrix tC22 = matrixalloc(getnrows(C22), getncols(C22));
    divideandconquer(A21, B12, tC22);
    divideandconquer(A22, B22, C22);
    matrixadd(tC22, C22, C22);
    matrixfree(tC22);
}


