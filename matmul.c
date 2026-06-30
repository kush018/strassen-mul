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
matrixsub(struct matrix A, struct matrix B, struct matrix C) {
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
            mset(C, i, j, a - b);
        }
    }
}

void
matrixscale(struct matrix A, struct matrix B, mtype x) {
    if (!(getnrows(A) == getnrows(B) && getncols(A) == getncols(B))) {
        error_at_line(0, 0, __FILE__, __LINE__, "Matrix dimensions do not match");
        abort();
    }
    for (int i = 0; i < getnrows(A); i++) {
        for (int j = 0; j < getncols(A); j++) {
            mtype a = mget(A, i, j);
            mset(B, i, j, a*x);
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
    int ar = getnrows(A);
    int ac = getncols(A);
    int br = getnrows(B);
    int bc = getncols(B);
    int cr = getnrows(C);
    int cc = getncols(C);

    if (!(ac == br && cr == ar && cc == bc)) {
        error_at_line(0, 0, __FILE__, __LINE__, "Matrix dimensions do not match");
        abort();
    }

#define MINSIZE 32
    if (ar <= MINSIZE || ac <= MINSIZE || br <= MINSIZE || bc <= MINSIZE) {
        // base case of recursion
        matrixmul(A, B, C);
        return;
    }
#undef MINSIZE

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

void 
strassenmul_padded(struct matrix A, struct matrix B, struct matrix C) {
        if (!(getncols(A) == getnrows(B) && getnrows(C) == getnrows(A) && getncols(C) == getncols(B))) {
        error_at_line(0, 0, __FILE__, __LINE__, "Matrix dimensions do not match");
        abort();
    }

    int maxdim = 0;    
    if (getnrows(A) > maxdim)
        maxdim = getnrows(A);
    if (getncols(A) > maxdim)
        maxdim = getncols(A);
    if (getncols(B) > maxdim)
        maxdim = getncols(B);

    int newdim = 1;
    while (maxdim) {
        maxdim >>= 1;
        newdim <<= 1;
    }

    struct matrix Apad = zeropad(A, 0, newdim - getnrows(A), 0, newdim - getncols(A));
    struct matrix Bpad = zeropad(B, 0, newdim - getnrows(B), 0, newdim - getncols(B));
    struct matrix Cpad = zeropad(C, 0, newdim - getnrows(C), 0, newdim - getncols(C));

    strassenmul(Apad, Bpad, Cpad);

}

void
strassenmul(struct matrix A, struct matrix B, struct matrix C) {

    int ar = getnrows(A);
    int ac = getncols(A);
    int br = getnrows(B);
    int bc = getncols(B);
    int cr = getnrows(C);
    int cc = getncols(C);

    if (!(ar == ac && ac == br && br == bc && bc == cr && cr == cc)) {
        error_at_line(0, 0, __FILE__, __LINE__, "A, B and C must all be square matrices with equal dimension");
        abort();
    }

    int dim = ar;

#define MINSIZE 16
    if (dim <= MINSIZE) {
        // base case of recursion
        matrixmul(A, B, C);
        return;
    }
#undef MINSIZE

    if (dim % 2 != 0) {
        error_at_line(0, 0, __FILE__, __LINE__, "A, B and C must all have an even numbered dimension");
        abort();
    }

    int subdim = dim / 2;

    struct matrix A1 = splitrows(A, 0, 1, dim/2-1);
    struct matrix A2 = splitrows(A, dim/2, 1, dim-1);

    struct matrix A11 = splitcols(A1, 0, 1, dim/2-1);
    struct matrix A12 = splitcols(A1, dim/2, 1, dim-1);
    struct matrix A21 = splitcols(A2, 0, 1, dim/2-1);
    struct matrix A22 = splitcols(A2, dim/2, 1, dim-1);

    struct matrix B1 = splitrows(B, 0, 1, dim/2-1);
    struct matrix B2 = splitrows(B, dim/2, 1, dim-1);

    struct matrix B11 = splitcols(B1, 0, 1, dim/2-1);
    struct matrix B12 = splitcols(B1, dim/2, 1, dim-1);
    struct matrix B21 = splitcols(B2, 0, 1, dim/2-1);
    struct matrix B22 = splitcols(B2, dim/2, 1, dim-1);

    struct matrix C1 = splitrows(C, 0, 1, dim/2-1);
    struct matrix C2 = splitrows(C, dim/2, 1, dim-1);

    struct matrix C11 = splitcols(C1, 0, 1, dim/2-1);
    struct matrix C12 = splitcols(C1, dim/2, 1, dim-1);
    struct matrix C21 = splitcols(C2, 0, 1, dim/2-1);
    struct matrix C22 = splitcols(C2, dim/2, 1, dim-1);

    int unit_size = subdim * subdim;
    mtype *buffers = malloc(9 * unit_size * sizeof(mtype));
    if (buffers == NULL) {
        error_at_line(0, 0, __FILE__, __LINE__, "Call to malloc() failed");
        abort();
    }

    // S1 = B12 - B22
    struct matrix S1 = newmatrix(buffers, unit_size, subdim, subdim);
    matrixsub(B12, B22, S1);
    // P1 = A11 * S1
    struct matrix P1 = newmatrix(buffers + unit_size, unit_size, subdim, subdim);
    strassenmul(A11, S1, P1);
    // HINT: FREE(S1)

    // S2 = A11 + A12
    struct matrix S2 = S1;
    matrixadd(A11, A12, S2);
    // P2 = S2 * B22
    struct matrix P2 = newmatrix(buffers + 2*unit_size, unit_size, subdim, subdim);
    strassenmul(S2, B22, P2);
    // HINT: FREE(S2)

    // S3 = A21 + A22
    struct matrix S3 = S2;
    matrixadd(A21, A22, S3);
    // P3 = S3 * B11
    struct matrix P3 = newmatrix(buffers + 3*unit_size, unit_size, subdim, subdim);
    strassenmul(S3, B11, P3);
    // HINT: FREE(S3)

    // S4 = B21 - B11
    struct matrix S4 = S3;
    matrixsub(B21, B11, S4);
    // P4 = A22 * S4
    struct matrix P4 = newmatrix(buffers + 4*unit_size, unit_size, subdim, subdim);
    strassenmul(A22, S4, P4);
    // HINT: FREE(S4)

    // S5 = A11 + A22
    struct matrix S5 = S4;
    matrixadd(A11, A22, S5);
    // S6 = B11 + B22
    struct matrix S6 = newmatrix(buffers + 5*unit_size, unit_size, subdim, subdim);
    matrixadd(B11, B22, S6);
    // P5 = S5 * S6
    struct matrix P5 = newmatrix(buffers + 6*unit_size, unit_size, subdim, subdim);
    strassenmul(S5, S6, P5);
    // HINT: FREE(S5)
    // HINT: FREE(S6)

    // S7 = A12 - A22
    struct matrix S7 = S5;
    matrixsub(A12, A22, S7);
    // S8 = B21 + B22
    struct matrix S8 = S6;
    matrixadd(B21, B22, S8);
    // P6 = S7 * S8
    struct matrix P6 = newmatrix(buffers + 7*unit_size, unit_size, subdim, subdim);
    strassenmul(S7, S8, P6);
    // HINT: FREE(S7)
    // HINT: FREE(S8)

    // S9 = A11 - A21
    struct matrix S9 = S7;
    matrixsub(A11, A21, S9);
    // S10 = B11 + B12
    struct matrix S10 = S8;
    matrixadd(B11, B12, S10);
    // P7 = S9 * S10
    struct matrix P7 = newmatrix(buffers + 8*unit_size, unit_size, subdim, subdim);
    strassenmul(S9, S10, P7);
    // HINT: FREE(S9)
    // HINT: FREE(S10)
    
    // C11 = P5 + P4 - P2 + P6
    matrixadd(P5, P4, C11);
    matrixadd(C11, P6, C11);
    matrixsub(C11, P2, C11);
    // HINT: FREE(P6)

    // C12 = P1 + P2
    matrixadd(P1, P2, C12);
    // HINT: FREE(P2)

    // C21 = P3 + P4
    matrixadd(P3, P4, C21);
    // HINT: FREE(P4)

    // C22 = P5 + P1 - P3 - P7
    matrixadd(P5, P1, C22);
    matrixsub(C22, P3, C22);
    matrixsub(C22, P7, C22);
    // HINT: FREE(P5)
    // HINT: FREE(P1)
    // HINT: FREE(P3)
    // HINT: FREE(P7)

    free(buffers);
}


