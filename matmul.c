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
    for (int i = 0; i < getnrows(A); i++) {
        for (int j = 0; j < getncols(A); j++) {
            mtype a = mget(A, i, j);
            mtype b = mget(B, i, j);
            mset(C, i, j, a + b);
        }
    }
}

void
matrixmul(struct matrix A, struct matrix B, struct matrix C) {
    if (!(getncols(A) == getnrows(B) && getnrows(C) == getnrows(A) && getncols(C) == getncols(B))) {
        error_at_line(0, 0, __FILE__, __LINE__, "Matrix dimensions do not match");
        abort();
    }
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
divideandconquer(struct matrix A, struct matrix B, struct matrix C) {
    if (getncols(A) != getnrows(B)) {
        // error
    }

    int ar = getnrows(A);
    int ac = getncols(A);
    int br = getnrows(B);
    int bc = getncols(B);

    int k = 1;
    if (ar <= k || ac <= k || br <= k || bc <= k) {
        matrixmul(A, B, C);
        return C;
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

    int cr = ar;
    int cc = bc;

    struct matrix C1 = splitrows(C, 0, 1, cr/2-1);
    struct matrix C2 = splitrows(C, cr/2, 1, cr-1);

    struct matrix C11 = splitcols(C1, 0, 1, cc/2-1);
    struct matrix C12 = splitcols(C1, cc/2, 1, cc-1);
    struct matrix C21 = splitcols(C2, 0, 1, cc/2-1);
    struct matrix C22 = splitcols(C2, cc/2, 1, cc-1);


}


