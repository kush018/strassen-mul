#include "matrix.h"
#include "matmul.h"
#include "profiler.h"

#include <time.h>
#include <sys/param.h>
#include <stdlib.h>
#include <error.h>
#include <errno.h>

void
matrix_add(matrix D, matrix S0, matrix S1) {
#ifdef DEBUG
    if (!(matrix_rows(D) == matrix_rows(S0) && matrix_rows(S0) == matrix_rows(S1) &&
          matrix_cols(D) == matrix_cols(S0) && matrix_cols(S0) == matrix_cols(S1))) {
            error_at_line(0, 0, __FILE__, __LINE__, "%s: Matrix dimensions do not match", __FUNCTION__);
            abort();
    }
#endif
    int rows = matrix_rows(D);
    int cols = matrix_cols(D);
    for (int i = 0; i < rows; i++) {
        for (int j = 0; j < cols; j++) {
            int sum = matrix_get(S0, i, j) + matrix_get(S1, i, j);
            matrix_set(D, i, j, sum);
        }
    }
}

void
matrix_sub(matrix D, matrix S0, matrix S1) {
#ifdef DEBUG
    if (!(matrix_rows(D) == matrix_rows(S0) && matrix_rows(S0) == matrix_rows(S1) &&
          matrix_cols(D) == matrix_cols(S0) && matrix_cols(S0) == matrix_cols(S1))) {
            error_at_line(0, 0, __FILE__, __LINE__, "%s: Matrix dimensions do not match", __FUNCTION__);
            abort();
    }
#endif
    int rows = matrix_rows(D);
    int cols = matrix_cols(D);
    for (int i = 0; i < rows; i++) {
        for (int j = 0; j < cols; j++) {
            int diff = matrix_get(S0, i, j) - matrix_get(S1, i, j);
            matrix_set(D, i, j, diff);
        }
    }
}

void 
matrix_copy(matrix D, matrix S) {
#ifdef DEBUG
    if (!(matrix_rows(D) == matrix_rows(S) && matrix_cols(D) == matrix_cols(S))) {
        error_at_line(0, 0, __FILE__, __LINE__, "%s: Matrix dimensions do not match", __FUNCTION__);
        abort();
    }
#endif
    int rows = matrix_rows(D);
    int cols = matrix_cols(D);
    for (int i = 0; i < rows; i++) {
        for (int j = 0; j < cols; j++) {
            int val = matrix_get(S, i, j);
            matrix_set(D, i, j, val);
        }
    }
}

void 
matrix_mul(matrix D, matrix S0, matrix S1) {
    PROFILE_START_TIMER();
#ifdef DEBUG
    if (!(matrix_rows(D) == matrix_rows(S0) && matrix_cols(D) == matrix_cols(S1) &&
        matrix_cols(S0) == matrix_rows(S1) )) {
            error_at_line(0, 0, __FILE__, __LINE__, "%s: Matrix dimensions do not match", __FUNCTION__);
            abort();
        }
#endif
    int p = matrix_rows(S0);
    int q = matrix_cols(S0);
    int r = matrix_cols(S1);
    for (int i = 0; i < p; i++) {
        for (int j = 0; j < r; j++) {
            int sum = 0;
            for (int k = 0; k < q; k++) {
                sum += matrix_get(S0, i, k) * matrix_get(S1, k, j);
            }
            matrix_set(D, i, j, sum);
        }
    }
    PROFILE_END_TIMER();
}

#ifndef STRASSEN_MINSIZE
#define STRASSEN_MINSIZE 32
#endif

#ifdef DEBUG
static mtype *matrix_strassen_memend;
#endif
static void _matrix_strassen(matrix D, matrix S0, matrix S1, mtype *mem);

void 
matrix_strassen(matrix D, matrix S0, matrix S1) {
    PROFILE_START_TIMER();
#ifdef DEBUG
    if (!(matrix_rows(D) == matrix_rows(S0) && matrix_cols(D) == matrix_cols(S1) &&
        matrix_cols(S0) == matrix_rows(S1) )) {
            error_at_line(0, 0, __FILE__, __LINE__, "%s: Matrix dimensions do not match", __FUNCTION__);
            abort();
        }
#endif
    int p = matrix_rows(S0);
    int q = matrix_cols(S0);
    int r = matrix_cols(S1);

    size_t mem_need = 0;
    while (MIN(MIN(p, q), r) > STRASSEN_MINSIZE) {
        p = (p+1)/2;
        q = (q+1)/2;
        r = (r+1)/2;
        mem_need += (p*q + q*r + p*r);
    }

    if (mem_need > 0) {
        mtype *mem = malloc(sizeof(mtype) * mem_need);
        if (mem == NULL) {
            error_at_line(0, errno, __FILE__, __LINE__, "%s: malloc: Memory allocation failed", __FUNCTION__);
            abort();
        }
#ifdef DEBUG
        matrix_strassen_memend = mem + mem_need;
#endif
        _matrix_strassen(D, S0, S1, mem);
        free(mem);
    } else {
        matrix_mul(D, S0, S1);
    }
    PROFILE_END_TIMER();
}

static void
_matrix_strassen(matrix C, matrix A, matrix B, mtype *mem) {
#ifdef DEBUG
    if (!(matrix_rows(C) == matrix_rows(A) && matrix_cols(C) == matrix_cols(B) &&
        matrix_cols(A) == matrix_rows(B) )) {
            error_at_line(0, 0, __FILE__, __LINE__, "%s: Matrix dimensions do not match", __FUNCTION__);
            abort();
        }
#endif
    int p = matrix_rows(A);
    int q = matrix_cols(A);
    int r = matrix_cols(B);

    if (MIN(MIN(p, q), r) <= STRASSEN_MINSIZE) {
        matrix_mul(C, A, B);
        return;
    }

    int ppad = (p+1)/2*2;
    int qpad = (q+1)/2*2;
    int rpad = (r+1)/2*2;

    matrix A11 = matrix_slice(A, 0,      ppad/2, 0,      qpad/2);
    matrix A12 = matrix_slice(A, 0,      ppad/2, qpad/2, qpad  );
    matrix A21 = matrix_slice(A, ppad/2, ppad,   0,      qpad/2);
    matrix A22 = matrix_slice(A, ppad/2, ppad,   qpad/2, qpad );

    matrix B11 = matrix_slice(B, 0,      qpad/2, 0,      rpad/2);
    matrix B12 = matrix_slice(B, 0,      qpad/2, rpad/2, rpad  );
    matrix B21 = matrix_slice(B, qpad/2, qpad,   0,      rpad/2);
    matrix B22 = matrix_slice(B, qpad/2, qpad,   rpad/2, rpad  );

    matrix C11 = matrix_slice(C, 0,      ppad/2, 0,      rpad/2);
    matrix C12 = matrix_slice(C, 0,      ppad/2, rpad/2, rpad  );
    matrix C21 = matrix_slice(C, ppad/2, ppad,   0,      rpad/2);
    matrix C22 = matrix_slice(C, ppad/2, ppad,   rpad/2, rpad  );

    matrix A00 = matrix_new(mem, ppad/2, qpad/2);
    mem += ppad/2 * qpad/2;
    matrix B00 = matrix_new(mem, qpad/2, rpad/2);
    mem += qpad/2 * rpad/2;
    matrix C00 = matrix_new(mem, ppad/2, rpad/2);
    mem += ppad/2 * rpad/2;
#ifdef DEBUG
    if (mem > matrix_strassen_memend) {
        error_at_line(0, 0, __FILE__, __LINE__, "%s: Ran out of memory", __FUNCTION__);
        abort();
    }
#endif

    // P1 = A11 * (B12 - B22)
    // C22 = C12 = P1
    matrix_sub(B00, B12, B22);
    _matrix_strassen(C00, A11, B00, mem);
    matrix_copy(C12, C00);
    matrix_copy(C22, C00);

    // P4 = A22 * (B21 - B11)
    // C11 = C21 = P4
    matrix_sub(B00, B21, B11);
    _matrix_strassen(C00, A22, B00, mem);
    matrix_copy(C11, C00);
    matrix_copy(C21, C00);

    // P5 = (A11 + A22) * (B11 + B22)
    // C11 += P5; C22 += P5
    matrix_add(A00, A11, A22);
    matrix_add(B00, B11, B22);
    _matrix_strassen(C00, A00, B00, mem);
    matrix_add(C11, C11, C00);
    matrix_add(C22, C22, C00);

    // P3 = (A21 + A22) * B11
    // C21 += P3; C22 -= P3
    matrix_add(A00, A21, A22);
    _matrix_strassen(C00, A00, B11, mem);
    matrix_add(C21, C21, C00);
    matrix_sub(C22, C22, C00);

    // P2 = (A11 + A12) * B22
    // C11 -= P2; C12 += P2
    matrix_add(A00, A11, A12);
    _matrix_strassen(C00, A00, B22, mem);
    matrix_sub(C11, C11, C00);
    matrix_add(C12, C12, C00);

    // P6 = (A12 - A22) * (B21 + B22)
    // C11 += P6
    matrix_sub(A00, A12, A22);
    matrix_add(B00, B21, B22);
    _matrix_strassen(C00, A00, B00, mem);
    matrix_add(C11, C11, C00);

    // P7 = (A11 - A21) * (B11 + B12)
    // C22 -= P7
    matrix_sub(A00, A11, A21);
    matrix_add(B00, B11, B12);
    _matrix_strassen(C00, A00, B00, mem);
    matrix_sub(C22, C22, C00);
}

