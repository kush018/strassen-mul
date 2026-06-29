
#ifndef _MATMUL_H
#define _MATMUL_H

#include "matrix.h"

void matrixadd(struct matrix A, struct matrix B, struct matrix C);
void matrixsub(struct matrix A, struct matrix B, struct matrix C);
void matrixmul(struct matrix A, struct matrix B, struct matrix C);
void matrixscale(struct matrix A, struct matrix B, mtype x);

void divideandconquer(struct matrix A, struct matrix B, struct matrix C);
void strassenmul(struct matrix A, struct matrix B, struct matrix C);
void strassenmul_padded(struct matrix A, struct matrix B, struct matrix C);

struct matrix matrixalloc(int nrows, int ncols);
void matrixfree(struct matrix A);

#endif
