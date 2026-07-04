
#ifndef _MATMUL_H
#define _MATMUL_H

#include "matrix.h"

void matrix_add(matrix D, matrix S0, matrix S1);
void matrix_sub(matrix D, matrix S0, matrix S1);
void matrix_copy(matrix D, matrix S);
void matrix_mul(matrix D, matrix S0, matrix S1);

void matrix_strassen(matrix D, matrix S0, matrix S1);

#endif
