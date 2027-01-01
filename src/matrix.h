#pragma once

#include "vector.h"

typedef struct {
    Vector x, y, z;  // rows
} Matrix;

// Return the matrix-vector product.
Vector matrix_vector(Matrix m, Vector v);

// Return the matrix-matrix product.
Matrix matrix_matrix(Matrix a, Matrix b);

// Return the transpose.
Matrix matrix_transpose(Matrix m);

// Return the determinant.
double matrix_determinant(Matrix m);

// Return the inverse; the matrix must not be singular.
Matrix matrix_inverse(Matrix m);
