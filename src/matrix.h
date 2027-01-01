#pragma once

#include "vector.h"

typedef struct {
    Vector x, y, z;  // rows
} Matrix;

// Return the matrix-vector product.
Vector matrix_vector(Matrix mat, Vector vec);

// Return the matrix-matrix product.
Matrix matrix_matrix(Matrix lhs, Matrix rhs);

// Return the transpose.
Matrix matrix_transpose(Matrix mat);

// Return the determinant.
double matrix_determinant(Matrix mat);

// Return the inverse; the matrix must not be singular.
Matrix matrix_inverse(Matrix mat);
