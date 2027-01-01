#pragma once

typedef struct {
    double x, y, z;
} Vector;

typedef struct {
    Vector left, right;
} VectorPair;

typedef struct {
    Vector unit;
    double norm;
} VectorNorm;

// Return `a + b`.
Vector vector_add(Vector a, Vector b);

// Return `a - b`.
Vector vector_sub(Vector a, Vector b);

// Return `s * v`.
Vector vector_mul(double s, Vector v);

// Return `v / s`.
Vector vector_div(Vector v, double s);

// Compute `a += b` in-place.
void vector_iadd(Vector *a, Vector b);

// Compute `a -= b` in-place.
void vector_isub(Vector *a, Vector b);

// Compute `v *= s` in-place.
void vector_imul(Vector *v, double s);

// Compute `v /= s` in-place.
void vector_idiv(Vector *v, double s);

// Return the component-wise absolute value.
Vector vector_abs(Vector v);

// Return the dot product.
double vector_dot(Vector a, Vector b);

// Return the 2-norm.
double vector_norm(Vector v);

// Return the squared 2-norm.
double vector_norm2(Vector v);

// Return the cross product.
Vector vector_cross(Vector a, Vector b);
