#include "matrix.h"

#include <assert.h>

_Static_assert(sizeof(Matrix) == sizeof(Vector[3]), "Matrix must be packed");

Vector matrix_vector(Matrix m, Vector v)
{
    return (Vector){
        vector_dot(m.x, v),
        vector_dot(m.y, v),
        vector_dot(m.z, v),
    };
}

Matrix matrix_matrix(Matrix a, Matrix b)
{
    Matrix b_t = matrix_transpose(b);
    return (Matrix){
        matrix_vector(b_t, a.x),
        matrix_vector(b_t, a.y),
        matrix_vector(b_t, a.z),
    };
}

Matrix matrix_transpose(Matrix m)
{
    return (Matrix){
        {m.x.x, m.y.x, m.z.x},
        {m.x.y, m.y.y, m.z.y},
        {m.x.z, m.y.z, m.z.z},
    };
}

double matrix_determinant(Matrix m)
{
    return vector_dot(m.x, vector_cross(m.y, m.z));
}

Matrix matrix_inverse(Matrix m)
{
    Matrix adj = {
        vector_cross(m.y, m.z),
        vector_cross(m.z, m.x),
        vector_cross(m.x, m.y),
    };

    double det = vector_dot(m.x, adj.x);
    return (Matrix){
        vector_div(adj.x, det),
        vector_div(adj.y, det),
        vector_div(adj.z, det),
    };
}
