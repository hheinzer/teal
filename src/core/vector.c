#include "vector.h"

#include <assert.h>
#include <math.h>

_Static_assert(sizeof(Vector) == sizeof(double[3]), "Vector must be packed");

Vector vector_add(Vector a, Vector b)
{
    return (Vector){
        a.x + b.x,
        a.y + b.y,
        a.z + b.z,
    };
}

Vector vector_sub(Vector a, Vector b)
{
    return (Vector){
        a.x - b.x,
        a.y - b.y,
        a.z - b.z,
    };
}

Vector vector_mul(double s, Vector v)
{
    return (Vector){
        s * v.x,
        s * v.y,
        s * v.z,
    };
}

Vector vector_div(Vector v, double s)
{
    assert(s != 0);
    return (Vector){
        v.x / s,
        v.y / s,
        v.z / s,
    };
}

void vector_iadd(Vector *a, Vector b)
{
    assert(a);
    a->x += b.x;
    a->y += b.y;
    a->z += b.z;
}

void vector_isub(Vector *a, Vector b)
{
    assert(a);
    a->x -= b.x;
    a->y -= b.y;
    a->z -= b.z;
}

void vector_imul(Vector *v, double s)
{
    assert(v);
    v->x *= s;
    v->y *= s;
    v->z *= s;
}

void vector_idiv(Vector *v, double s)
{
    assert(v && s != 0);
    v->x /= s;
    v->y /= s;
    v->z /= s;
}

Vector vector_abs(Vector v)
{
    return (Vector){
        fabs(v.x),
        fabs(v.y),
        fabs(v.z),
    };
}

double vector_dot(Vector a, Vector b)
{
    return (a.x * b.x) + (a.y * b.y) + (a.z * b.z);
}

double vector_norm(Vector v)
{
    return sqrt(vector_dot(v, v));
}

double vector_norm2(Vector v)
{
    return vector_dot(v, v);
}

Vector vector_cross(Vector a, Vector b)
{
    return (Vector){
        (a.y * b.z) - (a.z * b.y),
        (a.z * b.x) - (a.x * b.z),
        (a.x * b.y) - (a.y * b.x),
    };
}
