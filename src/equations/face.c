#include "face.h"

void face_average(void *avg_, const void *a_, const void *b_, int len)
{
    double *avg = avg_;
    const double *a = a_;
    const double *b = b_;
    for (int i = 0; i < len; i++) {
        avg[i] = (a[i] + b[i]) / 2;
    }
}

void face_correct(Vector *gradient_m, const double *primitive_l,
                  const double *primitive_r, VectorNorm correction, int stride)
{
    for (int i = 0; i < stride; i++) {
        double projection = vector_dot(gradient_m[i], correction.unit);
        double adjust =
            projection - ((primitive_r[i] - primitive_l[i]) / correction.norm);
        vector_isub(&gradient_m[i], vector_mul(adjust, correction.unit));
    }
}

void face_reconstruct(double *primitive_k, const double *primitive,
                      const Vector *gradient, Vector offset, int stride)
{
    for (int i = 0; i < stride; i++) {
        primitive_k[i] = primitive[i] + vector_dot(gradient[i], offset);
    }
}
