#include "face.h"

void face_average(void *avg_, const void *lhs_, const void *rhs_, int len)
{
    double *avg = avg_;
    const double *lhs = lhs_;
    const double *rhs = rhs_;
    for (int i = 0; i < len; i++) {
        avg[i] = (lhs[i] + rhs[i]) / 2;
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
