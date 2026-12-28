#pragma once

#include "vector.h"

void face_average(void *avg, const void *lhs, const void *rhs, int len);

void face_correct(Vector *gradient_m, const double *primitive_l, const double *primitive_r,
                  VectorNorm correction, int stride);

void face_reconstruct(double *primitive_k, const double *primitive, const Vector *gradient,
                      Vector offset, int stride);
