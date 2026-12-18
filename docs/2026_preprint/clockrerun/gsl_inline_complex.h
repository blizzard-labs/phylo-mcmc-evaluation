// Force-included (g++ -include) when building Historian on Linux. Historian spends most of its time in four
// one-line GSL complex functions; as calls into Ubuntu's libgsl they made it about 3x slower than the macOS
// build used in Experiment 2. These are the same formulas as GSL's complex/math.c, inlined: same-seed
// traces are identical to those of the plain build.
#pragma once
#include <gsl/gsl_complex.h>
#include <gsl/gsl_complex_math.h>
static inline gsl_complex inl_rect(double x, double y) { gsl_complex z; z.dat[0] = x; z.dat[1] = y; return z; }
static inline gsl_complex inl_add(gsl_complex a, gsl_complex b) { return inl_rect(a.dat[0] + b.dat[0], a.dat[1] + b.dat[1]); }
static inline gsl_complex inl_sub(gsl_complex a, gsl_complex b) { return inl_rect(a.dat[0] - b.dat[0], a.dat[1] - b.dat[1]); }
static inline gsl_complex inl_mul(gsl_complex a, gsl_complex b) {
  return inl_rect(a.dat[0] * b.dat[0] - a.dat[1] * b.dat[1], a.dat[0] * b.dat[1] + a.dat[1] * b.dat[0]); }
static inline gsl_complex inl_mul_real(gsl_complex a, double x) { return inl_rect(x * a.dat[0], x * a.dat[1]); }
#define gsl_complex_add inl_add
#define gsl_complex_sub inl_sub
#define gsl_complex_mul inl_mul
#define gsl_complex_mul_real inl_mul_real
