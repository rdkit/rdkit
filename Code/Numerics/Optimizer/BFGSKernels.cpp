//
//  Copyright (C) 2026 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
// Scalar implementation of the BFGS kernels. Builds with RDK_USE_HIGHWAY use
// BFGSKernelsHwy.cpp instead.
//
#include "BFGSOpt.h"

namespace BFGSOpt::detail {

double initDirection(unsigned int dim, const double *grad, double *xi,
                     const double *pos) {
  double sum = 0.0;
  for (unsigned int i = 0; i < dim; i++) {
    xi[i] = -grad[i];
    sum += pos[i] * pos[i];
  }
  return sum;
}

UpdateDots hessianTimesDGrad(unsigned int dim, const double *invHessian,
                             const double *dGrad, const double *xi,
                             double *hessDGrad) {
  UpdateDots dots;
  symmMatVecMul(dim, invHessian, dGrad, hessDGrad, false);
  for (unsigned int i = 0; i < dim; i++) {
    dots.fac += dGrad[i] * xi[i];
    dots.fae += dGrad[i] * hessDGrad[i];
    dots.sumDGrad += dGrad[i] * dGrad[i];
    dots.sumXi += xi[i] * xi[i];
  }
  return dots;
}

void updateInverseHessian(unsigned int dim, double *invHessian,
                          UpdateVectors v, UpdateVectors scaled,
                          const double *grad, double *newXi) {
  // Scale the factor with the smaller index on both sides of the diagonal
  // to keep the matrix exactly symmetric without strided mirror writes.
  std::fill_n(newXi, dim, 0.0);
  for (unsigned int i = 0; i < dim; ++i) {
    double *row = invHessian + static_cast<std::size_t>(i) * dim;
    for (unsigned int j = 0; j < i; ++j) {
      row[j] += scaled.xi[j] * v.xi[i] - scaled.hessDGrad[j] * v.hessDGrad[i] +
                scaled.dGrad[j] * v.dGrad[i];
    }
    for (unsigned int j = i; j < dim; ++j) {
      row[j] += scaled.xi[i] * v.xi[j] - scaled.hessDGrad[i] * v.hessDGrad[j] +
                scaled.dGrad[i] * v.dGrad[j];
    }
    const double gradi = grad[i];
    for (unsigned int j = 0; j < dim; ++j) {
      newXi[j] -= row[j] * gradi;
    }
  }
}

void newDirection(unsigned int dim, const double *invHessian,
                  const double *grad, double *xi) {
  symmMatVecMul(dim, invHessian, grad, xi, true);
}

}  // namespace BFGSOpt::detail
