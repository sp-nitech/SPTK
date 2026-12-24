// ------------------------------------------------------------------------ //
// Copyright 2021 SPTK Working Group                                        //
//                                                                          //
// Licensed under the Apache License, Version 2.0 (the "License");          //
// you may not use this file except in compliance with the License.         //
// You may obtain a copy of the License at                                  //
//                                                                          //
//     http://www.apache.org/licenses/LICENSE-2.0                           //
//                                                                          //
// Unless required by applicable law or agreed to in writing, software      //
// distributed under the License is distributed on an "AS IS" BASIS,        //
// WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied. //
// See the License for the specific language governing permissions and      //
// limitations under the License.                                           //
// ------------------------------------------------------------------------ //

#include "SPTK/math/toeplitz_plus_hankel_system_solver.h"

#include <cmath>    // std::fabs
#include <cstddef>  // std::size_t
#include <vector>   // std::vector

namespace {

const double kMinimumValueOfDeterminant(1e-6);

inline bool Invert2x2(double a0, double a1, double a2, double a3, double* inv0,
                      double* inv1, double* inv2, double* inv3) {
  const double determinant(a0 * a3 - a1 * a2);
  if (std::fabs(determinant) < kMinimumValueOfDeterminant) {
    return false;
  }
  const double inverse_of_determinant(1.0 / determinant);
  *inv0 = a3 * inverse_of_determinant;
  *inv1 = -a1 * inverse_of_determinant;
  *inv2 = -a2 * inverse_of_determinant;
  *inv3 = a0 * inverse_of_determinant;
  return true;
}

}  // namespace

namespace sptk {

ToeplitzPlusHankelSystemSolver::ToeplitzPlusHankelSystemSolver(
    int num_order, bool coefficients_modification)
    : num_order_(num_order),
      coefficients_modification_(coefficients_modification),
      is_valid_(true) {
  if (num_order_ < 0) {
    is_valid_ = false;
    return;
  }
}

bool ToeplitzPlusHankelSystemSolver::Run(
    const std::vector<double>& toeplitz_coefficient_vector,
    const std::vector<double>& hankel_coefficient_vector,
    const std::vector<double>& constant_vector,
    std::vector<double>* solution_vector,
    ToeplitzPlusHankelSystemSolver::Buffer* buffer) const {
  // Check inputs.
  const int length(num_order_ + 1);
  if (!is_valid_ ||
      toeplitz_coefficient_vector.size() !=
          static_cast<std::size_t>(2 * length - 1) ||
      hankel_coefficient_vector.size() !=
          static_cast<std::size_t>(2 * length - 1) ||
      constant_vector.size() != static_cast<std::size_t>(length) ||
      NULL == solution_vector || NULL == buffer) {
    return false;
  }

  // Prepare contiguous flat scratch buffers inside Buffer without changing ABI.
  if (solution_vector->size() != static_cast<std::size_t>(length)) {
    solution_vector->resize(length);
  }
  if (buffer->bar_.size() != static_cast<std::size_t>(4 * length)) {
    buffer->bar_.resize(4 * length);
  }
  if (buffer->g_.size() != static_cast<std::size_t>(4 * length)) {
    buffer->g_.resize(4 * length);
  }
  if (buffer->tmp_vector_.size() != static_cast<std::size_t>(2 * length)) {
    buffer->tmp_vector_.resize(2 * length);
  }

  double* r(&buffer->bar_[0]);
  double* x(&buffer->g_[0]);
  double* p(&buffer->tmp_vector_[0]);
  const double* c(&constant_vector[0]);

  // Step 0)
  {
    const double* t(&(toeplitz_coefficient_vector[0]));
    const double* h(&(hankel_coefficient_vector[0]));
    for (int i(0); i < length; ++i) {
      double* ri(r + 4 * i);
      ri[0] = t[num_order_ + i];
      ri[1] = h[num_order_ + i];
      ri[2] = h[num_order_ - i];
      ri[3] = t[num_order_ - i];
    }

    if (coefficients_modification_) {
      const double d0(t[num_order_]);
      for (int i(0); i < length; i += 2) {
        double* ri(r + 4 * i);
        ri[0] += d0;
        ri[3] += d0;
      }
      for (int i((0 == num_order_ % 2) ? 0 : 1); i < length; i += 2) {
        double* ri(r + 4 * i);
        ri[1] -= d0;
        ri[2] -= d0;
      }
    }
  }

  // Step 1)
  double vx0(r[0]);
  double vx1(r[1]);
  double vx2(r[2]);
  double vx3(r[3]);
  {
    x[0] = 1.0;
    x[1] = 0.0;
    x[2] = 0.0;
    x[3] = 1.0;

    double inv0, inv1, inv2, inv3;
    if (!Invert2x2(vx0, vx1, vx2, vx3, &inv0, &inv1, &inv2, &inv3)) {
      return false;
    }
    const double bar0(c[0]);
    const double bar1(c[length - 1]);
    p[0] = inv0 * bar0 + inv1 * bar1;
    p[1] = inv2 * bar0 + inv3 * bar1;
  }

  // Step 2)
  for (int i(1); i < length; ++i) {
    // a) & b) Calculate E_x and \bar{e}_p in a single pass over R[i - j].
    double ex0(0.0), ex1(0.0), ex2(0.0), ex3(0.0);
    double ep0(0.0), ep1(0.0);
    for (int j(0); j < i; ++j) {
      const double* rk(r + 4 * (i - j));
      const double r0(rk[0]);
      const double r1(rk[1]);
      const double r2(rk[2]);
      const double r3(rk[3]);

      const double* xj(x + 4 * j);
      const double x0(xj[0]);
      const double x1(xj[1]);
      const double x2(xj[2]);
      const double x3(xj[3]);
      ex0 += r0 * x0 + r1 * x2;
      ex1 += r0 * x1 + r1 * x3;
      ex2 += r2 * x0 + r3 * x2;
      ex3 += r2 * x1 + r3 * x3;

      const double* pj(p + 2 * j);
      const double p0(pj[0]);
      const double p1(pj[1]);
      ep0 += r0 * p0 + r1 * p1;
      ep1 += r2 * p0 + r3 * p1;
    }

    // c) Calculate B_x = inv(CrossTranspose(V_x)) * E_x.
    double inv0, inv1, inv2, inv3;
    if (!Invert2x2(vx3, vx2, vx1, vx0, &inv0, &inv1, &inv2, &inv3)) {
      return false;
    }
    const double bx0(inv0 * ex0 + inv1 * ex2);
    const double bx1(inv0 * ex1 + inv1 * ex3);
    const double bx2(inv2 * ex0 + inv3 * ex2);
    const double bx3(inv2 * ex1 + inv3 * ex3);

    // d) Update X in place using symmetric (j, i - j) pairs.
    for (int j(1), k(i - 1); j <= k; ++j, --k) {
      double* xj(x + 4 * j);
      const double a0(xj[0]);
      const double a1(xj[1]);
      const double a2(xj[2]);
      const double a3(xj[3]);
      if (j < k) {
        double* xk(x + 4 * k);
        const double b0(xk[0]);
        const double b1(xk[1]);
        const double b2(xk[2]);
        const double b3(xk[3]);
        xj[0] = a0 - (b3 * bx0 + b2 * bx2);
        xj[1] = a1 - (b3 * bx1 + b2 * bx3);
        xj[2] = a2 - (b1 * bx0 + b0 * bx2);
        xj[3] = a3 - (b1 * bx1 + b0 * bx3);
        xk[0] = b0 - (a3 * bx0 + a2 * bx2);
        xk[1] = b1 - (a3 * bx1 + a2 * bx3);
        xk[2] = b2 - (a1 * bx0 + a0 * bx2);
        xk[3] = b3 - (a1 * bx1 + a0 * bx3);
      } else {
        xj[0] = a0 - (a3 * bx0 + a2 * bx2);
        xj[1] = a1 - (a3 * bx1 + a2 * bx3);
        xj[2] = a2 - (a1 * bx0 + a0 * bx2);
        xj[3] = a3 - (a1 * bx1 + a0 * bx3);
      }
    }
    double* xi(x + 4 * i);
    xi[0] = -bx0;
    xi[1] = -bx1;
    xi[2] = -bx2;
    xi[3] = -bx3;

    // d') Update V_x -= CrossTranspose(E_x) * B_x.
    vx0 -= ex3 * bx0 + ex2 * bx2;
    vx1 -= ex3 * bx1 + ex2 * bx3;
    vx2 -= ex1 * bx0 + ex0 * bx2;
    vx3 -= ex1 * bx1 + ex0 * bx3;

    // e) Calculate \bar{g}.
    if (!Invert2x2(vx3, vx2, vx1, vx0, &inv0, &inv1, &inv2, &inv3)) {
      return false;
    }
    const double tv0(c[i] - ep0);
    const double tv1(c[length - 1 - i] - ep1);
    const double g0(inv0 * tv0 + inv1 * tv1);
    const double g1(inv2 * tv0 + inv3 * tv1);

    // f) Update \bar{p}.
    for (int j(0); j < i; ++j) {
      const double* xk(x + 4 * (i - j));
      double* pj(p + 2 * j);
      pj[0] += xk[3] * g0 + xk[2] * g1;
      pj[1] += xk[1] * g0 + xk[0] * g1;
    }
    p[2 * i] = g0;
    p[2 * i + 1] = g1;
  }

  // Step 3)
  {
    double* a(&((*solution_vector)[0]));
    for (int i(0); i < length; ++i) {
      a[i] = p[2 * i];
    }
  }

  return true;
}

}  // namespace sptk
