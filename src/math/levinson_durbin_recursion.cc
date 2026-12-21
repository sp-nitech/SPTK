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

#include "SPTK/math/levinson_durbin_recursion.h"

#include <cmath>    // std::fabs, std::isnan, std::sqrt
#include <cstddef>  // std::size_t
#include <vector>   // std::vector

namespace sptk {

LevinsonDurbinRecursion::LevinsonDurbinRecursion(int num_order)
    : num_order_(num_order), is_valid_(true) {
  if (num_order_ < 0) {
    is_valid_ = false;
    return;
  }
}

bool LevinsonDurbinRecursion::Run(
    const std::vector<double>& autocorrelation,
    std::vector<double>* linear_predictive_coefficients, bool* is_stable,
    LevinsonDurbinRecursion::Buffer* buffer) const {
  // Check inputs.
  const int length(num_order_ + 1);
  if (!is_valid_ ||
      autocorrelation.size() != static_cast<std::size_t>(length) ||
      NULL == linear_predictive_coefficients || NULL == is_stable ||
      NULL == buffer) {
    return false;
  }

  // Prepare memories.
  if (linear_predictive_coefficients->size() !=
      static_cast<std::size_t>(length)) {
    linear_predictive_coefficients->resize(length);
  }

  *is_stable = true;

  const double* r(autocorrelation.data());
  double* a(linear_predictive_coefficients->data());

  // Set initial condition.
  a[0] = 0.0;
  double e(r[0]);
  if (0.0 == e || std::isnan(e)) {
    return false;
  }

  // Perform Durbin's iterative algorithm in-place using symmetric pair updates.
  for (int i(1); i < length; ++i) {
    double k(-r[i]);
    for (int j(1); j < i; ++j) {
      k -= a[j] * r[i - j];
    }
    k /= e;

    if (1.0 <= std::fabs(k)) {
      *is_stable = false;
    }

    const int pair_limit((i + 1) / 2);
    for (int j(1); j < pair_limit; ++j) {
      const double aj(a[j]);
      const double aij(a[i - j]);
      a[j] = aj + k * aij;
      a[i - j] = aij + k * aj;
    }
    if (0 == (i % 2)) {
      const int mid(i / 2);
      const double am(a[mid]);
      a[mid] = am + k * am;
    }
    a[i] = k;

    e *= 1.0 - k * k;
    if (0.0 == e || std::isnan(e)) {
      return false;
    }
  }

  // Set gain.
  a[0] = std::sqrt(e);

  return true;
}

bool LevinsonDurbinRecursion::Run(
    std::vector<double>* input_and_output, bool* is_stable,
    LevinsonDurbinRecursion::Buffer* buffer) const {
  if (NULL == input_and_output || NULL == buffer) return false;
  buffer->c_.assign(input_and_output->begin(), input_and_output->end());
  return Run(buffer->c_, input_and_output, is_stable, buffer);
}

}  // namespace sptk
