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

#include "SPTK/math/frequency_transform.h"

#include <algorithm>  // std::copy, std::fill
#include <cstddef>    // std::size_t
#include <vector>     // std::vector

namespace sptk {

FrequencyTransform::FrequencyTransform(int num_input_order,
                                       int num_output_order, double alpha)
    : num_input_order_(num_input_order),
      num_output_order_(num_output_order),
      alpha_(alpha),
      is_valid_(true) {
  if (num_input_order_ < 0 || num_output_order_ < 0 ||
      !sptk::IsValidAlpha(alpha_)) {
    is_valid_ = false;
    return;
  }
}

bool FrequencyTransform::Run(const std::vector<double>& minimum_phase_sequence,
                             std::vector<double>* warped_sequence,
                             FrequencyTransform::Buffer* buffer) const {
  // Check inputs.
  const int input_length(num_input_order_ + 1);
  if (!is_valid_ ||
      minimum_phase_sequence.size() != static_cast<std::size_t>(input_length) ||
      NULL == warped_sequence || NULL == buffer) {
    return false;
  }

  // Prepare memories.
  const int output_length(num_output_order_ + 1);
  if (warped_sequence->size() != static_cast<std::size_t>(output_length)) {
    warped_sequence->resize(output_length);
  }

  // There is no need to convert input when alpha is zero.
  if (0.0 == alpha_) {
    if (num_input_order_ < num_output_order_) {
      std::copy(minimum_phase_sequence.begin(), minimum_phase_sequence.end(),
                warped_sequence->begin());
      std::fill(warped_sequence->begin() + input_length, warped_sequence->end(),
                0.0);
    } else {
      std::copy(minimum_phase_sequence.begin(),
                minimum_phase_sequence.begin() + output_length,
                warped_sequence->begin());
    }
    return true;
  }

  std::fill(warped_sequence->begin(), warped_sequence->end(), 0.0);

  const double alpha(alpha_);
  const double beta(1.0 - alpha * alpha);
  const double* c(&(minimum_phase_sequence[0]));
  double* g(&((*warped_sequence)[0]));

  // Apply recursive formula using 4-step anti-diagonal wavefront blocking.
  // Each (step, m) cell executes the exact same binary64 operations as the
  // scalar recurrence while exposing 4 independent dependency chains and
  // eliminating intermediate d[] memory traffic.
  int i(num_input_order_);
  if (4 <= num_output_order_) {
    for (; 3 <= i; i -= 4) {
      const double d0(g[0]);
      const double g0_0(c[i] + alpha * d0);
      const double d1(g[1]);
      const double g0_1(beta * d0 + alpha * d1);
      const double d2(g[2]);
      const double g0_2(d1 + alpha * (d2 - g0_1));
      const double d3(g[3]);
      const double g0_3(d2 + alpha * (d3 - g0_2));
      const double d4(g[4]);
      const double g0_4(d3 + alpha * (d4 - g0_3));

      const double g1_0(c[i - 1] + alpha * g0_0);
      const double g1_1(beta * g0_0 + alpha * g0_1);
      const double g1_2(g0_1 + alpha * (g0_2 - g1_1));
      const double g1_3(g0_2 + alpha * (g0_3 - g1_2));

      const double g2_0(c[i - 2] + alpha * g1_0);
      const double g2_1(beta * g1_0 + alpha * g1_1);
      const double g2_2(g1_1 + alpha * (g1_2 - g2_1));

      const double g3_0(c[i - 3] + alpha * g2_0);
      const double g3_1(beta * g2_0 + alpha * g2_1);

      g[0] = g3_0;
      g[1] = g3_1;

      double p0(d4), q0(g0_4);
      double p1(g0_3), q1(g1_3);
      double p2(g1_2), q2(g2_2);
      double p3(g2_1), q3(g3_1);

      for (int m(5); m <= num_output_order_; ++m) {
        const double x0(g[m]);
        const double n0(p0 + alpha * (x0 - q0));
        const double n1(p1 + alpha * (q0 - q1));
        const double n2(p2 + alpha * (q1 - q2));
        const double n3(p3 + alpha * (q2 - q3));
        g[m - 3] = n3;
        p0 = x0;
        p1 = q0;
        p2 = q1;
        p3 = q2;
        q0 = n0;
        q1 = n1;
        q2 = n2;
        q3 = n3;
      }

      {
        const double n1(p1 + alpha * (q0 - q1));
        const double n2(p2 + alpha * (q1 - q2));
        const double n3(p3 + alpha * (q2 - q3));
        g[num_output_order_ - 2] = n3;
        p2 = q1;
        p3 = q2;
        q1 = n1;
        q2 = n2;
        q3 = n3;
      }
      {
        const double n2(p2 + alpha * (q1 - q2));
        const double n3(p3 + alpha * (q2 - q3));
        g[num_output_order_ - 1] = n3;
        p3 = q2;
        q2 = n2;
        q3 = n3;
      }
      g[num_output_order_] = p3 + alpha * (q2 - q3);
    }
  }

  for (; 0 <= i; --i) {
    double d_prev(g[0]);
    double g_prev(c[i] + alpha * d_prev);
    g[0] = g_prev;
    if (1 <= num_output_order_) {
      const double d_cur(g[1]);
      g_prev = beta * d_prev + alpha * d_cur;
      g[1] = g_prev;
      d_prev = d_cur;
    }
    for (int m(2); m <= num_output_order_; ++m) {
      const double d_cur(g[m]);
      g_prev = d_prev + alpha * (d_cur - g_prev);
      g[m] = g_prev;
      d_prev = d_cur;
    }
  }

  return true;
}

}  // namespace sptk
