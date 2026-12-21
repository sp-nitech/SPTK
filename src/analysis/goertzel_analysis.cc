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

#include "SPTK/analysis/goertzel_analysis.h"

#include <cmath>    // std::cos, std::round, std::sin
#include <cstddef>  // std::size_t
#include <vector>   // std::vector

namespace sptk {

GoertzelAnalysis::GoertzelAnalysis(double sampling_rate,
                                   const std::vector<double>& frequencies,
                                   int fft_length)
    : is_valid_(true) {
  if (sampling_rate <= 0.0 || frequencies.empty() || fft_length <= 0) {
    is_valid_ = false;
    return;
  }

  const int table_size(static_cast<int>(frequencies.size()));
  sine_table_.resize(table_size);
  cosine_table_.resize(table_size);
  for (int k(0); k < table_size; ++k) {
    if (frequencies[k] < 0.0 || 0.5 * sampling_rate <= frequencies[k]) {
      is_valid_ = false;
      break;
    }
    const double n(std::round(fft_length * frequencies[k] / sampling_rate));
    const double omega(sptk::kTwoPi * n / fft_length);
    sine_table_[k] = std::sin(omega);
    cosine_table_[k] = std::cos(omega);
  }
}

bool GoertzelAnalysis::Run(const std::vector<double>& signals,
                           std::vector<double>* real_part,
                           std::vector<double>* imag_part) const {
  // Check inputs.
  if (!is_valid_ || NULL == real_part || NULL == imag_part) {
    return false;
  }

  // Prepare memories.
  const int table_size(static_cast<int>(sine_table_.size()));
  if (real_part->size() != static_cast<std::size_t>(table_size)) {
    real_part->resize(table_size);
  }
  if (imag_part->size() != static_cast<std::size_t>(table_size)) {
    imag_part->resize(table_size);
  }

  const int signal_size(static_cast<int>(signals.size()));
  const double* x(signals.data());
  const double* cos_table(cosine_table_.data());
  const double* sin_table(sine_table_.data());
  double* real(real_part->data());
  double* imag(imag_part->data());

  // Process 16 and 4 target frequencies per pass over the input signal to
  // expose SIMD parallelism across independent second-order IIR filters.
  int k(0);
  while (k + 16 <= table_size) {
    double c[16];
    double s1[16] = {0.0};
    double s2[16] = {0.0};
    for (int j(0); j < 16; ++j) {
      c[j] = 2.0 * cos_table[k + j];
    }
    for (int t(0); t < signal_size; ++t) {
      const double xt(x[t]);
      for (int j(0); j < 16; ++j) {
        const double s0(xt + c[j] * s1[j] - s2[j]);
        s2[j] = s1[j];
        s1[j] = s0;
      }
    }
    for (int j(0); j < 16; ++j) {
      real[k + j] = s1[j] * cos_table[k + j] - s2[j];
      imag[k + j] = s1[j] * sin_table[k + j];
    }
    k += 16;
  }

  while (k + 4 <= table_size) {
    double c[4];
    double s1[4] = {0.0};
    double s2[4] = {0.0};
    for (int j(0); j < 4; ++j) {
      c[j] = 2.0 * cos_table[k + j];
    }
    for (int t(0); t < signal_size; ++t) {
      const double xt(x[t]);
      for (int j(0); j < 4; ++j) {
        const double s0(xt + c[j] * s1[j] - s2[j]);
        s2[j] = s1[j];
        s1[j] = s0;
      }
    }
    for (int j(0); j < 4; ++j) {
      real[k + j] = s1[j] * cos_table[k + j] - s2[j];
      imag[k + j] = s1[j] * sin_table[k + j];
    }
    k += 4;
  }

  while (k < table_size) {
    // Perform second-order IIR filtering.
    const double c(2.0 * cos_table[k]);
    double s1(0.0), s2(0.0);
    for (int t(0); t < signal_size; ++t) {
      const double s0(x[t] + c * s1 - s2);
      s2 = s1;
      s1 = s0;
    }
    // Perform first-order FIR filtering.
    real[k] = s1 * cos_table[k] - s2;
    imag[k] = s1 * sin_table[k];
    ++k;
  }

  return true;
}

}  // namespace sptk
