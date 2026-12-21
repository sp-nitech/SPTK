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

#include "SPTK/math/inverse_discrete_cosine_transform.h"

#include <algorithm>  // std::copy
#include <cmath>      // std::cos, std::sin, std::sqrt
#include <cstddef>    // std::size_t
#include <vector>     // std::vector

namespace sptk {

InverseDiscreteCosineTransform::InverseDiscreteCosineTransform(int dct_length)
    : dct_length_(dct_length), fourier_transform_(2 * dct_length) {
  if (!fourier_transform_.IsValid()) {
    return;
  }

  const int dft_length(fourier_transform_.GetLength());
  const double argument(sptk::kPi / dft_length);
  const double c(1.0 / std::sqrt(dft_length));
  cosine_table_.resize(dft_length);
  sine_table_.resize(dft_length);
  cosine_table_[0] = c * std::sqrt(2.0);
  sine_table_[0] = 0.0;
  for (int i(1); i < dft_length; ++i) {
    cosine_table_[i] = std::cos(argument * i) * c;
    sine_table_[i] = -std::sin(argument * i) * c;
  }
}

bool InverseDiscreteCosineTransform::Run(
    const std::vector<double>& real_part_input,
    const std::vector<double>& imag_part_input,
    std::vector<double>* real_part_output,
    std::vector<double>* imag_part_output,
    InverseDiscreteCosineTransform::Buffer* buffer) const {
  // Check inputs.
  if (!fourier_transform_.IsValid() ||
      real_part_input.size() != static_cast<std::size_t>(dct_length_) ||
      imag_part_input.size() != static_cast<std::size_t>(dct_length_) ||
      NULL == real_part_output || NULL == imag_part_output || NULL == buffer) {
    return false;
  }

  // Prepare memories.
  const int dft_length(fourier_transform_.GetLength());
  if (buffer->fourier_transform_real_part_.size() !=
      static_cast<std::size_t>(dft_length)) {
    buffer->fourier_transform_real_part_.resize(dft_length);
  }
  if (buffer->fourier_transform_imag_part_.size() !=
      static_cast<std::size_t>(dft_length)) {
    buffer->fourier_transform_imag_part_.resize(dft_length);
  }

  if (real_part_output->size() != static_cast<std::size_t>(dct_length_)) {
    real_part_output->resize(dct_length_);
  }
  if (imag_part_output->size() != static_cast<std::size_t>(dct_length_)) {
    imag_part_output->resize(dct_length_);
  }

  const double* in_real(real_part_input.data());
  const double* in_imag(imag_part_input.data());
  const double* cosine_table(cosine_table_.data());
  const double* sine_table(sine_table_.data());
  double* fourier_transform_real_part(
      buffer->fourier_transform_real_part_.data());
  double* fourier_transform_imag_part(
      buffer->fourier_transform_imag_part_.data());

  // Fused copy + pre-twiddle for [0, dct_length_).
  for (int i(0); i < dct_length_; ++i) {
    const double tr(in_real[i]);
    const double ti(in_imag[i]);
    const double c(cosine_table[i]);
    const double s(sine_table[i]);
    fourier_transform_real_part[i] = tr * c - ti * s;
    fourier_transform_imag_part[i] = tr * s + ti * c;
  }
  fourier_transform_real_part[dct_length_] =
      0.0 * cosine_table[dct_length_] - 0.0 * sine_table[dct_length_];
  fourier_transform_imag_part[dct_length_] =
      0.0 * sine_table[dct_length_] + 0.0 * cosine_table[dct_length_];

  // Fused negate-mirror + pre-twiddle for (dct_length_, dft_length).
  for (int i(1); i < dct_length_; ++i) {
    const int dst(dft_length - i);
    const double tr(-in_real[i]);
    const double ti(-in_imag[i]);
    const double c(cosine_table[dst]);
    const double s(sine_table[dst]);
    fourier_transform_real_part[dst] = tr * c - ti * s;
    fourier_transform_imag_part[dst] = tr * s + ti * c;
  }

  if (!fourier_transform_.Run(&buffer->fourier_transform_real_part_,
                              &buffer->fourier_transform_imag_part_)) {
    return false;
  }

  std::copy(buffer->fourier_transform_real_part_.begin(),
            buffer->fourier_transform_real_part_.begin() + dct_length_,
            real_part_output->begin());
  std::copy(buffer->fourier_transform_imag_part_.begin(),
            buffer->fourier_transform_imag_part_.begin() + dct_length_,
            imag_part_output->begin());

  return true;
}

bool InverseDiscreteCosineTransform::Run(
    std::vector<double>* real_part, std::vector<double>* imag_part,
    InverseDiscreteCosineTransform::Buffer* buffer) const {
  if (NULL == real_part || NULL == imag_part) return false;
  return Run(*real_part, *imag_part, real_part, imag_part, buffer);
}

}  // namespace sptk
