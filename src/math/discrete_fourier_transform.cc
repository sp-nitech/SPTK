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

#include "SPTK/math/discrete_fourier_transform.h"

#include <cmath>    // std::cos, std::sin
#include <cstddef>  // std::size_t
#include <vector>   // std::vector

namespace sptk {

DiscreteFourierTransform::DiscreteFourierTransform(int dft_length)
    : dft_length_(dft_length), is_valid_(true) {
  if (dft_length_ <= 0) {
    is_valid_ = false;
    return;
  }

  sine_table_.resize(dft_length_);
  cosine_table_.resize(dft_length_);
  for (int i(0); i < dft_length_; ++i) {
    const double argument(-sptk::kTwoPi * i / dft_length_);
    sine_table_[i] = std::sin(argument);
    cosine_table_[i] = std::cos(argument);
  }
}

bool DiscreteFourierTransform::Run(
    const std::vector<double>& real_part_input,
    const std::vector<double>& imag_part_input,
    std::vector<double>* real_part_output,
    std::vector<double>* imag_part_output) const {
  // Check inputs
  if (!is_valid_ ||
      real_part_input.size() != static_cast<std::size_t>(dft_length_) ||
      imag_part_input.size() != static_cast<std::size_t>(dft_length_) ||
      NULL == real_part_output || NULL == imag_part_output) {
    return false;
  }

  // Prepare memories.
  if (real_part_output->size() != static_cast<std::size_t>(dft_length_)) {
    real_part_output->resize(dft_length_);
  }
  if (imag_part_output->size() != static_cast<std::size_t>(dft_length_)) {
    imag_part_output->resize(dft_length_);
  }

  const int length(dft_length_);
  const double* input_x(&(real_part_input[0]));
  const double* input_y(&(imag_part_input[0]));
  const double* cos_tab(&(cosine_table_[0]));
  const double* sin_tab(&(sine_table_[0]));
  double* output_x(&((*real_part_output)[0]));
  double* output_y(&((*imag_part_output)[0]));

  bool all_imag_zero(true);
  for (int n(0); n < length; ++n) {
    if (0.0 != input_y[n]) {
      all_imag_zero = false;
      break;
    }
  }

  if (all_imag_zero) {
    int k(0);
    for (; k + 3 < length; k += 4) {
      const int step0(k);
      const int step1(k + 1);
      const int step2(k + 2);
      const int step3(k + 3);
      const int wrap0(step0 - length);
      const int wrap1(step1 - length);
      const int wrap2(step2 - length);
      const int wrap3(step3 - length);
      int idx0(0), idx1(0), idx2(0), idx3(0);
      double sx0(0.0), sy0(0.0);
      double sx1(0.0), sy1(0.0);
      double sx2(0.0), sy2(0.0);
      double sx3(0.0), sy3(0.0);
      for (int n(0); n < length; ++n) {
        const double ix(input_x[n]);

        sx0 += ix * cos_tab[idx0];
        sy0 += ix * sin_tab[idx0];
        const int next0(idx0 + wrap0);
        idx0 = (next0 >= 0) ? next0 : (idx0 + step0);

        sx1 += ix * cos_tab[idx1];
        sy1 += ix * sin_tab[idx1];
        const int next1(idx1 + wrap1);
        idx1 = (next1 >= 0) ? next1 : (idx1 + step1);

        sx2 += ix * cos_tab[idx2];
        sy2 += ix * sin_tab[idx2];
        const int next2(idx2 + wrap2);
        idx2 = (next2 >= 0) ? next2 : (idx2 + step2);

        sx3 += ix * cos_tab[idx3];
        sy3 += ix * sin_tab[idx3];
        const int next3(idx3 + wrap3);
        idx3 = (next3 >= 0) ? next3 : (idx3 + step3);
      }
      output_x[k] = sx0;
      output_y[k] = sy0;
      output_x[k + 1] = sx1;
      output_y[k + 1] = sy1;
      output_x[k + 2] = sx2;
      output_y[k + 2] = sy2;
      output_x[k + 3] = sx3;
      output_y[k + 3] = sy3;
    }

    for (; k < length; ++k) {
      const int wrap(k - length);
      int idx(0);
      double sum_x(0.0);
      double sum_y(0.0);
      for (int n(0); n < length; ++n) {
        const double ix(input_x[n]);
        sum_x += ix * cos_tab[idx];
        sum_y += ix * sin_tab[idx];
        const int next(idx + wrap);
        idx = (next >= 0) ? next : (idx + k);
      }
      output_x[k] = sum_x;
      output_y[k] = sum_y;
    }

    return true;
  }

  int k(0);
  for (; k + 3 < length; k += 4) {
    const int step0(k);
    const int step1(k + 1);
    const int step2(k + 2);
    const int step3(k + 3);
    const int wrap0(step0 - length);
    const int wrap1(step1 - length);
    const int wrap2(step2 - length);
    const int wrap3(step3 - length);
    int idx0(0), idx1(0), idx2(0), idx3(0);
    double sx0(0.0), sy0(0.0);
    double sx1(0.0), sy1(0.0);
    double sx2(0.0), sy2(0.0);
    double sx3(0.0), sy3(0.0);
    for (int n(0); n < length; ++n) {
      const double ix(input_x[n]);
      const double iy(input_y[n]);

      const double c0(cos_tab[idx0]);
      const double s0(sin_tab[idx0]);
      sx0 += ix * c0 - iy * s0;
      sy0 += ix * s0 + iy * c0;
      const int next0(idx0 + wrap0);
      idx0 = (next0 >= 0) ? next0 : (idx0 + step0);

      const double c1(cos_tab[idx1]);
      const double s1(sin_tab[idx1]);
      sx1 += ix * c1 - iy * s1;
      sy1 += ix * s1 + iy * c1;
      const int next1(idx1 + wrap1);
      idx1 = (next1 >= 0) ? next1 : (idx1 + step1);

      const double c2(cos_tab[idx2]);
      const double s2(sin_tab[idx2]);
      sx2 += ix * c2 - iy * s2;
      sy2 += ix * s2 + iy * c2;
      const int next2(idx2 + wrap2);
      idx2 = (next2 >= 0) ? next2 : (idx2 + step2);

      const double c3(cos_tab[idx3]);
      const double s3(sin_tab[idx3]);
      sx3 += ix * c3 - iy * s3;
      sy3 += ix * s3 + iy * c3;
      const int next3(idx3 + wrap3);
      idx3 = (next3 >= 0) ? next3 : (idx3 + step3);
    }
    output_x[k] = sx0;
    output_y[k] = sy0;
    output_x[k + 1] = sx1;
    output_y[k + 1] = sy1;
    output_x[k + 2] = sx2;
    output_y[k + 2] = sy2;
    output_x[k + 3] = sx3;
    output_y[k + 3] = sy3;
  }

  for (; k < length; ++k) {
    const int wrap(k - length);
    int idx(0);
    double sum_x(0.0);
    double sum_y(0.0);
    for (int n(0); n < length; ++n) {
      const double ix(input_x[n]);
      const double iy(input_y[n]);
      const double c(cos_tab[idx]);
      const double s(sin_tab[idx]);
      sum_x += ix * c - iy * s;
      sum_y += ix * s + iy * c;
      const int next(idx + wrap);
      idx = (next >= 0) ? next : (idx + k);
    }
    output_x[k] = sum_x;
    output_y[k] = sum_y;
  }

  return true;
}

bool DiscreteFourierTransform::Run(std::vector<double>* real_part,
                                   std::vector<double>* imag_part) const {
  if (NULL == real_part || NULL == imag_part) return false;
  std::vector<double> real_part_input(*real_part);
  std::vector<double> imag_part_input(*imag_part);
  return Run(real_part_input, imag_part_input, real_part, imag_part);
}

}  // namespace sptk
