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

#include "SPTK/math/fast_fourier_transform.h"

#include <algorithm>  // std::copy, std::fill, std::swap
#include <cmath>      // std::sin
#include <cstddef>    // std::size_t
#include <vector>     // std::vector

namespace sptk {

FastFourierTransform::FastFourierTransform(int fft_length)
    : FastFourierTransform(fft_length - 1, fft_length) {
}

FastFourierTransform::FastFourierTransform(int num_order, int fft_length)
    : num_order_(num_order),
      fft_length_(fft_length),
      half_fft_length_(fft_length_ / 2),
      is_valid_(true) {
  if (num_order_ < 0 || fft_length_ <= num_order_ ||
      !sptk::IsPowerOfTwo(fft_length_)) {
    is_valid_ = false;
    return;
  }

  if (4 <= fft_length_) {
    const int quarter_fft_length(fft_length_ / 4);
    const int table_size(fft_length_ - quarter_fft_length + 1);
    const double argument(sptk::kPi / fft_length_ * 2);
    std::vector<double> sine_table(table_size);
    for (int i(0); i < table_size; ++i) {
      sine_table[i] = std::sin(argument * i);
    }
    sine_table[half_fft_length_] = 0.0;

    // Precompute contiguous per-stage twiddle factors.
    stage_cos_.reserve(fft_length_ - 2);
    stage_sin_.reserve(fft_length_ - 2);
    int lmx(half_fft_length_);
    int lf(1);
    while (1 < lmx) {
      int sin_idx(0);
      int cos_idx(quarter_fft_length);
      for (int i(0); i < lmx; ++i) {
        stage_sin_.push_back(sine_table[sin_idx]);
        stage_cos_.push_back(sine_table[cos_idx]);
        sin_idx += lf;
        cos_idx += lf;
      }
      lmx /= 2;
      lf *= 2;
    }

    // Precompute bit-reversal swap pairs.
    bit_reversal_a_.reserve(half_fft_length_);
    bit_reversal_b_.reserve(half_fft_length_);
    const int dec_fft_length(fft_length_ - 1);
    for (int idx(0), j(0); idx < dec_fft_length; ++idx) {
      if (idx < j) {
        bit_reversal_a_.push_back(idx);
        bit_reversal_b_.push_back(j);
      }
      int li(half_fft_length_);
      while (li <= j) {
        j -= li;
        li /= 2;
      }
      j += li;
    }
  }
}

bool FastFourierTransform::Run(const std::vector<double>& real_part_input,
                               const std::vector<double>& imag_part_input,
                               std::vector<double>* real_part_output,
                               std::vector<double>* imag_part_output) const {
  // Check inputs.
  if (!is_valid_ ||
      real_part_input.size() != static_cast<std::size_t>(num_order_ + 1) ||
      imag_part_input.size() != static_cast<std::size_t>(num_order_ + 1) ||
      NULL == real_part_output || NULL == imag_part_output) {
    return false;
  }

  // Prepare memories.
  if (real_part_output->size() != static_cast<std::size_t>(fft_length_)) {
    real_part_output->resize(fft_length_);
  }
  if (imag_part_output->size() != static_cast<std::size_t>(fft_length_)) {
    imag_part_output->resize(fft_length_);
  }

  // Copy inputs and fill zero.
  if (&real_part_input != real_part_output) {
    std::copy(real_part_input.begin(), real_part_input.end(),
              real_part_output->begin());
  }
  std::fill(real_part_output->begin() + (num_order_ + 1),
            real_part_output->end(), 0.0);
  if (&imag_part_input != imag_part_output) {
    std::copy(imag_part_input.begin(), imag_part_input.end(),
              imag_part_output->begin());
  }
  std::fill(imag_part_output->begin() + (num_order_ + 1),
            imag_part_output->end(), 0.0);

  if (1 == fft_length_) {
    return true;
  }

  double* x(real_part_output->data());
  double* y(imag_part_output->data());

  if (2 == fft_length_) {
    const double t1(x[0] - x[1]);
    const double t2(y[0] - y[1]);
    x[0] += x[1];
    y[0] += y[1];
    x[1] = t1;
    y[1] = t2;
    return true;
  }

  // Cache-blocked DIF stages (lmx >= 4) with contiguous stage twiddles.
  int tw_off(0);
  int lmx(half_fft_length_);
  while (4 <= lmx) {
    const int lix(lmx * 2);
    const double* cosp(stage_cos_.data() + tw_off);
    const double* sinp(stage_sin_.data() + tw_off);
    for (int base(0); base < fft_length_; base += lix) {
      double* x0(x + base);
      double* x1(x0 + lmx);
      double* y0(y + base);
      double* y1(y0 + lmx);
      for (int i(0); i < lmx; ++i) {
        const double xr0(x0[i]);
        const double yr0(y0[i]);
        const double xr1(x1[i]);
        const double yr1(y1[i]);
        const double t1(xr0 - xr1);
        const double t2(yr0 - yr1);
        x0[i] = xr0 + xr1;
        y0[i] = yr0 + yr1;
        x1[i] = cosp[i] * t1 + sinp[i] * t2;
        y1[i] = cosp[i] * t2 - sinp[i] * t1;
      }
    }
    tw_off += lmx;
    lmx /= 2;
  }

  // Fused penultimate (lmx == 2) and final (lmx == 1) stages in registers.
  {
    const double c0(stage_cos_[tw_off]);
    const double s0(stage_sin_[tw_off]);
    const double c1(stage_cos_[tw_off + 1]);
    const double s1(stage_sin_[tw_off + 1]);
    for (int base(0); base < fft_length_; base += 4) {
      double* xb(x + base);
      double* yb(y + base);

      const double t1_0(xb[0] - xb[2]);
      const double t2_0(yb[0] - yb[2]);
      const double ax0(xb[0] + xb[2]);
      const double ay0(yb[0] + yb[2]);
      const double ax2(c0 * t1_0 + s0 * t2_0);
      const double ay2(c0 * t2_0 - s0 * t1_0);

      const double t1_1(xb[1] - xb[3]);
      const double t2_1(yb[1] - yb[3]);
      const double ax1(xb[1] + xb[3]);
      const double ay1(yb[1] + yb[3]);
      const double ax3(c1 * t1_1 + s1 * t2_1);
      const double ay3(c1 * t2_1 - s1 * t1_1);

      xb[0] = ax0 + ax1;
      yb[0] = ay0 + ay1;
      xb[1] = ax0 - ax1;
      yb[1] = ay0 - ay1;
      xb[2] = ax2 + ax3;
      yb[2] = ay2 + ay3;
      xb[3] = ax2 - ax3;
      yb[3] = ay2 - ay3;
    }
  }

  // Bit reversal using precomputed swap pairs.
  {
    const int num_swaps(static_cast<int>(bit_reversal_a_.size()));
    const int* br_a(bit_reversal_a_.data());
    const int* br_b(bit_reversal_b_.data());
    for (int i(0); i < num_swaps; ++i) {
      const int ia(br_a[i]);
      const int ib(br_b[i]);
      std::swap(x[ia], x[ib]);
      std::swap(y[ia], y[ib]);
    }
  }

  return true;
}

bool FastFourierTransform::Run(std::vector<double>* real_part,
                               std::vector<double>* imag_part) const {
  if (NULL == real_part || NULL == imag_part) return false;
  return Run(*real_part, *imag_part, real_part, imag_part);
}

}  // namespace sptk
