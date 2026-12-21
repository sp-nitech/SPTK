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

#ifndef SPTK_FILTER_INVERSE_LINE_SPECTRAL_PAIRS_DIGITAL_FILTER_H_
#define SPTK_FILTER_INVERSE_LINE_SPECTRAL_PAIRS_DIGITAL_FILTER_H_

#include <vector>  // std::vector

#include "SPTK/filter/line_spectral_pairs_digital_filter.h"
#include "SPTK/utils/sptk_utils.h"

namespace sptk {

/**
 * Apply inverse line spectral pairs (LSP) digital filter to signals.
 *
 * The transfer function @f$H(z)@f$ of inverse LSP filter is
 * @f[
 *   H(z) = \displaystyle\frac{1}{K}
 *          \left( 1 + \frac{P(z) - 1 + Q(z) - 1}{2} \right),
 * @f]
 * where @f$P(z)@f$ and @f$Q(z)@f$ are defined in
 * LineSpectralPairsDigitalFilter.
 *
 * Given the @f$M@f$-th order filter coefficients,
 * @f[
 *   \begin{array}{cccc}
 *     K, & \omega(1), & \ldots, & \omega(M),
 *   \end{array}
 * @f]
 * an output signal is obtained by applying @f$H(z)@f$ to an input signal in
 * time domain.
 *
 * The filter has the same structure as LineSpectralPairsDigitalFilter except
 * that the feedback loop is removed. Since the internal states are driven by
 * the input signal in the same way as those of LineSpectralPairsDigitalFilter
 * are driven by its output signal, the input signal of
 * LineSpectralPairsDigitalFilter is exactly recovered even if the filter
 * coefficients vary with time, as long as the same section ordering is used.
 */
class InverseLineSpectralPairsDigitalFilter {
 public:
  /**
   * Buffer for InverseLineSpectralPairsDigitalFilter class.
   */
  class Buffer {
   public:
    Buffer() {
    }

    virtual ~Buffer() {
    }

   private:
    std::vector<double> d1_;
    std::vector<double> d2_;
    std::vector<double> ab_;

    friend class InverseLineSpectralPairsDigitalFilter;
    DISALLOW_COPY_AND_ASSIGN(Buffer);
  };

  /**
   * @param[in] num_filter_order Order of filter coefficients, @f$M@f$.
   * @param[in] section_ordering_type Ordering of second-order sections.
   */
  explicit InverseLineSpectralPairsDigitalFilter(
      int num_filter_order,
      LineSpectralPairsDigitalFilter::SectionOrderingType
          section_ordering_type = LineSpectralPairsDigitalFilter::kAscending);

  virtual ~InverseLineSpectralPairsDigitalFilter() {
  }

  /**
   * @return Order of coefficients.
   */
  int GetNumFilterOrder() const {
    return num_filter_order_;
  }

  /**
   * @return Ordering of second-order sections.
   */
  LineSpectralPairsDigitalFilter::SectionOrderingType GetSectionOrderingType()
      const {
    return section_ordering_type_;
  }

  /**
   * @return True if this object is valid.
   */
  bool IsValid() const {
    return is_valid_;
  }

  /**
   * @param[in] filter_coefficients @f$M@f$-th order LSP filter coefficients.
   * @param[in] filter_input Input signal.
   * @param[out] filter_output Output signal.
   * @param[in,out] buffer Buffer.
   * @return True on success, false on failure.
   */
  bool Run(const std::vector<double>& filter_coefficients, double filter_input,
           double* filter_output,
           InverseLineSpectralPairsDigitalFilter::Buffer* buffer) const;

  /**
   * @param[in] filter_coefficients @f$M@f$-th order LSP filter coefficients.
   * @param[in,out] input_and_output Input/output signal.
   * @param[in,out] buffer Buffer.
   * @return True on success, false on failure.
   */
  bool Run(const std::vector<double>& filter_coefficients,
           double* input_and_output,
           InverseLineSpectralPairsDigitalFilter::Buffer* buffer) const;

 private:
  const int num_filter_order_;
  const LineSpectralPairsDigitalFilter::SectionOrderingType
      section_ordering_type_;

  bool is_valid_;

  std::vector<int> section_order_;

  DISALLOW_COPY_AND_ASSIGN(InverseLineSpectralPairsDigitalFilter);
};

}  // namespace sptk

#endif  // SPTK_FILTER_INVERSE_LINE_SPECTRAL_PAIRS_DIGITAL_FILTER_H_
