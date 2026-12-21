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

#include "SPTK/utils/sptk_utils.h"

#ifdef _WIN32
#include <fcntl.h>
#include <io.h>
#endif  // _WIN32

#include <algorithm>  // std::fill_n, std::transform
#include <cctype>     // std::tolower
#include <cerrno>     // errno, ERANGE
#include <cmath>      // std::ceil, std::exp, std::log, std::sqrt, etc.
#include <cstdint>    // std::int8_t, std::int16_t, std::int32_t, etc.
#include <cstdio>     // std::snprintf
#include <cstdlib>    // std::strtod, std::strtol
#include <iomanip>    // std::setw
#include <ios>        // std::ios_base
#include <iostream>   // std::cerr, std::cin, std::endl, std::left
#include <limits>     // std::numeric_limits
#include <string>     // std::string

#include "SPTK/utils/int24_t.h"
#include "SPTK/utils/uint24_t.h"

namespace {

// 34 is a reasonable number near log(1e-15)
static const double kThresholdOfInformationLossInLogSpace(-34.0);

}  // namespace

namespace sptk {

template <typename T>
bool ReadStream(T* data_to_read, std::istream* input_stream) {
  if (NULL == data_to_read || NULL == input_stream || input_stream->eof()) {
    return false;
  }

  const int type_byte(sizeof(*data_to_read));
  input_stream->read(reinterpret_cast<char*>(data_to_read), type_byte);

  return (type_byte == input_stream->gcount()) ? !input_stream->fail() : false;
}

bool ReadStream(sptk::Matrix* matrix_to_read, std::istream* input_stream) {
  if (NULL == matrix_to_read || 0 == matrix_to_read->GetNumRow() ||
      0 == matrix_to_read->GetNumColumn() || NULL == input_stream ||
      input_stream->eof()) {
    return false;
  }

  const int type_byte(sizeof((*matrix_to_read)[0][0]));

  const int num_read_bytes(type_byte * matrix_to_read->GetNumRow() *
                           matrix_to_read->GetNumColumn());
  input_stream->read(reinterpret_cast<char*>(&((*matrix_to_read)[0][0])),
                     num_read_bytes);

  return (num_read_bytes == input_stream->gcount()) ? !input_stream->fail()
                                                    : false;
}

bool ReadStream(sptk::SymmetricMatrix* matrix_to_read,
                std::istream* input_stream) {
  if (NULL == matrix_to_read) {
    return false;
  }

  const int dim(matrix_to_read->GetNumDimension());
  sptk::Matrix matrix(dim, dim);
  if (!sptk::ReadStream(&matrix, input_stream)) {
    return false;
  }

  for (int i(0); i < dim; ++i) {
    for (int j(0); j <= i; ++j) {
      (*matrix_to_read)[i][j] = matrix[i][j];
    }
  }

  return true;
}

template <typename T>
bool ReadStream(bool zero_padding, int stream_skip, int read_point,
                int read_size, std::vector<T>* sequence_to_read,
                std::istream* input_stream, int* actual_read_size) {
  if (stream_skip < 0 || read_point < 0 || read_size <= 0 ||
      NULL == sequence_to_read || NULL == input_stream || input_stream->eof()) {
    return false;
  }

  const int type_byte(sizeof((*sequence_to_read)[0]));

  if (0 < stream_skip) {
    input_stream->ignore(type_byte * stream_skip);
    if (input_stream->eof()) return false;
  }

  const int end(read_point + read_size);
  if (sequence_to_read->size() < static_cast<std::size_t>(end)) {
    sequence_to_read->resize(end);
  }

  const int num_read_bytes(type_byte * read_size);
  input_stream->read(
      reinterpret_cast<char*>(&((*sequence_to_read)[0]) + read_point),
      num_read_bytes);

  const int gcount(static_cast<int>(input_stream->gcount()));
  if (NULL != actual_read_size) {
    *actual_read_size = gcount / type_byte;
  }

  if (num_read_bytes == gcount) {
    return !input_stream->fail();
  } else if (zero_padding && 0 < gcount) {
    // Use std::ceil to zero incomplete data
    // as gcount may not be a multiple of sizeof(double).
    const int num_zeros(static_cast<int>(
        std::ceil(static_cast<double>(num_read_bytes - gcount) / type_byte)));
    if (num_zeros < 0) {
      return false;  // Something wrong!
    }

    std::fill_n(sequence_to_read->begin() + end - num_zeros, num_zeros,
                static_cast<T>(0));

    return !input_stream->bad();
  }

  return false;
}

template <typename T>
bool WriteStream(T data_to_write, std::ostream* output_stream) {
  if (NULL == output_stream) {
    return false;
  }

  output_stream->write(reinterpret_cast<const char*>(&data_to_write),
                       sizeof(data_to_write));

  return !output_stream->fail();
}

bool WriteStream(const sptk::Matrix& matrix_to_write,
                 std::ostream* output_stream) {
  if (0 == matrix_to_write.GetNumRow() || 0 == matrix_to_write.GetNumColumn() ||
      NULL == output_stream) {
    return false;
  }

  output_stream->write(reinterpret_cast<const char*>(&(matrix_to_write[0][0])),
                       sizeof(matrix_to_write[0][0]) *
                           matrix_to_write.GetNumRow() *
                           matrix_to_write.GetNumColumn());

  return !output_stream->fail();
}

bool WriteStream(const sptk::SymmetricMatrix& matrix_to_write,
                 std::ostream* output_stream) {
  const int dim(matrix_to_write.GetNumDimension());
  if (0 == dim) {
    return false;
  }

  for (int i(0); i < dim; ++i) {
    for (int j(0); j < dim; ++j) {
      if (!WriteStream(matrix_to_write[i][j], output_stream)) {
        return false;
      }
    }
  }

  return true;
}

template <typename T>
bool WriteStream(int write_point, int write_size,
                 const std::vector<T>& sequence_to_write,
                 std::ostream* output_stream, int* actual_write_size) {
  if (write_point < 0 || write_size <= 0 || NULL == output_stream) {
    return false;
  }

  const int end(write_point + write_size);
  if (sequence_to_write.size() < static_cast<std::size_t>(end)) {
    return false;
  }

  const int before((NULL == actual_write_size)
                       ? 0
                       : static_cast<int>(output_stream->tellp()));

  output_stream->write(
      reinterpret_cast<const char*>(&(sequence_to_write[0]) + write_point),
      sizeof(sequence_to_write[0]) * write_size);

  // When output_stream is cout, actual_write_size is always zero.
  if (NULL != actual_write_size) {
    const int after(static_cast<int>(output_stream->tellp()));
    const int type_byte(sizeof(sequence_to_write[0]));
    *actual_write_size = (after - before) / type_byte;
  }

  return !output_stream->fail();
}

#ifndef DOXYGEN_SHOULD_SKIP_THIS
template <>
bool WriteStream(int write_point, int write_size,
                 const std::vector<std::string>& sequence_to_write,
                 std::ostream* output_stream, int* actual_write_size) {
  if (write_point < 0 || write_size <= 0 || NULL == output_stream) {
    return false;
  }

  const int end(write_point + write_size);
  if (sequence_to_write.size() < static_cast<std::size_t>(end)) {
    return false;
  }

  const int before((NULL == actual_write_size)
                       ? 0
                       : static_cast<int>(output_stream->tellp()));

  for (int i(write_point); i < end; ++i) {
    *output_stream << sequence_to_write[i] << std::endl;
  }

  if (NULL != actual_write_size) {
    const int after(static_cast<int>(output_stream->tellp()));
    *actual_write_size = after - before;
  }

  return !output_stream->fail();
}
#endif  // DOXYGEN_SHOULD_SKIP_THIS

template <typename T>
bool SnPrintf(T data, const std::string& print_format, std::size_t buffer_size,
              char* buffer) {
  if (print_format.empty() || 0 == buffer_size || NULL == buffer) {
    return false;
  }

  return (std::snprintf(buffer, buffer_size, print_format.c_str(), data) < 0)
             ? false
             : true;
}

#ifndef DOXYGEN_SHOULD_SKIP_THIS
template <>
bool SnPrintf(int24_t data, const std::string& print_format,
              std::size_t buffer_size, char* buffer) {
  if (print_format.empty() || 0 == buffer_size || NULL == buffer) {
    return false;
  }

  return (std::snprintf(buffer, buffer_size, print_format.c_str(),
                        static_cast<int>(data)) < 0)
             ? false
             : true;
}
#endif  // DOXYGEN_SHOULD_SKIP_THIS

#ifndef DOXYGEN_SHOULD_SKIP_THIS
template <>
bool SnPrintf(uint24_t data, const std::string& print_format,
              std::size_t buffer_size, char* buffer) {
  if (print_format.empty() || 0 == buffer_size || NULL == buffer) {
    return false;
  }

  return (std::snprintf(buffer, buffer_size, print_format.c_str(),
                        static_cast<int>(data)) < 0)
             ? false
             : true;
}
#endif  // DOXYGEN_SHOULD_SKIP_THIS

const char* ConvertBooleanToString(bool input) {
  return input ? "TRUE" : "FALSE";
}

bool ConvertStringToInteger(const std::string& input, int* output) {
  if (input.empty() || NULL == output) {
    return false;
  }

  char* end;
  int converted_value(static_cast<int>(std::strtol(input.c_str(), &end, 10)));

  if (0 == input.compare(end) || '\0' != *end || ERANGE == errno) {
    return false;
  }

  *output = converted_value;
  return true;
}

bool ConvertStringToDouble(const std::string& input, double* output) {
  if (input.empty() || NULL == output) {
    return false;
  }

  char* end;
  double converted_value(std::strtod(input.c_str(), &end));

  if (0 == input.compare(end) || '\0' != *end || ERANGE == errno) {
    return false;
  }

  *output = converted_value;
  return true;
}

bool ConvertSpecialStringToDouble(const std::string& input, double* output) {
  if (input.empty() || NULL == output) {
    return false;
  }

  bool is_negative;
  std::string no_sign_input;
  if ('+' == input[0]) {
    is_negative = false;
    no_sign_input = input.substr(1);
  } else if ('-' == input[0]) {
    is_negative = true;
    no_sign_input = input.substr(1);
  } else {
    is_negative = false;
    no_sign_input = input;
  }

  std::string lowercase_input(no_sign_input);
  std::transform(no_sign_input.begin(), no_sign_input.end(),
                 lowercase_input.begin(), [](unsigned char c) {
                   return static_cast<unsigned char>(std::tolower(c));
                 });

  double value;
  if ("pi" == lowercase_input) {
    value = sptk::kPi;
  } else if ("db" == lowercase_input) {
    value = sptk::kNeper;
  } else if ("cent" == lowercase_input) {
    value = 1200.0 * sptk::kOctave;
  } else if ("semitone" == lowercase_input) {
    value = 12.0 * sptk::kOctave;
  } else if ("octave" == lowercase_input) {
    value = sptk::kOctave;
  } else if (lowercase_input.find("sqrt") == 0 &&
             ConvertStringToDouble(lowercase_input.substr(4), &value) &&
             0.0 <= value) {
    value = std::sqrt(value);
  } else if (lowercase_input.find("ln") == 0 &&
             ConvertStringToDouble(lowercase_input.substr(2), &value) &&
             0.0 < value) {
    value = std::log(value);
  } else if (lowercase_input.find("exp") == 0 &&
             ConvertStringToDouble(lowercase_input.substr(3), &value)) {
    value = std::exp(value);
  } else if ("inf" == lowercase_input) {
    value = std::numeric_limits<double>::infinity();
  } else if ("nan" == lowercase_input) {
    value = std::numeric_limits<double>::quiet_NaN();
  } else {
    return false;
  }

  *output = is_negative ? -value : value;
  return true;
}

bool IsEven(int num) {
  return (0 == num % 2);
}

bool IsInRange(int num, int min, int max) {
  return (min <= num && num <= max);
}

bool IsInRange(double num, double min, double max) {
  return (min <= num && num <= max);
}

bool IsPowerOfTwo(int num) {
  return !((num < 1) || (num & (num - 1)));
}

bool IsValidAlpha(double alpha) {
  return (std::fabs(alpha) < 1.0);
}

bool IsValidGamma(double gamma) {
  return (std::fabs(gamma) <= 1.0);
}

int NextPowTwo(int num) {
  num--;
  num |= num >> 1;
  num |= num >> 2;
  num |= num >> 4;
  num |= num >> 8;
  num |= num >> 16;
  num++;
  return num;
}

int ExtractSign(double num) {
  if (0.0 < num) return 1;
  if (num < 0.0) return -1;
  return 0;
}

double FloorLog(double num) {
  return (num <= 0.0) ? kLogZero : std::log(num);
}

double FloorLog2(double num) {
  return (num <= 0.0) ? kLogZero : std::log2(num);
}

double FloorLog10(double num) {
  return (num <= 0.0) ? kLogZero : std::log10(num);
}

double AddInLogSpace(double log_x, double log_y) {
  if (log_x == log_y) return log_x + kLogTwo;
  const double smaller((log_x < log_y) ? log_x : log_y);
  const double greater((log_x < log_y) ? log_y : log_x);
  const double diff(smaller - greater);
  if (diff < kThresholdOfInformationLossInLogSpace) return greater;
  return greater + std::log1p(std::exp(diff));
}

double Warp(double omega, double alpha) {
  if (0.0 == alpha) return omega;
  return (omega + 2.0 * std::atan2(alpha * std::sin(omega),
                                   1.0 - alpha * std::cos(omega)));
}

double Warp(double omega, double alpha, double theta) {
  if (0.0 == alpha && 0.0 == theta) return omega;
  const double x(omega - theta);
  const double y(omega + theta);
  return (omega + std::atan2(alpha * std::sin(x), 1.0 - alpha * std::cos(x)) +
          std::atan2(alpha * std::sin(y), 1.0 - alpha * std::cos(y)));
}

bool ComputeLejaOrdering(const std::vector<double>& points,
                         std::vector<int>* ordering) {
  if (NULL == ordering) {
    return false;
  }

  // Margin to break ties deterministically in favor of a smaller index.
  const double kMargin(1e-9);

  const int num_points(static_cast<int>(points.size()));
  if (ordering->size() != static_cast<std::size_t>(num_points)) {
    ordering->resize(num_points);
  }
  std::vector<bool> is_chosen(num_points, false);
  std::vector<double> log_distance(num_points, 0.0);
  for (int n(0); n < num_points; ++n) {
    int best_index(-1);
    double best_score(0.0);
    for (int i(0); i < num_points; ++i) {
      if (is_chosen[i]) continue;
      const double score(0 == n ? std::fabs(points[i]) : log_distance[i]);
      if (best_index < 0 || best_score + kMargin < score) {
        best_index = i;
        best_score = score;
      }
    }
    if (best_index < 0) {
      return false;
    }
    is_chosen[best_index] = true;
    (*ordering)[n] = best_index;
    for (int i(0); i < num_points; ++i) {
      if (!is_chosen[i]) {
        log_distance[i] += std::log(std::fabs(points[i] - points[best_index]));
      }
    }
  }

  return true;
}

void PrintDataType(const std::string& symbol, std::ostream* stream) {
  std::string data_type("");
  std::size_t data_size(0);

  if ("c" == symbol) {
    data_type = "char";
    data_size = sizeof(std::int8_t);
  } else if ("s" == symbol) {
    data_type = "short";
    data_size = sizeof(std::int16_t);
  } else if ("h" == symbol) {
    data_type = "int";
    data_size = sizeof(int24_t);
  } else if ("i" == symbol) {
    data_type = "int";
    data_size = sizeof(std::int32_t);
  } else if ("l" == symbol) {
    data_type = "long";
    data_size = sizeof(std::int64_t);
  } else if ("C" == symbol) {
    data_type = "unsigned char";
    data_size = sizeof(std::uint8_t);
  } else if ("S" == symbol) {
    data_type = "unsigned short";
    data_size = sizeof(std::uint16_t);
  } else if ("H" == symbol) {
    data_type = "unsigned int";
    data_size = sizeof(uint24_t);
  } else if ("I" == symbol) {
    data_type = "unsigned int";
    data_size = sizeof(std::uint32_t);
  } else if ("L" == symbol) {
    data_type = "unsigned long";
    data_size = sizeof(std::uint64_t);
  } else if ("f" == symbol) {
    data_type = "float";
    data_size = sizeof(float);
  } else if ("d" == symbol) {
    data_type = "double";
    data_size = sizeof(double);
  } else if ("e" == symbol) {
    data_type = "long double";
    data_size = sizeof(long double);
  } else if ("a" == symbol) {
    data_type = "ascii";
  }

  std::ostringstream oss;
  oss << std::setw(2) << std::left << symbol;
  if (0 < data_size) {
    oss << "(" << data_type << ", " << data_size << "byte)";
  } else {
    oss << "(" << data_type << ")";
  }
  *stream << std::setw(27) << std::left << oss.str();
}

void PrintErrorMessage(const std::string& program_name,
                       const std::ostringstream& message) {
  std::ostringstream stream;
  stream << program_name << ": " << message.str() << "!" << std::endl;
  std::cerr << stream.str();
}

bool SetBinaryMode(bool fast_io) {
#ifdef _WIN32
  if (-1 == _setmode(_fileno(stdin), _O_BINARY) ||
      -1 == _setmode(_fileno(stdout), _O_BINARY)) {
    return false;
  }
#endif  // _WIN32
  if (fast_io) {
    std::ios_base::sync_with_stdio(false);
    std::cin.tie(NULL);
  }
  return true;
}

// clang-format off
#ifndef DOXYGEN_SHOULD_SKIP_THIS
template bool ReadStream<bool>(bool*, std::istream*);
template bool ReadStream<std::int8_t>(std::int8_t*, std::istream*);
template bool ReadStream<std::int16_t>(std::int16_t*, std::istream*);
template bool ReadStream<int24_t>(int24_t*, std::istream*);
template bool ReadStream<std::int32_t>(std::int32_t*, std::istream*);
template bool ReadStream<std::int64_t>(std::int64_t*, std::istream*);
template bool ReadStream<std::uint8_t>(std::uint8_t*, std::istream*);
template bool ReadStream<std::uint16_t>(std::uint16_t*, std::istream*);
template bool ReadStream<uint24_t>(uint24_t*, std::istream*);
template bool ReadStream<std::uint32_t>(std::uint32_t*, std::istream*);
template bool ReadStream<std::uint64_t>(std::uint64_t*, std::istream*);
template bool ReadStream<float>(float*, std::istream*);
template bool ReadStream<double>(double*, std::istream*);
template bool ReadStream<long double>(long double*, std::istream*);
template bool ReadStream<std::int8_t>(bool, int, int, int, std::vector<std::int8_t>*, std::istream*, int*);      // NOLINT
template bool ReadStream<std::int16_t>(bool, int, int, int, std::vector<std::int16_t>*, std::istream*, int*);    // NOLINT
template bool ReadStream<int24_t>(bool, int, int, int, std::vector<int24_t>*, std::istream*, int*);              // NOLINT
template bool ReadStream<std::int32_t>(bool, int, int, int, std::vector<std::int32_t>*, std::istream*, int*);    // NOLINT
template bool ReadStream<std::int64_t>(bool, int, int, int, std::vector<std::int64_t>*, std::istream*, int*);    // NOLINT
template bool ReadStream<std::uint8_t>(bool, int, int, int, std::vector<std::uint8_t>*, std::istream*, int*);    // NOLINT
template bool ReadStream<std::uint16_t>(bool, int, int, int, std::vector<std::uint16_t>*, std::istream*, int*);  // NOLINT
template bool ReadStream<uint24_t>(bool, int, int, int, std::vector<uint24_t>*, std::istream*, int*);            // NOLINT
template bool ReadStream<std::uint32_t>(bool, int, int, int, std::vector<std::uint32_t>*, std::istream*, int*);  // NOLINT
template bool ReadStream<std::uint64_t>(bool, int, int, int, std::vector<std::uint64_t>*, std::istream*, int*);  // NOLINT
template bool ReadStream<float>(bool, int, int, int, std::vector<float>*, std::istream*, int*);                  // NOLINT
template bool ReadStream<double>(bool, int, int, int, std::vector<double>*, std::istream*, int*);                // NOLINT
template bool ReadStream<long double>(bool, int, int, int, std::vector<long double>*, std::istream*, int*);      // NOLINT
template bool WriteStream<bool>(bool, std::ostream*);
template bool WriteStream<std::int8_t>(std::int8_t, std::ostream*);
template bool WriteStream<std::int16_t>(std::int16_t, std::ostream*);
template bool WriteStream<int24_t>(int24_t, std::ostream*);
template bool WriteStream<std::int32_t>(std::int32_t, std::ostream*);
template bool WriteStream<std::int64_t>(std::int64_t, std::ostream*);
template bool WriteStream<std::uint8_t>(std::uint8_t, std::ostream*);
template bool WriteStream<std::uint16_t>(std::uint16_t, std::ostream*);
template bool WriteStream<uint24_t>(uint24_t, std::ostream*);
template bool WriteStream<std::uint32_t>(std::uint32_t, std::ostream*);
template bool WriteStream<std::uint64_t>(std::uint64_t, std::ostream*);
template bool WriteStream<float>(float, std::ostream*);
template bool WriteStream<double>(double, std::ostream*);
template bool WriteStream<long double>(long double, std::ostream*);
template bool WriteStream<std::int8_t>(int, int, const std::vector<std::int8_t>&, std::ostream*, int*);      // NOLINT
template bool WriteStream<std::int16_t>(int, int, const std::vector<std::int16_t>&, std::ostream*, int*);    // NOLINT
template bool WriteStream<int24_t>(int, int, const std::vector<int24_t>&, std::ostream*, int*);              // NOLINT
template bool WriteStream<std::int32_t>(int, int, const std::vector<std::int32_t>&, std::ostream*, int*);    // NOLINT
template bool WriteStream<std::int64_t>(int, int, const std::vector<std::int64_t>&, std::ostream*, int*);    // NOLINT
template bool WriteStream<std::uint8_t>(int, int, const std::vector<std::uint8_t>&, std::ostream*, int*);    // NOLINT
template bool WriteStream<std::uint16_t>(int, int, const std::vector<std::uint16_t>&, std::ostream*, int*);  // NOLINT
template bool WriteStream<uint24_t>(int, int, const std::vector<uint24_t>&, std::ostream*, int*);            // NOLINT
template bool WriteStream<std::uint32_t>(int, int, const std::vector<std::uint32_t>&, std::ostream*, int*);  // NOLINT
template bool WriteStream<std::uint64_t>(int, int, const std::vector<std::uint64_t>&, std::ostream*, int*);  // NOLINT
template bool WriteStream<float>(int, int, const std::vector<float>&, std::ostream*, int*);                  // NOLINT
template bool WriteStream<double>(int, int, const std::vector<double>&, std::ostream*, int*);                // NOLINT
template bool WriteStream<long double>(int, int, const std::vector<long double>&, std::ostream*, int*);      // NOLINT
template bool SnPrintf(std::int8_t, const std::string&, std::size_t, char*);
template bool SnPrintf(std::int16_t, const std::string&, std::size_t, char*);
template bool SnPrintf(std::int32_t, const std::string&, std::size_t, char*);
template bool SnPrintf(std::int64_t, const std::string&, std::size_t, char*);
template bool SnPrintf(std::uint8_t, const std::string&, std::size_t, char*);
template bool SnPrintf(std::uint16_t, const std::string&, std::size_t, char*);
template bool SnPrintf(std::uint32_t, const std::string&, std::size_t, char*);
template bool SnPrintf(std::uint64_t, const std::string&, std::size_t, char*);
template bool SnPrintf(float, const std::string&, std::size_t, char*);
template bool SnPrintf(double, const std::string&, std::size_t, char*);
template bool SnPrintf(long double, const std::string&, std::size_t, char*);
#endif  // DOXYGEN_SHOULD_SKIP_THIS
// clang-format on

}  // namespace sptk
