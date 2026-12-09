// Copyright (C) 2026 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#ifndef DP3_COMMON_NPZWRITER_H_
#define DP3_COMMON_NPZWRITER_H_

#include <complex>
#include <cstddef>
#include <cstdint>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace dp3::common {

/// Writes named NumPy arrays to an uncompressed ZIP32 (.npz) archive.
class NpzWriter {
 public:
  /// Adds a float64 array. Supply values in row-major order.
  void AddArray(std::string name, std::span<const std::size_t> shape,
                std::span<const double> values);

  /// Adds a complex128 array. Supply values in row-major order.
  void AddArray(std::string name, std::span<const std::size_t> shape,
                std::span<const std::complex<double>> values);

  /// Adds an ASCII string as a NumPy Unicode scalar of the given width.
  void AddString(std::string name, std::string_view value, std::size_t width);

  /// Writes all added arrays, replacing the file if it already exists.
  void Write(const std::string& filename) const;

 private:
  struct Entry {
    std::string name;
    std::vector<std::uint8_t> data;
    std::uint32_t crc;
  };

  void AddEntry(std::string name, std::vector<std::uint8_t> data);

  std::vector<Entry> entries_;
};

}  // namespace dp3::common

#endif  // DP3_COMMON_NPZWRITER_H_
