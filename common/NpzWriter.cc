// Copyright (C) 2026 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#include "NpzWriter.h"

#include <algorithm>
#include <array>
#include <bit>
#include <fstream>
#include <limits>
#include <locale>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace {

template <typename UInt>
std::array<uint8_t, sizeof(UInt)> LittleEndianBytes(UInt value) {
  std::array<uint8_t, sizeof(UInt)> bytes;
  for (size_t i = 0; i < bytes.size(); ++i) {
    bytes[i] = static_cast<uint8_t>(value >> (i * 8));
  }
  return bytes;
}

template <typename UInt>
void AppendLittleEndian(std::vector<uint8_t>& output, UInt value) {
  const auto bytes = LittleEndianBytes(value);
  output.insert(output.end(), bytes.begin(), bytes.end());
}

void ValidateShape(std::span<const size_t> shape, size_t value_count) {
  size_t remaining = value_count;
  if (std::ranges::find(shape, 0) != shape.end()) {
    if (remaining == 0) return;
  } else {
    for (size_t extent : shape) {
      if (remaining % extent != 0) {
        remaining = 0;
        break;
      }
      remaining /= extent;
    }
    if (remaining == 1) return;
  }
  throw std::invalid_argument("NPZ array shape does not match the value count");
}

std::vector<uint8_t> MakeNpyArray(const std::string& dtype,
                                  std::span<const size_t> shape,
                                  const std::vector<uint8_t>& data) {
  std::ostringstream shape_stream;
  shape_stream.imbue(std::locale::classic());
  shape_stream << '(';
  for (size_t i = 0; i < shape.size(); ++i) {
    if (i != 0) shape_stream << ", ";
    shape_stream << shape[i];
  }
  if (shape.size() == 1) shape_stream << ',';
  shape_stream << ')';

  std::string header =
      "{'descr': '" + dtype +
      "', 'fortran_order': False, 'shape': " + shape_stream.str() + ", }";
  constexpr size_t kPreambleSize = 10;
  const size_t padding = (16 - ((kPreambleSize + header.size() + 1) % 16)) % 16;
  header.append(padding, ' ');
  header.push_back('\n');
  if (header.size() > std::numeric_limits<uint16_t>::max()) {
    throw std::runtime_error("NumPy array header exceeds NPY 1.0 limits");
  }

  const std::array<uint8_t, 8> preamble{0x93, 'N', 'U', 'M', 'P', 'Y', 1, 0};
  std::vector<uint8_t> result;
  result.reserve(kPreambleSize + header.size() + data.size());
  result.insert(result.end(), preamble.begin(), preamble.end());
  AppendLittleEndian(result, static_cast<uint16_t>(header.size()));
  result.insert(result.end(), header.begin(), header.end());
  result.insert(result.end(), data.begin(), data.end());
  return result;
}

uint32_t Crc32(const std::vector<uint8_t>& data) {
  uint32_t crc = 0xffffffffu;
  for (uint8_t byte : data) {
    crc ^= byte;
    for (unsigned int bit = 0; bit != 8; ++bit) {
      crc = (crc >> 1) ^ ((crc & 1) ? 0xedb88320u : 0u);
    }
  }
  return crc ^ 0xffffffffu;
}

template <typename UInt>
void WriteLittleEndian(std::ostream& stream, UInt value) {
  const auto bytes = LittleEndianBytes(value);
  stream.write(reinterpret_cast<const char*>(bytes.data()), bytes.size());
}

void Write16(std::ostream& stream, uint16_t value) {
  WriteLittleEndian(stream, value);
}

void Write32(std::ostream& stream, uint32_t value) {
  WriteLittleEndian(stream, value);
}

}  // namespace

namespace dp3::common {

void NpzWriter::AddArray(std::string name, std::span<const size_t> shape,
                         std::span<const double> values) {
  ValidateShape(shape, values.size());
  std::vector<uint8_t> data;
  data.reserve(values.size_bytes());
  for (double value : values) {
    AppendLittleEndian(data, std::bit_cast<uint64_t>(value));
  }
  AddEntry(std::move(name), MakeNpyArray("<f8", shape, data));
}

void NpzWriter::AddArray(std::string name, std::span<const size_t> shape,
                         std::span<const std::complex<double>> values) {
  ValidateShape(shape, values.size());
  std::vector<uint8_t> data;
  data.reserve(values.size_bytes());
  for (const std::complex<double>& value : values) {
    AppendLittleEndian(data, std::bit_cast<uint64_t>(value.real()));
    AppendLittleEndian(data, std::bit_cast<uint64_t>(value.imag()));
  }
  AddEntry(std::move(name), MakeNpyArray("<c16", shape, data));
}

void NpzWriter::AddString(std::string name, std::string_view value,
                          size_t width) {
  if (width == 0 || value.size() > width) {
    throw std::invalid_argument("NPZ string does not fit its Unicode width");
  }
  if (std::ranges::any_of(value, [](unsigned char ch) { return ch > 0x7f; })) {
    throw std::invalid_argument(
        "NPZ string must contain only ASCII characters");
  }
  std::vector<uint8_t> data;
  if (width > std::numeric_limits<uint32_t>::max() / sizeof(uint32_t)) {
    throw std::invalid_argument("NPZ string width exceeds ZIP32 limits");
  }
  data.reserve(width * sizeof(uint32_t));
  for (char ch : value) {
    AppendLittleEndian(data, static_cast<uint32_t>(ch));
  }
  data.resize(width * sizeof(uint32_t), 0);
  AddEntry(std::move(name),
           MakeNpyArray("<U" + std::to_string(width), {}, data));
}

void NpzWriter::AddEntry(std::string name, std::vector<uint8_t> data) {
  name += ".npy";
  const uint32_t crc = Crc32(data);
  entries_.push_back({std::move(name), std::move(data), crc});
}

void NpzWriter::Write(const std::string& filename) const {
  constexpr size_t kLocalHeaderSize = 30;
  constexpr size_t kCentralHeaderSize = 46;
  constexpr uint32_t kMaxZipSize = std::numeric_limits<uint32_t>::max();
  constexpr uint16_t kMaxZipEntries = std::numeric_limits<uint16_t>::max();
  constexpr uint16_t kMaxNameSize = std::numeric_limits<uint16_t>::max();
  constexpr uint16_t kZipDate = 0x0021;  // 1980-01-01.

  const auto size_error = [&filename] {
    return std::runtime_error("NPZ archive exceeds ZIP32 limits: " + filename);
  };
  if (entries_.size() > kMaxZipEntries) throw size_error();
  std::vector<uint32_t> offsets;
  offsets.reserve(entries_.size());
  uint64_t local_size = 0;
  uint64_t central_size = 0;
  for (const Entry& entry : entries_) {
    if (entry.name.size() > kMaxNameSize || entry.data.size() > kMaxZipSize ||
        local_size > kMaxZipSize) {
      throw size_error();
    }
    offsets.push_back(static_cast<uint32_t>(local_size));
    local_size +=
        kLocalHeaderSize + entry.name.size() + uint64_t{entry.data.size()};
    central_size += kCentralHeaderSize + entry.name.size();
  }
  if (local_size + central_size > kMaxZipSize) throw size_error();

  std::ofstream stream(filename, std::ios::binary | std::ios::trunc);
  if (!stream) {
    throw std::runtime_error("Cannot create NPZ archive: " + filename);
  }
  for (const Entry& entry : entries_) {
    Write32(stream, 0x04034b50);  // Local file header signature.
    Write16(stream, 20);
    Write16(stream, 0);
    Write16(stream, 0);  // Stored, no compression.
    Write16(stream, 0);
    Write16(stream, kZipDate);
    Write32(stream, entry.crc);
    Write32(stream, static_cast<uint32_t>(entry.data.size()));
    Write32(stream, static_cast<uint32_t>(entry.data.size()));
    Write16(stream, static_cast<uint16_t>(entry.name.size()));
    Write16(stream, 0);
    stream.write(entry.name.data(), entry.name.size());
    stream.write(reinterpret_cast<const char*>(entry.data.data()),
                 entry.data.size());
  }

  for (size_t i = 0; i < entries_.size(); ++i) {
    const Entry& entry = entries_[i];
    Write32(stream, 0x02014b50);  // Central directory header signature.
    Write16(stream, 20);
    Write16(stream, 20);
    Write16(stream, 0);
    Write16(stream, 0);
    Write16(stream, 0);
    Write16(stream, kZipDate);
    Write32(stream, entry.crc);
    Write32(stream, static_cast<uint32_t>(entry.data.size()));
    Write32(stream, static_cast<uint32_t>(entry.data.size()));
    Write16(stream, static_cast<uint16_t>(entry.name.size()));
    Write16(stream, 0);
    Write16(stream, 0);
    Write16(stream, 0);
    Write16(stream, 0);
    Write32(stream, 0);
    Write32(stream, offsets[i]);
    stream.write(entry.name.data(), entry.name.size());
  }

  Write32(stream, 0x06054b50);  // End of central directory signature.
  Write16(stream, 0);
  Write16(stream, 0);
  Write16(stream, static_cast<uint16_t>(entries_.size()));
  Write16(stream, static_cast<uint16_t>(entries_.size()));
  Write32(stream, static_cast<uint32_t>(central_size));
  Write32(stream, static_cast<uint32_t>(local_size));
  Write16(stream, 0);
  stream.close();
  if (!stream) {
    throw std::runtime_error("Failed writing NPZ archive: " + filename);
  }
}

}  // namespace dp3::common
