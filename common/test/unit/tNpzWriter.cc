// Copyright (C) 2026 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#include "common/NpzWriter.h"

#include <array>
#include <bit>
#include <complex>
#include <cstdint>
#include <fstream>
#include <iterator>
#include <stdexcept>
#include <string>
#include <string_view>

#include <boost/crc.hpp>
#include <boost/endian/conversion.hpp>
#include <boost/test/unit_test.hpp>

#include "common/test/unit/fixtures/fDirectory.h"

using dp3::common::NpzWriter;
using dp3::common::test::FixtureDirectory;

namespace {

template <typename T>
T ReadLittleEndian(std::string_view data, size_t offset) {
  BOOST_REQUIRE_LE(offset, data.size());
  BOOST_REQUIRE_LE(sizeof(T), data.size() - offset);
  return boost::endian::endian_load<T, sizeof(T), boost::endian::order::little>(
      reinterpret_cast<const unsigned char*>(data.data() + offset));
}

// Follow a ZIP directory entry to the stored NPY member and return its payload.
std::string_view ReadNpyPayload(std::string_view archive, size_t& entry_offset,
                                std::string_view name, std::string_view dtype,
                                std::string_view shape) {
  const std::string_view entry = archive.substr(entry_offset);
  BOOST_REQUIRE_EQUAL(ReadLittleEndian<uint32_t>(entry, 0), 0x02014b50u);
  const size_t name_size = ReadLittleEndian<uint16_t>(entry, 28);
  BOOST_TEST(entry.substr(46, name_size) == name);
  const size_t extra_size = ReadLittleEndian<uint16_t>(entry, 30);
  const size_t comment_size = ReadLittleEndian<uint16_t>(entry, 32);
  entry_offset += 46 + name_size + extra_size + comment_size;

  const size_t local_offset = ReadLittleEndian<uint32_t>(entry, 42);
  const std::string_view local = archive.substr(local_offset);
  BOOST_REQUIRE_EQUAL(ReadLittleEndian<uint32_t>(local, 0), 0x04034b50u);
  BOOST_REQUIRE_EQUAL(ReadLittleEndian<uint16_t>(local, 8), 0u);  // Stored.
  const size_t local_name_size = ReadLittleEndian<uint16_t>(local, 26);
  BOOST_TEST(local.substr(30, local_name_size) == name);
  const size_t npy_offset =
      30 + local_name_size + ReadLittleEndian<uint16_t>(local, 28);
  const size_t npy_size = ReadLittleEndian<uint32_t>(entry, 24);
  const std::string_view npy = local.substr(npy_offset, npy_size);
  BOOST_REQUIRE_EQUAL(npy.size(), npy_size);
  boost::crc_32_type crc;
  crc.process_bytes(npy.data(), npy.size());
  BOOST_TEST(crc.checksum() == ReadLittleEndian<uint32_t>(entry, 16));
  BOOST_TEST(crc.checksum() == ReadLittleEndian<uint32_t>(local, 14));

  BOOST_REQUIRE(npy.starts_with(std::string_view{"\x93NUMPY\x01\x00", 8}));
  const size_t header_size = ReadLittleEndian<uint16_t>(npy, 8);
  const std::string_view header = npy.substr(10, header_size);
  BOOST_TEST(header.find("'descr': '" + std::string(dtype) + "'") !=
             std::string_view::npos);
  BOOST_TEST(header.find("'shape': " + std::string(shape)) !=
             std::string_view::npos);
  BOOST_TEST(header.find("'fortran_order': False") != std::string_view::npos);
  return npy.substr(10 + header_size);
}

}  // namespace

BOOST_AUTO_TEST_SUITE(npz_writer)

BOOST_FIXTURE_TEST_CASE(writes_named_arrays, FixtureDirectory) {
  const std::array values{1.25, -2.5, 3.75, 4.0};
  const std::array complex_values{std::complex<double>{-1.5, 2.25}};
  NpzWriter writer;
  writer.AddArray("real", std::array<size_t, 2>{2, 2}, values);
  writer.AddArray("complex", std::array<size_t, 1>{1}, complex_values);
  writer.AddString("label", "OK", 3);
  writer.Write("arrays.npz");

  std::ifstream input("arrays.npz", std::ios::binary);
  BOOST_REQUIRE(input.is_open());
  const std::string bytes{std::istreambuf_iterator<char>{input}, {}};
  const std::string_view archive = bytes;
  constexpr size_t kZipFooterSize = 22;
  BOOST_REQUIRE_GE(archive.size(), kZipFooterSize);
  const std::string_view footer =
      archive.substr(archive.size() - kZipFooterSize);
  BOOST_REQUIRE_EQUAL(ReadLittleEndian<uint32_t>(footer, 0), 0x06054b50u);
  BOOST_TEST(ReadLittleEndian<uint16_t>(footer, 10) == 3u);
  size_t entry_offset = ReadLittleEndian<uint32_t>(footer, 16);

  const std::string_view real =
      ReadNpyPayload(archive, entry_offset, "real.npy", "<f8", "(2, 2)");
  BOOST_REQUIRE_EQUAL(real.size(), values.size() * sizeof(double));
  for (size_t i = 0; i < values.size(); ++i) {
    BOOST_TEST(std::bit_cast<double>(ReadLittleEndian<uint64_t>(real, 8 * i)) ==
               values[i]);
  }

  const std::string_view complex =
      ReadNpyPayload(archive, entry_offset, "complex.npy", "<c16", "(1,)");
  BOOST_REQUIRE_EQUAL(complex.size(), 16u);
  BOOST_TEST(std::bit_cast<double>(ReadLittleEndian<uint64_t>(complex, 0)) ==
             complex_values[0].real());
  BOOST_TEST(std::bit_cast<double>(ReadLittleEndian<uint64_t>(complex, 8)) ==
             complex_values[0].imag());

  const std::string_view label =
      ReadNpyPayload(archive, entry_offset, "label.npy", "<U3", "()");
  BOOST_REQUIRE_EQUAL(label.size(), 12u);
  BOOST_TEST(ReadLittleEndian<uint32_t>(label, 0) == uint32_t{'O'});
  BOOST_TEST(ReadLittleEndian<uint32_t>(label, 4) == uint32_t{'K'});
  BOOST_TEST(ReadLittleEndian<uint32_t>(label, 8) == 0u);
  BOOST_TEST(entry_offset == archive.size() - kZipFooterSize);
}

BOOST_AUTO_TEST_CASE(rejects_invalid_shape) {
  NpzWriter writer;
  const std::array values{1.0, 2.0};
  const std::array<size_t, 2> shape{2, 2};
  BOOST_CHECK_THROW(writer.AddArray("real", shape, values),
                    std::invalid_argument);
}

BOOST_AUTO_TEST_CASE(rejects_invalid_string) {
  NpzWriter writer;
  BOOST_CHECK_THROW(writer.AddString("label", "OK", 1), std::invalid_argument);
  BOOST_CHECK_THROW(writer.AddString("label", "\xc3\xa9", 2),
                    std::invalid_argument);
}

BOOST_AUTO_TEST_SUITE_END()
