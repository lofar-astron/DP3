#include "aartfaac/File.h"

#include <complex>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <vector>

#include <boost/filesystem.hpp>  // for the unique_path generation
#include <boost/test/unit_test.hpp>

#include "base/RcuMode.h"

namespace {

template <typename T>
void PutField(std::vector<char>& buffer, size_t offset, T value) {
  std::memcpy(buffer.data() + offset, &value, sizeof(T));
}

struct SmallLegacyFileFixture {
  SmallLegacyFileFixture() {
    path = (std::filesystem::temp_directory_path() /
            boost::filesystem::unique_path("tmp%%%%%%%.vis").string())
               .string();

    // One timestep with two receivers, one channel and four polarizations:
    // 512-byte header + 3 baselines * 1 channel * 4 pols * 8 bytes = 608 bytes.
    std::vector<char> header(512, 0);
    PutField(header, 0, uint32_t{0x3B98F002});  // legacy magic
    PutField(header, 4, uint16_t{2});           // nr receivers
    PutField(header, 6, uint8_t{4});            // nr polarizations
    PutField(header, 7, uint8_t{15});           // correlation mode
    PutField(header, 8, 1.0);                   // start time
    PutField(header, 16, 2.0);                  // end time
    PutField(header, 336, uint32_t{1});         // nr samples per integration
    PutField(header, 340, uint16_t{1});         // nr channels
    PutField(header, 342, uint16_t{0});         // subband

    std::ofstream file(path, std::ios::binary);
    file.write(header.data(), header.size());
    const std::vector<char> data(96, 0);
    file.write(data.data(), data.size());
  }

  ~SmallLegacyFileFixture() { std::filesystem::remove(path); }

  std::string path;
};

}  // namespace

BOOST_AUTO_TEST_SUITE(aartfaacfile)

BOOST_FIXTURE_TEST_CASE(open_small_legacy_file, SmallLegacyFileFixture) {
  dp3::aartfaac::File file(path.c_str(), dp3::base::RcuMode::FromNumber(3));

  BOOST_CHECK_EQUAL(file.Header().Magic(), 0x3B98F002u);
  BOOST_CHECK_EQUAL(file.NAntennas(), 2u);
  BOOST_CHECK_EQUAL(file.NPolarizations(), 4u);
  BOOST_CHECK_EQUAL(file.CorrelationMode(), 15u);
  BOOST_CHECK_EQUAL(file.Header().NrChannels(), 1u);
  BOOST_CHECK_EQUAL(file.VisPerTimestep(), 12u);
  BOOST_CHECK_EQUAL(file.NTimesteps(), 1u);
  BOOST_CHECK_CLOSE(file.IntegrationTime(), 1.0, 1e-6);

  std::vector<std::complex<float>> data(file.VisPerTimestep());
  BOOST_REQUIRE_NO_THROW(file.ReadTimestep(data.data()));
  BOOST_CHECK(!file.HasMore());
}

BOOST_AUTO_TEST_SUITE_END()
