// Copyright (C) 2022 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#ifndef DP3_AARTFAAC_FILE_H_
#define DP3_AARTFAAC_FILE_H_

#include <complex>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>

#include "PacketHeader.h"

#include "base/RcuMode.h"

namespace dp3::aartfaac {

struct Timestep {
  double startTime, endTime;
};

/**
 * CASA times are not in MJD, but in s.
 */
constexpr double TimeToCasa(double timestamp) {
  return timestamp + ((2440587.5 - 2400000.5) * 86400.0);
}

// An AARTFAAC file has a header followed by the data, which is written as:
// std::complex<float>
// visibilities[nr_baselines][nr_channels][nr_pols][nr_pols];
class File {
 public:
  File(const char *filename, base::RcuMode mode)
      : filename_(filename), mode_(mode) {
    OpenAndReadHeader();
    bandwidth_ = mode.Bandwidth();
    if (mode.mode != base::RcuMode::Unused) {
      frequency_ = header_.FirstChannelFrequency();
    }
    SeekToTimestep(0);
  }

  explicit File(const char *filename)
      : filename_(filename), mode_(base::RcuMode::Unused) {
    OpenAndReadHeader();
    SeekToTimestep(0);
  }

  void SkipTimesteps(int count) {
    file_.seekg(count * (header_size_ + blockSize_), std::ios::cur);
    blockPosition_ += count;
  }

  void SeekToTimestep(size_t timestep) {
    file_.seekg(timestep * (header_size_ + blockSize_), std::ios::beg);
    blockPosition_ = timestep;
  }

  Timestep ReadTimestep(std::complex<float> *buffer) {
    ReadHeader();
    file_.read(reinterpret_cast<char *>(buffer), blockSize_);
    if (!file_) throw std::runtime_error("Error reading file");
    ++blockPosition_;

    return Timestep{TimeToCasa(header_.StartTime()),
                    TimeToCasa(header_.EndTime())};
  }

  Timestep ReadMetadata() {
    const size_t pos = blockPosition_;
    ReadHeader();
    SeekToTimestep(pos);
    return Timestep{TimeToCasa(header_.StartTime()),
                    TimeToCasa(header_.EndTime())};
  }

  bool HasMore() const {
    return blockPosition_ < (filesize_ / (header_size_ + blockSize_));
  }

  size_t NTimesteps() const { return filesize_ / (header_size_ + blockSize_); }

  size_t VisPerTimestep() const { return header_.VisPerTimestep(); }

  size_t NChannels() const { return header_.NrChannels(); }

  size_t NAntennas() const { return header_.NrReceivers(); }

  size_t NPolarizations() const { return header_.NrPolarizations(); }

  uint8_t CorrelationMode() const { return header_.CorrelationMode(); }

  double Bandwidth() const { return bandwidth_; }
  double StartTime() const { return TimeToCasa(header_.StartTime()); }
  double Frequency() const { return frequency_; }
  double IntegrationTime() const {
    return header_.EndTime() - header_.StartTime();
  }

  const PacketHeader &Header() const { return header_; }

  size_t BlockPos() const { return blockPosition_; }

 private:
  static constexpr size_t kV2HeaderSize = 512;
  static constexpr uint32_t kLegacyMagic = 0x3B98F002u;
  static constexpr uint32_t kCurrentMagic = 0x3B98F003u;

  void OpenAndReadHeader() {
    file_.open(filename_);
    file_.seekg(0, std::ios::end);
    filesize_ = file_.tellg();
    DetectHeaderSize();
    blockSize_ = sizeof(std::complex<float>) * header_.VisPerTimestep();
  }

  /// Determine the header layout once, from the first record's magic value.
  void DetectHeaderSize() {
    file_.seekg(0, std::ios::beg);
    uint32_t magic = 0;
    file_.read(reinterpret_cast<char *>(&magic), sizeof(magic));
    if (!file_) throw std::runtime_error("Error reading file");
    if (magic == kLegacyMagic) {
      header_size_ = kV2HeaderSize;
    } else if (magic == kCurrentMagic) {
      header_size_ = sizeof(PacketHeader);
    } else {
      throw std::runtime_error("Unsupported AARTFAAC header magic");
    }
    file_.seekg(0, std::ios::beg);
    ReadHeader();
  }

  void ReadHeader() {
    if (header_size_ == kV2HeaderSize) {
      // Only read the legacy header, never the start of the visibility block.
      LegacyHeader legacy_header;
      file_.read(reinterpret_cast<char *>(&legacy_header),
                 sizeof(legacy_header));
      if (!file_) throw std::runtime_error("Error reading file");
      header_ = ConvertLegacy512Header(legacy_header, mode_);
    } else {
      file_.read(reinterpret_cast<char *>(&header_), sizeof(PacketHeader));
      if (!file_) throw std::runtime_error("Error reading file");
    }
    header_.Check();
  }

  struct LegacyHeader {
    uint32_t magic;
    uint16_t nr_receivers;
    uint8_t nr_polarizations;
    uint8_t correlation_mode;
    double start_time;
    double end_time;
    uint32_t weights[78];
    uint32_t nr_samples_per_integration;
    uint16_t nr_channels;
    uint16_t subband;
    double first_channel_frequency;
    double channel_bandwidth;
    char pad[152];
  };
  static_assert(sizeof(LegacyHeader) == kV2HeaderSize);

  static PacketHeader ConvertLegacy512Header(const LegacyHeader &lh,
                                             base::RcuMode mode) {
    PacketHeader h;
    h.magic = lh.magic;
    h.nr_receivers = lh.nr_receivers;
    h.nr_polarizations = lh.nr_polarizations;
    h.correlation_mode = lh.correlation_mode;
    h.start_time = lh.start_time;
    h.end_time = lh.end_time;
    std::fill_n(h.weights, std::size(h.weights), 0u);
    for (size_t i = 0; i < 78; ++i) h.weights[i] = lh.weights[i];
    h.nr_samples_per_integration = lh.nr_samples_per_integration;
    h.nr_channels = lh.nr_channels;
    if (mode.mode != base::RcuMode::Unused) {
      // The legacy header stores a subband index; derive the frequency in the
      // same way as aartfaac-tools does.
      h.channel_bandwidth = mode.Bandwidth();
      h.first_channel_frequency =
          mode.Bandwidth() * lh.subband + mode.FrequencyOffset();
    } else {
      h.first_channel_frequency = lh.first_channel_frequency;
      h.channel_bandwidth = lh.channel_bandwidth;
    }
    return h;
  }

  std::ifstream file_;
  size_t blockSize_ = 0;
  size_t header_size_ = sizeof(PacketHeader);
  size_t filesize_ = 0;
  size_t blockPosition_ = 0;
  std::string filename_;
  PacketHeader header_;
  base::RcuMode mode_;
  double frequency_ = 0.0;
  double bandwidth_ = 0.0;
};
}  // namespace dp3::aartfaac
#endif  // AARTFAAC_FILE_H_
