// Copyright (C) 2022 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#ifndef DP3_STEPS_PREDICTIONGPURESOURCES_H_
#define DP3_STEPS_PREDICTIONGPURESOURCES_H_

#if defined(USE_FAST_PREDICT) && defined(HAVE_GPU_SUPPORT)
#include <memory>
#include <utility>

#include <cudawrappers/cu.hpp>

namespace dp3::steps {

constexpr int kPredictionGpuDeviceId = 0;

struct PredictionGpuResources {
  PredictionGpuResources() {
    cu::init();
    if (!(device = std::make_shared<cu::Device>(kPredictionGpuDeviceId))) {
      throw std::runtime_error("Failed to create CUDA device at index " +
                               std::to_string(kPredictionGpuDeviceId));
    }
    if (!(context =
              std::make_shared<cu::Context>(kPredictionGpuDeviceId, *device))) {
      throw std::runtime_error("Failed to create CUDA context at index " +
                               std::to_string(kPredictionGpuDeviceId));
    }
  }

  std::shared_ptr<cu::Device> device;
  std::shared_ptr<cu::Context> context;
};

inline std::pair<std::shared_ptr<cu::Device>, std::shared_ptr<cu::Context>>
GetPredictionGpuResources() {
  static PredictionGpuResources resources;
  return {resources.device, resources.context};
}

}  // namespace dp3::steps
#endif

#endif  // DP3_STEPS_PREDICTIONGPURESOURCES_H_
