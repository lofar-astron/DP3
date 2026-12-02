// Copyright (C) 2026 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

/// @file
/// Batch GPU predictions from multiple FastPredict steps.

#ifndef DP3_COMMON_FASTPREDICTBATCHER_H_
#define DP3_COMMON_FASTPREDICTBATCHER_H_

#ifdef USE_FAST_PREDICT

#if defined(HAVE_GPU_SUPPORT)

#include <array>
#include <deque>
#include <memory>
#include <mutex>
#include <vector>

#include <cudawrappers/cu.hpp>

#include "base/DPBuffer.h"

namespace predict {
class PredictPlanExecGPU;
}  // namespace predict

namespace dp3::steps {
class FastPredict;
}

namespace dp3::common {

/// Shared GPU execution behind independent direction-specific steps.
/// Grouping compatible directions into larger batches makes GPU execution more
/// efficient than predicting each direction separately.
/// The number of directions in a batch is mainly limited by the GPU memory
/// available for sources, beams, and outputs also see
/// FastPredictBatcher::EstimateMemory(...).
class FastPredictBatcher {
 public:
  /// Construct a batcher using the given GPU device and context.
  FastPredictBatcher(std::shared_ptr<cu::Device> device,
                     std::shared_ptr<cu::Context> context);
  ~FastPredictBatcher();

  /// Collect requests until Flush() is called.
  class Scope {
   public:
    explicit Scope(FastPredictBatcher* predictor);
    ~Scope();
    Scope(const Scope&) = delete;
    Scope& operator=(const Scope&) = delete;
    /// Execute and deliver collected predictions before returning.
    void Flush();

   private:
    /// Batcher collecting requests, or null after flushing.
    FastPredictBatcher* predictor_;
  };

  /// Submit a buffer to be included for batched prediction
  /// The endpoint must remain valid until the request completes or is canceled.
  void Submit(steps::FastPredict& endpoint,
              std::unique_ptr<base::DPBuffer> buffer);

 private:
  /// Direction endpoint and its input buffer.
  struct Request {
    steps::FastPredict* endpoint;            ///< Direction-specific step.
    std::unique_ptr<base::DPBuffer> buffer;  ///< Buffer to predict.
  };
  struct Batch;  ///< Combined sources, beam mappings, and pinned host data.
  struct PendingPrediction;  ///< Output, requests, and batch kept until
                             ///< delivery.

  /// Start collecting requests; throw if collection is already active.
  void Begin();
  /// Discard collected requests and end collection without predicting.
  void Cancel();
  /// End collection, execute collected requests, and deliver their results.
  void Flush();
  /// Split requests by compatibility, GPU memory, and index limits; drain
  /// results.
  void Run(std::vector<Request> requests);
  /// Prepare geometry and beams, reuse or build a batch, and enqueue batched
  /// prediction.
  void Execute(std::vector<Request> requests);
  /// Wait for the oldest output and pass each direction to its endpoint.
  void ConsumeOldest();
  /// Wait for and deliver all pending outputs in enqueue order.
  void Drain();
  /// Compare the predict settings, antenna geometry, time, exposure, and UVW.
  /// When all these match, the sources and beams can be combined into a single
  /// batch.
  static bool Compatible(const Request& left, const Request& right);
  /// Estimate device bytes for sources, beams, and outputs in a batch.
  static size_t EstimateMemory(const std::vector<Request>& requests);
  /// Check source, beam, and output dimensions against GPU index limits.
  static bool FitsIndexRange(const std::vector<Request>& requests);

  std::shared_ptr<cu::Device> device_;       ///< GPU device.
  std::shared_ptr<cu::Context> context_;     ///< GPU context.
  std::unique_ptr<cu::Stream> stream_;       ///< Prediction stream.
  std::unique_ptr<cu::Stream> copy_stream_;  ///< Output transfer stream.
  std::mutex collection_mutex_;    ///< Protects collecting_ and requests_.
  std::mutex execution_mutex_;     ///< Serializes batch execution and delivery.
  bool collecting_ = false;        ///< A collection scope is active.
  std::vector<Request> requests_;  ///< Collected requests.
  /// Cached batches, ordered from least to most recently used.
  std::vector<std::shared_ptr<Batch>> batches_;
  /// Reused GPU executor; recreated when plan dimensions or flags change.
  std::unique_ptr<predict::PredictPlanExecGPU> executor_;
  /// Two reusable output slots, allowing transfers to overlap execution.
  std::array<std::unique_ptr<PendingPrediction>, 2> slots_;
  /// Indices of in-flight slots in enqueue order.
  std::deque<size_t> pending_;
  size_t next_slot_ = 0;     ///< Slot for the next prediction.
  size_t cached_bytes_ = 0;  ///< Estimated device bytes for cached batches.
};

}  // namespace dp3::common

#endif  // HAVE_GPU_SUPPORT
#endif  // USE_FAST_PREDICT
#endif
