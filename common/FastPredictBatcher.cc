// Copyright (C) 2026 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#include "FastPredictBatcher.h"

#ifdef USE_FAST_PREDICT

#include <algorithm>
#include <array>
#include <chrono>
#include <exception>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>

#include <aocommon/logger.h>
#include <predict/plans/PredictPlanExecGPU.h>
#include <schaapcommon/threading/recursivefor.h>

#include "steps/FastPredict.h"

namespace dp3::common {

using steps::FastPredict;

struct FastPredictBatcher::Batch {
  std::vector<FastPredict*> endpoints;
  std::vector<size_t> generations;
  predict::PointSourceCollection points;
  predict::GaussianSourceCollection gaussians;
  std::vector<size_t> point_offsets{0};
  std::vector<size_t> gaussian_offsets{0};
  std::vector<int> point_beams;
  std::vector<int> gaussian_beams;
  // Beam IDs are local to an endpoint, whereas these ordinals are batch-wide.
  std::vector<std::pair<FastPredict*, size_t>> beam_keys;
  xt::xtensor<float, 4> beams;
  // Register fixed-size batch inputs once. Registrations must be destroyed
  // before their tensors. Pending predictions retain ownership of the batch.
  std::unique_ptr<cu::HostMemory> dev_pinned_point_spectra;
  std::unique_ptr<cu::HostMemory> dev_pinned_gaussian_spectra;
  std::unique_ptr<cu::HostMemory> dev_pinned_beams;
  size_t dev_estimated_bytes;

  Batch(const std::vector<Request>& requests)
      : dev_estimated_bytes(EstimateMemory(requests)) {
    const auto& settings = requests.front().endpoint->predict_settings_;
    std::map<std::pair<FastPredict*, size_t>, int> beam_ordinals;
    for (const Request& request : requests) {
      FastPredict& endpoint = *request.endpoint;
      endpoints.push_back(&endpoint);
      generations.push_back(endpoint.plan_generation_);
      if (settings.apply_beam) {
        std::set<size_t> beam_ids = endpoint.point_sources_.unique_beam_ids;
        beam_ids.insert(endpoint.gaussian_sources_.unique_beam_ids.begin(),
                        endpoint.gaussian_sources_.unique_beam_ids.end());
        for (size_t id : beam_ids) {
          if (beam_keys.size() >=
              static_cast<size_t>(std::numeric_limits<int>::max())) {
            throw std::runtime_error("Too many beams in prediction batch");
          }
          beam_ordinals.emplace(std::make_pair(&endpoint, id),
                                beam_keys.size());
          beam_keys.emplace_back(&endpoint, id);
        }
      }
      for (size_t i = 0; i < endpoint.point_sources_.Size(); ++i) {
        points.Add(endpoint.point_sources_[i]);
        if (settings.apply_beam) {
          point_beams.push_back(beam_ordinals.at(
              {&endpoint, endpoint.point_sources_.beam_id[i]}));
        }
      }
      for (size_t i = 0; i < endpoint.gaussian_sources_.Size(); ++i) {
        gaussians.Add(endpoint.gaussian_sources_[i]);
        if (settings.apply_beam) {
          gaussian_beams.push_back(beam_ordinals.at(
              {&endpoint, endpoint.gaussian_sources_.beam_id[i]}));
        }
      }
      point_offsets.push_back(points.Size());
      gaussian_offsets.push_back(gaussians.Size());
    }
    const size_t max_threads =
        schaapcommon::ThreadPool::GetInstance().NThreads();
    if (points.Size()) {
      points.EvaluateSpectra(settings.frequencies, max_threads);
      dev_pinned_point_spectra = std::make_unique<cu::HostMemory>(
          points.evaluated_spectra.data(),
          points.evaluated_spectra.size() * sizeof(float));
    }
    if (gaussians.Size()) {
      gaussians.EvaluateSpectra(settings.frequencies, max_threads);
      dev_pinned_gaussian_spectra = std::make_unique<cu::HostMemory>(
          gaussians.evaluated_spectra.data(),
          gaussians.evaluated_spectra.size() * sizeof(float));
    }
    if (settings.apply_beam) {
      beams.resize({std::max(size_t{1}, beam_keys.size()), settings.nstations,
                    size_t{2}, settings.nchannels});
      beams.fill(0.0f);
      dev_pinned_beams = std::make_unique<cu::HostMemory>(
          beams.data(), beams.size() * sizeof(float));
    }
  }

  bool Matches(const std::vector<Request>& requests) const {
    if (requests.size() != endpoints.size()) return false;
    for (size_t i = 0; i < requests.size(); ++i) {
      if (requests[i].endpoint != endpoints[i] ||
          requests[i].endpoint->plan_generation_ != generations[i]) {
        return false;
      }
    }
    return true;
  }

  void UpdateBeams() {
    for (size_t ordinal = 0; ordinal < beam_keys.size(); ++ordinal) {
      const auto [endpoint, id] = beam_keys[ordinal];
      const predict::BeamResponsePlan& plan = *endpoint->beam_response_plan_;
      const auto& values = plan.beam_cache.at(id);
      const auto& stations = plan.GetStationIndices();
      if (values.shape() !=
          std::array<size_t, 4>{stations.size(), 1, 2, beams.shape(3)}) {
        throw std::runtime_error("Invalid array-factor beam cache shape");
      }
      // Each station contains contiguous real and imaginary channel rows.
      // Copy directly to avoid view assignment and its temporary allocation.
      const size_t station_size = 2 * beams.shape(3);
      float* destination = beams.data() + ordinal * beams.strides()[0];
      for (size_t row = 0; row < stations.size(); ++row) {
        std::copy_n(values.data() + row * values.strides()[0], station_size,
                    destination + stations[row] * beams.strides()[1]);
      }
    }
  }
};

struct FastPredictBatcher::PendingPrediction {
  predict::PredictPlanExecGPU::BatchOutput
      output;  // Output buffer and GPU memory for a batch of directions.
  std::vector<Request>
      requests;  // The requests that are being processed in this batch.
  std::shared_ptr<Batch>
      batch;  // The batch of sources and beams that is being processed.
  size_t direction_size = 0;  // Number of directions in the batch.
  std::chrono::steady_clock::time_point
      prediction_start;  // Time when the prediction was started, used for
                         // profiling.
};

FastPredictBatcher::FastPredictBatcher(std::shared_ptr<cu::Device> device,
                                       std::shared_ptr<cu::Context> context)
    : device_(std::move(device)), context_(std::move(context)) {
  // Initialize GPU resources.
  context_->setCurrent();
  stream_ = std::make_unique<cu::Stream>();
  copy_stream_ = std::make_unique<cu::Stream>(CU_STREAM_NON_BLOCKING);
}

FastPredictBatcher::~FastPredictBatcher() {
  context_->setCurrent();

  for (auto* stream : {stream_.get(), copy_stream_.get()}) {
    try {
      stream->synchronize();
    } catch (...) {
    }
  }
  for (auto& slot : slots_) slot.reset();
  batches_.clear();
  executor_.reset();
  copy_stream_.reset();
  stream_.reset();
}

FastPredictBatcher::Scope::Scope(FastPredictBatcher* predictor)
    : predictor_(predictor) {
  if (predictor_) predictor_->Begin();
}

FastPredictBatcher::Scope::~Scope() {
  if (predictor_) predictor_->Cancel();
}

void FastPredictBatcher::Scope::Flush() {
  FastPredictBatcher* predictor = predictor_;
  predictor_ = nullptr;
  if (predictor) predictor->Flush();
}

void FastPredictBatcher::Begin() {
  std::lock_guard lock(collection_mutex_);
  if (collecting_ || !requests_.empty()) {
    throw std::logic_error("Nested FastPredict collection scope");
  }
  collecting_ = true;
}

void FastPredictBatcher::Cancel() {
  std::lock_guard lock(collection_mutex_);
  requests_.clear();
  collecting_ = false;
}

void FastPredictBatcher::Submit(FastPredict& endpoint,
                                std::unique_ptr<base::DPBuffer> buffer) {
  {
    std::lock_guard lock(collection_mutex_);
    if (collecting_) {
      // Register request for batched prediction.
      requests_.push_back({&endpoint, std::move(buffer)});
      return;
    }
  }
  // collecting_ = false, so batched prediction is not active. Execute a single
  // request immediately.
  std::vector<Request> requests;
  requests.push_back({&endpoint, std::move(buffer)});
  Run(std::move(requests));
}

void FastPredictBatcher::Flush() {
  std::vector<Request> requests;
  {
    std::lock_guard lock(collection_mutex_);
    collecting_ = false;
    requests.swap(requests_);
  }
  Run(std::move(requests));
}

bool FastPredictBatcher::Compatible(const Request& left, const Request& right) {
  const auto& a = left.endpoint->predict_settings_;
  const auto& b = right.endpoint->predict_settings_;
  return a.nstations == b.nstations && a.nbaselines == b.nbaselines &&
         a.nchannels == b.nchannels && a.nstokes == b.nstokes &&
         a.compute_stokes_I_only == b.compute_stokes_I_only &&
         a.apply_beam == b.apply_beam && a.beam_mode == b.beam_mode &&
         a.reference.ra == b.reference.ra &&
         a.reference.dec == b.reference.dec &&
         a.scaled_ncp_uvw == b.scaled_ncp_uvw &&
         a.correct_frequency_smearing == b.correct_frequency_smearing &&
         a.correct_time_smearing == b.correct_time_smearing &&
         a.baselines == b.baselines && a.channel_widths == b.channel_widths &&
         std::equal(a.frequencies.begin(), a.frequencies.end(),
                    b.frequencies.begin(), b.frequencies.end()) &&
         left.endpoint->getInfoOut().antennaNames() ==
             right.endpoint->getInfoOut().antennaNames() &&
         std::equal(
             left.endpoint->getInfoOut().antennaPos().begin(),
             left.endpoint->getInfoOut().antennaPos().end(),
             right.endpoint->getInfoOut().antennaPos().begin(),
             right.endpoint->getInfoOut().antennaPos().end(),
             [](const auto& left_position, const auto& right_position) {
               const auto left_value = left_position.getValue().getValue();
               const auto right_value = right_position.getValue().getValue();
               return left_position.getRef().getType() ==
                          right_position.getRef().getType() &&
                      std::equal(left_value.begin(), left_value.end(),
                                 right_value.begin(), right_value.end());
             }) &&
         left.buffer->GetTime() == right.buffer->GetTime() &&
         left.buffer->GetExposure() == right.buffer->GetExposure() &&
         left.buffer->GetUvw().shape() == right.buffer->GetUvw().shape() &&
         std::equal(left.buffer->GetUvw().begin(), left.buffer->GetUvw().end(),
                    right.buffer->GetUvw().begin());
}

size_t FastPredictBatcher::EstimateMemory(
    const std::vector<Request>& requests) {
  const auto& plan = requests.front().endpoint->predict_settings_;
  size_t points = 0;
  size_t gaussians = 0;
  size_t beam_count = 0;
  const auto add_count = [](size_t& total, size_t count) {
    if (count > std::numeric_limits<size_t>::max() - total) {
      throw std::overflow_error("Prediction batch source count overflow");
    }
    total += count;
  };

  // Count the total number of point sources, Gaussian sources, and unique beams
  // across all requests.
  for (const Request& request : requests) {
    add_count(points, request.endpoint->point_sources_.Size());
    add_count(gaussians, request.endpoint->gaussian_sources_.Size());
    if (plan.apply_beam) {
      std::set<size_t> ids = request.endpoint->point_sources_.unique_beam_ids;
      ids.insert(request.endpoint->gaussian_sources_.unique_beam_ids.begin(),
                 request.endpoint->gaussian_sources_.unique_beam_ids.end());
      add_count(beam_count, ids.size());
    }
  }

  // Fetch the estimated VRAM size for sources, beams, and outputs in a batch.
  return predict::PredictPlanExecGPU::EstimateBatchMemory(
             plan, requests.size(), points, gaussians, beam_count)
      .dev_bytes;
}

bool FastPredictBatcher::FitsIndexRange(const std::vector<Request>& requests) {
  const auto& plan = requests.front().endpoint->predict_settings_;
  size_t points = 0;
  size_t gaussians = 0;
  size_t beams = 0;
  const size_t limit = std::numeric_limits<int>::max();
  for (const Request& request : requests) {
    const auto& endpoint = *request.endpoint;
    if (endpoint.point_sources_.Size() > limit - points ||
        endpoint.gaussian_sources_.Size() > limit - gaussians) {
      return false;
    }
    points += endpoint.point_sources_.Size();
    gaussians += endpoint.gaussian_sources_.Size();
    if (plan.apply_beam) {
      std::set<size_t> ids = endpoint.point_sources_.unique_beam_ids;
      ids.insert(endpoint.gaussian_sources_.unique_beam_ids.begin(),
                 endpoint.gaussian_sources_.unique_beam_ids.end());
      if (ids.size() > limit - beams) return false;
      beams += ids.size();
    }
  }
  return predict::PredictPlanExecGPU::BatchFitsIndexRange(
      plan, requests.size(), points, gaussians, beams);
}

void FastPredictBatcher::Run(std::vector<Request> requests) {
#if defined(ENABLE_TRACY_PROFILING)
  ZoneScoped;
#endif
  if (requests.empty()) return;

  // Lock the execution mutex to ensure that only one thread can execute the
  // batcher at a time.
  std::lock_guard lock(execution_mutex_);

  context_->setCurrent();
  size_t free_bytes;
  size_t total_bytes;
  cu::checkCudaCall(cuMemGetInfo(&free_bytes, &total_bytes));

  try {
    // Repeatedly construct and execute batches until all requests are
    // processed.
    while (!requests.empty()) {
      if (pending_.size() == slots_.size()) ConsumeOldest();
      cu::checkCudaCall(cuMemGetInfo(&free_bytes, &total_bytes));

      size_t reusable_bytes = executor_ ? executor_->DeviceCapacity() : 0;

      for (const auto& slot : slots_) {
        if (slot) reusable_bytes += slot->output.DeviceCapacity();
      }
      const size_t budget = free_bytes + reusable_bytes;

      // Estimate whether the current set of requests can fit within the GPU
      // memory budget.
      const auto fits_memory = [&](const std::vector<Request>& candidate) {
        const auto& plan = candidate.front().endpoint->predict_settings_;

        // Estimate the output bytes for the batch based on the number of
        // directions, polarizations, baselines, and channels.
        const size_t output_bytes =
            predict::PredictPlanExecGPU::EstimateBatchMemory(
                plan, candidate.size(), 0, 0, 0)
                .output_bytes;
        // Get the GPU VRAM capacity.
        // Double buffering allows one slot to be reused while the other is
        // still in flight.
        const size_t current_capacity =
            slots_[next_slot_] ? slots_[next_slot_]->output.DeviceCapacity()
                               : 0;
        const size_t other_capacity =
            slots_[1 - next_slot_]
                ? slots_[1 - next_slot_]->output.DeviceCapacity()
                : 0;
        const long double required =
            static_cast<long double>(EstimateMemory(candidate)) +
            other_capacity + std::max(current_capacity, output_bytes) -
            output_bytes;
        return required <= budget;
      };
      std::vector<Request> batch;
      batch.push_back(std::move(requests.front()));
      requests.erase(requests.begin());

      // Check if the batch can fit within the GPU index range.
      if (!FitsIndexRange(batch)) {
        throw std::runtime_error(
            "A single FastPredict direction exceeds the GPU index range: " +
            batch.front().endpoint->direction_str_);
      }
      std::set<FastPredict*> seen{batch.front().endpoint};
      for (size_t i = 0; i < requests.size();) {
        // Only the first pending buffer of each endpoint may enter this batch.
        // Later buffers stay pending even if their geometry matches.
        if (seen.insert(requests[i].endpoint).second &&
            Compatible(batch.front(), requests[i]) &&
            batch.size() < predict::PredictPlanExecGPU::MaxBatchDirections(
                               batch.front().endpoint->predict_settings_)) {
          batch.push_back(std::move(requests[i]));
          if (FitsIndexRange(batch) && fits_memory(batch)) {
            // The request fits in the batch, so remove it from the remaining
            // requests.
            requests.erase(requests.begin() + i);
            continue;
          }
          requests[i] = std::move(batch.back());
          batch.pop_back();
        }
        ++i;
      }

      std::sort(batch.begin(), batch.end(),
                [](const Request& a, const Request& b) {
                  return std::less<FastPredict*>{}(a.endpoint, b.endpoint);
                });

      // Run this batch on the GPU.
      Execute(std::move(batch));
    }
    Drain();
  } catch (...) {
    const auto error = std::current_exception();
    for (auto* stream : {stream_.get(), copy_stream_.get()}) {
      try {
        stream->synchronize();
      } catch (...) {
      }
    }
    pending_.clear();
    for (auto& slot : slots_) slot.reset();
    std::rethrow_exception(error);
  }
}

void FastPredictBatcher::Execute(std::vector<Request> requests) {
#if defined(ENABLE_TRACY_PROFILING)
  ZoneScoped;
#endif
  const auto prediction_start = std::chrono::steady_clock::now();
  const auto prepare = [&](size_t index) {
    Request& request = requests[index];
    FastPredict& endpoint = *request.endpoint;
    endpoint.PrepareGeometry(*request.buffer);
    endpoint.PrepareBeam(request.buffer->GetTime());
    if (endpoint.apply_beam_) {
      endpoint.beam_response_handler_.PrepareBeams(
          endpoint.predict_settings_, *endpoint.beam_response_plan_,
          endpoint.point_sources_, endpoint.gaussian_sources_,
          endpoint.meas_converter_, std::max(size_t{1}, endpoint.n_threads_));
    }
  };
  std::set<const everybeam::Telescope*> telescopes;
  bool shared_telescope = false;
  for (const Request& request : requests) {
    if (request.endpoint->apply_beam_ &&
        !telescopes.insert(&request.endpoint->getInfoOut().GetTelescope())
             .second) {
      shared_telescope = true;
    }
  }

  // Conservatively avoid concurrent EveryBeam calls on the same telescope.
  if (shared_telescope) {
    for (size_t i = 0; i < requests.size(); ++i) prepare(i);
  } else {
    schaapcommon::RecursiveFor recursive_for;
    recursive_for.Run(0, requests.size(), prepare);
  }
  auto it =
      std::find_if(batches_.begin(), batches_.end(),
                   [&](const auto& batch) { return batch->Matches(requests); });

  if (it == batches_.end()) {
    size_t free_bytes;
    size_t total_bytes;
    cu::checkCudaCall(cuMemGetInfo(&free_bytes, &total_bytes));

    const size_t required_bytes = EstimateMemory(requests);
    const size_t cache_limit = total_bytes / 2;
    // Bound the estimated memory for cached batches, including transient
    // subsets produced by fragmented BDA input.
    while (!batches_.empty() &&
           (cached_bytes_ > cache_limit ||
            required_bytes > cache_limit - cached_bytes_ ||
            required_bytes > free_bytes - free_bytes / 8)) {
      cached_bytes_ -= batches_.front()->dev_estimated_bytes;
      batches_.erase(batches_.begin());
      cu::checkCudaCall(cuMemGetInfo(&free_bytes, &total_bytes));
    }
    batches_.push_back(std::make_shared<Batch>(requests));
    cached_bytes_ += batches_.back()->dev_estimated_bytes;
    it = std::prev(batches_.end());
  } else if (std::next(it) != batches_.end()) {
    auto batch = std::move(*it);
    batches_.erase(it);
    batches_.push_back(std::move(batch));
    it = std::prev(batches_.end());
  }
  Batch& batch = **it;
  aocommon::Logger::Debug << "FastPredict GPU batch: " << requests.size()
                          << " directions, " << batch.points.Size()
                          << " point sources, " << batch.gaussians.Size()
                          << " Gaussian sources.\n";
  aocommon::Logger::Debug << "Estimated memory: " << batch.dev_estimated_bytes
                          << " bytes.\n";
  predict::PredictPlanSettings plan =
      requests.front().endpoint->predict_settings_;
  plan.uvw = requests.front().endpoint->station_uvw_;
  if (executor_) {
    const auto& previous = executor_->GetPlan();
    // Kernel parameter objects contain fixed dimensions and smearing flags.
    // Changing these requires a drained executor, not merely UpdatePlan().
    if (predict::PredictPlanExecGPU::RequiresReconfiguration(previous, plan)) {
      Drain();
      executor_.reset();
    }
  }
  const auto create_executor = [&] {
    executor_ =
        std::make_unique<predict::PredictPlanExecGPU>(plan, *device_, *stream_);
    executor_->SetNumThreads(
        schaapcommon::ThreadPool::GetInstance().NThreads());
  };
  if (!executor_) create_executor();
  executor_->UpdatePlan(plan);
  if (plan.apply_beam) batch.UpdateBeams();
  const auto enqueue = [&] {
    // Processing is double buffered, meaning that one slot can be used for
    // compute while the other is still in flight. This allows the GPU to
    // overlap compute and transfer.
    if (!slots_[next_slot_]) {
      slots_[next_slot_] = std::make_unique<PendingPrediction>();
    }
    executor_->EnqueueBatch(batch.points, batch.gaussians, batch.point_offsets,
                            batch.gaussian_offsets, slots_[next_slot_]->output,
                            *copy_stream_, batch.point_beams,
                            batch.gaussian_beams,
                            plan.apply_beam ? &batch.beams : nullptr);
  };
  try {
    enqueue();
  } catch (const cu::Error& error) {
    if (static_cast<CUresult>(error) != CUDA_ERROR_OUT_OF_MEMORY) throw;
    // A batch may fit by itself but not alongside retained output capacities.
    // Finish older work and retry once with only this batch resident.
    Drain();
    for (auto& slot : slots_) slot.reset();
    executor_.reset();
    create_executor();
    enqueue();
  }
  auto& slot = *slots_[next_slot_];
  slot.requests = std::move(requests);
  slot.batch = *it;
  slot.direction_size = (plan.compute_stokes_I_only ? 1 : 4) * plan.nbaselines *
                        2 * plan.nchannels;
  slot.prediction_start = prediction_start;
  pending_.push_back(next_slot_);

  // Switch to the other slot for the next batch. This allows the GPU to overlap
  // compute and transfer.
  next_slot_ = 1 - next_slot_;
}

void FastPredictBatcher::ConsumeOldest() {
  auto& slot = *slots_[pending_.front()];
  slot.output.Wait();
  const auto prediction_time =
      std::chrono::duration_cast<std::chrono::microseconds>(
          std::chrono::steady_clock::now() - slot.prediction_start);
  for (const Request& request : slot.requests) {
    request.endpoint->predict_time_ += prediction_time.count();
  }
  const float* output = slot.output.Data();
  schaapcommon::RecursiveFor recursive_for;
  recursive_for.Run(0, slot.requests.size(), [&](size_t direction) {
    slot.requests[direction].endpoint->ProcessBuffer(
        std::move(slot.requests[direction].buffer),
        output + direction * slot.direction_size);
  });
  slot.output.Release();
  slot.requests.clear();
  slot.batch.reset();
  pending_.pop_front();
}

void FastPredictBatcher::Drain() {
  while (!pending_.empty()) ConsumeOldest();
}

}  // namespace dp3::common

#endif
