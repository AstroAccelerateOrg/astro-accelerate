/**
 * MARS RFI mitigation for AstroAccelerate.
 *
 * A C++/CUDA port of the reference Python implementation of MARS (Morphology-Aware RFI
 * Segmentation, arXiv:2608.05546; https://github.com/Haalandspring/MARS, commit 7aff60a)
 * in its paper configuration: 2 s segments, direct threshold at 0.5, zero replacement, zero-DM fit,
 * 1 s running-median baseline, block rescale to mean 128 / standard deviation 6.
 *
 * MARS is Copyright (c) 2026 Leo and under the MIT licence; the licence text is in models/mars/LICENSE.
 * The network and its trained weights ship as models/mars/mars.onnx (see models/mars/README.md). The
 * TensorRT engine that runs them is built from that file on the machine in use (MarsEngine::prepare).
 *
 * mars_chunk_*() cleans each time chunk in place on the GPU inside the pipeline, between the chunk load and
 * zero-DM, so that the data do not travel to the host and back. The segments lie on one grid over the whole
 * observation, whatever the chunk boundaries, so the masks do not depend on how the observation is split.
 * The zero-DM fit, the baseline and the rescale blocks at the chunk edges are computed over one chunk.
 *
 * The reference does its normalisation in half precision. To reproduce its masks, every arithmetic
 * step that the reference rounds to half precision is rounded to half precision here as well, and
 * this file must be compiled WITHOUT --use_fast_math and with --fmad=false.
 *
 * Where each part comes from in the reference (src/mars_rfi/pipeline.py at commit 7aff60a):
 *
 *   Step here                                         Reference
 *   ------------------------------------------------  ------------------------------------------------------
 *   mars_histogram_kernel, segment_parameters         _run_pipeline_impl: statistics of the whole segments
 *     (median, MAD, mean, std, saturated channels)      and of the tail segment
 *   segment_parameters (persistent RFI),              detect_raw_segment_persistent_rfi_gpu,
 *     positive_robust_score, rolling_density,           _positive_robust_score_by_segment,
 *     rolling_any                                       _rolling_channel_density, _rolling_channel_any,
 *                                                       _guard_raw_detector_flags
 *   mars_nn_input_kernel                              apply_nn_input_blank_mode ("interp"),
 *                                                       split_segment_to_patches
 *   MarsEngine::infer, mars_mask_kernel               infer_patches (threshold 0.5), reconstruct_segment_mask
 *   mars_science_kernel, mars_replace_kernel,         _run_pipeline_impl: science normalisation, channel
 *     mars_fill_chunk_kernel                            flags by mask occupancy, zero fill, unprocessed tail
 *   mars_remove_common_mode, mars_fit_and_subtract    apply_zdot_gpu ("standard"), remove_baseline_gpu
 *   running_median                                    running_median_1d_gpu
 *   mars_block_sums_kernel, mars_block_scale,         rescale_to_uint8_filtool_gpu ("filtool_block")
 *     mars_rescale_kernel
 *
 * The public functions are documented in include/aa_mars.hpp, the use from an input file in
 * wiki/mars_rfi_mitigation.md.
 */

#include "aa_mars.hpp"
#include "aa_log.hpp"
#include "aa_timelog.hpp"

#include <algorithm>
#include <cctype>
#include <cerrno>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <string>
#include <utility>
#include <vector>

#ifdef AA_ENABLE_MARS
#include <cuda_runtime.h>
#include <cuda_fp16.h>
#include <omp.h>
#include <sys/stat.h>
#include <unistd.h>
// The TensorRT headers refer to TensorRT's own deprecated plugin types, which this file does not use.
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wdeprecated-declarations"
#include <NvInfer.h>
#include <NvOnnxParser.h>
#pragma GCC diagnostic pop
#endif

namespace astroaccelerate {

#ifndef AA_ENABLE_MARS

  // Build without MARS (the default, and every build that does not go through "make MARS=1"): the functions
  // exist so that the rest of the code links, the set-up reports why it cannot work, and nothing else happens.

  bool mars_chunk_configure(const aa_mars_options &, const int, const size_t, const double, const int) {
    LOG(log_level::error, "This build of AstroAccelerate has no MARS support. Rebuild with: make MARS=1 TENSORRT_INC=<dir> TENSORRT_LIB=<dir>");
    return false;
  }

  bool mars_chunk_enabled() {
    return false;
  }

  bool mars_chunk_clean(unsigned short *, float *, const unsigned short *, const size_t, const size_t) {
    return false;
  }

  void mars_chunk_finish() {
  }

#else

  namespace {

    const int   MARS_PATCH = 512;                 // the network works on 512 x 512 patches (channels x time samples)
    const size_t MARS_PATCH_ELEMENTS = 512 * 512;
    const int   MARS_BATCH = 32;                  // patches per inference call (as in the reference)
    const float MARS_MAD_CONST = 1.4826f;         // median absolute deviation (MAD) to standard deviation, for Gaussian noise
    const unsigned int MARS_NN_DEGENERATE = 1u;   // channel is not trusted as network input in this segment
    const unsigned int MARS_PREFLAGGED = 2u;      // channel is replaced for the whole segment

    // Settings of the persistent-RFI detector in segment_parameters(). The values are the reference defaults
    // (raw_segment_detector_* in its configuration). The detector scores every channel of a segment three ways:
    // how far its median and its spread stand out from the other channels (in robust sigma), and its share of
    // bright samples (occupancy). A channel with a strong score is a seed, one with a weak score is evidence.
    const float DET_HIGH_SIGMA = 5.0f;                 // median or spread score above this makes a seed
    const float DET_LOW_SIGMA = 2.5f;                  // median or spread score above this counts as evidence
    const float DET_SEED_OCCUPANCY = 0.10f;            // share of bright samples above this makes a seed
    const float DET_SUPPORT_OCCUPANCY = 0.02f;         // share of bright samples above this counts as evidence
    const int   DET_DENSITY_WINDOW = 49;               // channels in the window over which seeds and evidence are counted
    const float DET_DENSITY_THRESHOLD = 0.20f;         // share of seeds in the window that makes a channel part of a band core
    const float DET_SUPPORT_DENSITY_THRESHOLD = 0.35f; // share of evidence in the window that lets a core grow into a channel
    const int   DET_DILATE_CHANS = 4;                  // channels by which a core, and then the band, is grown on each side
    const float DET_MAX_LIVE_FRACTION = 0.5f;          // the detector is ignored if it flags a larger share of the live channels

    /**
     * Normalisation parameters of one channel in one segment, computed on the host by segment_parameters() and
     * read by the kernels. The data are normalised twice: robustly (median, MAD) for the network input, and
     * with mean and standard deviation for the "science" copy that becomes the output.
     */
    struct MarsChanParam {
      float med;          // median
      float safe_scale;   // scale for the network input: MAD * 1.4826, or the standard deviation where the MAD is
                          // too small; 1 if that is zero
      float mean;         // mean
      float safe_std;     // scale for the science data: standard deviation; 1 if that is zero
      float weight;       // interpolation weight between the nearest trusted channels (0 = left, 1 = right)
      int   left;         // nearest trusted channel below, or -1
      int   right;        // nearest trusted channel above, or -1
      unsigned int flags; // MARS_NN_DEGENERATE and/or MARS_PREFLAGGED
    };

    /** Round to half precision and back, as the reference does after every half-precision operation. */
    __host__ __device__ inline float hr(const float x) {
      return __half2float(__float2half(x));
    }

    //-------------------------------------------------------------------------------------------
    // Device kernels
    //-------------------------------------------------------------------------------------------

    /** 256-bin histogram of every channel of one segment. raw is time-major. Grid: nchans blocks of 256 threads. */
    __global__ void mars_histogram_kernel(const unsigned short *raw, unsigned int *hist, const int nchans, const int seg_len) {
      __shared__ unsigned int s_hist[256];
      const int c = blockIdx.x;
      s_hist[threadIdx.x] = 0;
      __syncthreads();
      const unsigned short *base = raw + c;
      for (int t = threadIdx.x; t < seg_len; t += blockDim.x) {
        const unsigned int v = base[(size_t) t * (size_t) nchans];
        atomicAdd(&s_hist[v & 255u], 1u);
      }
      __syncthreads();
      hist[(size_t) c * 256 + threadIdx.x] = s_hist[threadIdx.x];
    }

    /** Science branch: (raw - mean) / std in half precision, zero where the channel is pre-flagged. */
    __global__ void mars_science_kernel(const unsigned short *raw, const MarsChanParam *par, float *science,
                                        const size_t total_samples, const size_t t0, const int len, const int nchans) {
      const size_t idx = (size_t) blockIdx.x * blockDim.x + threadIdx.x;
      if (idx >= (size_t) len * (size_t) nchans) return;
      const size_t t = idx / nchans;
      const int c = (int) (idx % nchans);
      const MarsChanParam q = par[c];
      float out = 0.0f;
      if (!(q.flags & MARS_PREFLAGGED)) {
        out = hr(hr((float) raw[idx] - q.mean) / q.safe_std);
      }
      science[(size_t) c * total_samples + t0 + t] = out;
    }

    /** Robust z-score of one sample: (raw - median) / scale of its channel, in half precision. */
    __device__ inline float mars_z(const unsigned short *raw, const MarsChanParam *par, const size_t t, const int c, const int nchans) {
      return hr(((float) raw[t * (size_t) nchans + c] - par[c].med) / par[c].safe_scale);
    }

    /**
     * Network input for one segment: tanh((raw - median) / scale / tanh_scale), laid out as patches.
     * The segment is cut into ncb blocks of 512 channels and K blocks of 512 time samples; patch p = cb * K + k.
     * When nchans is not a multiple of 512 the last channel block is the top 512 channels, overlapping the one before.
     * A channel that is not trusted (MARS_NN_DEGENERATE) is shown as an interpolation of its nearest trusted neighbours.
     */
    __global__ void mars_nn_input_kernel(const unsigned short *raw, const MarsChanParam *par, __half *patches,
                                         const int nchans, const int K, const int full_cb, const int ncb, const float tanh_scale) {
      const size_t idx = (size_t) blockIdx.x * blockDim.x + threadIdx.x;
      if (idx >= (size_t) ncb * (size_t) K * MARS_PATCH_ELEMENTS) return;
      const int col = (int) (idx % MARS_PATCH);
      const size_t rest = idx / MARS_PATCH;
      const int row = (int) (rest % MARS_PATCH);
      const int p = (int) (rest / MARS_PATCH);
      const int cb = p / K;
      const int k = p % K;
      const int c = (cb < full_cb) ? (cb * MARS_PATCH + row) : (nchans - MARS_PATCH + row);
      const size_t t = (size_t) k * MARS_PATCH + col;

      const MarsChanParam q = par[c];
      float z;
      if (!(q.flags & MARS_NN_DEGENERATE)) {
        z = mars_z(raw, par, t, c, nchans);
      }
      else if (q.left >= 0 && q.right >= 0) {
        const float zl = mars_z(raw, par, t, q.left, nchans);
        const float zr = mars_z(raw, par, t, q.right, nchans);
        z = hr(hr(zl * hr(1.0f - q.weight)) + hr(zr * q.weight));
      }
      else if (q.left >= 0) {
        z = mars_z(raw, par, t, q.left, nchans);
      }
      else if (q.right >= 0) {
        z = mars_z(raw, par, t, q.right, nchans);
      }
      else {
        z = 0.0f;
      }
      patches[idx] = __float2half(tanhf(hr(z / tanh_scale)));
    }

    /**
     * Binary mask of one segment from the network output. One thread per (channel, time).
     * The mask is channel-major with rows of total_samples; the segment starts at position t0 of a row.
     * Where the last channel block overlaps the one before (nchans not a multiple of 512), the shared channels
     * take their value from the block before; only the channels above the last whole block come from the last block.
     */
    __global__ void mars_mask_kernel(const __half *logits, unsigned char *mask, const size_t total_samples, const size_t t0,
                                     const int nchans, const int K, const int full_cb) {
      const size_t idx = (size_t) blockIdx.x * blockDim.x + threadIdx.x;
      const int seg_time = K * MARS_PATCH;
      if (idx >= (size_t) nchans * (size_t) seg_time) return;
      const int c = (int) (idx / seg_time);
      const int t = (int) (idx % seg_time);
      int cb, row;
      if (c < full_cb * MARS_PATCH) {
        cb = c / MARS_PATCH;
        row = c % MARS_PATCH;
      }
      else {
        cb = full_cb;
        row = c - (nchans - MARS_PATCH);
      }
      const size_t p = (size_t) cb * K + (t / MARS_PATCH);
      const float logit = __half2float(logits[(p * MARS_PATCH + row) * MARS_PATCH + (t % MARS_PATCH)]);
      // Probability >= 0.5, taken as a threshold on the logit like the reference.
      mask[(size_t) c * total_samples + t0 + t] = (logit >= 0.0f) ? 1 : 0;
    }

    /**
     * Combine the network mask with the channel flags of one segment and zero the masked science samples.
     * The mask holds the whole segment. The science array holds one chunk, so it may hold only the samples
     * [lo, hi) of the segment; sample t of the segment is science[c * sci_stride + t + sci_shift].
     * Grid: nchans blocks of 256 threads. counters[0] += masked samples in [lo, hi), counters[1] += channels flagged by occupancy.
     */
    __global__ void mars_replace_kernel(unsigned char *mask, float *science, const MarsChanParam *par, unsigned long long *counters,
                                        const size_t mask_stride, const size_t mask_t0, const size_t sci_stride, const long long sci_shift,
                                        const int lo, const int hi, const int seg_time, const float ratio) {
      __shared__ int s_count[256];
      __shared__ int s_inside[256];
      const int c = blockIdx.x;
      unsigned char *m = mask + (size_t) c * mask_stride + mask_t0;
      float *x = science + (size_t) c * sci_stride;
      int local = 0, inside = 0;
      for (int t = threadIdx.x; t < seg_time; t += blockDim.x) {
        local += m[t];
        if (t >= lo && t < hi) inside += m[t];
      }
      s_count[threadIdx.x] = local;
      s_inside[threadIdx.x] = inside;
      __syncthreads();
      for (int s = blockDim.x / 2; s > 0; s >>= 1) {
        if (threadIdx.x < s) {
          s_count[threadIdx.x] += s_count[threadIdx.x + s];
          s_inside[threadIdx.x] += s_inside[threadIdx.x + s];
        }
        __syncthreads();
      }
      const int count = s_count[0];
      const int count_inside = s_inside[0];
      const bool by_occupancy = ((float) count / (float) seg_time) > ratio;
      const bool flagged = by_occupancy || (par[c].flags & MARS_PREFLAGGED);
      for (int t = threadIdx.x; t < seg_time; t += blockDim.x) {
        if (flagged) m[t] = 1;
        if (m[t] && t >= lo && t < hi) x[(long long) t + sci_shift] = 0.0f;
      }
      if (threadIdx.x == 0) {
        atomicAdd(&counters[0], (unsigned long long) (flagged ? (hi - lo) : count_inside));
        if (by_occupancy) atomicAdd(&counters[1], 1ull);
      }
    }

    /**
     * Positions [m_start, m_end) of every mask row are covered by no segment. Mask 1 there, and
     * science 0 where the chunk holds the sample (mask position m is chunk sample m - phase).
     */
    __global__ void mars_fill_chunk_kernel(unsigned char *mask, float *science, const size_t mask_stride, const size_t phase,
                                           const size_t sci_stride, const size_t m_start, const size_t m_end, const int nchans) {
      const size_t idx = (size_t) blockIdx.x * blockDim.x + threadIdx.x;
      const size_t width = m_end - m_start;
      if (idx >= width * (size_t) nchans) return;
      const size_t c = idx / width;
      const size_t m = m_start + idx % width;
      mask[c * mask_stride + m] = 1;
      if (m >= phase && (m - phase) < sci_stride) science[c * sci_stride + (m - phase)] = 0.0f;
    }

    /** s[t] = sum over channels of x[c][t], in double. One thread per time sample. */
    __global__ void mars_colsum_kernel(const float *x, double *s, const size_t total_samples, const int nchans) {
      const size_t t = (size_t) blockIdx.x * blockDim.x + threadIdx.x;
      if (t >= total_samples) return;
      double sum = 0.0;
      for (int c = 0; c < nchans; c++) sum += (double) x[(size_t) c * total_samples + t];
      s[t] = sum;
    }

    /** Per channel: xe = sum_t x, xs = sum_t x * s[t], in double. Grid: nchans blocks of 256 threads. */
    __global__ void mars_regress_sums_kernel(const float *x, const double *s, double *xe, double *xs, const size_t total_samples) {
      __shared__ double s_a[256];
      __shared__ double s_b[256];
      const int c = blockIdx.x;
      const float *row = x + (size_t) c * total_samples;
      double a = 0.0, b = 0.0;
      for (size_t t = threadIdx.x; t < total_samples; t += blockDim.x) {
        const double v = (double) row[t];
        a += v;
        b += v * s[t];
      }
      s_a[threadIdx.x] = a;
      s_b[threadIdx.x] = b;
      __syncthreads();
      for (int k = blockDim.x / 2; k > 0; k >>= 1) {
        if (threadIdx.x < k) {
          s_a[threadIdx.x] += s_a[threadIdx.x + k];
          s_b[threadIdx.x] += s_b[threadIdx.x + k];
        }
        __syncthreads();
      }
      if (threadIdx.x == 0) {
        xe[c] = s_a[0];
        xs[c] = s_b[0];
      }
    }

    /** x[c][t] -= alpha[c] * s[t] + beta[c], evaluated in double. */
    __global__ void mars_apply_fit_kernel(float *x, const double *s, const double *alpha, const double *beta, const size_t total_samples, const int nchans) {
      const size_t idx = (size_t) blockIdx.x * blockDim.x + threadIdx.x;
      if (idx >= total_samples * (size_t) nchans) return;
      const size_t c = idx / total_samples;
      const size_t t = idx % total_samples;
      const double basis = __dadd_rn(__dmul_rn(alpha[c], s[t]), beta[c]);
      x[idx] = (float) ((double) x[idx] - basis);
    }

    /**
     * Per (block, channel): sum of x and sum of x*x over the block. Grid: (nchans, nblocks), 256 threads.
     * Blocks lie on a grid that starts `phase` samples before x[.][0] (phase < block_len).
     */
    __global__ void mars_block_sums_kernel(const float *x, double *sums, const size_t total_samples, const size_t phase, const int block_len, const int nchans) {
      __shared__ double s_a[256];
      __shared__ double s_b[256];
      const int c = blockIdx.x;
      const size_t g0 = (size_t) blockIdx.y * (size_t) block_len;
      const size_t b0 = (g0 > phase) ? (g0 - phase) : 0;
      const size_t g1 = g0 + (size_t) block_len - phase;
      const size_t b1 = (g1 < total_samples) ? g1 : total_samples;
      const float *row = x + (size_t) c * total_samples;
      double a = 0.0, b = 0.0;
      for (size_t t = b0 + threadIdx.x; t < b1; t += blockDim.x) {
        const float v = row[t];
        a += (double) v;
        b += (double) __fmul_rn(v, v);
      }
      s_a[threadIdx.x] = a;
      s_b[threadIdx.x] = b;
      __syncthreads();
      for (int k = blockDim.x / 2; k > 0; k >>= 1) {
        if (threadIdx.x < k) {
          s_a[threadIdx.x] += s_a[threadIdx.x + k];
          s_b[threadIdx.x] += s_b[threadIdx.x + k];
        }
        __syncthreads();
      }
      if (threadIdx.x == 0) {
        sums[((size_t) blockIdx.y * nchans + c) * 2] = s_a[0];
        sums[((size_t) blockIdx.y * nchans + c) * 2 + 1] = s_b[0];
      }
    }

    /**
     * Rescale the chunk to 8 bits and write it time-major. Masked samples get the output mean.
     * Sample t of x is position t + phase of a mask row (rows are mask_stride long) and lies in block (t + phase) / block_len.
     */
    __global__ void mars_rescale_kernel(const float *x, const unsigned char *mask, unsigned short *out, const float *scl, const float *offs,
                                        const size_t total_samples, const size_t mask_stride, const size_t phase,
                                        const int block_len, const int nchans, const float masked_value) {
      const size_t idx = (size_t) blockIdx.x * blockDim.x + threadIdx.x;
      if (idx >= total_samples * (size_t) nchans) return;
      const size_t t = idx / nchans;
      const size_t c = idx % nchans;
      const size_t b = (t + phase) / block_len;
      float y;
      if (mask[c * mask_stride + phase + t]) {
        y = masked_value;
      }
      else {
        y = rintf(__fadd_rn(__fmul_rn(scl[b], x[c * total_samples + t]), offs[b]));
        if (!(y > 0.0f)) y = 0.0f;
        if (y > 255.0f) y = 255.0f;
      }
      out[idx] = (unsigned short) y;
    }

    /** Copy the chunk's part of a channel-major byte mask to time-major order. */
    __global__ void mars_export_mask_kernel(const unsigned char *mask, unsigned char *out, const size_t mask_stride, const size_t phase,
                                            const size_t t_count, const int nchans) {
      const size_t idx = (size_t) blockIdx.x * blockDim.x + threadIdx.x;
      if (idx >= t_count * (size_t) nchans) return;
      out[idx] = mask[(idx % nchans) * mask_stride + phase + idx / nchans];
    }

    //-------------------------------------------------------------------------------------------
    // Host helpers
    //-------------------------------------------------------------------------------------------

    /** Number of blocks of `threads` threads that give at least one thread per element. */
    inline unsigned int grid_for(const size_t elements, const int threads) {
      return (unsigned int) ((elements + threads - 1) / threads);
    }

    /** Median as the reference (torch.median) defines it: for an even count, the lower of the two middle values. */
    template<typename T>
    T lower_median(std::vector<T> values) {
      const size_t k = (values.size() - 1) / 2;
      std::nth_element(values.begin(), values.begin() + k, values.end());
      return values[k];
    }

    /** Pairwise summation: the rounding error grows much more slowly with the number of terms than in a plain loop. */
    double pairwise_sum(const double *v, const size_t n) {
      if (n <= 64) {
        double s = 0.0;
        for (size_t i = 0; i < n; i++) s += v[i];
        return s;
      }
      const size_t half = n / 2;
      return pairwise_sum(v, half) + pairwise_sum(v + half, n - half);
    }

    /** Share of true values in a window of channels centred on each channel (window clipped at the band edges). */
    void rolling_density(const std::vector<char> &mask, const int window_chans, std::vector<float> &density) {
      const int n = (int) mask.size();
      int window = std::max(1, window_chans);
      if (window % 2 == 0) window += 1;
      window = std::min(window, (n % 2 == 1) ? n : n - 1);
      window = std::max(1, window);
      const int pad = window / 2;
      std::vector<int> prefix(n + 1, 0);
      for (int c = 0; c < n; c++) prefix[c + 1] = prefix[c] + (mask[c] ? 1 : 0);
      density.resize(n);
      for (int c = 0; c < n; c++) {
        const int lo = std::max(0, c - pad);
        const int hi = std::min(n, c + pad + 1);
        density[c] = (float) (prefix[hi] - prefix[lo]) / (float) std::max(1, hi - lo);
      }
    }

    /** Dilation along frequency: out[c] is true when any channel within `radius` channels of c is true. */
    void rolling_any(const std::vector<char> &mask, const int radius, std::vector<char> &out) {
      if (radius <= 0) {
        out = mask;
        return;
      }
      std::vector<float> density;
      rolling_density(mask, 2 * radius + 1, density);
      out.resize(mask.size());
      for (size_t c = 0; c < mask.size(); c++) out[c] = density[c] > 0.0f;
    }

    /** Positive robust score across channels: (value - median) / (1.4826 * MAD), in half precision. */
    void positive_robust_score(const std::vector<float> &values, std::vector<float> &score) {
      const size_t n = values.size();
      const float center = lower_median(values);
      std::vector<float> residual(n), absres(n);
      for (size_t c = 0; c < n; c++) {
        residual[c] = hr(values[c] - center);
        absres[c] = fabsf(residual[c]);
      }
      const float scale = hr(lower_median(absres) * MARS_MAD_CONST);
      const float safe = std::max(scale, hr(1e-6f));
      score.resize(n);
      for (size_t c = 0; c < n; c++) score[c] = std::max(hr(residual[c] / safe), 0.0f);
    }

    /**
     * Statistics, channel flags and normalisation parameters of one segment, from its per-channel histograms.
     * Follows the reference step by step, including where it rounds to half precision.
     * Serial and free of shared state: the caller runs one segment per thread.
     * \param hist nchans histograms of 256 bins: hist[c * 256 + v] is the number of samples of channel c with value v.
     * \param n Samples per channel in the segment (every histogram sums to n).
     * \param is_tail True for the shorter segment at the end of the observation, which the reference handles in separate code.
     * \param par Output: nchans entries.
     */
    void segment_parameters(const unsigned int *hist, const int nchans, const int n, const bool is_tail,
                            const aa_mars_options &opt, MarsChanParam *par) {
      std::vector<float> med(nchans), mad(nchans), mean(nchans), stdv(nchans), sat_fraction(nchans);
      std::vector<char> dead(nchans);
      const unsigned int target = (unsigned int) ((n - 1) / 2);   // index of the lower median

      // Per channel: median, MAD, mean and standard deviation. The data are 8-bit, so all four follow exactly
      // from the histogram and the samples themselves are not needed on the host.
      for (int c = 0; c < nchans; c++) {
        const unsigned int *h = hist + (size_t) c * 256;
        // Median: the first value at which the running count passes the middle sample.
        unsigned int cum = 0;
        int m = 255;
        for (int v = 0; v < 256; v++) {
          cum += h[v];
          if (cum > target) { m = v; break; }
        }
        // MAD (median of |value - median|): widen a window around the median one value at a time, on both
        // sides, until it holds the middle sample. The half-width is then the median absolute deviation.
        cum = 0;
        int dev = 255;
        for (int d = 0; d < 256; d++) {
          if (d == 0) cum += h[m];
          else cum += ((m - d >= 0) ? h[m - d] : 0u) + ((m + d <= 255) ? h[m + d] : 0u);
          if (cum > target) { dev = d; break; }
        }
        // Mean and unbiased variance from the first two moments, summed in integers so that they are exact.
        long long sum1 = 0, sum2 = 0;
        for (int v = 0; v < 256; v++) {
          sum1 += (long long) v * h[v];
          sum2 += (long long) v * v * h[v];
        }
        const double mean_d = (double) sum1 / (double) n;
        const double var_d = (n > 1) ? ((double) sum2 - (double) sum1 * (double) sum1 / (double) n) / (double) (n - 1)
                                     : ((double) sum2 - (double) sum1 * (double) sum1 / (double) n) / (double) n;
        med[c] = (float) m;
        mad[c] = hr((float) dev * MARS_MAD_CONST);
        mean[c] = hr((float) mean_d);
        // The reference rounds the variance of a whole segment to half precision before the square root
        // (torch.var_mean, then sqrt), and takes the standard deviation of the tail segment in one step (torch.std).
        if (is_tail) {
          stdv[c] = hr(sqrtf((float) std::max(var_d, 0.0)));
        }
        else {
          stdv[c] = hr(sqrtf(std::max(hr((float) var_d), 0.0f)));
        }
        dead[c] = stdv[c] < 1e-6f;   // a channel that does not vary at all
      }

      // Saturated channels: too many samples above a bright threshold set by the channel medians.
      const float global_median = lower_median(med);
      std::vector<float> absdev(nchans);
      for (int c = 0; c < nchans; c++) absdev[c] = fabsf(med[c] - global_median);
      const float global_mad = hr(lower_median(absdev) * MARS_MAD_CONST);
      const float sat_threshold = hr(global_median + hr(opt.sat_sigma * global_mad));
      std::vector<char> unusable(nchans);
      for (int c = 0; c < nchans; c++) {
        const unsigned int *h = hist + (size_t) c * 256;
        unsigned int bright = 0;
        for (int v = 0; v < 256; v++) if ((float) v > sat_threshold) bright += h[v];
        sat_fraction[c] = (float) bright / (float) n;
        unusable[c] = sat_fraction[c] > opt.sat_ratio_segment;
      }

      // Persistent RFI: channels whose level, spread or bright occupancy stands out, grown along frequency.
      std::vector<float> median_score, spread_score, log_spread(nchans);
      positive_robust_score(med, median_score);
      const float tiny = hr(1e-6f);
      for (int c = 0; c < nchans; c++) log_spread[c] = hr(logf(std::max(mad[c], tiny)));
      positive_robust_score(log_spread, spread_score);
      std::vector<char> high_seed(nchans), low_evidence(nchans);
      for (int c = 0; c < nchans; c++) {
        high_seed[c] = (median_score[c] > DET_HIGH_SIGMA) || (spread_score[c] > DET_HIGH_SIGMA) || (sat_fraction[c] > DET_SEED_OCCUPANCY);
        low_evidence[c] = (median_score[c] > DET_LOW_SIGMA) || (spread_score[c] > DET_LOW_SIGMA) || (sat_fraction[c] > DET_SUPPORT_OCCUPANCY);
      }
      std::vector<float> high_density, low_density;
      rolling_density(high_seed, DET_DENSITY_WINDOW, high_density);
      rolling_density(low_evidence, DET_DENSITY_WINDOW, low_density);
      std::vector<char> dense_core(nchans), dense_support(nchans), expanded_core, dense_band(nchans), near_band;
      for (int c = 0; c < nchans; c++) {
        dense_core[c] = high_density[c] >= DET_DENSITY_THRESHOLD;
        dense_support[c] = low_density[c] >= DET_SUPPORT_DENSITY_THRESHOLD;
      }
      rolling_any(dense_core, DET_DILATE_CHANS, expanded_core);
      for (int c = 0; c < nchans; c++) dense_band[c] = dense_core[c] || (expanded_core[c] && dense_support[c]);
      rolling_any(dense_band, DET_DILATE_CHANS, near_band);
      std::vector<char> persistent(nchans);
      int live_count = 0, flagged_count = 0;
      for (int c = 0; c < nchans; c++) {
        persistent[c] = (high_seed[c] || dense_band[c] || (near_band[c] && low_evidence[c])) && !dead[c];
        live_count += dead[c] ? 0 : 1;
        flagged_count += persistent[c] ? 1 : 0;
      }
      // Guard: ignore the detector where it would blank an implausible share of the live channels.
      if ((float) flagged_count > DET_MAX_LIVE_FRACTION * (float) std::max(1, live_count)) {
        std::fill(persistent.begin(), persistent.end(), (char) 0);
      }
      for (int c = 0; c < nchans; c++) unusable[c] = unusable[c] || persistent[c];

      // Normalisation parameters.
      std::vector<char> nn_bad(nchans);
      for (int c = 0; c < nchans; c++) {
        const float scale = (mad[c] < opt.mad_min_valid) ? stdv[c] : mad[c];
        MarsChanParam &q = par[c];
        q.med = med[c];
        q.safe_scale = (scale > 1e-6f) ? scale : 1.0f;
        q.mean = mean[c];
        q.safe_std = (stdv[c] > 1e-6f) ? stdv[c] : 1.0f;
        q.weight = 0.0f;
        q.left = -1;
        q.right = -1;
        nn_bad[c] = (scale < 1e-6f) || unusable[c];
        q.flags = (nn_bad[c] ? MARS_NN_DEGENERATE : 0u) | (((stdv[c] < 1e-6f) || unusable[c]) ? MARS_PREFLAGGED : 0u);
      }
      // Channels that are not trusted are shown to the network as an interpolation of their neighbours.
      int last_live = -1;
      for (int c = 0; c < nchans; c++) {
        if (!nn_bad[c]) last_live = c;
        else par[c].left = last_live;
      }
      int next_live = -1;
      for (int c = nchans - 1; c >= 0; c--) {
        if (!nn_bad[c]) next_live = c;
        else par[c].right = next_live;
      }
      for (int c = 0; c < nchans; c++) {
        if (nn_bad[c] && par[c].left >= 0 && par[c].right >= 0) {
          par[c].weight = hr((float) (c - par[c].left) / (float) std::max(1, par[c].right - par[c].left));
        }
      }
    }

    /** Exact running median with reflect padding (the reference's baseline smoother). */
    void running_median(const std::vector<float> &x, int window, std::vector<float> &out) {
      const long n = (long) x.size();
      out = x;
      if (n <= 1 || window <= 1) return;
      if (window % 2 == 0) window += 1;
      if (window > n) window = (n % 2 == 1) ? (int) n : (int) (n - 1);
      if (window <= 1) return;
      const long pad = window / 2;
      std::vector<float> y(n + 2 * pad);
      for (long i = 0; i < pad; i++) y[i] = x[pad - i];
      for (long i = 0; i < n; i++) y[pad + i] = x[i];
      for (long i = 0; i < pad; i++) y[pad + n + i] = x[n - 2 - i];

      #pragma omp parallel
      {
        const int nthreads = omp_get_num_threads();
        const int tid = omp_get_thread_num();
        const long t_begin = n * tid / nthreads;
        const long t_end = n * (tid + 1) / nthreads;
        if (t_begin < t_end) {
          std::vector<float> w(y.begin() + t_begin, y.begin() + t_begin + window);
          std::sort(w.begin(), w.end());
          out[t_begin] = w[pad];
          for (long t = t_begin + 1; t < t_end; t++) {
            const float leaving = y[t - 1];
            const float entering = y[t + window - 1];
            const long pos_out = std::lower_bound(w.begin(), w.end(), leaving) - w.begin();
            long pos_in = std::lower_bound(w.begin(), w.end(), entering) - w.begin();
            if (pos_in > pos_out) {
              pos_in -= 1;
              std::memmove(&w[pos_out], &w[pos_out + 1], (size_t) (pos_in - pos_out) * sizeof(float));
            }
            else {
              std::memmove(&w[pos_in + 1], &w[pos_in], (size_t) (pos_out - pos_in) * sizeof(float));
            }
            w[pos_in] = entering;
            out[t] = w[pad];
          }
        }
      }
    }

    /** Copy the SIGPROC header of the input file and append a time-major byte payload. */
    bool write_like_input(const std::string &input_fil, const std::string &output_fil, const unsigned char *payload, const size_t bytes) {
      std::ifstream in(input_fil.c_str(), std::ios::binary);
      if (!in) return false;
      std::vector<char> head(65536);
      in.read(head.data(), (std::streamsize) head.size());
      const size_t got = (size_t) in.gcount();
      const char marker[] = "HEADER_END";
      const size_t marker_len = sizeof(marker) - 1;
      size_t header_len = 0;
      for (size_t i = 0; i + marker_len <= got; i++) {
        if (std::memcmp(head.data() + i, marker, marker_len) == 0) {
          header_len = i + marker_len;
          break;
        }
      }
      if (header_len == 0) return false;
      std::ofstream out(output_fil.c_str(), std::ios::binary);
      if (!out) return false;
      out.write(head.data(), (std::streamsize) header_len);
      out.write((const char *) payload, (std::streamsize) bytes);
      return (bool) out;
    }

    //-------------------------------------------------------------------------------------------
    // TensorRT
    //-------------------------------------------------------------------------------------------

    /**
     * Passes TensorRT's errors and warnings to the AstroAccelerate log; its informational messages are dropped.
     * With demote_errors set, errors are logged as warnings: used while a saved engine is tried, because a
     * saved engine that no longer loads is simply built again.
     */
    class MarsTrtLogger : public nvinfer1::ILogger {
    public:
      bool demote_errors = false;
      void log(Severity severity, const char *msg) noexcept override {
        if (severity <= Severity::kERROR) {
          LOG((demote_errors ? log_level::warning : log_level::error), std::string("TensorRT: ") + msg);
        }
        else if (severity == Severity::kWARNING) {
          LOG(log_level::warning, std::string("TensorRT: ") + msg);
        }
      }
    };

    // Settings of the engine build, as in the reference exporter.
    const int    MARS_ENGINE_MAX_BATCH = 64;                 // largest batch the engine accepts (this code sends MARS_BATCH)
    const size_t MARS_ENGINE_WORKSPACE = (size_t) 8 << 30;   // most memory TensorRT may use for one operation while building

    /** Reads a whole file. Returns false if it cannot be read or is empty. */
    bool read_file(const std::string &path, std::vector<char> &content) {
      content.clear();
      std::ifstream file(path.c_str(), std::ios::binary | std::ios::ate);
      if (!file) return false;
      const std::streamsize size = file.tellg();
      if (size <= 0) return false;
      file.seekg(0, std::ios::beg);
      content.resize((size_t) size);
      if (!file.read(content.data(), size)) {
        content.clear();
        return false;
      }
      return true;
    }

    /** 64-bit FNV-1a hash as 16 hexadecimal digits. Only used to tell model files apart in the name of a saved engine. */
    std::string fnv1a_hex(const std::vector<char> &data) {
      unsigned long long hash = 14695981039346656037ull;
      for (const char byte : data) {
        hash ^= (unsigned char) byte;
        hash *= 1099511628211ull;
      }
      char text[17];
      snprintf(text, sizeof(text), "%016llx", hash);
      return std::string(text);
    }

    /** Creates a directory and its parents, like "mkdir -p". Returns true if the directory exists afterwards. */
    bool make_directories(const std::string &path) {
      for (size_t i = 1; i <= path.size(); i++) {
        if (i == path.size() || path[i] == '/') {
          const std::string part = path.substr(0, i);
          if (mkdir(part.c_str(), 0777) != 0 && errno != EEXIST) return false;
        }
      }
      struct stat info;
      return stat(path.c_str(), &info) == 0 && S_ISDIR(info.st_mode);
    }

    /** The model file that ships with AstroAccelerate: models/mars/mars.onnx beside the running executable. */
    std::string default_model_path() {
      char buffer[4096];
      const ssize_t length = readlink("/proc/self/exe", buffer, sizeof(buffer) - 1);
      if (length <= 0) return std::string();
      const std::string executable(buffer, (size_t) length);
      const size_t slash = executable.find_last_of('/');
      if (slash == std::string::npos) return std::string();
      return executable.substr(0, slash + 1) + "models/mars/mars.onnx";
    }

    /**
     * Directory in which engines built on this machine are kept: $XDG_CACHE_HOME/astro-accelerate, or
     * ~/.cache/astro-accelerate when that variable is not set. Empty if there is neither.
     */
    std::string engine_cache_dir() {
      const char *cache = getenv("XDG_CACHE_HOME");
      if (cache != nullptr && cache[0] == '/') return std::string(cache) + "/astro-accelerate";
      const char *home = getenv("HOME");
      if (home != nullptr && home[0] == '/') return std::string(home) + "/.cache/astro-accelerate";
      return std::string();
    }

    /**
     * File name of the saved engine. An engine only works with the model it was built from, on the GPU model
     * and with the TensorRT version it was built with, so all three are in the name, with the largest batch.
     */
    std::string engine_cache_name(const std::vector<char> &onnx) {
      int device = 0;
      cudaGetDevice(&device);
      cudaDeviceProp properties;
      std::string gpu = "gpu";
      if (cudaGetDeviceProperties(&properties, device) == cudaSuccess) gpu = properties.name;
      for (char &letter : gpu) {
        if (!isalnum((unsigned char) letter)) letter = '_';
      }
      return "mars-" + fnv1a_hex(onnx) + "-trt" + std::to_string(getInferLibMajorVersion()) + "." + std::to_string(getInferLibMinorVersion())
          + "." + std::to_string(getInferLibPatchVersion()) + "." + std::to_string(getInferLibBuildVersion()) + "-" + gpu
          + "-batch" + std::to_string(MARS_ENGINE_MAX_BATCH) + ".engine";
    }

    /**
     * Build a TensorRT engine for the GPU in use from the MARS model in ONNX form. This is what the reference
     * exporter (export_tensorrt.py) does after it has written the ONNX file, with one difference: the network
     * is "strongly typed", so every layer runs in the precision that the model file states, which is half
     * precision throughout. The reference asks for the same with the FP16 builder flag, which TensorRT has
     * deprecated since 10.12.
     *
     * TensorRT chooses between implementations of a layer by timing them, so two builds of the same model
     * are not the same engine and their masks differ in a few samples per hundred thousand. That is as true
     * of the reference exporter. Only builder optimisation level 0 gave the same engine every time, and
     * its network ran at half the speed, so the default level is kept. To have the same masks on several
     * machines with the same GPU model, build once and give that engine to the others with engine_path.
     *
     * The result is returned in `plan`; it only works on this GPU model with this TensorRT version.
     */
    bool build_engine(const std::vector<char> &onnx, std::vector<char> &plan, nvinfer1::ILogger &logger) {
      bool ok = false;
      nvinfer1::INetworkDefinition *network = nullptr;
      nvonnxparser::IParser *parser = nullptr;
      nvinfer1::IBuilderConfig *config = nullptr;
      nvinfer1::IHostMemory *serialized = nullptr;
      nvinfer1::IBuilder *builder = nvinfer1::createInferBuilder(logger);
      do {
        if (builder == nullptr) break;
        network = builder->createNetworkV2(1U << static_cast<uint32_t>(nvinfer1::NetworkDefinitionCreationFlag::kSTRONGLY_TYPED));
        if (network == nullptr) break;
        parser = nvonnxparser::createParser(*network, logger);
        if (parser == nullptr) break;
        if (!parser->parse(onnx.data(), onnx.size())) {
          for (int i = 0; i < parser->getNbErrors(); i++) {
            LOG(log_level::error, std::string("MARS: the model file could not be read as ONNX: ") + parser->getError(i)->desc());
          }
          break;
        }
        if (network->getNbInputs() != 1 || network->getNbOutputs() != 1
            || strcmp(network->getInput(0)->getName(), "input") != 0 || strcmp(network->getOutput(0)->getName(), "output") != 0
            || network->getInput(0)->getType() != nvinfer1::DataType::kHALF || network->getOutput(0)->getType() != nvinfer1::DataType::kHALF) {
          LOG(log_level::error, "MARS: the model must have one half-precision input named 'input' and one half-precision output named 'output'.");
          break;
        }
        config = builder->createBuilderConfig();
        if (config == nullptr) break;
        size_t free_memory = 0, total_memory = 0;
        cudaMemGetInfo(&free_memory, &total_memory);
        config->setMemoryPoolLimit(nvinfer1::MemoryPoolType::kWORKSPACE, std::min(MARS_ENGINE_WORKSPACE, free_memory / 2));
        nvinfer1::IOptimizationProfile *profile = builder->createOptimizationProfile();   // owned by the builder
        if (profile == nullptr) break;
        if (!profile->setDimensions("input", nvinfer1::OptProfileSelector::kMIN, nvinfer1::Dims4{1, 1, MARS_PATCH, MARS_PATCH})
            || !profile->setDimensions("input", nvinfer1::OptProfileSelector::kOPT, nvinfer1::Dims4{MARS_ENGINE_MAX_BATCH, 1, MARS_PATCH, MARS_PATCH})
            || !profile->setDimensions("input", nvinfer1::OptProfileSelector::kMAX, nvinfer1::Dims4{MARS_ENGINE_MAX_BATCH, 1, MARS_PATCH, MARS_PATCH})) break;
        if (config->addOptimizationProfile(profile) < 0) break;
        serialized = builder->buildSerializedNetwork(*network, *config);
        if (serialized == nullptr || serialized->size() == 0) break;
        const char *bytes = (const char *) serialized->data();
        plan.assign(bytes, bytes + serialized->size());
        ok = true;
      } while (false);
      // The parser and the network must go before the builder.
      delete serialized;
      delete parser;
      delete config;
      delete network;
      delete builder;
      return ok;
    }

    /**
     * The MARS network as a TensorRT engine, with its own CUDA stream. An engine is tied to the GPU model and
     * the TensorRT version it was built with, so it is built on the machine that runs it (see prepare()).
     */
    struct MarsEngine {
      MarsTrtLogger logger;
      nvinfer1::IRuntime *runtime = nullptr;
      nvinfer1::ICudaEngine *engine = nullptr;
      nvinfer1::IExecutionContext *context = nullptr;
      cudaStream_t stream = nullptr;
      std::string origin;   // where the engine came from, for the log

      /** Drop a partly loaded engine, so that another one can be loaded. */
      void reset() {
        delete context;
        delete engine;
        delete runtime;
        context = nullptr;
        engine = nullptr;
        runtime = nullptr;
      }

      /**
       * Make a serialized engine ready to run, after checking that it is a MARS engine as this code needs it:
       * half-precision tensors named "input" and "output", patches of 512 x 512, and batches of MARS_BATCH allowed.
       * `name` says where the engine came from; with `quiet` a failure is not logged as an error here.
       */
      bool load_plan(const std::vector<char> &plan, const std::string &name, const bool quiet) {
        const log_level level = quiet ? log_level::warning : log_level::error;
        runtime = nvinfer1::createInferRuntime(logger);
        if (runtime == nullptr) return false;
        engine = runtime->deserializeCudaEngine(plan.data(), plan.size());
        if (engine == nullptr) {
          LOG(level, "MARS: TensorRT could not load the engine '" + name + "'. Engines are tied to the GPU model and TensorRT version they were built with.");
          return false;
        }
        if (engine->getTensorDataType("input") != nvinfer1::DataType::kHALF || engine->getTensorDataType("output") != nvinfer1::DataType::kHALF) {
          LOG(level, "MARS: the engine '" + name + "' must have half-precision tensors named 'input' and 'output'.");
          return false;
        }
        const nvinfer1::Dims max_shape = engine->getProfileShape("input", 0, nvinfer1::OptProfileSelector::kMAX);
        if (max_shape.nbDims != 4 || max_shape.d[0] < MARS_BATCH || max_shape.d[2] != MARS_PATCH || max_shape.d[3] != MARS_PATCH) {
          LOG(level, "MARS: the engine '" + name + "' must accept batches of " + std::to_string(MARS_BATCH) + " patches of 512 x 512.");
          return false;
        }
        context = engine->createExecutionContext();
        if (context == nullptr) return false;
        if (stream == nullptr && cudaStreamCreate(&stream) != cudaSuccess) return false;
        return context->setInputShape("input", nvinfer1::Dims4{MARS_BATCH, 1, MARS_PATCH, MARS_PATCH});
      }

      /**
       * Get the engine ready. In this order:
       *  1. If options.engine_path is set, that engine file is used as it is.
       *  2. Otherwise the engine that an earlier run built from the same model file, for the same GPU model and
       *     TensorRT version, is loaded from the cache directory (see engine_cache_dir()).
       *  3. Otherwise the engine is built from the model file (options.model_path, or the one that ships with
       *     AstroAccelerate) and saved in the cache directory. If it cannot be saved it is used all the same,
       *     and built again by the next run.
       */
      bool prepare(const aa_mars_options &opt) {
        std::vector<char> plan;
        if (!opt.engine_path.empty()) {
          origin = opt.engine_path;
          if (!read_file(opt.engine_path, plan)) {
            LOG(log_level::error, "MARS: cannot read the TensorRT engine '" + opt.engine_path + "' given with 'mars_engine'.");
            return false;
          }
          return load_plan(plan, origin, false);
        }

        const std::string model = opt.model_path.empty() ? default_model_path() : opt.model_path;
        std::vector<char> onnx;
        if (model.empty() || !read_file(model, onnx)) {
          LOG(log_level::error, "MARS: cannot read the model file '" + model + "'. It ships with AstroAccelerate as models/mars/mars.onnx and is "
              "looked for beside the executable. Give another place with 'mars_model <path>' in the input file.");
          return false;
        }

        const std::string directory = engine_cache_dir();
        const std::string saved_engine = directory.empty() ? std::string() : directory + "/" + engine_cache_name(onnx);
        if (!saved_engine.empty() && read_file(saved_engine, plan)) {
          logger.demote_errors = true;
          const bool loaded = load_plan(plan, saved_engine, true);
          logger.demote_errors = false;
          if (loaded) {
            origin = saved_engine;
            return true;
          }
          LOG(log_level::warning, "MARS: the saved engine could not be used and is built again.");
          reset();
        }

        LOG(log_level::notice, "MARS: building the TensorRT engine for this GPU from '" + model + "'. This is done once and takes some seconds.");
        const std::chrono::steady_clock::time_point start = std::chrono::steady_clock::now();
        if (!build_engine(onnx, plan, logger)) {
          LOG(log_level::error, "MARS: TensorRT could not build an engine from '" + model + "'.");
          return false;
        }
        const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
        char duration[32];
        snprintf(duration, sizeof(duration), "%.1f s", seconds);

        // Save through a temporary file, so that another run never reads a half-written engine.
        bool saved = false;
        if (!saved_engine.empty() && make_directories(directory)) {
          const std::string temporary = saved_engine + ".tmp." + std::to_string((long) getpid()) + "."
              + std::to_string((long long) start.time_since_epoch().count());
          std::ofstream file(temporary.c_str(), std::ios::binary);
          file.write(plan.data(), (std::streamsize) plan.size());
          file.close();
          saved = file.good() && rename(temporary.c_str(), saved_engine.c_str()) == 0;
          if (!saved) remove(temporary.c_str());
        }
        if (saved) {
          origin = saved_engine;
          LOG(log_level::notice, std::string("MARS: engine built in ") + duration + " and saved as '" + saved_engine + "'.");
        }
        else {
          origin = "the model file " + model + " (built, not saved)";
          const std::string where = directory.empty() ? std::string("because neither XDG_CACHE_HOME nor HOME names a directory")
                                                      : "in '" + directory + "'";
          LOG(log_level::warning, std::string("MARS: engine built in ") + duration + ", but it could not be saved " + where
              + ", so the next run builds it again. Set XDG_CACHE_HOME to a directory that can be written.");
        }
        return load_plan(plan, origin, false);
      }

      /**
       * Queue one batch of MARS_BATCH patches: d_input holds tanh-compressed data, d_output receives one logit per
       * element (zero or more means RFI). Returns once the batch is queued on the stream; the caller synchronises.
       */
      bool infer(__half *d_input, __half *d_output) {
        return context->setTensorAddress("input", d_input)
            && context->setTensorAddress("output", d_output)
            && context->enqueueV3(stream);
      }

      ~MarsEngine() {
        if (stream != nullptr) {
          cudaStreamSynchronize(stream);
          cudaStreamDestroy(stream);
        }
        delete context;
        delete engine;
        delete runtime;
      }
    };

    //-------------------------------------------------------------------------------------------
    // Bookkeeping
    //-------------------------------------------------------------------------------------------

    /** One normalisation segment of the observation (about 2 s of data). */
    struct MarsSegment {
      size_t t0;      // first sample
      int stat_len;   // samples used for the statistics and the science normalisation
      int K;          // 512-sample blocks given to the network
      bool is_tail;   // the shorter segment at the end of the observation
    };

    /** Wall-clock timer for one stage. It waits for the GPU at both ends, so the time includes the queued kernels. */
    struct StageTimer {
      std::chrono::steady_clock::time_point start;
      void begin() {
        cudaDeviceSynchronize();
        start = std::chrono::steady_clock::now();
      }
      double end_ms() {
        cudaDeviceSynchronize();
        return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count();
      }
    };

    /** A set of GPU allocations that are freed together. A failed allocation is logged with the name given in `what`. */
    struct DeviceBuffers {
      std::vector<void *> pointers;
      template<typename T> bool allocate(T **pointer, const size_t count, const char *what) {
        *pointer = nullptr;
        const cudaError_t e = cudaMalloc((void **) pointer, std::max<size_t>(count, 1) * sizeof(T));
        if (e != cudaSuccess) {
          LOG(log_level::error, std::string("MARS: could not allocate GPU memory for ") + what + " (" + cudaGetErrorString(e) + ")");
          return false;
        }
        pointers.push_back((void *) *pointer);
        return true;
      }
      void release() {
        for (void *p : pointers) cudaFree(p);
        pointers.clear();
      }
      ~DeviceBuffers() {
        release();
      }
    };

    /** Greatest common divisor. */
    int gcd_int(int a, int b) {
      while (b != 0) {
        const int r = a % b;
        a = b;
        b = r;
      }
      return a;
    }

    /** Checks for a CUDA error since the last check and logs it with the name of the stage in `where`. */
    bool cuda_ok(const char *where) {
      const cudaError_t e = cudaGetLastError();
      if (e != cudaSuccess) {
        LOG(log_level::error, std::string("MARS: GPU error in ") + where + " (" + cudaGetErrorString(e) + ")");
        return false;
      }
      return true;
    }

    //-------------------------------------------------------------------------------------------
    // Segment grid, common-mode removal and output scaling
    //-------------------------------------------------------------------------------------------

    /**
     * Segment layout of an observation of T samples: one grid over the whole observation, whatever the chunks.
     * A segment is K blocks of 512 samples, with K chosen so that it is as close as possible to
     * target_segment_seconds (for example 3 blocks = 1536 samples = 2.01 s at 1.31 ms sampling). What is left
     * after the last whole segment is the tail. If it holds at least 512 samples it is one shorter segment: its
     * statistics use all of it, and its whole 512-sample blocks go to the network. The samples after those
     * blocks (at most 511) are covered by no segment and are replaced.
     */
    struct MarsGeometry {
      size_t T;                 // samples in the observation
      int K;                    // 512-sample blocks per segment
      int seg_len;              // samples per segment
      size_t n_full;            // whole segments
      size_t usable_time;       // samples covered by whole segments
      size_t tail_len;          // samples after the last whole segment
      bool process_tail;        // the tail is long enough for the network
      int K_tail;               // 512-sample blocks of the tail given to the network
      size_t unprocessed_start; // first sample that no segment covers
      int full_cb, ncb, P;      // whole channel blocks, channel blocks, patches per whole segment
      int segs_per_group;       // segments handled together
      std::vector<MarsSegment> segments;

      MarsGeometry(const int nchans, const size_t nsamples, const double tsamp, const aa_mars_options &opt) {
        T = nsamples;
        const double target_samples = opt.target_segment_seconds / tsamp;
        K = std::max(1, (int) std::nearbyint(target_samples / MARS_PATCH));
        seg_len = K * MARS_PATCH;
        n_full = T / seg_len;
        usable_time = n_full * (size_t) seg_len;
        tail_len = T - usable_time;
        process_tail = tail_len >= (size_t) MARS_PATCH;
        K_tail = process_tail ? (int) (tail_len / MARS_PATCH) : 0;
        const size_t usable_tail = (size_t) K_tail * MARS_PATCH;
        full_cb = nchans / MARS_PATCH;
        ncb = full_cb + ((nchans % MARS_PATCH != 0) ? 1 : 0);
        P = ncb * K;
        for (size_t s = 0; s < n_full; s++) segments.push_back({s * (size_t) seg_len, seg_len, K, false});
        if (process_tail) segments.push_back({usable_time, (int) tail_len, K_tail, true});
        unprocessed_start = process_tail ? (usable_time + usable_tail) : usable_time;
        // Groups of whole segments whose patch count is a multiple of the batch size, so that the batches
        // are the same as when all patches of the observation are queued in order.
        const int align = MARS_BATCH / gcd_int(P, MARS_BATCH);
        segs_per_group = align * std::max(1, 384 / (P * align));
      }
    };

    /** Device buffers of the least-squares fit of every channel to a common profile (see mars_fit_and_subtract). */
    struct MarsFitBuffers {
      double *d_s = nullptr;       // profile, one value per time sample
      double *d_xe = nullptr, *d_xs = nullptr, *d_alpha = nullptr, *d_beta = nullptr;   // one value per channel
    };

    /** h_s[t] = sum over channels of x[c][t]. */
    void mars_channel_sum(const float *d_x, const MarsFitBuffers &fb, std::vector<double> &h_s, const size_t T, const int nchans) {
      mars_colsum_kernel<<<grid_for(T, 256), 256>>>(d_x, fb.d_s, T, nchans);
      cudaMemcpy(h_s.data(), fb.d_s, T * sizeof(double), cudaMemcpyDeviceToHost);
    }

    /**
     * Fit every channel to the profile h_s and subtract the fit: x -= alpha * s + beta, with alpha and beta the
     * least-squares solution per channel. This removes what the channel has in common with the profile and
     * leaves the rest, unlike subtracting the profile itself from every channel.
     */
    bool mars_fit_and_subtract(float *d_x, const MarsFitBuffers &fb, const std::vector<double> &h_s, const size_t T, const int nchans, const char *where) {
      std::vector<double> h_xe(nchans), h_xs(nchans), h_alpha(nchans), h_beta(nchans);
      const double se = pairwise_sum(h_s.data(), T);
      std::vector<double> sq(T);
      #pragma omp parallel for
      for (long t = 0; t < (long) T; t++) sq[t] = h_s[t] * h_s[t];
      const double ss = pairwise_sum(sq.data(), T);
      const double n = (double) T;
      const double denom = se * se - ss * n;
      if (std::fabs(denom) <= 1e-10) return true;      // profile has no variance: nothing to remove
      cudaMemcpy(fb.d_s, h_s.data(), T * sizeof(double), cudaMemcpyHostToDevice);
      mars_regress_sums_kernel<<<nchans, 256>>>(d_x, fb.d_s, fb.d_xe, fb.d_xs, T);
      cudaMemcpy(h_xe.data(), fb.d_xe, nchans * sizeof(double), cudaMemcpyDeviceToHost);
      cudaMemcpy(h_xs.data(), fb.d_xs, nchans * sizeof(double), cudaMemcpyDeviceToHost);
      for (int c = 0; c < nchans; c++) {
        h_alpha[c] = (h_xe[c] * se - h_xs[c] * n) / denom;
        h_beta[c] = (h_xs[c] * se - h_xe[c] * ss) / denom;
      }
      cudaMemcpy(fb.d_alpha, h_alpha.data(), nchans * sizeof(double), cudaMemcpyHostToDevice);
      cudaMemcpy(fb.d_beta, h_beta.data(), nchans * sizeof(double), cudaMemcpyHostToDevice);
      mars_apply_fit_kernel<<<grid_for((size_t) nchans * T, 256), 256>>>(d_x, fb.d_s, fb.d_alpha, fb.d_beta, T, nchans);
      return cuda_ok(where);
    }

    /**
     * The zero-DM fit, then the same fit against the running median of the zero-DM profile (the baseline),
     * over the T samples that d_x holds.
     */
    bool mars_remove_common_mode(float *d_x, const MarsFitBuffers &fb, const size_t T, const int nchans, const double tsamp,
                                 const aa_mars_options &opt, double &zero_dm_ms, double &baseline_ms) {
      std::vector<double> h_s(T);
      StageTimer timer;
      zero_dm_ms = 0.0;
      baseline_ms = 0.0;
      if (opt.zero_dm) {
        timer.begin();
        mars_channel_sum(d_x, fb, h_s, T, nchans);
        for (size_t t = 0; t < T; t++) h_s[t] /= (double) nchans;
        if (!mars_fit_and_subtract(d_x, fb, h_s, T, nchans, "zero-DM fit")) return false;
        zero_dm_ms = timer.end_ms();
      }
      timer.begin();
      int window = std::max(3, (int) (opt.baseline_width / tsamp));
      if (window % 2 == 0) window += 1;
      if ((size_t) window > T) window = (int) ((T % 2 == 0) ? T - 1 : T);
      mars_channel_sum(d_x, fb, h_s, T, nchans);
      std::vector<float> profile(T), smooth;
      for (size_t t = 0; t < T; t++) profile[t] = (float) h_s[t] / (float) nchans;
      running_median(profile, window, smooth);
      for (size_t t = 0; t < T; t++) h_s[t] = (double) smooth[t];
      if (!mars_fit_and_subtract(d_x, fb, h_s, T, nchans, "baseline removal")) return false;
      baseline_ms = timer.end_ms();
      return true;
    }

    /**
     * Scale and offset that bring one block to the output mean and standard deviation.
     * sums holds (sum, sum of squares) per channel; count is the number of samples in the block times the channels.
     * A block without variance gets scale 0, so that all of it becomes the output mean.
     * The intermediate values are volatile so that each one is rounded to single precision in the order written,
     * as in the reference; the compiler cannot fuse or reorder the steps.
     */
    void mars_block_scale(const double *sums, const int nchans, const double count, const aa_mars_options &opt, float &scale_out, float &offset_out) {
      double sum = 0.0, sum_sq = 0.0;
      for (int c = 0; c < nchans; c++) {
        sum += sums[c * 2];
        sum_sq += sums[c * 2 + 1];
      }
      volatile float block_mean = (float) (sum / count);
      volatile float mean_sq = (float) (sum_sq / count);
      volatile float mean_mean = block_mean * block_mean;
      volatile float variance = mean_sq - mean_mean;
      if (!(variance > 0.0f)) variance = 0.0f;
      volatile float block_std = sqrtf(variance);
      if (block_std > 1e-6f) {
        volatile float scale = opt.out_std / block_std;
        volatile float scaled_mean = scale * block_mean;
        scale_out = scale;
        offset_out = opt.out_mean - scaled_mean;
      }
      else {
        scale_out = 0.0f;
        offset_out = opt.out_mean;
      }
    }

    /** Checks what MARS needs from the data (8 bits, at least 512 channels, at least one sample) and logs what is missing. */
    bool mars_check_input(const int nchans, const size_t nsamples, const int nbits, const aa_mars_options &opt) {
      if (nbits != 8) {
        LOG(log_level::error, "MARS supports 8-bit data only (got " + std::to_string(nbits) + " bits).");
        return false;
      }
      if (nchans < MARS_PATCH) {
        LOG(log_level::error, "MARS in AstroAccelerate needs at least 512 frequency channels (got " + std::to_string(nchans) + ").");
        return false;
      }
      if (nsamples == 0) {
        LOG(log_level::error, "MARS: the observation is empty.");
        return false;
      }
      return true;
    }

    //-------------------------------------------------------------------------------------------
    // Cleaning session
    //-------------------------------------------------------------------------------------------

    /**
     * State of MARS for one observation. It lives from before the pipeline is planned (so that the pipeline plans
     * around the GPU memory MARS needs) until de-dispersion has finished.
     * Names: d_ is a device (GPU) buffer, h_ a host buffer. In clean(), C0 and C1 are the first sample of the
     * chunk and the one after its last, N is its length, and S0 is the start of the segment that holds C0.
     */
    struct MarsChunkSession {
      const aa_mars_options opt;
      const int nchans;
      const double tsamp;
      const MarsGeometry geo;
      const bool keep_nn_mask;     // the network's own mask is kept as well, for the nn_mask_fil output
      MarsEngine engine;
      DeviceBuffers fixed;         // buffers that do not depend on the chunk length
      DeviceBuffers sized;         // buffers sized by the chunk length
      void *d_reserve = nullptr;   // keeps the memory of the sized buffers out of the pipeline's plan
      unsigned short *d_edge = nullptr;                    // room for the two segments that cross the edges of a chunk
      unsigned int *d_hist = nullptr;                      // histograms of one group of segments
      MarsChanParam *d_par = nullptr;                      // channel parameters of one group of segments
      __half *d_patches = nullptr, *d_logits = nullptr;    // network input and output of one group of segments
      unsigned long long *d_counters = nullptr;            // [0] masked samples, [1] channels flagged by mask occupancy
      MarsFitBuffers fit;
      unsigned char *d_mask = nullptr, *d_nn_mask = nullptr;   // final mask and network mask of the chunk, channel-major
      double *d_sums = nullptr;                            // per block and channel: sum and sum of squares
      float *d_scl = nullptr, *d_offs = nullptr;           // per block: output scale and offset
      size_t capacity_samples = 0, capacity_mask = 0, patch_capacity = 0;   // sizes the buffers were allocated for
      std::vector<unsigned int> h_hist;
      std::vector<MarsChanParam> h_par;
      std::vector<unsigned char> out_bytes, mask_bytes, nn_bytes;   // optional outputs, whole observation
      TimeLog time_log;
      double total_ms = 0.0;
      unsigned long long masked = 0, flagged = 0;          // totals over all chunks, for the summary
      size_t cleaned_samples = 0, cleaned_end = 0;         // samples cleaned (overlaps counted twice); end of the last chunk
      int chunks = 0;

      MarsChunkSession(const aa_mars_options &options, const int nch, const size_t nsamples, const double ts)
        : opt(options), nchans(nch), tsamp(ts), geo(nch, nsamples, ts, options), keep_nn_mask(!options.nn_mask_fil.empty()) {}

      ~MarsChunkSession() {
        if (d_reserve != nullptr) cudaFree(d_reserve);
      }

      /** Load the network, allocate what does not depend on the chunk length, and hold back memory for the rest. */
      bool init() {
        StageTimer timer;
        timer.begin();
        if (!engine.prepare(opt)) return false;
        const size_t group_segments = (size_t) geo.segs_per_group;
        patch_capacity = ((group_segments * geo.P + MARS_BATCH - 1) / MARS_BATCH) * MARS_BATCH;
        if (!fixed.allocate(&d_edge, 2 * (size_t) geo.seg_len * nchans, "edge segments")) return false;
        if (!fixed.allocate(&d_hist, group_segments * nchans * 256, "histograms")) return false;
        if (!fixed.allocate(&d_par, group_segments * nchans, "channel parameters")) return false;
        if (!fixed.allocate(&d_patches, patch_capacity * MARS_PATCH_ELEMENTS, "network input")) return false;
        if (!fixed.allocate(&d_logits, patch_capacity * MARS_PATCH_ELEMENTS, "network output")) return false;
        if (!fixed.allocate(&d_counters, 2, "counters")) return false;
        if (!fixed.allocate(&fit.d_xe, nchans, "sums")) return false;
        if (!fixed.allocate(&fit.d_xs, nchans, "sums")) return false;
        if (!fixed.allocate(&fit.d_alpha, nchans, "fit coefficients")) return false;
        if (!fixed.allocate(&fit.d_beta, nchans, "fit coefficients")) return false;
        h_hist.resize(group_segments * nchans * 256);
        h_par.resize(group_segments * nchans);

        // One inference on zeros, so that everything TensorRT allocates lazily exists before the pipeline is planned.
        cudaMemset(d_patches, 0, (size_t) MARS_BATCH * MARS_PATCH_ELEMENTS * sizeof(__half));
        if (!engine.infer(d_patches, d_logits)) {
          LOG(log_level::error, "MARS: TensorRT inference failed.");
          return false;
        }
        cudaDeviceSynchronize();
        if (!cuda_ok("start-up")) return false;

        // The mask needs one byte per sample of a chunk (two when the network mask is kept as well); the pipeline
        // itself needs at least six (input and output buffers). Holding back that share of the free memory
        // (a seventh, normally) until the first chunk makes the pipeline plan chunks that leave room for the mask.
        size_t free_memory = 0, total_memory = 0;
        cudaMemGetInfo(&free_memory, &total_memory);
        const size_t mask_bytes = keep_nn_mask ? 2 : 1;
        const size_t reserve = free_memory / (6 + mask_bytes) * mask_bytes + ((size_t) 64 << 20);
        if (cudaMalloc(&d_reserve, reserve) != cudaSuccess) {
          cudaGetLastError();
          d_reserve = nullptr;
          LOG(log_level::error, "MARS: could not reserve " + std::to_string(reserve >> 20) + " MB of GPU memory for the chunk masks.");
          return false;
        }
        const double ms = timer.end_ms();
        total_ms += ms;
        time_log.adding("MARS", "Engine_Load", ms);
        time_log.adding("MARS", "total", ms);
        time_log.adding("Total", "total", ms);      // this part runs before the pipeline's own timer starts
        LOG(log_level::notice, "MARS (per chunk): " + std::to_string(nchans) + " channels x " + std::to_string(geo.T) + " samples; segment "
            + std::to_string(geo.seg_len) + " samples (" + std::to_string(geo.seg_len * tsamp) + " s). TensorRT engine loaded from " + engine.origin
            + "; " + std::to_string(reserve >> 20) + " MB of GPU memory held back for the chunk masks.");
        return true;
      }

      /**
       * Make the buffers that depend on the chunk length large enough for a chunk of N samples. The first call
       * gives up the memory held back in init(), which by now the pipeline has planned around. A mask row
       * covers whole segments, so it is up to two segments longer than the chunk.
       */
      bool ensure_sized_buffers(const size_t N) {
        if (N <= capacity_samples) return true;
        if (d_reserve != nullptr) {
          cudaFree(d_reserve);
          d_reserve = nullptr;
        }
        sized.release();
        const size_t mask_len = ((N + 2 * (size_t) geo.seg_len - 1) / geo.seg_len) * (size_t) geo.seg_len;
        const size_t n_blocks = mask_len / geo.seg_len;
        if (!sized.allocate(&d_mask, (size_t) nchans * mask_len, "the mask")) return false;
        d_nn_mask = nullptr;
        if (keep_nn_mask && !sized.allocate(&d_nn_mask, (size_t) nchans * mask_len, "the network mask")) return false;
        if (!sized.allocate(&fit.d_s, N, "the zero-DM profile")) return false;
        if (!sized.allocate(&d_sums, n_blocks * nchans * 2, "block sums")) return false;
        if (!sized.allocate(&d_scl, n_blocks, "scales")) return false;
        if (!sized.allocate(&d_offs, n_blocks, "offsets")) return false;
        capacity_samples = N;
        capacity_mask = mask_len;
        return true;
      }

      /**
       * A segment that is not wholly inside the chunk is assembled in a side buffer: the part the chunk holds is
       * copied on the GPU, the rest comes from the observation in host memory.
       */
      const unsigned short *stage_edge_segment(const int slot, const MarsSegment &seg, const unsigned short *d_chunk,
                                               const unsigned short *h_observation, const size_t C0, const size_t C1) {
        unsigned short *d_slot = d_edge + (size_t) slot * geo.seg_len * nchans;
        const size_t seg_end = seg.t0 + (size_t) seg.stat_len;
        const size_t lo = std::max(seg.t0, C0);
        const size_t hi = std::min(seg_end, C1);
        const size_t row = (size_t) nchans * sizeof(unsigned short);
        if (seg.t0 < lo) cudaMemcpy(d_slot, h_observation + seg.t0 * nchans, (lo - seg.t0) * row, cudaMemcpyHostToDevice);
        if (hi > lo) cudaMemcpy(d_slot + (lo - seg.t0) * nchans, d_chunk + (lo - C0) * nchans, (hi - lo) * row, cudaMemcpyDeviceToDevice);
        if (seg_end > hi) cudaMemcpy(d_slot + (hi - seg.t0) * nchans, h_observation + hi * nchans, (seg_end - hi) * row, cudaMemcpyHostToDevice);
        return d_slot;
      }

      /**
       * Clean the N samples starting at sample C0 of the observation, held time-major in d_chunk.
       * The steps, each timed for the time log:
       *  1. per group of segments: statistics and channel flags (GPU histograms, then the host), the two
       *     normalisations, the network, the mask, and zeroing of the masked samples;
       *  2. the samples at the end of the observation that no segment covers;
       *  3. zero-DM fit and baseline over the chunk;
       *  4. rescale to 8 bits, written over the raw chunk.
       * d_science is the caller's scratch buffer; it holds the normalised chunk, channel-major, between steps 1 and 4.
       */
      bool clean(unsigned short *d_chunk, float *d_science, const unsigned short *h_observation, const size_t C0, const size_t N) {
        StageTimer total_timer, timer;
        total_timer.begin();
        const size_t C1 = C0 + N;
        if (N == 0 || C1 > geo.T) {
          LOG(log_level::error, "MARS: the chunk (" + std::to_string(C0) + " to " + std::to_string(C1) + ") does not lie inside the observation.");
          return false;
        }
        const size_t seg_len = (size_t) geo.seg_len;
        const size_t S0 = (C0 / seg_len) * seg_len;                       // the mask rows start here
        const size_t phase = C0 - S0;                                     // chunk sample t is mask position t + phase
        const size_t M = ((phase + N + seg_len - 1) / seg_len) * seg_len; // positions of a mask row in use
        if (!ensure_sized_buffers(N)) return false;
        const size_t mask_stride = capacity_mask;
        cudaMemset(d_counters, 0, 2 * sizeof(unsigned long long));
        double t_stage = 0, t_stats = 0, t_norm = 0, t_inference = 0, t_replace = 0;

        // Segments of the global grid that overlap the chunk.
        const size_t first = std::min(C0 / seg_len, geo.segments.size());
        size_t last = first;
        while (last < geo.segments.size() && geo.segments[last].t0 < C1) last++;

        int edge_slot = 0;
        std::vector<const unsigned short *> raw(geo.segs_per_group, nullptr);
        for (size_t g0 = first; g0 < last; g0 += geo.segs_per_group) {
          const size_t n_segs = std::min((size_t) geo.segs_per_group, last - g0);

          timer.begin();
          for (size_t i = 0; i < n_segs; i++) {
            const MarsSegment &seg = geo.segments[g0 + i];
            if (seg.t0 >= C0 && seg.t0 + (size_t) seg.stat_len <= C1) {
              raw[i] = d_chunk + (seg.t0 - C0) * nchans;
            }
            else {
              if (edge_slot >= 2) {
                LOG(log_level::error, "MARS: more than two segments cross the edges of one chunk.");
                return false;
              }
              raw[i] = stage_edge_segment(edge_slot++, seg, d_chunk, h_observation, C0, C1);
            }
          }
          t_stage += timer.end_ms();

          timer.begin();
          for (size_t i = 0; i < n_segs; i++) {
            const MarsSegment &seg = geo.segments[g0 + i];
            mars_histogram_kernel<<<nchans, 256>>>(raw[i], d_hist + i * (size_t) nchans * 256, nchans, seg.stat_len);
          }
          cudaMemcpy(h_hist.data(), d_hist, n_segs * (size_t) nchans * 256 * sizeof(unsigned int), cudaMemcpyDeviceToHost);
          #pragma omp parallel for schedule(dynamic)
          for (long i = 0; i < (long) n_segs; i++) {
            const MarsSegment &seg = geo.segments[g0 + i];
            segment_parameters(h_hist.data() + i * (size_t) nchans * 256, nchans, seg.stat_len, seg.is_tail, opt, h_par.data() + i * (size_t) nchans);
          }
          cudaMemcpy(d_par, h_par.data(), n_segs * (size_t) nchans * sizeof(MarsChanParam), cudaMemcpyHostToDevice);
          t_stats += timer.end_ms();
          if (!cuda_ok("statistics")) return false;

          timer.begin();
          size_t patch_offset = 0;
          for (size_t i = 0; i < n_segs; i++) {
            const MarsSegment &seg = geo.segments[g0 + i];
            const size_t lo = std::max(seg.t0, C0);
            const size_t hi = std::min(seg.t0 + (size_t) seg.stat_len, C1);
            if (hi > lo) {
              mars_science_kernel<<<grid_for((hi - lo) * nchans, 256), 256>>>(raw[i] + (lo - seg.t0) * nchans, d_par + i * (size_t) nchans,
                                                                              d_science, N, lo - C0, (int) (hi - lo), nchans);
            }
            const size_t elements = (size_t) geo.ncb * seg.K * MARS_PATCH_ELEMENTS;
            mars_nn_input_kernel<<<grid_for(elements, 256), 256>>>(raw[i], d_par + i * (size_t) nchans, d_patches + patch_offset * MARS_PATCH_ELEMENTS,
                                                                  nchans, seg.K, geo.full_cb, geo.ncb, opt.tanh_scale);
            patch_offset += (size_t) geo.ncb * seg.K;
          }
          const size_t padded = ((patch_offset + MARS_BATCH - 1) / MARS_BATCH) * MARS_BATCH;
          if (padded > patch_offset) {
            cudaMemset(d_patches + patch_offset * MARS_PATCH_ELEMENTS, 0, (padded - patch_offset) * MARS_PATCH_ELEMENTS * sizeof(__half));
          }
          t_norm += timer.end_ms();
          if (!cuda_ok("network input")) return false;

          timer.begin();
          for (size_t b = 0; b < padded; b += MARS_BATCH) {
            if (!engine.infer(d_patches + b * MARS_PATCH_ELEMENTS, d_logits + b * MARS_PATCH_ELEMENTS)) {
              LOG(log_level::error, "MARS: TensorRT inference failed.");
              return false;
            }
          }
          t_inference += timer.end_ms();
          if (!cuda_ok("inference")) return false;

          timer.begin();
          patch_offset = 0;
          for (size_t i = 0; i < n_segs; i++) {
            const MarsSegment &seg = geo.segments[g0 + i];
            const int seg_time = seg.K * MARS_PATCH;
            const size_t elements = (size_t) nchans * seg_time;
            const size_t mask_t0 = seg.t0 - S0;
            mars_mask_kernel<<<grid_for(elements, 256), 256>>>(d_logits + patch_offset * MARS_PATCH_ELEMENTS, d_mask, mask_stride, mask_t0, nchans, seg.K, geo.full_cb);
            if (keep_nn_mask) {
              mars_mask_kernel<<<grid_for(elements, 256), 256>>>(d_logits + patch_offset * MARS_PATCH_ELEMENTS, d_nn_mask, mask_stride, mask_t0, nchans, seg.K, geo.full_cb);
            }
            const long long shift = (long long) seg.t0 - (long long) C0;     // segment sample t is chunk sample t + shift
            const int lo = (int) std::min((long long) seg_time, std::max(0ll, -shift));
            const int hi = (int) std::min((long long) seg_time, std::max(0ll, (long long) N - shift));
            mars_replace_kernel<<<nchans, 256>>>(d_mask, d_science, d_par + i * (size_t) nchans, d_counters, mask_stride, mask_t0, N, shift,
                                                 lo, hi, seg_time, opt.segment_channel_flag_ratio);
            patch_offset += (size_t) geo.ncb * seg.K;
          }
          t_replace += timer.end_ms();
          if (!cuda_ok("replacement")) return false;
        }

        // Samples at the end of the observation that no segment covers.
        timer.begin();
        size_t uncovered = 0;
        if (geo.unprocessed_start < C1) {
          const size_t m_start = std::max(geo.unprocessed_start, S0) - S0;
          const size_t m_end = std::min(geo.T, S0 + M) - S0;
          if (m_end > m_start) {
            mars_fill_chunk_kernel<<<grid_for((m_end - m_start) * nchans, 256), 256>>>(d_mask, d_science, mask_stride, phase, N, m_start, m_end, nchans);
            if (keep_nn_mask) {
              for (int c = 0; c < nchans; c++) cudaMemset(d_nn_mask + (size_t) c * mask_stride + m_start, 0, m_end - m_start);
            }
          }
          uncovered = (C1 - std::max(geo.unprocessed_start, C0)) * nchans;
        }
        unsigned long long h_counters[2] = {0, 0};
        cudaMemcpy(h_counters, d_counters, sizeof(h_counters), cudaMemcpyDeviceToHost);
        t_replace += timer.end_ms();
        if (!cuda_ok("replacement")) return false;

        // Zero-DM fit and baseline over this chunk.
        double t_zero_dm = 0, t_baseline = 0;
        if (!mars_remove_common_mode(d_science, fit, N, nchans, tsamp, opt, t_zero_dm, t_baseline)) return false;

        // Rescale each block of the global grid to 8 bits, in place of the raw chunk.
        timer.begin();
        const size_t n_blocks = M / seg_len;
        mars_block_sums_kernel<<<dim3(nchans, (unsigned int) n_blocks), 256>>>(d_science, d_sums, N, phase, geo.seg_len, nchans);
        std::vector<double> h_sums(n_blocks * nchans * 2);
        cudaMemcpy(h_sums.data(), d_sums, h_sums.size() * sizeof(double), cudaMemcpyDeviceToHost);
        std::vector<float> h_scl(n_blocks), h_offs(n_blocks);
        for (size_t b = 0; b < n_blocks; b++) {
          const size_t g0 = b * seg_len;
          const size_t b0 = (g0 > phase) ? (g0 - phase) : 0;
          const size_t b1 = std::min(N, g0 + seg_len - phase);
          mars_block_scale(&h_sums[b * nchans * 2], nchans, (double) (b1 - b0) * (double) nchans, opt, h_scl[b], h_offs[b]);
        }
        cudaMemcpy(d_scl, h_scl.data(), n_blocks * sizeof(float), cudaMemcpyHostToDevice);
        cudaMemcpy(d_offs, h_offs.data(), n_blocks * sizeof(float), cudaMemcpyHostToDevice);
        const float masked_value = std::min(255.0f, std::max(0.0f, std::nearbyint(opt.out_mean)));
        mars_rescale_kernel<<<grid_for(N * (size_t) nchans, 256), 256>>>(d_science, d_mask, d_chunk, d_scl, d_offs, N, mask_stride, phase,
                                                                         geo.seg_len, nchans, masked_value);
        const double t_rescale = timer.end_ms();
        if (!cuda_ok("rescale")) return false;

        const double ms = total_timer.end_ms();
        total_ms += ms;
        time_log.adding("MARS", "Edge_Segments", t_stage);
        time_log.adding("MARS", "Statistics", t_stats);
        time_log.adding("MARS", "Normalise", t_norm);
        time_log.adding("MARS", "Inference", t_inference);
        time_log.adding("MARS", "Mask_Replace", t_replace);
        time_log.adding("MARS", "Zero_DM", t_zero_dm);
        time_log.adding("MARS", "Baseline", t_baseline);
        time_log.adding("MARS", "Rescale", t_rescale);
        time_log.adding("MARS", "total", ms);
        masked += h_counters[0] + uncovered;
        flagged += h_counters[1];
        cleaned_samples += N;
        cleaned_end = std::max(cleaned_end, C1);
        chunks += 1;
        char line[256];
        snprintf(line, sizeof(line), "MARS: chunk %d, samples %zu to %zu: %.2f%% replaced, %.3f s.", chunks, C0, C1,
                 100.0 * (double) (h_counters[0] + uncovered) / ((double) N * nchans), ms / 1000.0);
        LOG(log_level::notice, std::string(line));

        return keep_outputs(d_chunk, d_science, h_observation, C0, N, mask_stride, phase);
      }

      /** Optional outputs for inspection and validation (not part of the MARS timing). d_scratch is free at this point. */
      bool keep_outputs(const unsigned short *d_chunk, float *d_scratch, const unsigned short *h_observation,
                        const size_t C0, const size_t N, const size_t mask_stride, const size_t phase) {
        const size_t whole = (size_t) nchans * geo.T;
        const size_t count = N * (size_t) nchans;
        if (!opt.output_fil.empty()) {
          if (out_bytes.empty()) {
            out_bytes.resize(whole);
            #pragma omp parallel for
            for (long i = 0; i < (long) whole; i++) out_bytes[i] = (unsigned char) h_observation[i];   // samples no chunk reaches stay raw
          }
          std::vector<unsigned short> values(count);
          cudaMemcpy(values.data(), d_chunk, count * sizeof(unsigned short), cudaMemcpyDeviceToHost);
          unsigned char *target = out_bytes.data() + C0 * nchans;
          #pragma omp parallel for
          for (long i = 0; i < (long) count; i++) target[i] = (unsigned char) values[i];
        }
        for (int which = 0; which < 2; which++) {
          const std::string &path = (which == 0) ? opt.mask_fil : opt.nn_mask_fil;
          const unsigned char *d_source = (which == 0) ? d_mask : d_nn_mask;
          std::vector<unsigned char> &bytes = (which == 0) ? mask_bytes : nn_bytes;
          if (path.empty() || d_source == nullptr) continue;
          if (bytes.empty()) bytes.assign(whole, 0);
          unsigned char *d_bytes = (unsigned char *) d_scratch;
          mars_export_mask_kernel<<<grid_for(count, 256), 256>>>(d_source, d_bytes, mask_stride, phase, N, nchans);
          cudaMemcpy(bytes.data() + C0 * nchans, d_bytes, count, cudaMemcpyDeviceToHost);
        }
        return cuda_ok("optional outputs");
      }

      /** Log the summary of the observation and write the optional output files. The destructors free the GPU memory. */
      void finish() {
        char line[320];
        snprintf(line, sizeof(line), "MARS (per chunk): %d chunk(s), samples 0 to %zu cleaned; %.2f%% of samples replaced; "
                 "%llu channel-segments flagged by mask occupancy; %.3f s in total (%.0f x real time).",
                 chunks, cleaned_end, cleaned_samples ? 100.0 * (double) masked / ((double) cleaned_samples * nchans) : 0.0,
                 flagged, total_ms / 1000.0, total_ms > 0.0 ? (double) cleaned_end * tsamp / (total_ms / 1000.0) : 0.0);
        LOG(log_level::notice, std::string(line));
        const std::pair<const std::string *, const std::vector<unsigned char> *> outputs[3] = {
          {&opt.output_fil, &out_bytes}, {&opt.mask_fil, &mask_bytes}, {&opt.nn_mask_fil, &nn_bytes}};
        for (const auto &o : outputs) {
          if (o.first->empty() || o.second->empty()) continue;
          if (write_like_input(opt.input_fil, *o.first, o.second->data(), o.second->size())) {
            LOG(log_level::notice, "MARS: written " + *o.first);
          }
          else {
            LOG(log_level::warning, "MARS: could not write " + *o.first);
          }
        }
      }
    };

    // The one session of this process: MARS handles one observation at a time (see include/aa_mars.hpp).
    MarsChunkSession *g_chunk_session = nullptr;

  } // anonymous namespace

  // The four public functions; their documentation is in include/aa_mars.hpp.

  bool mars_chunk_configure(const aa_mars_options &opt, const int nchans, const size_t nsamples, const double tsamp, const int nbits) {
    mars_chunk_finish();
    if (!mars_check_input(nchans, nsamples, nbits, opt)) return false;
    g_chunk_session = new MarsChunkSession(opt, nchans, nsamples, tsamp);
    if (!g_chunk_session->init()) {
      delete g_chunk_session;
      g_chunk_session = nullptr;
      return false;
    }
    return true;
  }

  bool mars_chunk_enabled() {
    return g_chunk_session != nullptr;
  }

  bool mars_chunk_clean(unsigned short *d_chunk, float *d_scratch, const unsigned short *h_observation, const size_t chunk_start, const size_t chunk_samples) {
    if (g_chunk_session == nullptr) return false;
    return g_chunk_session->clean(d_chunk, d_scratch, h_observation, chunk_start, chunk_samples);
  }

  void mars_chunk_finish() {
    if (g_chunk_session == nullptr) return;
    g_chunk_session->finish();
    delete g_chunk_session;
    g_chunk_session = nullptr;
  }

#endif // AA_ENABLE_MARS

} // namespace astroaccelerate
