#ifndef ASTRO_ACCELERATE_AA_MARS_HPP
#define ASTRO_ACCELERATE_AA_MARS_HPP

#include <cstddef>
#include <string>

/**
 * \file aa_mars.hpp
 * \brief MARS neural-network RFI mitigation of each time chunk on the GPU, inside the pipeline.
 * \details MARS (Morphology-Aware RFI Segmentation, arXiv:2608.05546) predicts an RFI mask with a small U-Net
 * and replaces the masked samples. This is a C++/CUDA port of the reference Python implementation
 * (https://github.com/Haalandspring/MARS, MIT licence, Copyright (c) 2026 Leo; the licence text is in
 * models/mars/LICENSE) in the configuration of the paper. The network and its weights ship with
 * AstroAccelerate as models/mars/mars.onnx. The user guide is wiki/mars_rfi_mitigation.md.
 *
 * The functions are always declared. They only do work in a build with MARS (make MARS=1, which needs
 * TensorRT). In any other build mars_chunk_configure() logs an error and returns false, and the other
 * three do nothing.
 *
 * Example usage. The generic pipeline (aa_permitted_pipelines_generic.hpp) already makes the calls of
 * steps 2 and 3, so a program only makes the call of step 1, before it plans the pipeline:
 * \code
 *   aa_mars_options options;   // the defaults use the model file that ships with AstroAccelerate
 *   // Step 1, once, before the pipeline is planned:
 *   if (!mars_chunk_configure(options, nchans, nsamples, tsamp, nbits)) return 1;
 *   // Build and run the pipeline as usual. For every time chunk the pipeline then makes the call of
 *   // step 2: mars_chunk_clean(d_chunk, d_scratch, h_observation, chunk_start, chunk_samples);
 *   // and when de-dispersion has finished the call of
 *   // step 3: mars_chunk_finish();
 * \endcode
 *
 * Limits:
 * - One observation at a time per process. All state is one object behind these functions. They are not
 *   thread-safe, and they use the CUDA device that is current when mars_chunk_configure() is called.
 * - 8-bit input with at least 512 frequency channels.
 * - GPU memory: one byte per sample of a chunk (two when nn_mask_fil is set) plus a part that does not
 *   depend on the chunk (about 1.7 GB for 4096 channels at 1.31 ms sampling; it grows as the sampling
 *   time gets shorter).
 * - The TensorRT engine is built on the machine that runs it and saved for later runs. TensorRT does not
 *   build the same engine twice, so the masks from two builds differ in a few samples per hundred
 *   thousand. With one saved engine the result does not change from run to run.
 *
 * Not tested. There is no unit test for this file; it was checked against the reference implementation
 * on whole observations through the standalone program. Not covered by those checks:
 * - data other than 8-bit, 4096 channels, 1.31 ms sampling, and GPUs other than an RTX 5090 with
 *   CUDA 13.0 and TensorRT 10.15;
 * - a number of channels that is not a multiple of 512;
 * - an observation whose length is not a multiple of 512 samples (see mars_chunk_clean());
 * - any value of the numerical settings in aa_mars_options other than the default;
 * - a model file other than the one that ships with AstroAccelerate;
 * - two processes that build and save the engine at the same moment (the file is written under a
 *   temporary name and renamed, so neither should read a partial file);
 * - any caller other than the standalone program (src/aa_main.cpp).
 */

namespace astroaccelerate {

  /**
   * \struct aa_mars_options
   * \brief Settings for MARS RFI mitigation.
   * \details The defaults of the numerical settings are the configuration of the MARS paper. Changing
   * one changes the result, and only the defaults have been compared with the reference implementation.
   * The bounds given below are not checked. The standalone program sets the paths from the input file
   * and leaves the numerical settings alone.
   */
  struct aa_mars_options {
    /** Optional. The MARS network and its weights as an ONNX file with half-precision tensors named
     * "input" and "output". Empty means the file that ships with AstroAccelerate, models/mars/mars.onnx,
     * looked for beside the running executable. On first use a TensorRT engine is built from it for the
     * GPU in use (some seconds) and saved in $XDG_CACHE_HOME/astro-accelerate, or
     * ~/.cache/astro-accelerate; later runs load the saved engine. */
    std::string model_path;
    /** Optional. A TensorRT engine to use as it is, in place of the model file: half-precision tensors
     * named "input" and "output", batches of 32 patches of 512 x 512. An engine only works on the GPU
     * model and with the TensorRT version it was built with. */
    std::string engine_path;
    /** Path of the input filterbank. Only read when one of the three outputs below is set: they copy
     * its SIGPROC header. */
    std::string input_fil;
    /** Optional: write the cleaned data as an 8-bit SIGPROC filterbank. Empty to disable. Samples that
     * no chunk reached keep their input value. */
    std::string output_fil;
    /** Optional: write the replacement mask (0 kept, 1 replaced) in the layout of the input. Empty to
     * disable. */
    std::string mask_fil;
    /** Optional: write the mask predicted by the network alone, before whole channels are flagged.
     * Empty to disable. Costs one more byte of GPU memory per sample of a chunk. */
    std::string nn_mask_fil;

    /** Requested length of a normalisation segment in seconds; must be positive. The length used is the
     * nearest multiple of 512 samples, at least 512. */
    double target_segment_seconds = 2.0;
    /** Bright threshold: median + sat_sigma * MAD of the channel medians. */
    float  sat_sigma = 6.0f;
    /** A channel is saturated when more than this share (0 to 1) of a segment is bright. */
    float  sat_ratio_segment = 0.5f;
    /** Below this MAD (in counts) the standard deviation is used as the scale. */
    float  mad_min_valid = 0.5f;
    /** Network input is tanh(z / tanh_scale); must be positive. */
    float  tanh_scale = 6.0f;
    /** Flag a whole channel of a segment when the network masks more than this share (0 to 1) of it. */
    float  segment_channel_flag_ratio = 0.5f;
    /** Fit and subtract the zero-DM profile from every channel after replacement. */
    bool   zero_dm = true;
    /** Running-median baseline width in seconds; must be positive. At least 3 samples are used. */
    double baseline_width = 1.0;
    /** Mean of the 8-bit output (0 to 255). Replaced samples get this value. */
    float  out_mean = 128.0f;
    /** Standard deviation of the 8-bit output; must be positive. */
    float  out_std = 6.0f;
  };

  /**
   * \brief Step 1: set MARS up so that the pipeline cleans every time chunk on the GPU.
   * \details Call this once per observation, after the GPU has been selected (aa_device_info) and before
   * the pipeline is planned (before aa_pipeline_api::bind for the ddtr plan, which sizes the time chunks
   * from the free GPU memory). It loads the network and holds back a share of the free GPU memory (a
   * seventh, or a quarter when nn_mask_fil is set), so that the pipeline plans time chunks that leave room
   * for the mask. Calling it again first ends the previous observation as mars_chunk_finish() does.
   * The first call on a machine also builds the TensorRT engine from the model file, which takes some
   * seconds (see aa_mars_options::model_path).
   * \param options Settings. All have defaults.
   * \param nchans Number of frequency channels. At least 512 (checked).
   * \param nsamples Number of time samples in the whole observation. At least 1 (checked).
   * \param tsamp Sampling time in seconds. Must be positive (not checked).
   * \param nbits Bits per sample of the input file. Must be 8 (checked).
   * \returns true on success. false, with an error in the log, if MARS cannot run: nchans, nsamples or
   * nbits outside its bounds, no model file, a model or an engine that does not fit, not enough GPU
   * memory, or a build without MARS.
   */
  bool mars_chunk_configure(const aa_mars_options &options,
                            const int nchans,
                            const size_t nsamples,
                            const double tsamp,
                            const int nbits);

  /**
   * \brief Tells whether the pipeline should call mars_chunk_clean().
   * \returns true between a successful mars_chunk_configure() and mars_chunk_finish(); false otherwise
   * and in a build without MARS.
   */
  bool mars_chunk_enabled();

  /**
   * \brief Step 2: clean one time chunk in place on the GPU.
   * \details Chunks may overlap and may come in any order; every call stands alone. The segments that
   * the network sees lie on one grid over the whole observation, so the mask of a sample does not depend
   * on the chunk it is in. The zero-DM fit, the baseline and the output scaling are computed over the
   * chunk, so the cleaned values can differ by a count when the same observation is split differently.
   * Samples at the end of the observation that are left after the last whole 512-sample block (at most
   * 511) are replaced with the output mean, as the reference does.
   * \param d_chunk Device buffer with nchans * chunk_samples values in time-major order
   * (channel + nchans * time), each 0 to 255. Overwritten with the cleaned data in the same layout.
   * \param d_scratch Device buffer with room for at least nchans * chunk_samples floats. Its content is
   * overwritten and has no meaning afterwards.
   * \param h_observation The whole observation in host memory, nchans * nsamples values, time-major.
   * Only read, and only where a segment crosses an edge of the chunk (and for the optional outputs).
   * \param chunk_start Index of the chunk's first time sample in the observation.
   * \param chunk_samples Number of time samples in the chunk. At least 1, and chunk_start + chunk_samples
   * must not exceed nsamples.
   * \returns true on success. false, with an error in the log, on a chunk outside the observation, a GPU
   * error, not enough GPU memory, or when MARS is not set up. The chunk is then not usable.
   */
  bool mars_chunk_clean(unsigned short *d_chunk,
                        float *d_scratch,
                        const unsigned short *h_observation,
                        const size_t chunk_start,
                        const size_t chunk_samples);

  /**
   * \brief Step 3: end the observation.
   * \details Logs a summary, writes the optional output files, and frees the network and all GPU memory
   * of MARS. Does nothing when MARS is not set up, so it is safe to call always.
   */
  void mars_chunk_finish();

} // namespace astroaccelerate

#endif // ASTRO_ACCELERATE_AA_MARS_HPP
