# **MARS RFI Mitigation**

MARS (Morphology-Aware RFI Segmentation, [arXiv:2608.05546](https://arxiv.org/abs/2608.05546)) is a neural-network RFI mitigation method. A small U-Net marks the samples that hold RFI, and the marked samples are replaced. AstroAccelerate contains a C++/CUDA port of the reference Python implementation ([github.com/Haalandspring/MARS](https://github.com/Haalandspring/MARS), MIT licence, commit `7aff60a`) in the configuration of the paper.

MARS is optional. It is switched on with the keyword `mars_chunked` in the input file and needs a build with TensorRT. Without the keyword AstroAccelerate behaves as before.

The network and its trained weights come with AstroAccelerate, as the file `models/mars/mars.onnx`. Nothing has to be downloaded, and no Python is needed.

## **What it does**

MARS cleans every time chunk on the GPU, straight after the chunk is copied to the GPU and before zero-DM, the corner turn and de-dispersion. The data do not travel back to the host.

For each chunk it does the following.

1. It cuts the data into segments of about 2 s and computes the median, the median absolute deviation, the mean and the standard deviation of every channel in every segment.
2. It flags channels that are dead, saturated or hold persistent RFI in a segment.
3. It normalises the data and gives them to the network in patches of 512 channels by 512 time samples. The network returns a mask.
4. It flags a whole channel of a segment when the network masks more than half of it.
5. It replaces the masked samples with the mean of the output.
6. It fits the zero-DM profile to every channel and subtracts the fit, and does the same with a 1 s running-median baseline.
7. It rescales the result to 8-bit values with mean 128 and standard deviation 6.

The rest of the pipeline therefore sees data with a flat bandpass (mean 128, standard deviation 6) and with the replaced samples at exactly 128.

The segments lie on one grid over the whole observation, so the mask of a sample does not depend on how the observation is split into chunks. Steps 6 and 7 are computed over one chunk, so the cleaned values can differ by a count when the same observation is split differently.

The other RFI options can be switched on together with MARS: `rfi` runs before it, on the host, and `zero_dm`, `zero_dm_with_outliers` and `oldrfi` run after it on the cleaned chunk. These combinations have not been tested.

## **Requirements**

* 8-bit input data with at least 512 frequency channels.
* TensorRT 10, from a build that matches the major version of CUDA: the headers `NvInfer.h` and `NvOnnxParser.h`, and the libraries `libnvinfer.so.10` and `libnvonnxparser.so.10` with the `libnvinfer_builder_resource` files that come with them. All are in NVIDIA's TensorRT download. With the pip packages (for example `tensorrt-cu13`) the libraries are in `site-packages/tensorrt_libs`, and the headers are in the `include` directory of the matching tag of [github.com/NVIDIA/TensorRT](https://github.com/NVIDIA/TensorRT).
* A directory that can be written, for the engine that is built on the first run (see "The model and the engine").
* GPU memory: one byte per sample of a time chunk, plus a part that does not depend on the chunk (about 1.7 GB for 4096 channels at 1.31 ms sampling). AstroAccelerate plans its time chunks around this, so the chunks get shorter. An observation does not have to fit in GPU memory.

## **Building**

MARS is built with the Makefile that comes with the repository:

    make MARS=1 TENSORRT_INC=<directory with the TensorRT headers> TENSORRT_LIB=<directory with the TensorRT libraries>

The other options of the Makefile are given as usual, for example `CUDA_INSTALL_PATH=/usr/local/cuda/` and `GENCODE_FLAGS="-gencode arch=compute_120,code=sm_120"`. The path of the TensorRT libraries is stored in the executable, so it does not have to be on `LD_LIBRARY_PATH`.

A TensorRT build for CUDA 13 needs CUDA 13. AstroAccelerate compiles with CUDA 13; the two clock rates in its device information are then reported as 0, because CUDA 13 no longer provides them.

Without `MARS=1` the build needs no TensorRT. The keyword `mars_chunked` then stops the program with the message "This build of AstroAccelerate has no MARS support".

The CMake and Meson builds have no switch for MARS yet. They build AstroAccelerate without it.

## **The model and the engine**

The MARS network and its trained weights are in `models/mars/mars.onnx` (0.6 MB). `models/mars/README.md` says where the file comes from.

TensorRT cannot run this file directly. It first has to be turned into an "engine", and an engine only works on one GPU model with one version of TensorRT. AstroAccelerate does this itself:

* **First run.** AstroAccelerate builds the engine for the GPU in use and saves it. This took 11 s on an RTX 5090.
* **Later runs.** The saved engine is loaded, which takes about 0.05 s. It is built again when the model file, the GPU model or the TensorRT version changes.

The engine is saved in `$XDG_CACHE_HOME/astro-accelerate/`, or in `~/.cache/astro-accelerate/` when that variable is not set. If the directory cannot be written, MARS still runs, but every run builds the engine again and the log says so.

The model file is looked for beside the executable, as `models/mars/mars.onnx`. That is where it is when AstroAccelerate is built in its source directory. If the executable is moved, give the file with `mars_model <path>`.

**Two builds of the engine are not the same.** TensorRT chooses between implementations of a layer by timing them, and the choice does not always come out the same. In 23 builds on one GPU we saw three different results (15, 5 and 3 builds). Between two of them, 3 to 6 of every 100,000 samples of the network's mask differ, and in our tests the result of the search did not change in any way that matters (see "How it was checked"). The reference implementation has the same property. With one saved engine, the results on a machine do not change from run to run. To get the same masks on several machines with the same GPU model and TensorRT version, copy the saved engine and give it to the others with `mars_engine <path>`.

On the first run the engine build leaves a little less GPU memory free (about 80 MB of 32 GB), so a long observation can be split into time chunks at a slightly different place than in later runs.

## **Input file keywords**

| Keyword | Argument | Meaning |
|---|---|---|
| `mars_chunked` | none | Switch MARS on. |
| `mars_model` | path | Optional. An ONNX model file to use in place of `models/mars/mars.onnx`. |
| `mars_engine` | path | Optional. A ready TensorRT engine to use as it is. Nothing is built or saved then. |
| `mars_output_fil` | path | Optional. Write the cleaned data as an 8-bit SIGPROC filterbank. |
| `mars_mask_fil` | path | Optional. Write the mask of replaced samples (0 kept, 1 replaced) as a filterbank. |
| `mars_nn_mask_fil` | path | Optional. Write the mask that the network predicted, before whole channels are flagged. |

For example:

    range    0    150  0.1  1 1
    sigma_cutoff    6
    analysis
    periodicity
    mars_chunked
    -mars_output_fil ~/cleaned.fil
    file ~/filterbank/observation.fil

Notes:

* A path may start with `~` and may contain environment variables. It may not contain spaces, and it must be shorter than 100 characters: a longer word overruns a buffer in the input-file reader of AstroAccelerate, which usually stops the program.
* The three output files are for checking what MARS did; the search does not need them. Each one holds the whole observation in host memory (one byte per sample) until de-dispersion has finished, and `mars_nn_mask_fil` also needs one more byte of GPU memory per sample of a chunk. Samples that the pipeline did not process keep their input value in the cleaned file and are 0 in the masks.
* AstroAccelerate ignores keywords that it does not know. A misspelt `mars_chunked` therefore runs without cleaning and without a message. Check the log for the lines below.
* The numerical settings of MARS (segment length, thresholds, output mean and standard deviation) are fixed to the values of the paper. They are fields of `aa_mars_options` in `include/aa_mars.hpp` and cannot be set from the input file.

## **What the log shows**

On the first run on a machine, while the engine is built:

    MARS: building the TensorRT engine for this GPU from '.../models/mars/mars.onnx'. This is done once and takes some seconds.
    MARS: engine built in 10.6 s and saved as '~/.cache/astro-accelerate/mars-952129ad351ddd39-trt10.15.1.29-NVIDIA_GeForce_RTX_5090-batch64.engine'.

At the start of every run:

    MARS RFI mitigation will run on each time chunk inside the pipeline.
    MARS (per chunk): 4096 channels x 76800 samples; segment 1536 samples (2.013266 s). TensorRT engine loaded from ~/.cache/astro-accelerate/mars-952129ad351ddd39-trt10.15.1.29-NVIDIA_GeForce_RTX_5090-batch64.engine; 4336 MB of GPU memory held back for the chunk masks.

For every time chunk:

    MARS: chunk 1, samples 0 to 76736: 13.64% replaced, 0.255 s.

When de-dispersion has finished:

    MARS (per chunk): 1 chunk(s), samples 0 to 76736 cleaned; 13.64% of samples replaced; 4193 channel-segments flagged by mask occupancy; 0.302 s in total (333 x real time).

(These lines are from a 101 s observation with 4096 channels on a 32 GB GPU; the paths are shortened.) The summary of times at the end of the run has a group "MARS" with the time of each step. On the first run the total includes the time to build the engine.

**Look at the share of samples replaced.** If it is very high, little of the observation is left for the search (see the next section).

## **Limits and known problems**

* **Clipped data.** In one test observation that was clipped at zero (more than half of all samples were exactly 0) MARS replaced 98% of the data, and most of the pulsar's signal was lost. The reference implementation does the same on these data. Do not use MARS on such data.
* 8-bit input only, and at least 512 channels.
* One observation at a time per process.
* Two builds of the engine do not give exactly the same masks (see "The model and the engine").
* At the end of the observation, the samples after the last whole block of 512 (at most 511) are replaced with the output mean.
* MARS is available from the standalone program and from C++ (`include/aa_mars.hpp`). The Python interface has no call for it.

## **Cost**

The first run on a machine builds the engine, which took 11 s on an RTX 5090. After that, measured on the same GPU with 4096 channels at 1.31 ms sampling, including loading the engine:

| Length of the observation | Time of the MARS step |
|---|---|
| 101 s | 0.30 s |
| 268 s | 0.69 s |
| 839 s | 2.0 s |
| 1275 s | 3.2 s |

That is 330 to 410 times faster than real time. About three quarters of the step is the network.

## **How it was checked**

The port was compared with the reference implementation (commit `7aff60a`, paper configuration, TensorRT FP16) on four 8-bit observations with 4096 channels and 1.31 ms sampling, run through the standalone program. The reference runs out of GPU memory on two of them, so those two were compared on their first 268 s.

* **With an engine that AstroAccelerate built from the shipped model.**
  * Masks: identical on the two whole observations. On the two excerpts 293 and 5 samples of the network mask differ, out of 838 million, and 16 and 1 samples of the final mask.
  * Cleaned data: between 0.01% and 0.5% of the samples differ from the reference. On three observations every difference is one count. On the fourth (the clipped observation described under the limits above) 0.001% of the samples differ by more.
  * These are exactly the numbers obtained when AstroAccelerate is given the reference's own engine file: the two engines gave the same output, byte for byte, on all four inputs.
* **With another engine built the same way.** A second build differed from the reference in 0.003% to 0.005% of the samples of the network mask, and in up to 0.003% of the final mask, on the same four inputs. Two builds of the reference's own engine differ by as much (next point).
* **Between two builds of the engine,** on the four whole observations (two builds by the reference's exporter) and, for the third result we saw, on the shortest one. The network mask differed in 0.003% to 0.006% of the samples, the final mask in 0.0002% to 0.005%, and the cleaned data in 0.03% to 0.3%, most of them by one count. In the search, the strength of the pulsar changed by 0.3% at most and its place among the candidates by 4 at most.
* **Splitting into chunks.** When an observation is forced into 2 to 24 chunks the masks stay identical, and 6% to 16% of the cleaned samples differ from the reference, nearly all of them by one count (19 counts at most).
* **Memory checker.** `compute-sanitizer` reports nothing in the MARS kernels.

Not tested: other bit depths, channel counts and sampling times; a channel count that is not a multiple of 512; an observation whose length is not a multiple of 512 samples; other GPUs, and versions of CUDA and TensorRT other than 13.0 and 10.15; a model file other than the shipped one; MARS together with the other RFI options; and calling it from a program other than the standalone one. There is no unit test for MARS.

## **Reference**

MARS is under the MIT licence; the licence text is in `models/mars/LICENSE`.

If you use MARS, please cite the MARS paper, *MARS: A Lightweight Morphology-Aware RFI Segmentation Network for Mask-Guided Mitigation in Radio Astronomy* ([arXiv:2608.05546](https://arxiv.org/abs/2608.05546)), and the reference software as its repository asks ([github.com/Haalandspring/MARS](https://github.com/Haalandspring/MARS)).
