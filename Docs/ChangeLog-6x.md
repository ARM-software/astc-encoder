# 6.x series change log

This page summarizes the major functional and performance changes in each
release of the 6.x series.

All performance data on this page is measured on an Intel Xeon w7-3465X clocked
at 3.9 GHz, running `astcenc` using AVX2 and 12 threads.

<!-- ---------------------------------------------------------------------- -->
## 6.0.0

**Status:** In development.

The 6.0.0 release is a major release, with multiple new features, new SIMD ISA
support, as well as significant performance and memory optimizations. The
change list below only documents the main optimizations.

Thank you to Epic Games for the contribution of the LZ RDO implementation, and
to AMD for the contribution of the AVX-512 backend.

This release includes changes to the public interface in the `astcenc.h`
header. We always recommend rebuilding your client-side code using the
header from the same release to avoid compatibility issues.

* **Major API and feature updates:**
  * **API Change:** Added support for rate-distortion optimization for LDR
    images to reduce the size of bundled ASTC texture assets. Enable it by
    setting the config flag `ASTCENC_FLG_USE_LZ_RDO` and setting the
    appropriate `lz_rdo_lambda` value (0 = no RDO, 10 = light RDO, 20 =
    moderate RDO, etc.). Enabled by the CLI by passing the `-rdo-lambda`
    command line option.
  * **API Change:** Added a row stride to `astcenc_image` for compression input
    and decompression output. A zero stride indicates tightly packed rows.
  * **API Change:** Changed to `size_t` for image dimensions, context thread
    counts, and thread indices in the library API.
  * **API Change:** Changed decompression so that images containing invalid
    encodings for the current profile, now returns an identifiable
    `ASTCENC_ERR_BAD_BLOCK` return code. The image will still be decompressed,
    using the specified block error color for the ASTC profile in use. The
    command line tool will write the image, emit a warning, and exit with code
    2 for these failures. Functional errors continue to use exit code 1.
  * **API Change:** Changed `ASTCENC_PRE_FAST` preset to map to numeric quality
    20 (previously 10). Updated settings increase search effort to improve
    image quality, but still retain a substantial speed advantage over
    `ASTCENC_PRE_MEDIUM`.
  * **API Change:** Changed `ASTCENC_PRE_THOROUGH` preset to map to numeric
    quality 95 (previously 98).
  * **API Change:** Changed `ASTCENC_PRE_VERYTHOROUGH` preset to map to
    numeric quality 98 (previously 99). Updated settings reduce search effort
    to provide a more even increase in compression time between quality 95 and
    100.
  * **Feature:** Added an AVX-512 SIMD backend to the library, with a
    corresponding command line tool variant operating on 512-bit vectors.
  * **Feature:** Added 128-bit and 256-bit SVE2 backends requiring the BitPerm
    extension.
  * **Build Change:** Changed AVX2 builds to also require BMI and BMI2.
  * **Build Change:** Removed the SSE2 backend. The minimum x86-64 SIMD target
    is now SSE4.1 with POPCNT; use the None backend for older CPUs.
  * **Build Change:** Changed NEON builds to also require the Arm DotProduct
     extension. Set `-DASTCENC_NEON_DOTPROD=OFF` to build for older Arm64 CPUs.
  * **Build Change:** Changed to require C++20 to build the codec, replacing
    local library functions with new standard library operations where possible.
  * **Build Change:** Changed to require Clang 18 or newer, GCC 13 or newer, or
    Visual Studio 2022 or newer. Require CMake 3.21 or newer.
* **Codec library updates:**
  * **Bug fix:** Disabled dual-plane encoding at a zero correlation cutoff.
  * **Bug fix:** Preserved HDR endpoint mode bits when quantization rounds down
    across a mode bit boundary.
  * **Bug fix:** Changed to wait for outstanding tasks to finish before
    releasing shared buffers when compression is cancelled.
  * **Bug fix:** Removed a data race when reporting compression progress.
  * **Bug fix:** Removed incorrectly shared data that could cause concurrently
    initializing contexts to use an incorrect configuration.
  * **Bug fix:** Preserved the error threshold inherited by child contexts,
    avoiding a second conversion from dB.
  * **Image quality:** Reduced visible HDR artifacts with perceptual mode
    enabled by weighting logarithmic channel errors according to the geometric
    mean of channel brightness.
  * **Image quality:** Reduced XY normal map quality drops that could occur due
    to Z component clipping during reconstruction.
  * **Image quality:** Added an exact-match LDR luminance block encoding trial
    for 4x4, 5x4, 5x5, and 6x5 blocks.
  * **Optimization:** Restructured weight decimation filtering to use packed
    8-bit integer table lookups and dot products.
  * **Optimization:** Restructured `decimation_info` and `partition_info` to
    reduce the memory size of the structures.
  * **Optimization:** Restructured `block_size_descriptor` to only allocate the
    number of `decimation_info` and `partition_info` structures needed by the
    current codec configuration.
  * **Optimization:** Restructured partition candidate selection by processing
    multiple candidates in parallel on wider vector hardware, one candidate for
    every 128 bits in the available SIMD vectors. This significantly improves
    performance on 256-bit and 512-bit vector hardware.
  * **Optimization:** Specialized partition candidate selection for
    luminance-only blocks, whose color values lie on a line through the origin.
  * **Optimization:** Specialized many data paths for luminance+alpha data,
    which is commonly used for normal maps.
  * **Optimization:** Used analytical calculations of weight change error deltas
    in `realign_weights_decimated()` and `realign_weights_undecimated()`.
    Compute simpler linear and quadratic error coefficients, then use them to
    compute the up and down candidate color deltas.
  * **Optimization:** Precomputed an infilled weight set for the realign loop
    in `realign_weights_decimated()`, rebuilding set entries if a decimated
    weight changes, rather than always recomputing the infilled value every
    loop iteration.
  * **Optimization:** Reused RGB partition metrics computed during ideal weight
    generation when selecting endpoint formats, avoiding a duplicate texel
    scan.
  * **Optimization:** Skipped RGB+lumashift endpoint error calculations for LDR
    blocks, as this encoding is only available for HDR.
  * **Optimization:** Interpolated deltas in `lerp_color_int()` and its unrolled
    specialization, saving one multiply.
  * **Optimization:** Copied non-decimated weight grids when unpacking symbolic
    blocks, avoiding redundant interpolation.
  * **Optimization:** Used native dot products and simplify mask reduction in
    NEON. Use immediate shifts and native absolute value in NEON and four-lane
    SVE.
  * **Optimization:** Used SoA-style SIMD batches for k-means cluster
    assignment.
  * **Optimization:** Stopped constructing three- and four-partition
    endpoint-format combinations that exceed the allowed endpoint integer
    limit.
  * **Optimization:** Stopped multi-partition endpoint-format searches when
    quantization level would make a high-precision combinations unreachable.
  * **Optimization:** Specialized ISE decoding at compile time into functions
    for each quantization level to improve RDO performance.
  * **Optimization:** Optimized the implementation of `unorm16_to_sf16()` to
    improve RDO performance.
  * **Optimization:** Used NEON combined shift-and-insert for byte packing in
    `interleave_rgba8()`.
  * **Optimization:** Used SVE narrowing stores in the 4-wide implementation of
    `pack_and_store_low_bytes()`.
* **Command line tool updates:**
  * **CLI Change:** Changed to allow writing to an LDR output file format, such
    as PNG, when compressing an HDR image in test mode. The tool will output
    multiple files, one for each active integer f-stop exposure level.
  * **Feature:** Added test mode reporting for SSIM for LDR images and
    exposure-averaged mSSIM for HDR images. HDR exposures follow the `-mpsnr`
    range.
  * **Feature:** Added test mode reporting of DEFLATE compression when using
    RDO. This requires building the CLI with zlib support, which is not enabled
    in our release binaries.
  * **Change:** Changed test mode to automatically center HDR image quality
    metric exposures on the original image's geometric mean luminance, covering
    two stops on either side. An explicit `-mpsnr` range overrides automatic
    exposure selection.
  * **Feature:** Added crop region support for compression. Crop regions are
    extracted in the image coordinate space before flipping or preprocessing.
* **Build system updates:**
  * **Bug fix:** Restored Clang compression performance by disabling unintended
    floating-point trapping, retaining precise arithmetic and the configured
    FMA contraction policy.

- - -

_Copyright © 2026, Arm Limited and contributors._
