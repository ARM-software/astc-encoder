// SPDX-License-Identifier: Apache-2.0
// ----------------------------------------------------------------------------
// Copyright 2011-2026 Arm Limited
//
// Licensed under the Apache License, Version 2.0 (the "License"); you may not
// use this file except in compliance with the License. You may obtain a copy
// of the License at:
//
//     http://www.apache.org/licenses/LICENSE-2.0
//
// Unless required by applicable law or agreed to in writing, software
// distributed under the License is distributed on an "AS IS" BASIS, WITHOUT
// WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied. See the
// License for the specific language governing permissions and limitations
// under the License.
// ----------------------------------------------------------------------------

/**
 * @brief Functions and data declarations.
 */

#if !defined(ASTCENCCLI_INTERNAL_INCLUDED)
#define ASTCENCCLI_INTERNAL_INCLUDED

#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <vector>

#include "astcenc.h"
#include "astcenc_mathlib.h"

/**
 * @brief Mark a variable as unused.
 */
#define ASTCENC_UNUSED(x) ((void)x)

/**
 * @brief The payload stored in a compressed ASTC image.
 */
struct astc_compressed_image
{
	/** @brief The block width in texels. */
	unsigned int block_x { 0 };

	/** @brief The block height in texels. */
	unsigned int block_y { 0 };

	/** @brief The block depth in texels. */
	unsigned int block_z { 0 };

	/** @brief The image width in texels. */
	size_t dim_x { 0 };

	/** @brief The image height in texels. */
	size_t dim_y { 0 };

	/** @brief The image depth in texels. */
	size_t dim_z { 0 };

	/** @brief The binary data payload. */
	std::vector<uint8_t> data;
};

/**
 * @brief Config options that have been read from command line.
 */
struct cli_config_options
{
	/** @brief The number of threads to use for processing. */
	unsigned int thread_count;

	/** @brief The number of image slices to load for a 3D image. */
	unsigned int array_size;

	/** @brief @c true if running in silent mode with minimal output. */
	bool silentmode;

	/** @brief @c true if the images should be y-flipped. */
	bool y_flip;

#if defined(ASTCENC_DIAGNOSTICS)
	/** @brief @c true if diagnostic images should be stored. */
	bool diagnostic_images;
#endif

	/** @brief @c true if HDR exposures are selected from the original image. */
	bool is_hdr_fstop_auto;

	/** @brief The low exposure fstop for error computation. */
	int low_fstop;

	/** @brief The high exposure fstop for error computation. */
	int high_fstop;

	/** @brief The  pre-encode swizzle. */
	astcenc_swizzle swz_encode;

	/** @brief The  post-decode swizzle. */
	astcenc_swizzle swz_decode;

	/** @brief The crop origin in input image texels. */
	size_t crop_origin[3];

	/** @brief The crop size in texels, or zero to use the remaining extent. */
	size_t crop_size[3];

	/** @brief The number of crop origin dimensions specified, or zero if omitted. */
	unsigned int crop_origin_dims;

	/** @brief The number of crop size dimensions specified, or zero if omitted. */
	unsigned int crop_size_dims;

	/** @brief Whether any crop option was specified. */
	bool is_crop_requested;
};

/**
 * @brief Print a string to stderr.
 *
 * @param format   The string to print.
 */
static inline void print_error(
	const char* format
) {
	fprintf(stderr, "%s", format);
}

/**
 * @brief Print a formatted string to stderr.
 *
 * @tparam _Args    The types of the format arguments.
 *
 * @param  format   The printf-style format string.
 * @param  args     The values to format.
 */
template<typename ... _Args>
static inline void print_error(
	const char* format,
	_Args...args
) {
	fprintf(stderr, format, args...);
}

/**
 * @brief A custom deleter so we can use RAII to manage astcenc_image structs.
 */
struct astcenc_image_deleter
{
	void operator()(astcenc_image* img) const;
};

/**
 * @brief A smart pointer wrapper around an astcenc_image.
 */
using astcenc_image_ptr = std::unique_ptr<astcenc_image, astcenc_image_deleter>;

/**
 * @brief Load uncompressed image.
 *
 * @param      filename          The file path on disk.
 * @param      y_flip            Should this image be Y flipped?
 * @param[out] is_hdr            Is the loaded image HDR?
 * @param[out] component_count   The number of components in the loaded image.
 *
 * @return The loaded image, or @c nullptr on error.
 */
astcenc_image_ptr load_ncimage(
	const char* filename,
	bool y_flip,
	bool& is_hdr,
	unsigned int& component_count);

/**
 * @brief Load uncompressed PNG image.
 *
 * @param      filename          The file path on disk.
 * @param      y_flip            Should this image be Y flipped?
 * @param[out] is_hdr            Is the loaded image HDR?
 * @param[out] component_count   The number of components in the loaded image.
 *
 * @return The loaded image, or @c nullptr on error.
 */
astcenc_image_ptr load_png_with_wuffs(
	const char* filename,
	bool y_flip,
	bool& is_hdr,
	unsigned int& component_count);

/**
 * @brief Save an uncompressed image.
 *
 * @param img        The source data for the image.
 * @param filename   The name of the file to save.
 * @param y_flip     Should the image be vertically flipped?
 *
 * @return @c true on error, @c false on success.
 */
bool store_ncimage(
	const astcenc_image* img,
	const char* filename,
	int y_flip);

/**
 * @brief Check if the output file type requires a specific bitness.
 *
 * @param filename   The file name, containing the extension to check.
 *
 * @return Valid values are:
 *     * -1 - error - unknown file type.
 *     *  0 - no enforced bitness.
 *     *  8 - enforced 8-bit UNORM.
 *     * 16 - enforced 16-bit FP16.
 */
int get_output_filename_enforced_bitness(
	const char* filename);

/**
 * @brief Allocate a new image in a canonical format.
 *
 * Allocated images are returned in a RAII-managed smart pointer.
 *
 * @param bitness   The number of bits per component (8, 16, or 32).
 * @param dim_x     The width of the image, in texels.
 * @param dim_y     The height of the image, in texels.
 * @param dim_z     The depth of the image, in texels.
 *
 * @return The allocated image, or @c nullptr if the image memory size overflows.
 */
astcenc_image_ptr alloc_image(
	unsigned int bitness,
	size_t dim_x,
	size_t dim_y,
	size_t dim_z);

/**
 * @brief Determine the number of active components in an image.
 *
 * @param img   The image to analyze.
 *
 * @return The number of active components in the image.
 */
unsigned int determine_image_components(
	const astcenc_image* img);

/**
 * @brief Load a compressed .astc image.
 *
 * @param      filename   The file to load.
 * @param[out] img        The image to populate with loaded data.
 *
 * @return @c true on error, @c false on success.
 */
bool load_cimage(
	const char* filename,
	astc_compressed_image& img);

/**
 * @brief Store a compressed .astc image.
 *
 * @param img        The image to store.
 * @param filename   The file to save.
 *
 * @return @c true on error, @c false on success.
 */
bool store_cimage(
	const astc_compressed_image& img,
	const char* filename);

#if defined(ASTCENC_RDO_SIZE)
/**
 * @brief Report the ASTC payload size before and after level 9 raw DEFLATE compression.
 *
 * @param img   The compressed image to measure.
 *
 * @return @c true on error, @c false on success.
 */
bool print_compression_metrics(
	const astc_compressed_image& img);
#endif

/**
 * @brief Load a compressed .ktx image.
 *
 * @param      filename   The file to load.
 * @param[out] is_srgb    Is this an sRGB encoded file?
 * @param[out] img        The image to populate with loaded data.
 *
 * @return @c true on error, @c false on success.
 */
bool load_ktx_compressed_image(
	const char* filename,
	bool& is_srgb,
	astc_compressed_image& img) ;

/**
 * @brief Store a compressed .ktx image.
 *
 * @param img        The image to store.
 * @param filename   The file to store.
 * @param is_srgb    Is this an sRGB encoded file?
 *
 * @return @c true on error, @c false on success.
 */
bool store_ktx_compressed_image(
	const astc_compressed_image& img,
	const char* filename,
	bool is_srgb);

/**
 * @brief Create an image from a 2D float data array.
 *
 * @param data     The raw input data.
 * @param dim_x    The width of the image, in texels.
 * @param dim_y    The height of the image, in texels.
 * @param y_flip   Should this image be vertically flipped?
 *
 * @return The populated image, or @c nullptr if the image memory size overflows.
 */
astcenc_image_ptr astc_img_from_floatx4_array(
	const float* data,
	size_t dim_x,
	size_t dim_y,
	bool y_flip);

/**
 * @brief Create an image from a 2D byte data array.
 *
 * @param data     The raw input data.
 * @param dim_x    The width of the image, in texels.
 * @param dim_y    The height of the image, in texels.
 * @param y_flip   Should this image be vertically flipped?
 *
 * @return The populated image, or @c nullptr if the image memory size overflows.
 */
astcenc_image_ptr astc_img_from_unorm8x4_array(
	const uint8_t* data,
	size_t dim_x,
	size_t dim_y,
	bool y_flip);

/**
 * @brief Create a flattened RGBA FLOAT32 data array for a single slice from an image structure.
 *
 * @param img       The input image.
 * @param y_flip    Should the data in the array be Y flipped?
 * @param z_index   The slice index to convert.
 *
 * @return The data array.
 */
std::vector<float> floatx4_array_from_astc_img(
	const astcenc_image* img,
	bool y_flip,
	size_t z_index);

/* ============================================================================
  Functions for printing build info and help messages
============================================================================ */

/**
 * @brief Print the tool copyright and version header to stdout.
 */
void astcenc_print_header();

/**
 * @brief Print the tool copyright, version, and short-form help to stdout.
 */
void astcenc_print_shorthelp();

/**
 * @brief Print the tool copyright, version, and long-form help to stdout.
 */
void astcenc_print_longhelp();

/**
 * @brief Select an HDR exposure using the original image's geometric mean luminance.
 *
 * @param img   The FP16 or FP32 original image, including any crop view.
 *
 * @return The nearest whole fstop mapping the geometric mean to 18% grey, clamped to [-10, 10],
 *         or zero for black images.
 */
int compute_hdr_exposure(
	const astcenc_image* img);

/**
 * @brief Tone map a nonnegative HDR color component for exposure previews and metrics.
 *
 * @param val     The nonnegative color value to tone map.
 * @param fstop   The exposure fstop, in range [-12, 12].
 *
 * @return The mapped color value in [0.0f, 255.0f] range.
 */
float tone_map_hdr(
	float val,
	int fstop);

/** @brief Error metrics computed for a pair of images. */
struct image_error_metrics
{
	/** @brief RGB PSNR in dB. */
	double psnr_rgb;

	/** @brief RGBA PSNR in dB. */
	double psnr_rgba;

	/** @brief Alpha-weighted PSNR in dB. */
	double psnr_alpha_weighted;

	/** @brief RGB RMSE in 8-bit unorm units for LDR or linear units for HDR. */
	double rmse_rgb;

	/** @brief RGBA RMSE in the same units as @c rmse_rgb. */
	double rmse_rgba;

	/** @brief Peak RGB component in the source image. */
	double rgb_peak;

	/** @brief HDR RGB PSNR normalized to the source peak. */
	double psnr_normalized;

	/** @brief HDR multiexposure RGB PSNR in dB. */
	double mpsnr;

	/** @brief HDR log-space RGB RMSE. */
	double log_rmse;

	/** @brief RGB SSIM for LDR or multiexposure RGB SSIM for HDR. */
	double ssim_rgb;

	/** @brief RGBA SSIM, or RGB SSIM when alpha is opaque. */
	double ssim_rgba;

	/** @brief Mean normal map angular error in degrees. */
	double mean_angular_error;

	/** @brief Worst normal map angular error in degrees. */
	double worst_angular_error;

	/** @brief The low HDR exposure fstop. */
	int fstop_lo;

	/** @brief The high HDR exposure fstop. */
	int fstop_hi;

	/** @brief Whether HDR metrics were computed. */
	bool is_hdr;

	/** @brief Whether normal map metrics were computed. */
	bool is_normal_map;

	/** @brief Whether every decoded texel has alpha equal to 1. */
	bool is_opaque;
};

/**
 * @brief Compute error metrics comparing two images.
 *
 * @param is_hdr             @c true if HDR metrics should be computed.
 * @param is_normal_map      @c true if normal map metrics should be computed.
 * @param input_components   The number of input color components.
 * @param img1               The original image.
 * @param img2               The compressed image.
 * @param fstop_lo           The low exposure fstop (HDR only).
 * @param fstop_hi           The high exposure fstop (HDR only).
 * @return The computed metrics for the intersection of the images.
 */
image_error_metrics compute_error_metrics(
	bool is_hdr,
	bool is_normal_map,
	int input_components,
	const astcenc_image* img1,
	const astcenc_image* img2,
	int fstop_lo,
	int fstop_hi);

/**
 * @brief Print the CLI image comparison report.
 *
 * @param metrics   The computed metrics.
 * @param img1      The original image.
 * @param img2      The compressed image.
 */
void print_error_metrics(
	const image_error_metrics& metrics,
	const astcenc_image& img1,
	const astcenc_image& img2);

/**
 * @brief Get the current time.
 *
 * @return The current time in seconds since arbitrary epoch.
 */
double get_time();

/**
 * @brief Get the number of logical CPUs.
 *
 * @return The number of online or onlineable logical CPUs in the system.
 */
int get_cpu_count();

/**
 * @brief Launch N worker threads and wait for them to complete.
 *
 * All threads run the same thread function, and have the same thread payload, but are given a
 * unique thread ID (0 .. N-1) as a parameter to the run function to allow thread-specific behavior.
 *
 * @param operation      The name of the operation for this async task.
 * @param thread_count   The number of threads to spawn.
 * @param func           The function to execute. Must have the signature:
 *                       void (int thread_count, int thread_id, void* payload)
 * @param payload        Pointer to an opaque thread payload object.
 */
void launch_threads(
	const char* operation,
	int thread_count,
	void (*func)(int, int, void*),
	void *payload);

/**
 * @brief Set the current thread name to a string value.
 *
 * For portability strings should be no longer than 16 characters.
 *
 * @param name   The thread name.
 */
void set_thread_name(
	const char* name);

/**
 * @brief The main entry point.
 *
 * @param argc   The number of arguments.
 * @param argv   The vector of arguments.
 *
 * @return 0 on success, 1 on error, or 2 if the output contains decode error colors.
 */
int astcenc_main(
	int argc,
	char **argv);

#endif
