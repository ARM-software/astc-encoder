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
 * @brief Functions for codec library front-end.
 */

#include "astcenc.h"
#include "astcenccli_internal.h"

#if defined(_WIN32)
	#include <io.h>
	#define isatty _isatty
#else
	#include <unistd.h>
#endif
#include <atomic>
#include <cassert>
#include <charconv>
#include <cerrno>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <limits>
#include <string>
#include <vector>
#include <memory>
#include <utility>

/* ============================================================================
	Data structure definitions
============================================================================ */

typedef unsigned int astcenc_operation;

struct mode_entry
{
	const char* opt;
	astcenc_operation operation;
	astcenc_profile decode_mode;
};

/* ============================================================================
	Constants and literals
============================================================================ */

/** @brief Stage bit indicating we need to load a compressed image. */
static const unsigned int ASTCENC_STAGE_LD_COMP    = 1 << 0;

/** @brief Stage bit indicating we need to store a compressed image. */
static const unsigned int ASTCENC_STAGE_ST_COMP    = 1 << 1;

/** @brief Stage bit indicating we need to load an uncompressed image. */
static const unsigned int ASTCENC_STAGE_LD_NCOMP   = 1 << 2;

/** @brief Stage bit indicating we need to store an uncompressed image. */
static const unsigned int ASTCENC_STAGE_ST_NCOMP   = 1 << 3;

/** @brief Stage bit indicating we need compress an image. */
static const unsigned int ASTCENC_STAGE_COMPRESS   = 1 << 4;

/** @brief Stage bit indicating we need to decompress an image. */
static const unsigned int ASTCENC_STAGE_DECOMPRESS = 1 << 5;

/** @brief Stage bit indicating we need to compare an image with the original input. */
static const unsigned int ASTCENC_STAGE_COMPARE    = 1 << 6;

/** @brief Operation indicating an unknown request (should never happen). */
static const astcenc_operation ASTCENC_OP_UNKNOWN  = 0;

/** @brief Operation indicating the user wants to print long-form help text and version info. */
static const astcenc_operation ASTCENC_OP_HELP     = 1 << 7;

/** @brief Operation indicating the user wants to print short-form help text and version info. */
static const astcenc_operation ASTCENC_OP_VERSION  = 1 << 8;

/** @brief Operation indicating the user wants to compress and store an image. */
static const astcenc_operation ASTCENC_OP_COMPRESS =
                               ASTCENC_STAGE_LD_NCOMP |
                               ASTCENC_STAGE_COMPRESS |
                               ASTCENC_STAGE_ST_COMP;

/** @brief Operation indicating the user wants to decompress and store an image. */
static const astcenc_operation ASTCENC_OP_DECOMPRESS =
                               ASTCENC_STAGE_LD_COMP |
                               ASTCENC_STAGE_DECOMPRESS |
                               ASTCENC_STAGE_ST_NCOMP;

/** @brief Operation indicating the user wants to test a compression setting on an image. */
static const astcenc_operation ASTCENC_OP_TEST =
                               ASTCENC_STAGE_LD_NCOMP |
                               ASTCENC_STAGE_COMPRESS |
                               ASTCENC_STAGE_DECOMPRESS |
                               ASTCENC_STAGE_COMPARE |
                               ASTCENC_STAGE_ST_NCOMP;

/**
 * @brief Image preprocessing tasks prior to encoding.
 */
enum astcenc_preprocess
{
	/** @brief No image preprocessing. */
	ASTCENC_PP_NONE = 0,
	/** @brief Normal vector unit-length normalization. */
	ASTCENC_PP_NORMALIZE,
	/** @brief Color data alpha premultiplication. */
	ASTCENC_PP_PREMULTIPLY
};

/** @brief Decode table for command line operation modes. */
static const mode_entry modes[] {
	{"-cl",      ASTCENC_OP_COMPRESS,   ASTCENC_PRF_LDR},
	{"-dl",      ASTCENC_OP_DECOMPRESS, ASTCENC_PRF_LDR},
	{"-tl",      ASTCENC_OP_TEST,       ASTCENC_PRF_LDR},
	{"-cs",      ASTCENC_OP_COMPRESS,   ASTCENC_PRF_LDR_SRGB},
	{"-ds",      ASTCENC_OP_DECOMPRESS, ASTCENC_PRF_LDR_SRGB},
	{"-ts",      ASTCENC_OP_TEST,       ASTCENC_PRF_LDR_SRGB},
	{"-ch",      ASTCENC_OP_COMPRESS,   ASTCENC_PRF_HDR_RGB_LDR_A},
	{"-dh",      ASTCENC_OP_DECOMPRESS, ASTCENC_PRF_HDR_RGB_LDR_A},
	{"-th",      ASTCENC_OP_TEST,       ASTCENC_PRF_HDR_RGB_LDR_A},
	{"-cH",      ASTCENC_OP_COMPRESS,   ASTCENC_PRF_HDR},
	{"-dH",      ASTCENC_OP_DECOMPRESS, ASTCENC_PRF_HDR},
	{"-tH",      ASTCENC_OP_TEST,       ASTCENC_PRF_HDR},
	{"-h",       ASTCENC_OP_HELP,       ASTCENC_PRF_HDR},
	{"-help",    ASTCENC_OP_HELP,       ASTCENC_PRF_HDR},
	{"-v",       ASTCENC_OP_VERSION,    ASTCENC_PRF_HDR},
	{"-version", ASTCENC_OP_VERSION,    ASTCENC_PRF_HDR}
};

/**
 * @brief Compression workload definition for worker threads.
 */
struct compression_workload
{
	astcenc_context* context;
	astcenc_image* image;
	astcenc_swizzle swizzle;
	uint8_t* data_out;
	size_t data_len;
	astcenc_error error;
};

/**
 * @brief Decompression workload definition for worker threads.
 */
struct decompression_workload
{
	astcenc_context* context;
	uint8_t* data;
	size_t data_len;
	astcenc_image* image_out;
	astcenc_swizzle swizzle;

	/** @brief An error reported by any worker, or success if no worker failed. */
	std::atomic<astcenc_error> error;
};

/**
 * @brief A custom deleter so we can use RAII to manage codec contexts.
 */
struct astcenc_context_deleter
{
	void operator()(astcenc_context* context) const
	{
		astcenc_context_free(context);
	}
};

/**
 * @brief A smart pointer wrapper around an astcenc_context.
 */
using astcenc_context_ptr = std::unique_ptr<astcenc_context, astcenc_context_deleter>;

/**
 * @brief Callback emitting a progress bar.
 *
 * @param value   The compression progress percentage, from 0 to 100.
 */
extern "C" void progress_emitter(
	float value
) {
	const unsigned int bar_size = 25;
	unsigned int parts = static_cast<int>(value / 4.0f);

	char buffer[bar_size + 3];
	buffer[0] = '[';

	for (unsigned int i = 0; i < parts; i++)
	{
		buffer[i + 1] = '=';
	}

	for (unsigned int i = parts; i < bar_size; i++)
	{
		buffer[i + 1] = ' ';
	}

	buffer[bar_size + 1] = ']';
	buffer[bar_size + 2] = '\0';

	printf("    Progress: %s %03.1f%%\r", buffer, static_cast<double>(value));
	fflush(stdout);
}

/**
 * @brief Advance past an option and validate its argument count.
 *
 * @param         option           The command line option being parsed.
 * @param         argc             The command line argument count.
 * @param         argument_count   The number of arguments required by the option.
 * @param[in,out] argidx           The current command line argument index.
 *
 * @return @c true if arguments are missing, @c false on success.
 */
static bool advance_option(
	const char* option,
	int argc,
	int argument_count,
	int& argidx
) {
	argidx += argument_count + 1;
	if (argidx > argc)
	{
		const char* suffix = argument_count == 1 ? "" : "s";
		print_error("ERROR: %s switch requires %d argument%s\n",
		            option, argument_count, suffix);
		return true;
	}

	return false;
}

/**
 * @brief Parse an unsigned integer command line argument.
 *
 * @param      option   The command line option being parsed.
 * @param      value    The command line argument to parse.
 * @param[out] result   The parsed unsigned integer.
 *
 * @return @c true if the value is invalid, @c false on success.
 */
static bool parse_unsigned(
	const char* option,
	const char* value,
	unsigned int& result
) {
	// Ignore any spaces at the start of the string
	const char* parse_start = value;
	while (std::isspace(static_cast<unsigned char>(*parse_start)))
	{
		parse_start++;
	}

	errno = 0;
	char* endptr;
	unsigned long parsed = strtoul(value, &endptr, 10);
	bool invalid = \
	    (parse_start[0] == '-') ||                              // Value negative
	    (errno == ERANGE) ||                                    // Value exceeds range of strtoul
	    (parsed > std::numeric_limits<unsigned int>::max()) ||  // Value exceeds range of uint
	    (endptr == parse_start) ||                              // Value empty string
	    (endptr[0] != '\0');                                    // Value ends with non-numeric values

	if (invalid)
	{
		print_error("ERROR: Value for %s switch must be positive integer\n", option);
		return true;
	}

	result = static_cast<unsigned int>(parsed);
	return false;
}

/**
 * @brief Parse a two- or three-dimensional crop argument.
 *
 * @param      option       The command line option being parsed.
 * @param      value        The command line argument to parse.
 * @param[out] result       The parsed coordinates or sizes.
 * @param[out] dimensions   The number of dimensions specified.
 *
 * @return @c true if the value is invalid, @c false on success.
 */
static bool parse_crop(
	const char* option,
	const char* value,
	size_t result[3],
	unsigned int& dimensions
) {
	const char* end = value + strlen(value);
	dimensions = 0;
	while (dimensions < 3)
	{
		auto parsed = std::from_chars(value, end, result[dimensions]);
		if (parsed.ec != std::errc())
		{
			break;
		}

		dimensions++;
		if (parsed.ptr == end)
		{
			if (dimensions >= 2)
			{
				return false;
			}
			break;
		}

		if (*parsed.ptr != 'x')
		{
			break;
		}
		value = parsed.ptr + 1;
	}

	print_error("ERROR: Value for %s switch must have form XxY or XxYxZ\n", option);
	return true;
}

/**
 * @brief Parse a signed integer command line argument.
 *
 * @param      option   The command line option being parsed.
 * @param      value    The command line argument to parse.
 * @param[out] result   The parsed signed integer.
 *
 * @return @c true if the value is invalid, @c false on success.
 */
static bool parse_signed(
	const char* option,
	const char* value,
	int& result
) {
	// Ignore any spaces at the start of the string
	const char* parse_start = value;
	while (std::isspace(static_cast<unsigned char>(*parse_start)))
	{
		parse_start++;
	}

	errno = 0;
	char* endptr;
	long parsed = strtol(value, &endptr, 10);
	bool invalid = \
	    (errno == ERANGE) ||                           // Value exceeds range of strtol
	    (parsed < std::numeric_limits<int>::min()) ||  // Value exceeds low range of int
	    (parsed > std::numeric_limits<int>::max()) ||  // Value exceeds high range of int
	    (endptr == parse_start) ||                     // Value empty string
	    (endptr[0] != '\0');                           // Value ends with non-numeric

	if (invalid)
	{
		print_error("ERROR: Value for %s switch must be integer\n", option);
		return true;
	}

	result = static_cast<int>(parsed);
	return false;
}

/**
 * @brief Parse a floating-point command line option.
 *
 * Note that precision underflow is not an error, and will just round to
 * nearest representable value.
 *
 * @param      option   The command line option being parsed, or @c nullptr to
 *                      suppress error reporting.
 * @param      value    The command line argument to parse.
 * @param[out] result   The parsed floating-point value.
 *
 * @return @c true if the value is invalid, @c false on success.
 */
static bool parse_float(
	const char* option,
	const char* value,
	float& result
) {
	// Ignore any spaces at the start of the string
	const char* parse_start = value;
	while (std::isspace(static_cast<unsigned char>(*parse_start)))
	{
		parse_start++;
	}

	errno = 0;
	char* endptr;
	double parsed = strtod(value, &endptr);
	bool invalid = \
	    (errno == ERANGE) ||                                                     // Value exceeds range of strtod
	    !std::isfinite(parsed) ||                                                // Value is infinity or NaN
	    (parsed < static_cast<double>(std::numeric_limits<float>::lowest())) ||  // Value exceeds low range of float
	    (parsed > static_cast<double>(std::numeric_limits<float>::max())) ||     // Value exceeds high range of float
	    (endptr == parse_start) ||                                               // Value is an empty string
	    (endptr[0] != '\0');                                                     // Value ends with non-numeric values

	if (invalid)
	{
		if (option)
		{
			print_error("ERROR: Value for %s switch must be floating-point number\n", option);
		}

		return true;
	}

	result = static_cast<float>(parsed);
	return false;
}

/**
 * @brief Test if a string ends with a given suffix.
 *
 * @param target   The string to test.
 * @param suffix   The suffix to match.
 *
 * @return @c true if the string ends with the suffix, @c false otherwise.
 */
static bool ends_with(
	const std::string& target,
	const std::string& suffix
) {
	return (target.size() >= suffix.size()) &&
	       (0 == target.compare(target.size() - suffix.size(), suffix.size(), suffix));
}

/**
 * @brief Runner callback function for a compression worker thread.
 *
 * @param thread_count   The number of threads in the worker pool.
 * @param thread_id      The index of this thread in the worker pool.
 * @param payload        The parameters for this thread.
 */
static void compression_workload_runner(
	int thread_count,
	int thread_id,
	void* payload
) {
	(void)thread_count;

	char name[16] { 0 };
	std::snprintf(name, 16, "astc workc %d", thread_id);
	set_thread_name(name);

	compression_workload* work = static_cast<compression_workload*>(payload);
	astcenc_error error = astcenc_compress_image(
	                       work->context, work->image, &work->swizzle,
	                       work->data_out, work->data_len, thread_id);

	// Concurrent error writes race; which failure is reported is nondeterministic
	if (error != ASTCENC_SUCCESS)
	{
		work->error = error;
	}
}

/**
 * @brief Runner callback function for a decompression worker thread.
 *
 * @param thread_count   The number of threads in the worker pool.
 * @param thread_id      The index of this thread in the worker pool.
 * @param payload        The parameters for this thread.
 */
static void decompression_workload_runner(
	int thread_count,
	int thread_id,
	void* payload
) {
	(void)thread_count;

	char name[16] { 0 };
	std::snprintf(name, 16, "astc workd %d", thread_id);
	set_thread_name(name);

	decompression_workload* work = static_cast<decompression_workload*>(payload);
	astcenc_error error = astcenc_decompress_image(
	                       work->context, work->data, work->data_len,
	                       work->image_out, &work->swizzle, thread_id);

	// Preserve failures from any worker without racing with other error reports
	if (error != ASTCENC_SUCCESS)
	{
		work->error = error;
	}
}

/**
 * @brief Utility to generate a slice file name from a pattern.
 *
 * Convert "foo/bar.png" into "foo/bar_<slice>.png"
 *
 * @param      basename   The base pattern; must contain a file extension.
 * @param      index      The slice index.
 * @param[out] error      Set to @c false on success, @c true on error (no extension found).
 *
 * @return The slice file name.
 */
static std::string get_slice_filename(
	const std::string& basename,
	size_t index,
	bool& error
) {
	size_t sep = basename.find_last_of('.');
	if (sep == std::string::npos)
	{
		error = true;
		return "";
	}

	std::string base = basename.substr(0, sep);
	std::string ext = basename.substr(sep);
	std::string name = base + "_" + std::to_string(index) + ext;
	error = false;
	return name;
}

/**
 * @brief Load an uncompressed image from disk, optionally from slice files.
 *
 * @param      filename          The file to load, or a pattern for array loads.
 * @param      dim_z             The number of slices to load.
 * @param      y_flip            Should this image be Y flipped?
 * @param[out] is_hdr            Is the loaded image HDR?
 * @param[out] component_count   The number of components in the loaded image.
 *
 * @return The loaded image, or @c nullptr on error.
 */
static astcenc_image_ptr load_uncomp_file(
	const char* filename,
	size_t dim_z,
	bool y_flip,
	bool& is_hdr,
	unsigned int& component_count
) {
	astcenc_image_ptr image;

	// Load 2D images directly
	if (dim_z == 1)
	{
		return load_ncimage(filename, y_flip, is_hdr, component_count);
	}
	else
	{
		bool slice_is_hdr;
		unsigned int slice_component_count;
		std::vector<astcenc_image_ptr> slices;

		// For a 3D image load an array of slices
		for (size_t image_index = 0; image_index < dim_z; image_index++)
		{
			bool error;
			std::string slice_name = get_slice_filename(filename, image_index, error);
			if (error)
			{
				print_error("ERROR: Image pattern does not contain file extension: %s\n", filename);
				break;
			}

			auto slice = load_ncimage(slice_name.c_str(), y_flip,
			                          slice_is_hdr, slice_component_count);
			if (!slice)
			{
				break;
			}

			// Check it is not a 3D image
			if (slice->dim_z != 1)
			{
				print_error("ERROR: Image arrays do not support 3D sources: %s\n", slice_name.c_str());
				break;
			}

			// Check slices are consistent with each other
			if (image_index != 0)
			{
				if ((is_hdr != slice_is_hdr) || (component_count != slice_component_count))
				{
					print_error("ERROR: Image array[0] and [%zu] are different formats\n", image_index);
					break;
				}

				if ((slices[0]->dim_x != slice->dim_x) ||
				    (slices[0]->dim_y != slice->dim_y) ||
				    (slices[0]->dim_z != slice->dim_z))
				{
					print_error("ERROR: Image array[0] and [%zu] are different dimensions\n", image_index);
					break;
				}
			}
			else
			{
				is_hdr = slice_is_hdr;
				component_count = slice_component_count;
			}

			slices.push_back(std::move(slice));
		}

		// If all slices loaded correctly then repack them into a single image
		if (slices.size() == dim_z)
		{
			size_t dim_x = slices[0]->dim_x;
			size_t dim_y = slices[0]->dim_y;
			int bitness = is_hdr ? 16 : 8;
			size_t slice_size = dim_x * dim_y;

			image = alloc_image(bitness, dim_x, dim_y, dim_z);
			if (!image)
			{
				print_error("ERROR: Image memory size overflow\n");
				return nullptr;
			}

			// Combine 2D source images into one 3D image
			for (size_t z = 0; z < dim_z; z++)
			{
				if (image->data_type == ASTCENC_TYPE_U8)
				{
					uint8_t* data8 = static_cast<uint8_t*>(image->data[z]);
					uint8_t* data8src = static_cast<uint8_t*>(slices[z]->data[0]);
					size_t copy_size = slice_size * 4 * sizeof(uint8_t);
					memcpy(data8, data8src, copy_size);
				}
				else if (image->data_type == ASTCENC_TYPE_F16)
				{
					uint16_t* data16 = static_cast<uint16_t*>(image->data[z]);
					uint16_t* data16src = static_cast<uint16_t*>(slices[z]->data[0]);
					size_t copy_size = slice_size * 4 * sizeof(uint16_t);
					memcpy(data16, data16src, copy_size);
				}
				else  // if (image->data_type == ASTCENC_TYPE_F32)
				{
					assert(image->data_type == ASTCENC_TYPE_F32);
					float* data32 = static_cast<float*>(image->data[z]);
					float* data32src = static_cast<float*>(slices[z]->data[0]);
					size_t copy_size = slice_size * 4 * sizeof(float);
					memcpy(data32, data32src, copy_size);
				}
			}
		}
	}

	return image;
}

/**
 * @brief Parse the command line.
 *
 * @param      argc        Command line argument count.
 * @param[in]  argv        Command line argument vector.
 * @param[out] operation   Codec operation mode.
 * @param[out] profile     Codec color profile.
 *
 * @return @c true on error, @c false on success.
 */
static bool parse_commandline_options(
	int argc,
	char **argv,
	astcenc_operation& operation,
	astcenc_profile& profile
) {
	assert(argc >= 2); (void)argc;

	profile = ASTCENC_PRF_LDR;
	operation = ASTCENC_OP_UNKNOWN;

	int modes_count = sizeof(modes) / sizeof(modes[0]);
	for (int i = 0; i < modes_count; i++)
	{
		if (!strcmp(modes[i].opt, argv[1]))
		{
			operation = modes[i].operation;
			profile = modes[i].decode_mode;
			break;
		}
	}

	if (operation == ASTCENC_OP_UNKNOWN)
	{
		print_error("ERROR: Unrecognized operation '%s'. Run '-h' for usage information.\n", argv[1]);
		return true;
	}

	return false;
}

/**
 * @brief Initialize the astcenc_config.
 *
 * @param      argc         Command line argument count.
 * @param[in]  argv         Command line argument vector.
 * @param      profile      Codec color profile.
 * @param      operation    Codec operation mode.
 * @param      comp_image   Compressed image if a decompress operation.
 * @param[out] preprocess   Image preprocess operation.
 * @param[out] config       Codec configuration.
 *
 * @return @c true on error, @c false on success.
 */
static bool init_astcenc_config(
	int argc,
	char **argv,
	astcenc_profile profile,
	astcenc_operation operation,
	astc_compressed_image& comp_image,
	astcenc_preprocess& preprocess,
	astcenc_config& config
) {
	unsigned int block_x = 0;
	unsigned int block_y = 0;
	unsigned int block_z = 1;

	// For decode the block size is set by the incoming image
	if (operation == ASTCENC_OP_DECOMPRESS)
	{
		block_x = comp_image.block_x;
		block_y = comp_image.block_y;
		block_z = comp_image.block_z;
	}

	float quality = 0.0f;
	preprocess = ASTCENC_PP_NONE;

	// Parse the command line's encoding options
	int argidx = 4;
	if (operation & ASTCENC_STAGE_COMPRESS)
	{
		// Read and decode block size
		if (argc < 5)
		{
			print_error("ERROR: Block size must be specified\n");
			return true;
		}

		int cnt2D, cnt3D;
		int dimensions = sscanf(argv[4], "%ux%u%nx%u%n",
		                        &block_x, &block_y, &cnt2D, &block_z, &cnt3D);
		// Character after the last match should be a NUL
		if (!(((dimensions == 2) && !argv[4][cnt2D]) || ((dimensions == 3) && !argv[4][cnt3D])))
		{
			print_error("ERROR: Block size '%s' is invalid\n", argv[4]);
			return true;
		}

		// Read and decode search quality
		if (argc < 6)
		{
			print_error("ERROR: Search quality level must be specified\n");
			return true;
		}

		if (!strcmp(argv[5], "-fastest"))
		{
			quality = ASTCENC_PRE_FASTEST;
		}
		else if (!strcmp(argv[5], "-fast"))
		{
			quality = ASTCENC_PRE_FAST;
		}
		else if (!strcmp(argv[5], "-medium"))
		{
			quality = ASTCENC_PRE_MEDIUM;
		}
		else if (!strcmp(argv[5], "-thorough"))
		{
			quality = ASTCENC_PRE_THOROUGH;
		}
		else if (!strcmp(argv[5], "-verythorough"))
		{
			quality = ASTCENC_PRE_VERYTHOROUGH;
		}
		else if (!strcmp(argv[5], "-exhaustive"))
		{
			quality = ASTCENC_PRE_EXHAUSTIVE;
		}
		else
		{
			float value;
			bool parse_error = parse_float(nullptr, argv[5], value);
			if (parse_error)
			{
				print_error("ERROR: Search quality/preset '%s' is invalid\n", argv[5]);
				return true;
			}

			quality = value;
		}

		argidx = 6;
	}

	unsigned int flags = 0;

	// Assemble codec flags
	while (argidx < argc)
	{
		if (!strcmp(argv[argidx], "-a"))
		{
			// Skip over the data value for now
			argidx++;
			flags |= ASTCENC_FLG_USE_ALPHA_WEIGHT;
		}
		else if (!strcmp(argv[argidx], "-normal"))
		{
			flags |= ASTCENC_FLG_MAP_NORMAL;
		}
		else if (!strcmp(argv[argidx], "-decode_unorm8"))
		{
			flags |= ASTCENC_FLG_USE_DECODE_UNORM8;
		}
		else if (!strcmp(argv[argidx], "-rgbm"))
		{
			// Skip over the data value for now
			argidx++;
			flags |= ASTCENC_FLG_MAP_RGBM;
		}
		else if (!strcmp(argv[argidx], "-perceptual"))
		{
			flags |= ASTCENC_FLG_USE_PERCEPTUAL;
		}
		else if (!strcmp(argv[argidx], "-pp-normalize"))
		{
			if (preprocess != ASTCENC_PP_NONE)
			{
				print_error("ERROR: Only a single image preprocess can be used\n");
				return true;
			}
			preprocess = ASTCENC_PP_NORMALIZE;
		}
		else if (!strcmp(argv[argidx], "-pp-premultiply"))
		{
			if (preprocess != ASTCENC_PP_NONE)
			{
				print_error("ERROR: Only a single image preprocess can be used\n");
				return true;
			}
			preprocess = ASTCENC_PP_PREMULTIPLY;
		}
		else if (!strcmp(argv[argidx], "-rdo-lambda"))
		{
			// Skip over the data value for now
			argidx++;
			flags |= ASTCENC_FLG_USE_LZ_RDO;
		}
		argidx ++;
	}

#if defined(ASTCENC_DECOMPRESS_ONLY)
	flags |= ASTCENC_FLG_DECOMPRESS_ONLY;
#else
	// Decompression can skip some memory allocation, but need full tables
	if (operation == ASTCENC_OP_DECOMPRESS)
	{
		flags |= ASTCENC_FLG_DECOMPRESS_ONLY;
	}
	// Full codec, but only decodes own output, so codec can omit unused tables
	else
	{
		flags |= ASTCENC_FLG_SELF_DECOMPRESS_ONLY;
	}
#endif

	astcenc_error status = astcenc_config_init(profile, block_x, block_y, block_z,
	                                           quality, flags, &config);
	if (status == ASTCENC_ERR_BAD_BLOCK_SIZE)
	{
		print_error("ERROR: Block size '%ux%ux%u' is invalid\n", block_x, block_y, block_z);
		return true;
	}
	else if (status == ASTCENC_ERR_BAD_DECODE_MODE)
	{
		print_error("ERROR: decode_unorm8 is not supported by HDR profiles\n");
		return true;
	}
	else if (status == ASTCENC_ERR_BAD_CPU_FLOAT)
	{
		print_error("ERROR: astcenc must not be compiled with -ffast-math\n");
		return true;
	}
	else if (status != ASTCENC_SUCCESS)
	{
		print_error("ERROR: Init config failed with %s\n", astcenc_get_error_string(status));
		return true;
	}

	return false;
}

/**
 * @brief Edit the astcenc_config.
 *
 * @param         argc         Command line argument count.
 * @param[in]     argv         Command line argument vector.
 * @param         operation    Codec operation.
 * @param[out]    cli_config   Command line config.
 * @param[in,out] config       Codec configuration.
 *
 * @return @c true on error, @c false on success.
 */
static bool edit_astcenc_config(
	int argc,
	char **argv,
	const astcenc_operation operation,
	cli_config_options& cli_config,
	astcenc_config& config
) {

	int argidx = (operation & ASTCENC_STAGE_COMPRESS) ? 6 : 4;

	while (argidx < argc)
	{
		if (!strcmp(argv[argidx], "-silent"))
		{
			argidx++;
			cli_config.silentmode = 1;
		}
		else if (!strcmp(argv[argidx], "--croporigin"))
		{
			const char* option = argv[argidx];
			bool is_arg_error = advance_option(option, argc, 1, argidx);
			if (is_arg_error)
			{
				return true;
			}

			cli_config.crop_origin[2] = 0;
			bool is_parse_error = parse_crop(option, argv[argidx - 1],
			                                 cli_config.crop_origin, cli_config.crop_origin_dims);
			if (is_parse_error)
			{
				return true;
			}

			cli_config.is_crop_requested = true;
		}
		else if (!strcmp(argv[argidx], "--cropsize"))
		{
			const char* option = argv[argidx];
			bool is_arg_error = advance_option(option, argc, 1, argidx);
			if (is_arg_error)
			{
				return true;
			}

			cli_config.crop_size[2] = 1;
			bool is_parse_error = parse_crop(option, argv[argidx - 1],
			                                 cli_config.crop_size, cli_config.crop_size_dims);
			if (is_parse_error)
			{
				return true;
			}

			if ((cli_config.crop_size[0] == 0) ||
			    (cli_config.crop_size[1] == 0) ||
			    (cli_config.crop_size[2] == 0))
			{
				print_error("ERROR: Values for %s switch must be greater than zero\n", option);
				return true;
			}

			cli_config.is_crop_requested = true;
		}
		else if (!strcmp(argv[argidx], "-cw"))
		{
			bool arg_error = advance_option(argv[argidx], argc, 4, argidx);
			if (arg_error)
			{
				return true;
			}

			float r_weight;
			float g_weight;
			float b_weight;
			float a_weight;
			bool parse_error = parse_float(argv[argidx - 5], argv[argidx - 4], r_weight) ||
			                   parse_float(argv[argidx - 5], argv[argidx - 3], g_weight) ||
			                   parse_float(argv[argidx - 5], argv[argidx - 2], b_weight) ||
			                   parse_float(argv[argidx - 5], argv[argidx - 1], a_weight);
			if (parse_error)
			{
				return true;
			}

			config.cw_r_weight = r_weight;
			config.cw_g_weight = g_weight;
			config.cw_b_weight = b_weight;
			config.cw_a_weight = a_weight;
		}
		else if (!strcmp(argv[argidx], "-a"))
		{
			bool arg_error = advance_option(argv[argidx], argc, 1, argidx);
			if (arg_error)
			{
				return true;
			}

			unsigned int value;
			bool parse_error = parse_unsigned(argv[argidx - 2], argv[argidx - 1], value);
			if (parse_error)
			{
				return true;
			}

			config.a_scale_radius = value;
		}
		else if (!strcmp(argv[argidx], "-esw"))
		{
			bool arg_error = advance_option(argv[argidx], argc, 1, argidx);
			if (arg_error)
			{
				return true;
			}

			if (strlen(argv[argidx - 1]) != 4)
			{
				print_error("ERROR: -esw pattern does not contain 4 characters\n");
				return true;
			}

			astcenc_swz swizzle_components[4];
			for (int i = 0; i < 4; i++)
			{
				switch (argv[argidx - 1][i])
				{
				case 'r':
					swizzle_components[i] = ASTCENC_SWZ_R;
					break;
				case 'g':
					swizzle_components[i] = ASTCENC_SWZ_G;
					break;
				case 'b':
					swizzle_components[i] = ASTCENC_SWZ_B;
					break;
				case 'a':
					swizzle_components[i] = ASTCENC_SWZ_A;
					break;
				case '0':
					swizzle_components[i] = ASTCENC_SWZ_0;
					break;
				case '1':
					swizzle_components[i] = ASTCENC_SWZ_1;
					break;
				default:
					print_error("ERROR: -esw component '%c' is not valid\n", argv[argidx - 1][i]);
					return true;
				}
			}

			cli_config.swz_encode.r = swizzle_components[0];
			cli_config.swz_encode.g = swizzle_components[1];
			cli_config.swz_encode.b = swizzle_components[2];
			cli_config.swz_encode.a = swizzle_components[3];
		}
		else if (!strcmp(argv[argidx], "-ssw"))
		{
			bool arg_error = advance_option(argv[argidx], argc, 1, argidx);
			if (arg_error)
			{
				return true;
			}

			size_t char_count = strlen(argv[argidx - 1]);
			if (char_count == 0)
			{
				print_error("ERROR: -ssw pattern contains no characters\n");
				return true;
			}

			if (char_count > 4)
			{
				print_error("ERROR: -ssw pattern contains more than 4 characters\n");
				return true;
			}

			bool found_r = false;
			bool found_g = false;
			bool found_b = false;
			bool found_a = false;

			for (size_t i = 0; i < char_count; i++)
			{
				switch (argv[argidx - 1][i])
				{
				case 'r':
					found_r = true;
					break;
				case 'g':
					found_g = true;
					break;
				case 'b':
					found_b = true;
					break;
				case 'a':
					found_a = true;
					break;
				default:
					print_error("ERROR: -ssw component '%c' is not valid\n", argv[argidx - 1][i]);
					return true;
				}
			}

			config.cw_r_weight = found_r ? 1.0f : 0.0f;
			config.cw_g_weight = found_g ? 1.0f : 0.0f;
			config.cw_b_weight = found_b ? 1.0f : 0.0f;
			config.cw_a_weight = found_a ? 1.0f : 0.0f;
		}
		else if (!strcmp(argv[argidx], "-dsw"))
		{
			bool arg_error = advance_option(argv[argidx], argc, 1, argidx);
			if (arg_error)
			{
				return true;
			}

			if (strlen(argv[argidx - 1]) != 4)
			{
				print_error("ERROR: -dsw switch does not contain 4 characters\n");
				return true;
			}

			astcenc_swz swizzle_components[4];
			for (int i = 0; i < 4; i++)
			{
				switch (argv[argidx - 1][i])
				{
				case 'r':
					swizzle_components[i] = ASTCENC_SWZ_R;
					break;
				case 'g':
					swizzle_components[i] = ASTCENC_SWZ_G;
					break;
				case 'b':
					swizzle_components[i] = ASTCENC_SWZ_B;
					break;
				case 'a':
					swizzle_components[i] = ASTCENC_SWZ_A;
					break;
				case '0':
					swizzle_components[i] = ASTCENC_SWZ_0;
					break;
				case '1':
					swizzle_components[i] = ASTCENC_SWZ_1;
					break;
				case 'z':
					swizzle_components[i] =  ASTCENC_SWZ_Z;
					break;
				default:
					print_error("ERROR: -dsw component '%c' is not valid\n", argv[argidx - 1][i]);
					return true;
				}
			}

			cli_config.swz_decode.r = swizzle_components[0];
			cli_config.swz_decode.g = swizzle_components[1];
			cli_config.swz_decode.b = swizzle_components[2];
			cli_config.swz_decode.a = swizzle_components[3];
		}
		// Presets begin here
		else if (!strcmp(argv[argidx], "-normal"))
		{
			argidx++;

			cli_config.swz_encode.r = ASTCENC_SWZ_R;
			cli_config.swz_encode.g = ASTCENC_SWZ_R;
			cli_config.swz_encode.b = ASTCENC_SWZ_R;
			cli_config.swz_encode.a = ASTCENC_SWZ_G;

			cli_config.swz_decode.r = ASTCENC_SWZ_R;
			cli_config.swz_decode.g = ASTCENC_SWZ_A;
			cli_config.swz_decode.b = ASTCENC_SWZ_Z;
			cli_config.swz_decode.a = ASTCENC_SWZ_1;
		}
		else if (!strcmp(argv[argidx], "-rgbm"))
		{
			bool arg_error = advance_option(argv[argidx], argc, 1, argidx);
			if (arg_error)
			{
				return true;
			}

			float value;
			bool parse_error = parse_float(argv[argidx - 2], argv[argidx - 1], value);
			if (parse_error)
			{
				return true;
			}

			config.rgbm_m_scale = value;
			config.cw_a_weight = 2.0f * config.rgbm_m_scale;
		}
		else if (!strcmp(argv[argidx], "-decode_unorm8"))
		{
			argidx++;
		}
		else if (!strcmp(argv[argidx], "-perceptual"))
		{
			argidx++;
		}
		else if (!strcmp(argv[argidx], "-pp-normalize"))
		{
			argidx++;
		}
		else if (!strcmp(argv[argidx], "-pp-premultiply"))
		{
			argidx++;
		}
		else if (!strcmp(argv[argidx], "-blockmodelimit"))
		{
			bool arg_error = advance_option(argv[argidx], argc, 1, argidx);
			if (arg_error)
			{
				return true;
			}

			unsigned int value;
			bool parse_error = parse_unsigned(argv[argidx - 2], argv[argidx - 1], value);
			if (parse_error)
			{
				return true;
			}

			config.tune_block_mode_limit = value;
		}
		else if (!strcmp(argv[argidx], "-partitioncountlimit"))
		{
			bool arg_error = advance_option(argv[argidx], argc, 1, argidx);
			if (arg_error)
			{
				return true;
			}

			unsigned int value;
			bool parse_error = parse_unsigned(argv[argidx - 2], argv[argidx - 1], value);
			if (parse_error)
			{
				return true;
			}

			config.tune_partition_count_limit = value;
		}
		else if (!strcmp(argv[argidx], "-2partitionindexlimit"))
		{
			bool arg_error = advance_option(argv[argidx], argc, 1, argidx);
			if (arg_error)
			{
				return true;
			}

			unsigned int value;
			bool parse_error = parse_unsigned(argv[argidx - 2], argv[argidx - 1], value);
			if (parse_error)
			{
				return true;
			}

			config.tune_2partition_index_limit = value;
		}
		else if (!strcmp(argv[argidx], "-3partitionindexlimit"))
		{
			bool arg_error = advance_option(argv[argidx], argc, 1, argidx);
			if (arg_error)
			{
				return true;
			}

			unsigned int value;
			bool parse_error = parse_unsigned(argv[argidx - 2], argv[argidx - 1], value);
			if (parse_error)
			{
				return true;
			}

			config.tune_3partition_index_limit = value;
		}
		else if (!strcmp(argv[argidx], "-4partitionindexlimit"))
		{
			bool arg_error = advance_option(argv[argidx], argc, 1, argidx);
			if (arg_error)
			{
				return true;
			}

			unsigned int value;
			bool parse_error = parse_unsigned(argv[argidx - 2], argv[argidx - 1], value);
			if (parse_error)
			{
				return true;
			}

			config.tune_4partition_index_limit = value;
		}
		else if (!strcmp(argv[argidx], "-2partitioncandidatelimit"))
		{
			bool arg_error = advance_option(argv[argidx], argc, 1, argidx);
			if (arg_error)
			{
				return true;
			}

			unsigned int value;
			bool parse_error = parse_unsigned(argv[argidx - 2], argv[argidx - 1], value);
			if (parse_error)
			{
				return true;
			}

			config.tune_2partitioning_candidate_limit = value;
		}
		else if (!strcmp(argv[argidx], "-3partitioncandidatelimit"))
		{
			bool arg_error = advance_option(argv[argidx], argc, 1, argidx);
			if (arg_error)
			{
				return true;
			}

			unsigned int value;
			bool parse_error = parse_unsigned(argv[argidx - 2], argv[argidx - 1], value);
			if (parse_error)
			{
				return true;
			}

			config.tune_3partitioning_candidate_limit = value;
		}
		else if (!strcmp(argv[argidx], "-4partitioncandidatelimit"))
		{
			bool arg_error = advance_option(argv[argidx], argc, 1, argidx);
			if (arg_error)
			{
				return true;
			}

			unsigned int value;
			bool parse_error = parse_unsigned(argv[argidx - 2], argv[argidx - 1], value);
			if (parse_error)
			{
				return true;
			}

			config.tune_4partitioning_candidate_limit = value;
		}
		else if (!strcmp(argv[argidx], "-dblimit"))
		{
			bool arg_error = advance_option(argv[argidx], argc, 1, argidx);
			if (arg_error)
			{
				return true;
			}

			if ((config.profile == ASTCENC_PRF_LDR) || (config.profile == ASTCENC_PRF_LDR_SRGB))
			{
				float value;
				bool parse_error = parse_float(argv[argidx - 2], argv[argidx - 1], value);
				if (parse_error)
				{
					return true;
				}

				config.tune_db_limit = value;
			}
		}
		else if (!strcmp(argv[argidx], "-2partitionlimitfactor"))
		{
			bool arg_error = advance_option(argv[argidx], argc, 1, argidx);
			if (arg_error)
			{
				return true;
			}

			float value;
			bool parse_error = parse_float(argv[argidx - 2], argv[argidx - 1], value);
			if (parse_error)
			{
				return true;
			}

			config.tune_2partition_early_out_limit_factor = value;
		}
		else if (!strcmp(argv[argidx], "-3partitionlimitfactor"))
		{
			bool arg_error = advance_option(argv[argidx], argc, 1, argidx);
			if (arg_error)
			{
				return true;
			}

			float value;
			bool parse_error = parse_float(argv[argidx - 2], argv[argidx - 1], value);
			if (parse_error)
			{
				return true;
			}

			config.tune_3partition_early_out_limit_factor = value;
		}
		else if (!strcmp(argv[argidx], "-2planelimitcorrelation"))
		{
			bool arg_error = advance_option(argv[argidx], argc, 1, argidx);
			if (arg_error)
			{
				return true;
			}

			float value;
			bool parse_error = parse_float(argv[argidx - 2], argv[argidx - 1], value);
			if (parse_error)
			{
				return true;
			}

			config.tune_2plane_early_out_limit_correlation = value;
		}
		else if (!strcmp(argv[argidx], "-2planecomponentlimitfactor"))
		{
			bool arg_error = advance_option(argv[argidx], argc, 1, argidx);
			if (arg_error)
			{
				return true;
			}

			float value;
			bool parse_error = parse_float(argv[argidx - 2], argv[argidx - 1], value);
			if (parse_error)
			{
				return true;
			}

			config.tune_2plane_component_limit_factor = value;
		}
		else if (!strcmp(argv[argidx], "-refinementlimit"))
		{
			bool arg_error = advance_option(argv[argidx], argc, 1, argidx);
			if (arg_error)
			{
				return true;
			}

			unsigned int value;
			bool parse_error = parse_unsigned(argv[argidx - 2], argv[argidx - 1], value);
			if (parse_error)
			{
				return true;
			}

			config.tune_refinement_limit = value;
		}
		else if (!strcmp(argv[argidx], "-candidatelimit"))
		{
			bool arg_error = advance_option(argv[argidx], argc, 1, argidx);
			if (arg_error)
			{
				return true;
			}

			unsigned int value;
			bool parse_error = parse_unsigned(argv[argidx - 2], argv[argidx - 1], value);
			if (parse_error)
			{
				return true;
			}

			config.tune_candidate_limit = value;
		}
		else if (!strcmp(argv[argidx], "-j"))
		{
			bool arg_error = advance_option(argv[argidx], argc, 1, argidx);
			if (arg_error)
			{
				return true;
			}

			unsigned int value;
			bool parse_error = parse_unsigned(argv[argidx - 2], argv[argidx - 1], value);
			if (parse_error)
			{
				return true;
			}

			cli_config.thread_count = value;

			if (cli_config.thread_count < 1)
			{
				print_error("ERROR: -j switch value must be at least 1\n");
				return true;
			}
		}
		else if (!strcmp(argv[argidx], "-yflip"))
		{
			argidx++;
			cli_config.y_flip = 1;
		}
		else if (!strcmp(argv[argidx], "-mpsnr"))
		{
			bool arg_error = advance_option(argv[argidx], argc, 2, argidx);
			if (arg_error)
			{
				return true;
			}

			int low_fstop;
			bool parse_error = parse_signed(argv[argidx - 3], argv[argidx - 2], low_fstop);
			if (parse_error)
			{
				return true;
			}

			int high_fstop;
			parse_error = parse_signed(argv[argidx - 3], argv[argidx - 1], high_fstop);
			if (parse_error)
			{
				return true;
			}

			cli_config.low_fstop = low_fstop;
			cli_config.high_fstop = high_fstop;
			cli_config.is_hdr_fstop_auto = false;

			if (cli_config.high_fstop < cli_config.low_fstop)
			{
				print_error("ERROR: -mpsnr switch <low> is greater than <high>\n");
				return true;
			}

			if ((cli_config.low_fstop < -12) || (cli_config.high_fstop > 12))
			{
				print_error("ERROR: -mpsnr fstops must be in range [-12, 12]\n");
				return true;
			}
		}
		else if (!strcmp(argv[argidx], "-zdim"))
		{
			// Only supports compressing
			if (!(operation & ASTCENC_STAGE_COMPRESS))
			{
				print_error("ERROR: -zdim switch is only valid for compression\n");
				return true;
			}

			bool arg_error = advance_option(argv[argidx], argc, 1, argidx);
			if (arg_error)
			{
				return true;
			}

			unsigned int value;
			bool parse_error = parse_unsigned(argv[argidx - 2], argv[argidx - 1], value);
			if (parse_error)
			{
				return true;
			}

			if (value == 0)
			{
				print_error("ERROR: -zdim switch value must be at least 1\n");
				return true;
			}

			cli_config.array_size = value;
		}
#if defined(ASTCENC_DIAGNOSTICS)
		else if (!strcmp(argv[argidx], "-dtrace"))
		{
			bool arg_error = advance_option(argv[argidx], argc, 1, argidx);
			if (arg_error)
			{
				return true;
			}

			config.trace_file_path = argv[argidx - 1];
		}
		else if (!strcmp(argv[argidx], "-dimage"))
		{
			argidx += 1;
			cli_config.diagnostic_images = true;
		}
#endif
		else if (!strcmp(argv[argidx], "-rdo-lambda"))
		{
			bool arg_error = advance_option(argv[argidx], argc, 1, argidx);
			if (arg_error)
			{
				return true;
			}

			float value;
			bool parse_error = parse_float(argv[argidx - 2], argv[argidx - 1], value);
			if (parse_error)
			{
				return true;
			}

			config.lz_rdo_lambda = value;
		}
		else if (!strcmp(argv[argidx], "-rdo-endpoints"))
		{
			bool arg_error = advance_option(argv[argidx], argc, 1, argidx);
			if (arg_error)
			{
				return true;
			}

			unsigned int value;
			bool parse_error = parse_unsigned(argv[argidx - 2], argv[argidx - 1], value);
			if (parse_error)
			{
				return true;
			}

			config.tune_lz_rdo_endpoint_history_size = value;
		}
		else if (!strcmp(argv[argidx], "-rdo-weights"))
		{
			bool arg_error = advance_option(argv[argidx], argc, 1, argidx);
			if (arg_error)
			{
				return true;
			}

			unsigned int value;
			bool parse_error = parse_unsigned(argv[argidx - 2], argv[argidx - 1], value);
			if (parse_error)
			{
				return true;
			}

			config.tune_lz_rdo_weight_history_size = value;
		}
		else if (!strcmp(argv[argidx], "-rdo-passes"))
		{
			bool arg_error = advance_option(argv[argidx], argc, 1, argidx);
			if (arg_error)
			{
				return true;
			}

			unsigned int value;
			bool parse_error = parse_unsigned(argv[argidx - 2], argv[argidx - 1], value);
			if (parse_error)
			{
				return true;
			}

			config.tune_lz_rdo_num_passes = value;
		}
		else
		{
			print_error("ERROR: Argument '%s' not recognized\n", argv[argidx]);
			return true;
		}
	}

	if (cli_config.thread_count <= 0)
	{
		cli_config.thread_count = get_cpu_count();
	}

#if defined(ASTCENC_DIAGNOSTICS)
	// Force single threaded for diagnostic builds
	cli_config.thread_count = 1;

	if (!config.trace_file_path)
	{
		print_error("ERROR: Diagnostics builds must set -dtrace\n");
		return true;
	}
#endif

	return false;
}

/**
 * @brief Print the config settings in a human readable form.
 *
 * @param[in] cli_config   Command line config.
 * @param[in] config       Codec configuration.
 */
static void print_astcenc_config(
	const cli_config_options& cli_config,
	const astcenc_config& config
) {
	// Print all encoding settings unless specifically told otherwise
	if (!cli_config.silentmode)
	{
		printf("Compressor settings\n");
		printf("===================\n\n");

		switch (config.profile)
		{
		case ASTCENC_PRF_LDR:
			printf("    Color profile:              LDR linear\n");
			break;
		case ASTCENC_PRF_LDR_SRGB:
			printf("    Color profile:              LDR sRGB\n");
			break;
		case ASTCENC_PRF_HDR_RGB_LDR_A:
			printf("    Color profile:              HDR RGB + LDR A\n");
			break;
		case ASTCENC_PRF_HDR:
			printf("    Color profile:              HDR RGBA\n");
			break;
		}

		if (config.block_z == 1)
		{
			printf("    Block size:                 %ux%u\n", config.block_x, config.block_y);
		}
		else
		{
			printf("    Block size:                 %ux%ux%u\n", config.block_x, config.block_y, config.block_z);
		}

		printf("    Bitrate:                    %3.2f bpp\n", 128.0 / (config.block_x * config.block_y * config.block_z));
		printf("    RGB alpha scale weight:     %u\n", (config.flags & ASTCENC_FLG_USE_ALPHA_WEIGHT));
		if ((config.flags & ASTCENC_FLG_USE_ALPHA_WEIGHT))
		{
			printf("    Radius RGB alpha scale:     %u texels\n", config.a_scale_radius);
		}

		printf("    R component weight:         %g\n", static_cast<double>(config.cw_r_weight));
		printf("    G component weight:         %g\n", static_cast<double>(config.cw_g_weight));
		printf("    B component weight:         %g\n", static_cast<double>(config.cw_b_weight));
		printf("    A component weight:         %g\n", static_cast<double>(config.cw_a_weight));
		printf("    Partition cutoff:           %u partitions\n", config.tune_partition_count_limit);
		printf("    2 partition index cutoff:   %u partition ids\n", config.tune_2partition_index_limit);
		printf("    3 partition index cutoff:   %u partition ids\n", config.tune_3partition_index_limit);
		printf("    4 partition index cutoff:   %u partition ids\n", config.tune_4partition_index_limit);
		printf("    PSNR cutoff:                %g dB\n", static_cast<double>(config.tune_db_limit));
		printf("    3 partition cutoff:         %g\n", static_cast<double>(config.tune_2partition_early_out_limit_factor));
		printf("    4 partition cutoff:         %g\n", static_cast<double>(config.tune_3partition_early_out_limit_factor));
		printf("    2 plane correlation cutoff: %g\n", static_cast<double>(config.tune_2plane_early_out_limit_correlation));
		printf("    2 plane component cutoff:   %g\n", static_cast<double>(config.tune_2plane_component_limit_factor));
		printf("    Block mode centile cutoff:  %g%%\n", static_cast<double>(config.tune_block_mode_limit));
		printf("    Candidate cutoff:           %u candidates\n", config.tune_candidate_limit);
		printf("    Refinement cutoff:          %u iterations\n", config.tune_refinement_limit);
		printf("    Compressor thread count:    %u\n", cli_config.thread_count);

		if ((config.flags & ASTCENC_FLG_USE_LZ_RDO))
		{
			printf("    LZ-RDO endpoint history:    %u elements\n", config.tune_lz_rdo_endpoint_history_size);
			printf("    LZ-RDO weight history:      %u elements\n", config.tune_lz_rdo_weight_history_size);
			printf("    LZ-RDO num passes:          %u\n", config.tune_lz_rdo_num_passes);
		}

		printf("\n");
	}
}

/**
 * @brief Create a non-owning view of a cropped image.
 *
 * @param      input        The source image.
 * @param      cli_config   The command line crop settings.
 * @param[out] slices       Storage for the selected slice pointers.
 * @param[out] output       The cropped image view.
 *
 * @return @c true if the crop is invalid or exceeds the input dimensions, @c false on success.
 */
static bool image_crop_view(
	const astcenc_image& input,
	const cli_config_options& cli_config,
	std::vector<void*>& slices,
	astcenc_image& output
) {
	if ((input.dim_z > 1) && ((cli_config.crop_origin_dims == 2) || (cli_config.crop_size_dims == 2)))
	{
		print_error("ERROR: Crop options require three dimensions for a 3D input image\n");
		return true;
	}

	size_t dims[3] { input.dim_x, input.dim_y, input.dim_z };
	size_t spans[3];
	for (unsigned int axis = 0; axis < 3; axis++)
	{
		size_t origin = cli_config.crop_origin[axis];
		size_t span = cli_config.crop_size[axis];
		if ((origin >= dims[axis]) || ((span != 0) && (span > dims[axis] - origin)))
		{
			print_error("ERROR: Crop region exceeds input image dimensions\n");
			return true;
		}

		if (span == 0)
		{
			span = dims[axis] - origin;
		}

		spans[axis] = span;
	}

	size_t component_size = sizeof(float);
	if (input.data_type == ASTCENC_TYPE_U8)
	{
		component_size = sizeof(uint8_t);
	}
	else if (input.data_type == ASTCENC_TYPE_F16)
	{
		component_size = sizeof(uint16_t);
	}

	size_t row_stride = input.row_stride;
	size_t offset = cli_config.crop_origin[1] * row_stride +
	                cli_config.crop_origin[0] * 4 * component_size;
	slices.resize(spans[2]);
	for (size_t z = 0; z < spans[2]; z++)
	{
		slices[z] = static_cast<uint8_t*>(input.data[z + cli_config.crop_origin[2]]) + offset;
	}

	output = astcenc_image {
		.dim_x = spans[0],
		.dim_y = spans[1],
		.dim_z = spans[2],
		.data_type = input.data_type,
		.data = slices.data(),
		.row_stride = row_stride
	};
	return false;
}

/**
 * @brief Get the value of a single pixel in an image.
 *
 * Note, this implementation is not particularly optimal as it puts format
 * checks in the inner-most loop. For the CLI preprocess passes this is deemed
 * acceptable as these are not performance critical paths.
 *
 * @param[in] img   The input image.
 * @param     x     The pixel x coordinate.
 * @param     y     The pixel y coordinate.
 * @param     z     The pixel z coordinate.
 *
 * @return The sampled pixel color.
 */
static vfloat4 image_get_pixel(
	const astcenc_image& img,
	size_t x,
	size_t y,
	size_t z
) {
	// We should never escape bounds
	assert(x < img.dim_x);
	assert(y < img.dim_y);
	assert(z < img.dim_z);

	if (img.data_type == ASTCENC_TYPE_U8)
	{
		uint8_t* data = static_cast<uint8_t*>(img.data[z]);
		size_t row_stride = img.row_stride / sizeof(uint8_t);

		float r = data[(row_stride * y) + (4 * x    )] / 255.0f;
		float g = data[(row_stride * y) + (4 * x + 1)] / 255.0f;
		float b = data[(row_stride * y) + (4 * x + 2)] / 255.0f;
		float a = data[(row_stride * y) + (4 * x + 3)] / 255.0f;

		return vfloat4(r, g, b, a);
	}
	else if (img.data_type == ASTCENC_TYPE_F16)
	{
		uint16_t* data = static_cast<uint16_t*>(img.data[z]);
		size_t row_stride = img.row_stride / sizeof(uint16_t);

		vint4 colori(
			data[(row_stride * y) + (4 * x    )],
			data[(row_stride * y) + (4 * x + 1)],
			data[(row_stride * y) + (4 * x + 2)],
			data[(row_stride * y) + (4 * x + 3)]
		);

		return float16_to_float(colori);
	}
	else  // if (img.data_type == ASTCENC_TYPE_F32)
	{
		assert(img.data_type == ASTCENC_TYPE_F32);
		float* data = static_cast<float*>(img.data[z]);
		size_t row_stride = img.row_stride / sizeof(float);

		return vfloat4(
			data[(row_stride * y) + (4 * x    )],
			data[(row_stride * y) + (4 * x + 1)],
			data[(row_stride * y) + (4 * x + 2)],
			data[(row_stride * y) + (4 * x + 3)]
		);
	}
}

/**
 * @brief Store one LDR exposure for each active HDR metric fstop.
 *
 * @param image        The decompressed image.
 * @param filename     The base output filename, including its LDR extension.
 * @param cli_config   The CLI configuration containing the exposure range and image orientation.
 *
 * @return @c true on error, @c false on success.
 */
static bool store_ldr_exposures(
	const astcenc_image& image,
	const std::string& filename,
	const cli_config_options& cli_config
) {
	auto exposure = alloc_image(8, image.dim_x, image.dim_y, image.dim_z);
	if (!exposure)
	{
		return true;
	}

	size_t extension = filename.rfind('.');
	std::string base = filename;
	std::string ending;
	if (extension != std::string::npos)
	{
		base = filename.substr(0, extension);
		ending = filename.substr(extension);
	}

	for (int fstop = cli_config.low_fstop; fstop <= cli_config.high_fstop; fstop++)
	{
		// Apply the metric tone map to RGB, retaining linear alpha
		for (size_t z = 0; z < image.dim_z; z++)
		{
			auto* data = static_cast<uint8_t*>(exposure->data[z]);
			for (size_t y = 0; y < image.dim_y; y++)
			{
				for (size_t x = 0; x < image.dim_x; x++)
				{
					vfloat4 color = clamp(0.0f, 65504.0f, image_get_pixel(image, x, y, z));
					float components[4];
					store(color, components);
					size_t index = (y * image.dim_x + x) * 4;
					for (int c = 0; c < 3; c++)
					{
						float mapped = tone_map_hdr(components[c], fstop);
						data[index + c] = static_cast<uint8_t>(astc::flt2int_rtn(mapped));
					}

					float alpha = astc::clamp1f(color.lane<3>()) * 255.0f;
					data[index + 3] = static_cast<uint8_t>(astc::flt2int_rtn(alpha));
				}
			}
		}

		std::string suffix = "_" + std::to_string(fstop);
		if (fstop > 0)
		{
			suffix = "_+" + std::to_string(fstop);
		}

		std::string output = base + suffix + ending;
		bool is_store_error = store_ncimage(exposure.get(), output.c_str(), cli_config.y_flip);
		if (is_store_error)
		{
			print_error("ERROR: Failed to write exposure image %s\n", output.c_str());
			return true;
		}
	}

	return false;
}

/**
 * @brief Set the value of a single pixel in an image.
 *
 * @param[out] img     The output image; must use F32 texture components.
 * @param      x       The pixel x coordinate.
 * @param      y       The pixel y coordinate.
 * @param      z       The pixel z coordinate.
 * @param      pixel   The pixel color value to write.
 */
static void image_set_pixel(
	astcenc_image& img,
	size_t x,
	size_t y,
	size_t z,
	vfloat4 pixel
) {
	// We should never escape bounds
	assert(x < img.dim_x);
	assert(y < img.dim_y);
	assert(z < img.dim_z);
	assert(img.data_type == ASTCENC_TYPE_F32);

	float* data = static_cast<float*>(img.data[z]);

	data[(4 * img.dim_x * y) + (4 * x    )] = pixel.lane<0>();
	data[(4 * img.dim_x * y) + (4 * x + 1)] = pixel.lane<1>();
	data[(4 * img.dim_x * y) + (4 * x + 2)] = pixel.lane<2>();
	data[(4 * img.dim_x * y) + (4 * x + 3)] = pixel.lane<3>();
}

#if defined(ASTCENC_DIAGNOSTICS)
/**
 * @brief Set the value of a single pixel in an image.
 *
 * @param[out] img     The output image; must use U8 texture components.
 * @param      x       The pixel x coordinate.
 * @param      y       The pixel y coordinate.
 * @param      pixel   The pixel color value to write.
 */
static void image_set_pixel_u8(
	astcenc_image& img,
	size_t x,
	size_t y,
	vint4 pixel
) {
	// We should never escape bounds
	assert(x < img.dim_x);
	assert(y < img.dim_y);
	assert(img.data_type == ASTCENC_TYPE_U8);

	uint8_t* data = static_cast<uint8_t*>(img.data[0]);
	pack_and_store_low_bytes(pixel, data + (4 * img.dim_x * y) + (4 * x));
}
#endif

/**
 * @brief Create a copy of @c input with forced unit-length normal vectors.
 *
 * It is assumed that all normal vectors are stored in the RGB components, and
 * stored in a packed unsigned range of [0,1] which must be unpacked prior
 * normalization. Data must then be repacked into this form for handing over to
 * the core codec.
 *
 * @param[in]  input    The input image.
 * @param[out] output   The output image, must use F32 components.
 */
static void image_preprocess_normalize(
	const astcenc_image& input,
	astcenc_image& output
) {
	for (size_t z = 0; z < input.dim_z; z++)
	{
		for (size_t y = 0; y < input.dim_y; y++)
		{
			for (size_t x = 0; x < input.dim_x; x++)
			{
				vfloat4 pixel = image_get_pixel(input, x, y, z);

				// Stash alpha component and zero
				float a = pixel.lane<3>();
				pixel.set_lane<3>(0.0f);

				// Decode [0,1] normals to [-1,1]
				pixel.set_lane<0>((pixel.lane<0>() * 2.0f) - 1.0f);
				pixel.set_lane<1>((pixel.lane<1>() * 2.0f) - 1.0f);
				pixel.set_lane<2>((pixel.lane<2>() * 2.0f) - 1.0f);

				// Normalize pixel and restore alpha
				pixel = normalize(pixel);
				pixel.set_lane<3>(a);

				// Encode [-1,1] normals to [0,1]
				pixel.set_lane<0>((pixel.lane<0>() + 1.0f) / 2.0f);
				pixel.set_lane<1>((pixel.lane<1>() + 1.0f) / 2.0f);
				pixel.set_lane<2>((pixel.lane<2>() + 1.0f) / 2.0f);

				image_set_pixel(output, x, y, z, pixel);
			}
		}
	}
}

/**
 * @brief Linearize an sRGB value.
 *
 * @param a   The sRGB color component to linearize.
 *
 * @return The linearized value.
 */
static float srgb_to_linear(
	float a
) {
	if (a <= 0.04045f)
	{
		return a * (1.0f / 12.92f);
	}

	return powf((a + 0.055f) * (1.0f / 1.055f), 2.4f);
}

/**
 * @brief sRGB gamma-encode a linear value.
 *
 * @param a   The linear color component to gamma-encode.
 *
 * @return The gamma encoded value.
 */
static float linear_to_srgb(
	float a
) {
	if (a <= 0.0031308f)
	{
		return a * 12.92f;
	}

	return 1.055f * powf(a, 1.0f / 2.4f) - 0.055f;
}

/**
 * @brief Create a copy of @c input with premultiplied color data.
 *
 * If we are compressing sRGB data we linearize the data prior to
 * premultiplication and re-gamma-encode afterwards.
 *
 * @param[in]  input     The input image.
 * @param[out] output    The output image, must use F32 components.
 * @param      profile   The encoding profile.
 */
static void image_preprocess_premultiply(
	const astcenc_image& input,
	astcenc_image& output,
	astcenc_profile profile
) {
	for (size_t z = 0; z < input.dim_z; z++)
	{
		for (size_t y = 0; y < input.dim_y; y++)
		{
			for (size_t x = 0; x < input.dim_x; x++)
			{
				vfloat4 pixel = image_get_pixel(input, x, y, z);

				// Linearize sRGB
				if (profile == ASTCENC_PRF_LDR_SRGB)
				{
					pixel.set_lane<0>(srgb_to_linear(pixel.lane<0>()));
					pixel.set_lane<1>(srgb_to_linear(pixel.lane<1>()));
					pixel.set_lane<2>(srgb_to_linear(pixel.lane<2>()));
				}

				// Premultiply pixel in linear-space
				pixel.set_lane<0>(pixel.lane<0>() * pixel.lane<3>());
				pixel.set_lane<1>(pixel.lane<1>() * pixel.lane<3>());
				pixel.set_lane<2>(pixel.lane<2>() * pixel.lane<3>());

				// Gamma-encode sRGB
				if (profile == ASTCENC_PRF_LDR_SRGB)
				{
					pixel.set_lane<0>(linear_to_srgb(pixel.lane<0>()));
					pixel.set_lane<1>(linear_to_srgb(pixel.lane<1>()));
					pixel.set_lane<2>(linear_to_srgb(pixel.lane<2>()));
				}

				image_set_pixel(output, x, y, z, pixel);
			}
		}
	}
}

#if defined(ASTCENC_DIAGNOSTICS)
/**
 * @brief Populate a single diagnostic image showing aspects of the encoding.
 *
 * @param      context      The context to use.
 * @param      image        The compressed image to analyze.
 * @param[out] diag_image   The output visualization image to populate.
 * @param      texel_func   The per-texel callback used to determine output color.
 */
static void print_diagnostic_image(
	astcenc_context* context,
	const astc_compressed_image& image,
	astcenc_image& diag_image,
	std::function<vint4(astcenc_block_info&, size_t, size_t)> texel_func
) {
	size_t block_cols = astc::get_block_count_safe(image.dim_x, image.block_x);
	size_t block_rows = astc::get_block_count_safe(image.dim_y, image.block_y);

	const uint8_t* data = image.data.data();
	for (size_t block_y = 0; block_y < block_rows; block_y++)
	{
		for (size_t block_x = 0; block_x < block_cols; block_x++)
		{
			astcenc_block_info block_info;
			astcenc_get_block_info(context, data, &block_info);
			data += 16;

			size_t start_row = block_y * image.block_y;
			size_t start_col = block_x * image.block_x;

			size_t end_row = astc::min(start_row + image.block_y, image.dim_y);
			size_t end_col = astc::min(start_col + image.block_x, image.dim_x);

			for (size_t texel_y = start_row; texel_y < end_row; texel_y++)
			{
				for (size_t texel_x = start_col; texel_x < end_col; texel_x++)
				{
					vint4 color = texel_func(block_info, texel_x - start_col, texel_y - start_row);
					image_set_pixel_u8(diag_image, texel_x, texel_y, color);
				}
			}
		}
	}
}

/**
 * @brief Print a set of diagnostic images showing aspects of the encoding.
 *
 * @param context       The context to use.
 * @param image         The compressed image to analyze.
 * @param output_file   The output file name to use as a stem for new names.
 */
static void print_diagnostic_images(
	astcenc_context* context,
	const astc_compressed_image& image,
	const std::string& output_file
) {
	if (image.dim_z != 1)
	{
		return;
	}

	// Find a supported file extension
	size_t index = output_file.find_last_of(".");
	std::string stem = output_file;
	if (index != std::string::npos)
	{
		stem = stem.substr(0, index);
	}

	auto diag_image = alloc_image(8, image.dim_x, image.dim_y, image.dim_z);
	if (!diag_image)
	{
		print_error("ERROR: Image memory size overflow\n");
		return;
	}

	// ---- ---- ---- ---- Partitioning ---- ---- ---- ----
	auto partition_func = [](astcenc_block_info& info, size_t texel_x, size_t texel_y) {
		const vint4 colors[] {
			vint4(  0,   0,   0, 255),
			vint4(255,   0,   0, 255),
			vint4(  0, 255,   0, 255),
			vint4(  0,   0, 255, 255),
			vint4(255, 255, 255, 255)
		};

		size_t texel_index = texel_y * info.block_x + texel_x;

		int partition { 0 };
		if (!info.is_constant_block)
		{
			partition = info.partition_assignment[texel_index] + 1;
		}

		return colors[partition];
	};

	print_diagnostic_image(context, image, *diag_image, partition_func);
	std::string fname = stem + "_diag_partitioning.png";
	store_ncimage(diag_image.get(), fname.c_str(), false);

	// ---- ---- ---- ---- Weight planes  ---- ---- ---- ----
	auto texel_func1 = [](astcenc_block_info& info, size_t texel_x, size_t texel_y) {
		(void)texel_x;
		(void)texel_y;

		const vint4 colors[] {
			vint4(  0,   0,   0, 255),
			vint4(255,   0,   0, 255),
			vint4(  0, 255,   0, 255),
			vint4(  0,   0, 255, 255),
			vint4(255, 255, 255, 255)
		};

		int component { 0 };
		if (info.is_dual_plane_block)
		{
			component = info.dual_plane_component + 1;
		}

		return colors[component];
	};

	print_diagnostic_image(context, image, *diag_image, texel_func1);
	fname = stem + "_diag_weight_plane2.png";
	store_ncimage(diag_image.get(), fname.c_str(), false);

	// ---- ---- ---- ---- Weight density  ---- ---- ---- ----
	auto texel_func2 = [](astcenc_block_info& info, size_t texel_x, size_t texel_y) {
		(void)texel_x;
		(void)texel_y;

		float density = 0.0f;
		if (!info.is_constant_block)
		{
			float texel_count = static_cast<float>(info.block_x * info.block_y);
			float weight_count = static_cast<float>(info.weight_x * info.weight_y);
			density = weight_count / texel_count;
		}

		int densityi = static_cast<int>(255.0f * density);
		return vint4(densityi, densityi, densityi, 255);
	};

	print_diagnostic_image(context, image, *diag_image, texel_func2);
	fname = stem + "_diag_weight_density.png";
	store_ncimage(diag_image.get(), fname.c_str(), false);

	// ---- ---- ---- ---- Weight quant  ---- ---- ---- ----
	auto texel_func3 = [](astcenc_block_info& info, size_t texel_x, size_t texel_y) {
		(void)texel_x;
		(void)texel_y;

		int quant { 0 };
		if (!info.is_constant_block)
		{
			quant = info.weight_level_count - 1;
		}

		return vint4(quant, quant, quant, 255);
	};

	print_diagnostic_image(context, image, *diag_image, texel_func3);
	fname = stem + "_diag_weight_quant.png";
	store_ncimage(diag_image.get(), fname.c_str(), false);

	// ---- ---- ---- ---- Color quant  ---- ---- ---- ----
	auto texel_func4 = [](astcenc_block_info& info, size_t texel_x, size_t texel_y) {
		(void)texel_x;
		(void)texel_y;

		int quant { 0 };
		if (!info.is_constant_block)
		{
			quant = info.color_level_count - 1;
		}

		return vint4(quant, quant, quant, 255);
	};

	print_diagnostic_image(context, image, *diag_image, texel_func4);
	fname = stem + "_diag_color_quant.png";
	store_ncimage(diag_image.get(), fname.c_str(), false);

	// ---- ---- ---- ---- Color endpoint mode: Index ---- ---- ---- ----
	auto texel_func5 = [](astcenc_block_info& info, size_t texel_x, size_t texel_y) {
		(void)texel_x;
		(void)texel_y;

		size_t texel_index = texel_y * info.block_x + texel_x;

		int cem { 255 };
		if (!info.is_constant_block)
		{
			uint8_t partition = info.partition_assignment[texel_index];
			cem = info.color_endpoint_modes[partition] * 16;
		}

		return vint4(cem, cem, cem, 255);
	};

	print_diagnostic_image(context, image, *diag_image, texel_func5);
	fname = stem + "_diag_cem_index.png";
	store_ncimage(diag_image.get(), fname.c_str(), false);

	// ---- ---- ---- ---- Color endpoint mode: Components ---- ---- ---- ----
	auto texel_func6 = [](astcenc_block_info& info, size_t texel_x, size_t texel_y) {
		(void)texel_x;
		(void)texel_y;

		const vint4 colors[] {
			vint4(  0,   0,   0, 255),
			vint4(255,   0,   0, 255),
			vint4(  0, 255,   0, 255),
			vint4(  0,   0, 255, 255),
			vint4(255, 255, 255, 255)
		};

		size_t texel_index = texel_y * info.block_x + texel_x;

		int components { 0 };
		if (!info.is_constant_block)
		{
			uint8_t partition = info.partition_assignment[texel_index];
			uint8_t cem = info.color_endpoint_modes[partition];

			switch (cem)
			{
				case 0:
				case 1:
				case 2:
				case 3:
					components = 1;
					break;
				case 4:
				case 5:
					components = 2;
					break;
				case 6:
				case 7:
				case 8:
				case 9:
				case 11:
					components = 3;
					break;
				default:
					components = 4;
					break;
			}
		}

		return colors[components];
	};

	print_diagnostic_image(context, image, *diag_image, texel_func6);
	fname = stem + "_diag_cem_components.png";
	store_ncimage(diag_image.get(), fname.c_str(), false);

	// ---- ---- ---- ---- Color endpoint mode: Style ---- ---- ---- ----
	auto texel_func7 = [](astcenc_block_info& info, size_t texel_x, size_t texel_y) {
		(void)texel_x;
		(void)texel_y;

		const vint4 colors[] {
			vint4(  0,   0,   0, 255),
			vint4(255,   0,   0, 255),
			vint4(  0, 255,   0, 255),
			vint4(  0,   0, 255, 255),
		};

		size_t texel_index = texel_y * info.block_x + texel_x;

		int style { 0 };
		if (!info.is_constant_block)
		{
			uint8_t partition = info.partition_assignment[texel_index];
			uint8_t cem = info.color_endpoint_modes[partition];

			switch (cem)
			{
				// Direct - two absolute endpoints
				case 0:
				case 1:
				case 2:
				case 3:
				case 4:
				case 8:
				case 11:
				case 12:
				case 14:
				case 15:
					style = 1;
					break;
				// Offset - one absolute plus delta
				case 5:
				case 9:
				case 13:
					style = 2;
					break;
				// Scale - one absolute plus scale
				case 6:
				case 7:
				case 10:
					style = 3;
					break;
				// Shouldn't happen ...
				default:
					style = 0;
					break;
			}
		}

		return colors[style];
	};

	print_diagnostic_image(context, image, *diag_image, texel_func7);
	fname = stem + "_diag_cem_style.png";
	store_ncimage(diag_image.get(), fname.c_str(), false);

	// ---- ---- ---- ---- Color endpoint mode: Style ---- ---- ---- ----
	auto texel_func8 = [](astcenc_block_info& info, size_t texel_x, size_t texel_y) {
		(void)texel_x;
		(void)texel_y;

		size_t texel_index = texel_y * info.block_x + texel_x;

		int style { 0 };
		if (!info.is_constant_block)
		{
			uint8_t partition = info.partition_assignment[texel_index];
			uint8_t cem = info.color_endpoint_modes[partition];

			switch (cem)
			{
				// LDR blocks
				case 0:
				case 1:
				case 4:
				case 5:
				case 6:
				case 8:
				case 9:
				case 10:
				case 12:
				case 13:
					style = 128;
					break;
				// HDR blocks
				default:
					style = 155;
					break;
			}
		}

		return vint4(style, style, style, 255);
	};

	print_diagnostic_image(context, image, *diag_image, texel_func8);
	fname = stem + "_diag_cem_hdr.png";
	store_ncimage(diag_image.get(), fname.c_str(), false);
}
#endif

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
	char **argv
) {
	set_thread_name("astc main");

	double start_time = get_time();

	if (argc < 2)
	{
		astcenc_print_shorthelp();
		return 0;
	}

	astcenc_operation operation;
	astcenc_profile profile;
	bool error = parse_commandline_options(argc, argv, operation, profile);
	if (error)
	{
		return 1;
	}

	switch (operation)
	{
	case ASTCENC_OP_HELP:
		astcenc_print_longhelp();
		return 0;
	case ASTCENC_OP_VERSION:
		astcenc_print_header();
		return 0;
	default:
		break;
	}

	std::string input_filename = argc >= 3 ? argv[2] : "";
	std::string output_filename = argc >= 4 ? argv[3] : "";

	if (input_filename.empty())
	{
		print_error("ERROR: Input file not specified\n");
		return 1;
	}

	if (output_filename.empty())
	{
		print_error("ERROR: Output file not specified\n");
		return 1;
	}

	// Load the compressed input file if needed

	// This has to come first, as the block size is in the file header
	astc_compressed_image image_comp {};
	if (operation & ASTCENC_STAGE_LD_COMP)
	{
		if (ends_with(input_filename, ".astc"))
		{
			error = load_cimage(input_filename.c_str(), image_comp);
			if (error)
			{
				return 1;
			}
		}
		else if (ends_with(input_filename, ".ktx"))
		{
			bool is_srgb;
			error = load_ktx_compressed_image(input_filename.c_str(), is_srgb, image_comp);
			if (error)
			{
				return 1;
			}

			if (is_srgb && (profile != ASTCENC_PRF_LDR_SRGB))
			{
				printf("WARNING: Input file is sRGB, but decompressing as linear\n");
			}

			if (!is_srgb && (profile == ASTCENC_PRF_LDR_SRGB))
			{
				printf("WARNING: Input file is linear, but decompressing as sRGB\n");
			}
		}
		else
		{
			print_error("ERROR: Unknown compressed input file type\n");
			return 1;
		}
	}

	astcenc_config config {};
	astcenc_preprocess preprocess;
	error = init_astcenc_config(argc, argv, profile, operation, image_comp, preprocess, config);
	if (error)
	{
		return 1;
	}

	// Initialize cli_config_options with default values
	cli_config_options cli_config {
		.thread_count = 0,
		.array_size = 1,
		.silentmode = false,
		.y_flip = false,
#if defined(ASTCENC_DIAGNOSTICS)
		.diagnostic_images = false,
#endif
		.is_hdr_fstop_auto = true,
		.low_fstop = -2,
		.high_fstop = 2,
		.swz_encode = { ASTCENC_SWZ_R, ASTCENC_SWZ_G, ASTCENC_SWZ_B, ASTCENC_SWZ_A },
		.swz_decode = { ASTCENC_SWZ_R, ASTCENC_SWZ_G, ASTCENC_SWZ_B, ASTCENC_SWZ_A },
		.crop_origin = { 0, 0, 0 },
		.crop_size = { 0, 0, 0 },
		.crop_origin_dims = 0,
		.crop_size_dims = 0,
		.is_crop_requested = false
	};

	error = edit_astcenc_config(argc, argv, operation, cli_config, config);
	if (error)
	{
		return 1;
	}

	// Enable progress callback if not in silent mode and using a terminal
	#if defined(_WIN32)
		int stdoutfno = _fileno(stdout);
	#else
		int stdoutfno = STDOUT_FILENO;
	#endif

	if ((!cli_config.silentmode) && isatty(stdoutfno))
	{
		config.progress_callback = progress_emitter;
	}

	astcenc_image_ptr image_uncomp_in_storage;
	astcenc_image* image_uncomp_in = nullptr;
	astcenc_image image_crop {};
	std::vector<void*> crop_slices;
	unsigned int image_uncomp_in_component_count = 0;
	bool image_uncomp_in_is_hdr = false;
	astcenc_image_ptr image_decomp_out;

	astcenc_error codec_status;
	astcenc_context_ptr codec_context;

#if defined(_WIN32)
	bool is_null = (output_filename == "NUL") || (output_filename == "nul");
#else
	bool is_null = output_filename == "/dev/null";
#endif

	// Preflight - check we have valid extensions for storing a file
	if (operation & ASTCENC_STAGE_ST_NCOMP)
	{
		int bitness = get_output_filename_enforced_bitness(output_filename.c_str());
		if (bitness < 0)
		{
			const char *eptr = strrchr(output_filename.c_str(), '.');
			eptr = eptr ? eptr : "";
			print_error("ERROR: Unknown uncompressed output file type '%s'\n", eptr);
			return 1;
		}
	}

	if (operation & ASTCENC_STAGE_ST_COMP)
	{
		if (!(is_null || ends_with(output_filename, ".astc") || ends_with(output_filename, ".ktx")))
		{
			const char *eptr = strrchr(output_filename.c_str(), '.');
			eptr = eptr ? eptr : "";
			print_error("ERROR: Unknown compressed output file type '%s'\n", eptr);
			return 1;
		}
	}

	// Load the uncompressed input file if needed
	if (operation & ASTCENC_STAGE_LD_NCOMP)
	{
		// A cropped image must be flipped after selecting the region
		bool is_y_flip_needed = cli_config.y_flip && !cli_config.is_crop_requested;
		image_uncomp_in_storage = load_uncomp_file(
		    input_filename.c_str(), cli_config.array_size, is_y_flip_needed,
		    image_uncomp_in_is_hdr, image_uncomp_in_component_count);
		image_uncomp_in = image_uncomp_in_storage.get();
		if (!image_uncomp_in)
		{
			print_error("ERROR: Failed to load uncompressed image file\n");
			return 1;
		}

		if (cli_config.is_crop_requested)
		{
			error = image_crop_view(*image_uncomp_in, cli_config, crop_slices, image_crop);
			if (error)
			{
				return 1;
			}

			image_uncomp_in = &image_crop;
			if (cli_config.y_flip)
			{
				unsigned int bitness = 32;
				if (image_crop.data_type == ASTCENC_TYPE_U8)
				{
					bitness = 8;
				}
				else if (image_crop.data_type == ASTCENC_TYPE_F16)
				{
					bitness = 16;
				}

				auto image_flipped = alloc_image(bitness, image_crop.dim_x, image_crop.dim_y, image_crop.dim_z);
				if (!image_flipped)
				{
					print_error("ERROR: Failed to allocate flipped image\n");
					return 1;
				}

				size_t row_bytes = image_crop.dim_x * 4 * (bitness / 8);
				for (size_t z = 0; z < image_crop.dim_z; z++)
				{
					auto* source = static_cast<uint8_t*>(image_crop.data[z]);
					auto* target = static_cast<uint8_t*>(image_flipped->data[z]);
					for (size_t y = 0; y < image_crop.dim_y; y++)
					{
						memcpy(target + y * row_bytes,
						       source + (image_crop.dim_y - y - 1) * image_crop.row_stride, row_bytes);
					}
				}

				image_uncomp_in_storage = std::move(image_flipped);
				image_uncomp_in = image_uncomp_in_storage.get();
			}
		}

		// Check the selected depth so a single cropped plane can use 2D blocks
		if ((cli_config.array_size > 1) && (config.block_z == 1) && (image_uncomp_in->dim_z > 1))
		{
			print_error("ERROR: -zdim with 3D input data for a 2D output format\n");
			return 1;
		}

		if (preprocess != ASTCENC_PP_NONE)
		{
			// Use float storage to preserve fractional color values during preprocessing
			auto image_pp = alloc_image(32,
			                            image_uncomp_in->dim_x,
			                            image_uncomp_in->dim_y,
			                            image_uncomp_in->dim_z);
			if (!image_pp)
			{
				print_error("ERROR: Failed to allocate preprocessed image\n");
				return 1;
			}

			if (preprocess == ASTCENC_PP_NORMALIZE)
			{
				image_preprocess_normalize(*image_uncomp_in, *image_pp);
			}

			if (preprocess == ASTCENC_PP_PREMULTIPLY)
			{
				image_preprocess_premultiply(*image_uncomp_in, *image_pp,
				                             config.profile);
			}

			image_uncomp_in_storage = std::move(image_pp);
			image_uncomp_in = image_uncomp_in_storage.get();
		}

		if (!cli_config.silentmode)
		{
			printf("Source image\n");
			printf("============\n\n");
			printf("    Source:                     %s\n", input_filename.c_str());
			printf("    Color profile:              %s\n", image_uncomp_in_is_hdr ? "HDR" : "LDR");
			if (image_uncomp_in->dim_z > 1)
			{
				printf("    Dimensions:                 3D, %zux%zux%zu\n",
				       image_uncomp_in->dim_x, image_uncomp_in->dim_y, image_uncomp_in->dim_z);
			}
			else
			{
				printf("    Dimensions:                 2D, %zux%zu\n",
				       image_uncomp_in->dim_x, image_uncomp_in->dim_y);
			}
			printf("    Components:                 %d\n\n", image_uncomp_in_component_count);
		}
	}

	// Determine decompression output bitness, if limited by file type
	bool is_ldr_exposure_output = false;
	int out_bitness = 0;
	if (operation & ASTCENC_STAGE_DECOMPRESS)
	{
		out_bitness = get_output_filename_enforced_bitness(output_filename.c_str());
		if (out_bitness == 0)
		{
			bool is_hdr = (config.profile == ASTCENC_PRF_HDR) ||
			              (config.profile == ASTCENC_PRF_HDR_RGB_LDR_A);
			if (is_hdr)
			{
				out_bitness = 16;
			}
			else
			{
				out_bitness = 8;
			}
		}

		// Preserve HDR values until after quality metrics and exposure tone mapping
		is_ldr_exposure_output = (operation == ASTCENC_OP_TEST) && image_uncomp_in_is_hdr &&
		                         (out_bitness == 8) && !is_null;
		if (is_ldr_exposure_output)
		{
			out_bitness = 16;
		}

		// If decompressed output is unorm8 then force the decode_unorm8 heuristics for compression
		if (out_bitness == 8)
		{
			config.flags |= ASTCENC_FLG_USE_DECODE_UNORM8;
		}
	}

	astcenc_context* codec_context_raw { nullptr };
	codec_status = astcenc_context_alloc(&config, cli_config.thread_count, &codec_context_raw, nullptr);
	if (codec_status != ASTCENC_SUCCESS)
	{
		print_error("ERROR: Codec context alloc failed: %s\n", astcenc_get_error_string(codec_status));
		return 1;
	}
	codec_context.reset(codec_context_raw);

	double image_size = 0.0;
	if (image_uncomp_in)
	{
		image_size = static_cast<double>(image_uncomp_in->dim_x) *
		             static_cast<double>(image_uncomp_in->dim_y) *
		             static_cast<double>(image_uncomp_in->dim_z);
	}
	else
	{
		image_size = static_cast<double>(image_comp.dim_x) *
		             static_cast<double>(image_comp.dim_y) *
		             static_cast<double>(image_comp.dim_z);
	}

	// Compress an image
	double compression_time = 0.0;
	if (operation & ASTCENC_STAGE_COMPRESS)
	{
		print_astcenc_config(cli_config, config);

		size_t blocks_x = astc::get_block_count_safe(image_uncomp_in->dim_x, config.block_x);
		size_t blocks_y = astc::get_block_count_safe(image_uncomp_in->dim_y, config.block_y);
		size_t blocks_z = astc::get_block_count_safe(image_uncomp_in->dim_z, config.block_z);

		bool overflow { false };

		size_t buffer_size = astc::mul_safe(blocks_x, blocks_y, overflow);
		buffer_size = astc::mul_safe(buffer_size, blocks_z, overflow);
		buffer_size = astc::mul_safe(buffer_size, 16, overflow);
		if (overflow)
		{
			print_error("ERROR: Image memory size overflow\n");
			return 1;
		}

		image_comp.data.resize(buffer_size);

		compression_workload work;
		work.context = codec_context.get();
		work.image = image_uncomp_in;
		work.swizzle = cli_config.swz_encode;
		work.data_out = image_comp.data.data();
		work.data_len = buffer_size;
		work.error = ASTCENC_SUCCESS;

		// Only launch worker threads for multi-threaded use - it makes basic single-threaded
		// profiling and debugging a little less convoluted
		double start_compression_time = get_time();

		if (config.progress_callback)
		{
			printf("Compression\n");
			printf("===========\n");
			printf("\n");
		}

		if (cli_config.thread_count > 1)
		{
			launch_threads("Compression", cli_config.thread_count,
			               compression_workload_runner, &work);
		}
		else
		{
			work.error = astcenc_compress_image(
			    work.context, work.image, &work.swizzle,
			    work.data_out, work.data_len, 0);
		}

		astcenc_compress_reset(codec_context.get());

		if (config.progress_callback)
		{
			printf("\n\n");
		}

		compression_time = get_time() - start_compression_time;

		if (work.error != ASTCENC_SUCCESS)
		{
			print_error("ERROR: Codec compress failed: %s\n",
			            astcenc_get_error_string(work.error));
			return 1;
		}

		image_comp.block_x = config.block_x;
		image_comp.block_y = config.block_y;
		image_comp.block_z = config.block_z;
		image_comp.dim_x = image_uncomp_in->dim_x;
		image_comp.dim_y = image_uncomp_in->dim_y;
		image_comp.dim_z = image_uncomp_in->dim_z;
	}

	// Decompress an image
	double decompression_time = 0.0;
	bool is_decompression_warning = false;
	if (operation & ASTCENC_STAGE_DECOMPRESS)
	{
		image_decomp_out = alloc_image(
		    out_bitness, image_comp.dim_x, image_comp.dim_y, image_comp.dim_z);
		if (!image_decomp_out)
		{
			print_error("ERROR: Image memory size overflow\n");
			return 1;
		}

		decompression_workload work;
		work.context = codec_context.get();
		work.data = image_comp.data.data();
		work.data_len = image_comp.data.size();
		work.image_out = image_decomp_out.get();
		work.swizzle = cli_config.swz_decode;
		work.error = ASTCENC_SUCCESS;

		// Only launch worker threads for multi-threaded use - it makes basic single-threaded
		// profiling and debugging a little less convoluted
		double start_decompression_time = get_time();

		if (cli_config.thread_count > 1)
		{
			launch_threads("Decompression", cli_config.thread_count,
			               decompression_workload_runner, &work);
		}
		else
		{
			work.error = astcenc_decompress_image(
			    work.context, work.data, work.data_len,
			    work.image_out, &work.swizzle, 0);
		}

		astcenc_decompress_reset(codec_context.get());

		decompression_time = get_time() - start_decompression_time;


		astcenc_error decode_status = work.error.load();
		if (decode_status == ASTCENC_ERR_BAD_BLOCK)
		{
			print_error("WARNING: Invalid or unsupported blocks decoded as error colors\n");
			is_decompression_warning = true;
		}
		else if (decode_status != ASTCENC_SUCCESS)
		{
			print_error("ERROR: Codec decompress failed: %s\n",
			            astcenc_get_error_string(decode_status));
			return 1;
		}
	}

	// Print metrics in comparison mode
	if (operation & ASTCENC_STAGE_COMPARE)
	{
		bool is_normal_map = config.flags & ASTCENC_FLG_MAP_NORMAL;

		// Use the original image's exposure range for both metrics and preview files
		if (image_uncomp_in_is_hdr && cli_config.is_hdr_fstop_auto)
		{
			int fstop = compute_hdr_exposure(image_uncomp_in);
			cli_config.low_fstop = fstop - 2;
			cli_config.high_fstop = fstop + 2;
		}

		compute_error_metrics(
		    image_uncomp_in_is_hdr, is_normal_map,
		    image_uncomp_in_component_count,
		    image_uncomp_in, image_decomp_out.get(),
		    cli_config.low_fstop, cli_config.high_fstop);
	}

	// Store compressed image
	if (operation & ASTCENC_STAGE_ST_COMP)
	{
		if (ends_with(output_filename, ".astc"))
		{
			error = store_cimage(image_comp, output_filename.c_str());
			if (error)
			{
				print_error("ERROR: Failed to store compressed image\n");
				return 1;
			}
		}
		else if (ends_with(output_filename, ".ktx"))
		{
			bool srgb = profile == ASTCENC_PRF_LDR_SRGB;
			error = store_ktx_compressed_image(image_comp, output_filename.c_str(), srgb);
			if (error)
			{
				print_error("ERROR: Failed to store compressed image\n");
				return 1;
			}
		}
		else
		{
			if (!is_null)
			{
				print_error("ERROR: Unknown compressed output file type\n");
				return 1;
			}
		}
	}

	// Store decompressed image
	if (operation & ASTCENC_STAGE_ST_NCOMP)
	{
		if (!is_null)
		{
			bool is_store_error;
			if (is_ldr_exposure_output)
			{
				is_store_error = store_ldr_exposures(*image_decomp_out, output_filename, cli_config);
			}
			else
			{
				is_store_error = store_ncimage(image_decomp_out.get(), output_filename.c_str(),
				                              cli_config.y_flip);
			}

			if (is_store_error)
			{
				print_error("ERROR: Failed to write output image %s\n", output_filename.c_str());
				return 1;
			}
		}
	}

#if defined(ASTCENC_DIAGNOSTICS)
	// Store diagnostic images
	if (cli_config.diagnostic_images && !is_null)
	{
		print_diagnostic_images(codec_context.get(), image_comp, output_filename);
	}
#endif

	if ((operation & ASTCENC_STAGE_COMPARE) || (!cli_config.silentmode))
	{
		double end_time = get_time();
		double total_time = end_time - start_time;

		printf("Performance metrics\n");
		printf("===================\n\n");
		printf("    Total time:                %8.4f s\n", total_time);

		if (operation & ASTCENC_STAGE_COMPRESS)
		{
			double compression_rate = image_size / (compression_time * 1000000.0);

			printf("    Coding time:               %8.4f s\n", compression_time);
			printf("    Coding rate:               %8.4f MT/s\n", compression_rate);
		}

		if (operation & ASTCENC_STAGE_DECOMPRESS)
		{
			double decompression_rate = image_size / (decompression_time * 1000000.0);
			printf("    Decoding time:             %8.4f s\n", decompression_time);
			printf("    Decoding rate:             %8.4f MT/s\n", decompression_rate);
		}
	}

#if defined(ASTCENC_RDO_SIZE)
	if ((operation & ASTCENC_STAGE_COMPARE) && (config.lz_rdo_lambda > 0.0f))
	{
		bool is_metrics_error = print_compression_metrics(image_comp);
		if (is_metrics_error)
		{
			return 1;
		}
	}
#endif

	if (is_decompression_warning)
	{
		return 2;
	}

	return 0;
}
