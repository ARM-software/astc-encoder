// SPDX-License-Identifier: Apache-2.0
// ----------------------------------------------------------------------------
// Copyright 2026 Arm Limited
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
 * @brief Entry point table export for one codec variant.
 *
 * This module exports the entry point table of one namespaced build of the
 * codec. It is compiled once per variant, with that variant's namespace.
 *
 * It is built without any extended ISA support, because the dispatch layer
 * reads the table before it knows whether the host can run the variant. Only
 * the entry points in the table need the ISA the variant was built for.
 */

#include "astcenc_dispatch.h"

#if !defined(ASTCENC_NS)
	#error "astcenc_dispatch_variant.cpp requires ASTCENC_NS to be defined"
#endif

#if !defined(ASTCENC_DISPATCH_ISA) || !defined(ASTCENC_DISPATCH_NAME)
	#error "astcenc_dispatch_variant.cpp requires the variant ISA and name"
#endif

namespace
{

/** @brief The context type of the variant this file was built for. */
using variant_context = ASTCENC_NS::astcenc_context;

/**
 * @brief Recover the variant context from the pointer handed out by dispatch.
 *
 * @param context   The context, as returned by this variant's context_alloc.
 *
 * @return The context typed for this variant.
 */
variant_context* to_context(
	void* context
) {
	return reinterpret_cast<variant_context*>(context);
}

/**
 * @brief Allocate a new codec context based on a config.
 *
 * @param[in]  config           Codec config.
 * @param      thread_count     Thread count to configure for.
 * @param[out] context          Location to store an opaque context pointer.
 * @param[in]  parent_context   Optional parent context to inherit tables from.
 *
 * @return @c ASTCENC_SUCCESS on success, or an error if allocation failed.
 */
astcenc_error context_alloc(
	const astcenc_config* config,
	size_t thread_count,
	void** context,
	const void* parent_context
) {
	variant_context* allocated = nullptr;
	astcenc_error status = ASTCENC_NS::astcenc_context_alloc(
		config, thread_count, &allocated,
		reinterpret_cast<const variant_context*>(parent_context));

	*context = allocated;
	return status;
}

/**
 * @brief Compress an image.
 *
 * @param         context        Codec context.
 * @param[in,out] image          An input image, in 2D slices.
 * @param         swizzle        Compression data swizzle.
 * @param[out]    data_out       Pointer to output data array.
 * @param         data_len       Length of the output data array.
 * @param         thread_index   Thread index of the calling thread.
 *
 * @return @c ASTCENC_SUCCESS on success, or an error if compression failed.
 */
astcenc_error compress_image(
	void* context,
	astcenc_image* image,
	const astcenc_swizzle* swizzle,
	uint8_t* data_out,
	size_t data_len,
	size_t thread_index
) {
	return ASTCENC_NS::astcenc_compress_image(
		to_context(context), image, swizzle, data_out, data_len, thread_index);
}

/**
 * @brief Reset the codec state for a new compression.
 *
 * @param context   Codec context.
 *
 * @return @c ASTCENC_SUCCESS on success, or an error if reset failed.
 */
astcenc_error compress_reset(
	void* context
) {
	return ASTCENC_NS::astcenc_compress_reset(to_context(context));
}

/**
 * @brief Cancel any pending compression operation.
 *
 * @param context   Codec context.
 *
 * @return @c ASTCENC_SUCCESS on success, or an error if cancellation failed.
 */
astcenc_error compress_cancel(
	void* context
) {
	return ASTCENC_NS::astcenc_compress_cancel(to_context(context));
}

/**
 * @brief Decompress an image.
 *
 * @param         context        Codec context.
 * @param[in]     data           Pointer to compressed data.
 * @param         data_len       Length of the compressed data, in bytes.
 * @param[in,out] image_out      Output image.
 * @param         swizzle        Decompression data swizzle.
 * @param         thread_index   Thread index of the calling thread.
 *
 * @return @c ASTCENC_SUCCESS on success, or an error if decompression failed.
 */
astcenc_error decompress_image(
	void* context,
	const uint8_t* data,
	size_t data_len,
	astcenc_image* image_out,
	const astcenc_swizzle* swizzle,
	size_t thread_index
) {
	return ASTCENC_NS::astcenc_decompress_image(
		to_context(context), data, data_len, image_out, swizzle, thread_index);
}

/**
 * @brief Reset the codec state for a new decompression.
 *
 * @param context   Codec context.
 *
 * @return @c ASTCENC_SUCCESS on success, or an error if reset failed.
 */
astcenc_error decompress_reset(
	void* context
) {
	return ASTCENC_NS::astcenc_decompress_reset(to_context(context));
}

/**
 * @brief Free the compressor context.
 *
 * @param context   The codec context.
 */
void context_free(
	void* context
) {
	ASTCENC_NS::astcenc_context_free(to_context(context));
}

/**
 * @brief Provide a high level summary of a block's encoding.
 *
 * @param      context   Codec context.
 * @param      data      One block of compressed ASTC data.
 * @param[out] info      The output info structure to populate.
 *
 * @return @c ASTCENC_SUCCESS if the block was decoded, or an error otherwise.
 */
astcenc_error get_block_info(
	void* context,
	const uint8_t data[16],
	astcenc_block_info* info
) {
	return ASTCENC_NS::astcenc_get_block_info(to_context(context), data, info);
}

/** @brief The entry point table for this variant. */
constexpr astcenc_dispatch table {
	.isa_name = ASTCENC_DISPATCH_NAME,
	.isa = static_cast<astcenc_dispatch_isa>(ASTCENC_DISPATCH_ISA),
	.config_init = &ASTCENC_NS::astcenc_config_init,
	.context_alloc = &context_alloc,
	.compress_image = &compress_image,
	.compress_reset = &compress_reset,
	.compress_cancel = &compress_cancel,
	.decompress_image = &decompress_image,
	.decompress_reset = &decompress_reset,
	.context_free = &context_free,
	.get_block_info = &get_block_info,
	.get_error_string = &ASTCENC_NS::astcenc_get_error_string
};

}

/**
 * @brief Get the entry point table for this variant.
 *
 * @return The table, which is valid for the lifetime of the program.
 */
extern "C" const astcenc_dispatch* ASTCENC_DISPATCH_GET(ASTCENC_NS)()
{
	return &table;
}
