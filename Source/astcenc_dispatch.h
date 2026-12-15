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
 * @brief Entry point table declarations for runtime ISA dispatch.
 *
 * This module declares the table of codec entry points that one namespaced
 * build of the codec exports, and the ISA that a host must support to run it.
 */

#if !defined(ASTCENC_DISPATCH_INCLUDED)
#define ASTCENC_DISPATCH_INCLUDED

#include <cstddef>
#include <cstdint>

#include "astcenc.h"

/**
 * @brief The ISA a codec variant needs, ordered worst to best.
 *
 * Dispatch picks the highest supported value, so the order is the preference
 * order. Arm and x86 variants never coexist in one binary, so a single
 * ordering covers both.
 */
enum astcenc_dispatch_isa
{
	ASTCENC_DISPATCH_ISA_NONE,
	ASTCENC_DISPATCH_ISA_NEON,
	ASTCENC_DISPATCH_ISA_SSE41,
	ASTCENC_DISPATCH_ISA_AVX2,
	ASTCENC_DISPATCH_ISA_AVX512
};

/**
 * @brief The entry points of one namespaced build of the codec.
 *
 * Contexts are held as @c void* because each variant has its own
 * @c astcenc_context type, and the layout differs with the vector width. The
 * pointer is only ever passed back to the variant that returned it.
 */
struct astcenc_dispatch
{
	/** @brief The name of the ISA, as used in the build artifact name. */
	const char* isa_name;

	/** @brief The ISA the host must support to run this variant. */
	astcenc_dispatch_isa isa;

	/** @brief Populate a codec config based on default settings. */
	astcenc_error (*config_init)(
		astcenc_profile profile,
		unsigned int block_x,
		unsigned int block_y,
		unsigned int block_z,
		float quality,
		unsigned int flags,
		astcenc_config* config);

	/** @brief Allocate a new codec context based on a config. */
	astcenc_error (*context_alloc)(
		const astcenc_config* config,
		size_t thread_count,
		void** context,
		const void* parent_context);

	/** @brief Compress an image. */
	astcenc_error (*compress_image)(
		void* context,
		astcenc_image* image,
		const astcenc_swizzle* swizzle,
		uint8_t* data_out,
		size_t data_len,
		size_t thread_index);

	/** @brief Reset the codec state for a new compression. */
	astcenc_error (*compress_reset)(
		void* context);

	/** @brief Cancel any pending compression operation. */
	astcenc_error (*compress_cancel)(
		void* context);

	/** @brief Decompress an image. */
	astcenc_error (*decompress_image)(
		void* context,
		const uint8_t* data,
		size_t data_len,
		astcenc_image* image_out,
		const astcenc_swizzle* swizzle,
		size_t thread_index);

	/** @brief Reset the codec state for a new decompression. */
	astcenc_error (*decompress_reset)(
		void* context);

	/** @brief Free the compressor context. */
	void (*context_free)(
		void* context);

	/** @brief Provide a high level summary of a block's encoding. */
	astcenc_error (*get_block_info)(
		void* context,
		const uint8_t data[16],
		astcenc_block_info* info);

	/** @brief Get a printable string for a specific status code. */
	const char* (*get_error_string)(
		astcenc_error status);
};

/**
 * @brief Get the name of the ISA variant that dispatch selected.
 *
 * @return The ISA name, as used in the build artifact name, or a note that no
 *         linked variant can run on this host.
 */
extern "C" const char* astcenc_dispatch_isa_name();

// Build the name of the table accessor that a variant exports. The namespace
// name is unique per variant, so the accessor name is too.
#define ASTCENC_DISPATCH_PASTE2(a, b) a ## b
#define ASTCENC_DISPATCH_PASTE(a, b) ASTCENC_DISPATCH_PASTE2(a, b)
#define ASTCENC_DISPATCH_GET(ns) ASTCENC_DISPATCH_PASTE(astcenc_dispatch_get_, ns)

#endif
