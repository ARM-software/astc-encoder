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
 * @brief Public API implementation for a runtime dispatch build.
 *
 * This module implements the public API of a runtime dispatch build. It
 * detects what the host CPU supports, picks the best codec variant linked into
 * the binary, and forwards every entry point to it.
 *
 * It is built without any extended ISA support, so that detection itself can
 * never execute an instruction the host does not have.
 */

#include "astcenc_dispatch.h"
#include "astcenc_dispatch_variants.h"

#if defined(__x86_64__) || defined(_M_X64) || defined(__i386__) || defined(_M_IX86)
#define ASTCENC_DISPATCH_X86 1
#else
#define ASTCENC_DISPATCH_X86 0
#endif

#if defined(__aarch64__) || defined(_M_ARM64)
#define ASTCENC_DISPATCH_ARM64 1
#else
#define ASTCENC_DISPATCH_ARM64 0
#endif

#if ASTCENC_DISPATCH_X86
#if !defined(__clang__) && defined(_MSC_VER)
#include <intrin.h>
#else
#include <cpuid.h>
#endif
#elif ASTCENC_DISPATCH_ARM64 && defined(ASTCENC_REQUIRE_NEON_DOTPROD)
#if defined(__linux__)
#include <sys/auxv.h>
#include <asm/hwcap.h>
#define ASTCENC_DISPATCH_DOTPROD_PROBE 1
#elif defined(_WIN32)
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
#define ASTCENC_DISPATCH_DOTPROD_PROBE 1
#elif defined(__APPLE__)
#include <sys/sysctl.h>
#define ASTCENC_DISPATCH_DOTPROD_PROBE 1
#elif defined(__FreeBSD__)
#include <sys/auxv.h>
#include <machine/elf.h>
#if !defined(HWCAP_ASIMDDP)
#define HWCAP_ASIMDDP (1 << 20)
#endif
#define ASTCENC_DISPATCH_DOTPROD_PROBE 1
#endif
#endif

#if !defined(ASTCENC_DISPATCH_DOTPROD_PROBE)
#define ASTCENC_DISPATCH_DOTPROD_PROBE 0
#endif

// Declare the table accessor exported by every variant linked in
#define ASTCENC_DISPATCH_VARIANT(vns, vname, visa) \
	extern "C" const astcenc_dispatch* ASTCENC_DISPATCH_GET(vns)();
ASTCENC_DISPATCH_VARIANTS
#undef ASTCENC_DISPATCH_VARIANT

namespace
{

#if ASTCENC_DISPATCH_X86

/**
 * @brief Read one CPUID leaf and subleaf.
 *
 * @param      leaf      The CPUID leaf to read.
 * @param      subleaf   The CPUID subleaf to read.
 * @param[out] data      The returned EAX, EBX, ECX, and EDX values.
 *
 * @return @c true if the leaf was readable.
 */
bool read_cpuid(
	unsigned int leaf,
	unsigned int subleaf,
	unsigned int data[4]
) {
#if !defined(__clang__) && defined(_MSC_VER)
	int values[4];
	__cpuid(values, 0);
	if (static_cast<unsigned int>(values[0]) < leaf)
	{
		return false;
	}

	__cpuidex(values, static_cast<int>(leaf), static_cast<int>(subleaf));
	for (unsigned int i = 0; i < 4; i++)
	{
		data[i] = static_cast<unsigned int>(values[i]);
	}

	return true;
#else
	return __get_cpuid_count(leaf, subleaf, &data[0], &data[1], &data[2], &data[3]) != 0;
#endif
}

/**
 * @brief Read the XCR0 register, which reports the state the OS will preserve.
 *
 * Feature bits in CPUID only mean the silicon can run the instructions. Wide
 * vector state is also lost across a context switch unless the OS enabled it,
 * so XCR0 must agree before a variant using those registers can be selected.
 *
 * @return The low 32 bits of XCR0, or zero if XCR0 cannot be read.
 */
unsigned int read_xcr0()
{
	unsigned int data[4];
	if (!read_cpuid(1, 0, data))
	{
		return 0;
	}

	// OSXSAVE = Bank 1, ECX, bit 27; without it XGETBV is not available
	if ((data[2] & (1u << 27)) == 0)
	{
		return 0;
	}

#if !defined(__clang__) && defined(_MSC_VER)
	return static_cast<unsigned int>(_xgetbv(0));
#else
	unsigned int eax, edx;
	__asm__ volatile("xgetbv" : "=a"(eax), "=d"(edx) : "c"(0));
	return eax;
#endif
}

/**
 * @brief Detect the best x86 ISA the host can run.
 *
 * @return The detected ISA.
 */
astcenc_dispatch_isa detect_host_isa()
{
	unsigned int leaf1[4]{0, 0, 0, 0};
	if (!read_cpuid(1, 0, leaf1))
	{
		return ASTCENC_DISPATCH_ISA_NONE;
	}

	// SSE4.1 = Bank 1, ECX, bit 19; POPCNT = bit 23; F16C = bit 29
	bool has_sse41 = (leaf1[2] & (1u << 19)) != 0;
	bool has_popcnt = (leaf1[2] & (1u << 23)) != 0;
	bool has_f16c = (leaf1[2] & (1u << 29)) != 0;

	if (!has_sse41 || !has_popcnt)
	{
		return ASTCENC_DISPATCH_ISA_NONE;
	}

	unsigned int leaf7[4]{0, 0, 0, 0};
	if (!read_cpuid(7, 0, leaf7))
	{
		return ASTCENC_DISPATCH_ISA_SSE41;
	}

	// BMI1 and BMI2 = Bank 7, EBX, bits 3 and 8; AVX2 = bit 5
	bool has_bmi = (leaf7[1] & (1u << 3)) != 0 && (leaf7[1] & (1u << 8)) != 0;
	bool has_avx2 = (leaf7[1] & (1u << 5)) != 0;

	// AVX-512 F/DQ/BW/VL are Bank 7 EBX; VBMI and VNNI are Bank 7 ECX
	bool has_avx512 = (leaf7[1] & (1u << 16)) != 0 &&
	                  (leaf7[1] & (1u << 17)) != 0 &&
	                  (leaf7[1] & (1u << 30)) != 0 &&
	                  (leaf7[1] & (1u << 31)) != 0 &&
	                  (leaf7[2] & (1u << 1)) != 0 &&
	                  (leaf7[2] & (1u << 11)) != 0;

	unsigned int xcr0 = read_xcr0();

	// XMM and YMM state (XCR0 bits 1 and 2)
	bool os_avx = (xcr0 & 0x6) == 0x6;

	// XMM, YMM, and ZMM state (XCR0 bits 1, 2, 5, 6, and 7)
	bool os_avx512 = (xcr0 & 0xE6) == 0xE6;

	if (has_avx512 && has_bmi && has_f16c && os_avx512)
	{
		return ASTCENC_DISPATCH_ISA_AVX512;
	}

	if (has_avx2 && has_bmi && has_f16c && os_avx)
	{
		return ASTCENC_DISPATCH_ISA_AVX2;
	}

	return ASTCENC_DISPATCH_ISA_SSE41;
}

#elif ASTCENC_DISPATCH_ARM64

/**
 * @brief Detect the best Arm ISA the host can run.
 *
 * NEON is mandatory on AArch64, so the only question is whether the host has
 * the extensions the NEON variant was built to require.
 *
 * @return The detected ISA.
 */
astcenc_dispatch_isa detect_host_isa()
{
#if defined(ASTCENC_REQUIRE_NEON_DOTPROD)
#if !ASTCENC_DISPATCH_DOTPROD_PROBE
	return ASTCENC_DISPATCH_ISA_NONE;
#elif defined(__linux__)
	if ((getauxval(AT_HWCAP) & HWCAP_ASIMDDP) == 0)
	{
		return ASTCENC_DISPATCH_ISA_NONE;
	}
#elif defined(_WIN32)
	// Use the documented feature number so this also builds with older SDK headers
	constexpr DWORD dot_product_feature = 43;
	if (!IsProcessorFeaturePresent(dot_product_feature))
	{
		return ASTCENC_DISPATCH_ISA_NONE;
	}
#elif defined(__APPLE__)
	int has_dotprod = 0;
	size_t has_dotprod_size = sizeof(has_dotprod);
	if (sysctlbyname("hw.optional.arm.FEAT_DotProd", &has_dotprod,
	                 &has_dotprod_size, nullptr, 0) != 0 ||
	    !has_dotprod)
	{
		return ASTCENC_DISPATCH_ISA_NONE;
	}
#elif defined(__FreeBSD__)
	unsigned long hwcap = 0;
	if (elf_aux_info(AT_HWCAP, &hwcap, static_cast<int>(sizeof(hwcap))) != 0 ||
	    (hwcap & HWCAP_ASIMDDP) == 0)
	{
		return ASTCENC_DISPATCH_ISA_NONE;
	}
#endif
#endif

	return ASTCENC_DISPATCH_ISA_NEON;
}

#else

/**
 * @brief Detect the best ISA the host can run.
 *
 * @return The detected ISA, which is always @c ASTCENC_DISPATCH_ISA_NONE on
 *         architectures without a SIMD backend.
 */
astcenc_dispatch_isa detect_host_isa()
{
	return ASTCENC_DISPATCH_ISA_NONE;
}

#endif

/**
 * @brief Pick the best variant that the host can run.
 *
 * @return The selected variant, or @c nullptr if no linked variant can run on
 *         this host.
 */
const astcenc_dispatch* select_variant()
{
	astcenc_dispatch_isa host_isa = detect_host_isa();
	const astcenc_dispatch* best = nullptr;

#define ASTCENC_DISPATCH_VARIANT(vns, vname, visa) \
	{ \
		const astcenc_dispatch* candidate = ASTCENC_DISPATCH_GET(vns)(); \
		if ((candidate->isa <= host_isa) && \
		    ((best == nullptr) || (candidate->isa > best->isa))) \
		{ \
			best = candidate; \
		} \
	}
	ASTCENC_DISPATCH_VARIANTS
#undef ASTCENC_DISPATCH_VARIANT

	return best;
}

/**
 * @brief Get the selected variant, detecting the host on first use.
 *
 * @return The selected variant, or @c nullptr if no linked variant can run.
 */
const astcenc_dispatch* variant()
{
	// Thread-safe initialization on first use, guaranteed by the language
	static const astcenc_dispatch* selected = select_variant();
	return selected;
}

}

/* See header for documentation. */
extern "C" const char* astcenc_dispatch_isa_name()
{
	const astcenc_dispatch* dispatch = variant();
	return dispatch ? dispatch->isa_name : "none supported";
}

/* See header for documentation. */
astcenc_error astcenc_config_init(
	astcenc_profile profile,
	unsigned int block_x,
	unsigned int block_y,
	unsigned int block_z,
	float quality,
	unsigned int flags,
	astcenc_config* config
) {
	const astcenc_dispatch* dispatch = variant();
	if (!dispatch)
	{
		return ASTCENC_ERR_NOT_IMPLEMENTED;
	}

	return dispatch->config_init(profile, block_x, block_y, block_z, quality, flags, config);
}

/* See header for documentation. */
astcenc_error astcenc_context_alloc(
	const astcenc_config* config,
	size_t thread_count,
	astcenc_context** context,
	const astcenc_context* parent_context
) {
	const astcenc_dispatch* dispatch = variant();
	if (!dispatch)
	{
		return ASTCENC_ERR_NOT_IMPLEMENTED;
	}

	void* allocated = nullptr;
	astcenc_error status = dispatch->context_alloc(
		config, thread_count, &allocated, parent_context);

	*context = reinterpret_cast<astcenc_context*>(allocated);
	return status;
}

/* See header for documentation. */
astcenc_error astcenc_compress_image(
	astcenc_context* context,
	astcenc_image* image,
	const astcenc_swizzle* swizzle,
	uint8_t* data_out,
	size_t data_len,
	size_t thread_index
) {
	const astcenc_dispatch* dispatch = variant();
	if (!dispatch)
	{
		return ASTCENC_ERR_NOT_IMPLEMENTED;
	}

	return dispatch->compress_image(context, image, swizzle, data_out, data_len, thread_index);
}

/* See header for documentation. */
astcenc_error astcenc_compress_reset(
	astcenc_context* context
) {
	const astcenc_dispatch* dispatch = variant();
	if (!dispatch)
	{
		return ASTCENC_ERR_NOT_IMPLEMENTED;
	}

	return dispatch->compress_reset(context);
}

/* See header for documentation. */
astcenc_error astcenc_compress_cancel(
	astcenc_context* context
) {
	const astcenc_dispatch* dispatch = variant();
	if (!dispatch)
	{
		return ASTCENC_ERR_NOT_IMPLEMENTED;
	}

	return dispatch->compress_cancel(context);
}

/* See header for documentation. */
astcenc_error astcenc_decompress_image(
	astcenc_context* context,
	const uint8_t* data,
	size_t data_len,
	astcenc_image* image_out,
	const astcenc_swizzle* swizzle,
	size_t thread_index
) {
	const astcenc_dispatch* dispatch = variant();
	if (!dispatch)
	{
		return ASTCENC_ERR_NOT_IMPLEMENTED;
	}

	return dispatch->decompress_image(
		context, data, data_len, image_out, swizzle, thread_index);
}

/* See header for documentation. */
astcenc_error astcenc_decompress_reset(
	astcenc_context* context
) {
	const astcenc_dispatch* dispatch = variant();
	if (!dispatch)
	{
		return ASTCENC_ERR_NOT_IMPLEMENTED;
	}

	return dispatch->decompress_reset(context);
}

/* See header for documentation. */
void astcenc_context_free(
	astcenc_context* context
) {
	const astcenc_dispatch* dispatch = variant();
	if (!dispatch)
	{
		return;
	}

	dispatch->context_free(context);
}

/* See header for documentation. */
astcenc_error astcenc_get_block_info(
	astcenc_context* context,
	const uint8_t data[16],
	astcenc_block_info* info
) {
	const astcenc_dispatch* dispatch = variant();
	if (!dispatch)
	{
		return ASTCENC_ERR_NOT_IMPLEMENTED;
	}

	return dispatch->get_block_info(context, data, info);
}

/* See header for documentation. */
const char* astcenc_get_error_string(
	astcenc_error status
) {
	const astcenc_dispatch* dispatch = variant();
	if (!dispatch)
	{
		return "ASTCENC_ERR_NOT_IMPLEMENTED";
	}

	return dispatch->get_error_string(status);
}
