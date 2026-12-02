// SPDX-License-Identifier: Apache-2.0
// ----------------------------------------------------------------------------
// Copyright 2020-2026 Arm Limited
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
 * @brief Application entry point.
 *
 * This module contains the first command line entry point veneer, used to
 * validate that the host extended ISA availability matches the tool build.
 * It is compiled without any extended ISA support so it's guaranteed to be
 * executable without any invalid instruction errors.
 */

#include <cstdio>

/**
 * @brief The main veneer entry point.
 *
 * @param argc   The number of arguments.
 * @param argv   The vector of arguments.
 *
 * @return 0 on success, non-zero otherwise.
 */
int astcenc_main_veneer(
	int argc,
	char **argv);

// x86-64 builds
#if (ASTCENC_SSE > 20)    || (ASTCENC_AVX > 0) || \
    (ASTCENC_POPCNT > 0) || (ASTCENC_F16C > 0)

static bool g_init { false };

/** Does this CPU support SSE 4.1? Set to -1 if not yet initialized. */
static bool g_cpu_has_sse41 { false };

/** @brief Does this CPU support BMI1? */
static bool g_cpu_has_bmi1 { false };

/** @brief Does this CPU support BMI2? */
static bool g_cpu_has_bmi2 { false };

/** Does this CPU support AVX2? Set to -1 if not yet initialized. */
static bool g_cpu_has_avx2 { false };

/** Does this CPU support AVX-512F, with OS ZMM state enabled? */
static bool g_cpu_has_avx512f { false };

/** Does this CPU support AVX-512DQ, with OS ZMM state enabled? */
static bool g_cpu_has_avx512dq { false };

/** Does this CPU support AVX-512BW, with OS ZMM state enabled? */
static bool g_cpu_has_avx512bw { false };

/** Does this CPU support AVX-512VL, with OS ZMM state enabled? */
static bool g_cpu_has_avx512vl { false };

/** Does this CPU support AVX-512 VBMI, with OS ZMM state enabled? */
static bool g_cpu_has_avx512vbmi { false };

/** @brief Does this CPU support AVX-512 VNNI, with OS ZMM state enabled? */
static bool g_cpu_has_avx512vnni { false };

/** Does this CPU support POPCNT? Set to -1 if not yet initialized. */
static bool g_cpu_has_popcnt { false };

/** Does this CPU support F16C? Set to -1 if not yet initialized. */
static bool g_cpu_has_f16c { false };

/* ============================================================================
   Platform code for Visual Studio
============================================================================ */
#if !defined(__clang__) && defined(_MSC_VER)
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
#include <intrin.h>

/**
 * @brief Detect platform CPU ISA support and update global trackers.
 */
static void detect_cpu_isa()
{
	int data[4];

	__cpuid(data, 0);
	int num_id = data[0];

	if (num_id >= 1)
	{
		__cpuidex(data, 1, 0);
		// SSE41 = Bank 1, ECX, bit 19
		g_cpu_has_sse41 = data[2] & (1 << 19) ? true : false;
		// POPCNT = Bank 1, ECX, bit 23
		g_cpu_has_popcnt = data[2] & (1 << 23) ? true : false;
		// F16C = Bank 1, ECX, bit 29
		g_cpu_has_f16c = data[2] & (1 << 29) ? true : false;
	}

	if (num_id >= 7)
	{
		__cpuidex(data, 7, 0);
		// BMI1 and BMI2 = Bank 7, EBX, bits 3 and 8
		g_cpu_has_bmi1 = (data[1] & (1 << 3)) != 0;
		g_cpu_has_bmi2 = (data[1] & (1 << 8)) != 0;

		// AVX2 = Bank 7, EBX, bit 5
		g_cpu_has_avx2 = data[1] & (1 << 5) ? true : false;

		// AVX-512 Bank 7: F/DQ/BW/VL are EBX, VBMI is ECX
		// Capture them before the leaf 1 read below overwrites data[]
		bool has_avx512f = (data[1] & (1u << 16)) != 0;
		bool has_avx512dq = (data[1] & (1u << 17)) != 0;
		bool has_avx512bw = (data[1] & (1u << 30)) != 0;
		bool has_avx512vl = (data[1] & (1u << 31)) != 0;
		bool has_avx512vbmi = (data[2] & (1u << 1)) != 0;
		bool has_avx512vnni = (data[2] & (1u << 11)) != 0;

		if (has_avx512f)
		{
			__cpuidex(data, 1, 0);
			bool osxsave = (data[2] & (1 << 27)) != 0;
			if (osxsave)
			{
				// XMM, YMM, and ZMM state (XCR0 bits 1, 2, 5, 6, 7)
				unsigned long long xcr = _xgetbv(0);
				bool os_avx512 = (xcr & 0xE6) == 0xE6;
				g_cpu_has_avx512f = os_avx512 && has_avx512f;
				g_cpu_has_avx512dq = os_avx512 && has_avx512dq;
				g_cpu_has_avx512bw = os_avx512 && has_avx512bw;
				g_cpu_has_avx512vl = os_avx512 && has_avx512vl;
				g_cpu_has_avx512vbmi = os_avx512 && has_avx512vbmi;
				g_cpu_has_avx512vnni = os_avx512 && has_avx512vnni;
			}
		}
	}

	// Ensure state bits are updated before init flag is updated
	MemoryBarrier();
	g_init = true;
}

/* ============================================================================
   Platform code for GCC and Clang
============================================================================ */
#else
#include <cpuid.h>

/**
 * @brief Detect platform CPU ISA support and update global trackers.
 */
static void detect_cpu_isa()
{
	unsigned int data[4];

	if (__get_cpuid_count(1, 0, &data[0], &data[1], &data[2], &data[3]))
	{
		// SSE41 = Bank 1, ECX, bit 19
		g_cpu_has_sse41 = data[2] & (1 << 19) ? true : false;
		// POPCNT = Bank 1, ECX, bit 23
		g_cpu_has_popcnt = data[2] & (1 << 23) ? true : false;
		// F16C = Bank 1, ECX, bit 29
		g_cpu_has_f16c = data[2] & (1 << 29) ? true : false;
	}


	if (__get_cpuid_count(7, 0, &data[0], &data[1], &data[2], &data[3]))
	{
		// BMI1 and BMI2 = Bank 7, EBX, bits 3 and 8
		g_cpu_has_bmi1 = (data[1] & (1 << 3)) != 0;
		g_cpu_has_bmi2 = (data[1] & (1 << 8)) != 0;

		// AVX2 = Bank 7, EBX, bit 5
		g_cpu_has_avx2 = data[1] & (1 << 5) ? true : false;

		// AVX-512 Bank 7: F/DQ/BW/VL are EBX, VBMI is ECX
		// Capture them before the leaf 1 read below overwrites data[].
		bool has_avx512f = (data[1] & (1u << 16)) != 0;
		bool has_avx512dq = (data[1] & (1u << 17)) != 0;
		bool has_avx512bw = (data[1] & (1u << 30)) != 0;
		bool has_avx512vl = (data[1] & (1u << 31)) != 0;
		bool has_avx512vbmi = (data[2] & (1u << 1)) != 0;
		bool has_avx512vnni = (data[2] & (1u << 11)) != 0;

		if (has_avx512f)
		{
			unsigned int eax, edx;
			if (__get_cpuid_count(1, 0, &data[0], &data[1], &data[2], &data[3]) &&
			    (data[2] & (1u << 27)))
			{
				// XMM, YMM, and ZMM state (XCR0 bits 1, 2, 5, 6, 7)
				__asm__ volatile ("xgetbv" : "=a"(eax), "=d"(edx) : "c"(0));
				bool os_avx512 = (eax & 0xE6) == 0xE6;
				g_cpu_has_avx512f = os_avx512 && has_avx512f;
				g_cpu_has_avx512dq = os_avx512 && has_avx512dq;
				g_cpu_has_avx512bw = os_avx512 && has_avx512bw;
				g_cpu_has_avx512vl = os_avx512 && has_avx512vl;
				g_cpu_has_avx512vbmi = os_avx512 && has_avx512vbmi;
				g_cpu_has_avx512vnni = os_avx512 && has_avx512vnni;
			}
		}
	}

	// Ensure state bits are updated before init flag is updated
	__sync_synchronize();
	g_init = true;
}
#endif

#if ASTCENC_POPCNT > 0
/**
 * @brief Run-time detection if the host CPU supports the POPCNT extension.
 *
 * @return @c true if supported, @c false if not.
 */
static bool cpu_supports_popcnt()
{
	if (!g_init)
	{
		detect_cpu_isa();
	}

	return g_cpu_has_popcnt;
}
#endif

#if ASTCENC_F16C > 0
/**
 * @brief Run-time detection if the host CPU supports F16C extension.
 *
 * @return @c true if supported, @c false if not.
 */
static bool cpu_supports_f16c()
{
	if (!g_init)
	{
		detect_cpu_isa();
	}

	return g_cpu_has_f16c;
}
#endif

#if ASTCENC_SSE >= 41
/**
 * @brief Run-time detection if the host CPU supports SSE 4.1 extension.
 *
 * @return @c true if supported, @c false if not.
 */
static bool cpu_supports_sse41()
{
	if (!g_init)
	{
		detect_cpu_isa();
	}

	return g_cpu_has_sse41;
}
#endif

#if ASTCENC_AVX >= 3
/**
 * @brief Run-time detection if the host CPU supports AVX-512F.
 *
 * @return @c true if supported, @c false if not.
 */
static bool cpu_supports_avx512f()
{
	if (!g_init)
	{
		detect_cpu_isa();
	}

	return g_cpu_has_avx512f;
}

/**
 * @brief Run-time detection if the host CPU supports AVX-512DQ.
 *
 * @return @c true if supported, @c false if not.
 */
static bool cpu_supports_avx512dq()
{
	if (!g_init)
	{
		detect_cpu_isa();
	}

	return g_cpu_has_avx512dq;
}

/**
 * @brief Run-time detection if the host CPU supports AVX-512BW.
 *
 * @return @c true if supported, @c false if not.
 */
static bool cpu_supports_avx512bw()
{
	if (!g_init)
	{
		detect_cpu_isa();
	}

	return g_cpu_has_avx512bw;
}

/**
 * @brief Run-time detection if the host CPU supports AVX-512VL.
 *
 * @return @c true if supported, @c false if not.
 */
static bool cpu_supports_avx512vl()
{
	if (!g_init)
	{
		detect_cpu_isa();
	}

	return g_cpu_has_avx512vl;
}

/**
 * @brief Run-time detection if the host CPU supports AVX-512 VBMI.
 *
 * @return @c true if supported, @c false if not.
 */
static bool cpu_supports_avx512vbmi()
{
	if (!g_init)
	{
		detect_cpu_isa();
	}

	return g_cpu_has_avx512vbmi;
}

/**
 * @brief Run-time detection if the host CPU supports AVX-512 VNNI.
 *
 * @return @c true if supported, @c false if not.
 */
static bool cpu_supports_avx512vnni()
{
	if (!g_init)
	{
		detect_cpu_isa();
	}

	return g_cpu_has_avx512vnni;
}
#endif

#if ASTCENC_AVX >= 2
/**
 * @brief Run-time detection of the BMI1 and BMI2 extensions.
 *
 * @return @c true if both extensions are supported, @c false otherwise.
 */
static bool cpu_supports_bmi()
{
	if (!g_init)
	{
		detect_cpu_isa();
	}

	return g_cpu_has_bmi1 && g_cpu_has_bmi2;
}

/**
 * @brief Run-time detection if the host CPU supports AVX 2 extension.
 *
 * @return @c true if supported, @c false if not.
 */
static bool cpu_supports_avx2()
{
	if (!g_init)
	{
		detect_cpu_isa();
	}

	return g_cpu_has_avx2;
}
#endif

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
 * @brief Validate CPU ISA support meets the requirements of this build of the library.
 *
 * Each library build is statically compiled for a particular set of CPU ISA features, such as the
 * SIMD support or other ISA extensions such as POPCNT. This function checks that the host CPU
 * actually supports everything this build needs.
 *
 * @return @c true on error, @c false on success.
 */
static bool validate_cpu_isa()
{
	#if ASTCENC_AVX >= 3
		if (!cpu_supports_avx512f())
		{
			print_error("ERROR: Host does not support AVX-512F ISA extension\n");
			return true;
		}

		if (!cpu_supports_avx512dq())
		{
			print_error("ERROR: Host does not support AVX-512DQ ISA extension\n");
			return true;
		}

		if (!cpu_supports_avx512bw())
		{
			print_error("ERROR: Host does not support AVX-512BW ISA extension\n");
			return true;
		}

		if (!cpu_supports_avx512vl())
		{
			print_error("ERROR: Host does not support AVX-512VL ISA extension\n");
			return true;
		}

		if (!cpu_supports_avx512vbmi())
		{
			print_error("ERROR: Host does not support AVX-512 VBMI ISA extension\n");
			return true;
		}

		if (!cpu_supports_avx512vnni())
		{
			print_error("ERROR: Host does not support AVX-512 VNNI ISA extension\n");
			return true;
		}
	#endif

	#if ASTCENC_AVX >= 2
		if (!cpu_supports_bmi())
		{
			print_error("ERROR: Host does not support BMI1 and BMI2 ISA extensions\n");
			return true;
		}

		if (!cpu_supports_avx2())
		{
			print_error("ERROR: Host does not support AVX2 ISA extension\n");
			return true;
		}
	#endif

	#if ASTCENC_F16C >= 1
		if (!cpu_supports_f16c())
		{
			print_error("ERROR: Host does not support F16C ISA extension\n");
			return true;
		}
	#endif

	#if ASTCENC_SSE >= 41
		if (!cpu_supports_sse41())
		{
			print_error("ERROR: Host does not support SSE4.1 ISA extension\n");
			return true;
		}
	#endif

	#if ASTCENC_POPCNT >= 1
		if (!cpu_supports_popcnt())
		{
			print_error("ERROR: Host does not support POPCNT ISA extension\n");
			return true;
		}
	#endif

	return false;
}

// Validate Arm SVE availability
#elif ASTCENC_SVE != 0

#include <sys/auxv.h>

/**
 * @brief Query whether the host supports SVE.
 *
 * @return @c true if SVE is available.
 */
static bool cpu_supports_sve()
{
	long hwcaps = getauxval(AT_HWCAP);
	return (hwcaps & HWCAP_SVE) != 0;
}

#if (ASTCENC_SVE >= 2)

/**
 * @brief Query whether the host supports SVE2 and BitPerm.
 *
 * @return @c true if both SVE2 and BitPerm are available.
 */
static bool cpu_supports_sve2()
{
	unsigned long hwcaps = getauxval(AT_HWCAP2);
	unsigned long required = HWCAP2_SVE2 | HWCAP2_SVEBITPERM;
	return (hwcaps & required) == required;
}

#endif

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
 * @brief Validate that SVE is supported.
 *
 * Note that this function checks that SVE is supported, but because it
 * runs in the veneer which is compiled without SVE support, we cannot
 * check the SVE width is correct. This is checked later.
 *
 * @return @c true on error, @c false on success.
 */
static bool validate_cpu_isa()
{
	if (!cpu_supports_sve())
	{
		print_error("ERROR: Host does not support SVE ISA extension\n");
		return true;
	}

#if (ASTCENC_SVE >= 2)
	if (!cpu_supports_sve2())
	{
		print_error("ERROR: Host does not support SVE2 and BitPerm ISA extensions\n");
		return true;
	}

#endif

	return false;
}

#elif defined(ASTCENC_REQUIRE_NEON_DOTPROD) && (defined(__linux__) || defined(_WIN32))

#if defined(__linux__)
	#include <sys/auxv.h>
	#include <asm/hwcap.h>
#else
	#define WIN32_LEAN_AND_MEAN
	#include <windows.h>
#endif

/** @brief Has CPU feature detection run? */
static bool g_init { false };

/** @brief Does this CPU support the Arm dot-product extension? */
static bool g_cpu_has_dotprod { false };

/**
 * @brief Detect platform CPU ISA support and update the feature flag.
 */
static void detect_cpu_isa()
{
#if defined(__linux__)
	g_cpu_has_dotprod = (getauxval(AT_HWCAP) & HWCAP_ASIMDDP) != 0;
#else
	// Use the documented feature number so this also builds with older SDK headers
	constexpr DWORD dot_product_feature = 43;
	g_cpu_has_dotprod = IsProcessorFeaturePresent(dot_product_feature) != 0;
#endif
	g_init = true;
}

/**
 * @brief Run-time detection of the Arm dot-product extension.
 *
 * @return @c true if the extension is supported.
 */
static bool cpu_supports_dotprod()
{
	if (!g_init)
	{
		detect_cpu_isa();
	}

	return g_cpu_has_dotprod;
}

/**
 * @brief Validate that the host supports the Arm dot-product extension.
 *
 * @return @c true on error, @c false on success.
 */
static bool validate_cpu_isa()
{
	if (!cpu_supports_dotprod())
	{
		fprintf(stderr, "ERROR: Host does not support the Arm NEON dot-product extension\n");
		return true;
	}

	return false;
}

#else

/**
 * @brief Validate CPU ISA support when no runtime check is needed.
 *
 * @return Always @c false (success).
 */
static bool validate_cpu_isa()
{
	return false;
}

#endif

/**
 * @brief Validate CPU support and run the command line tool.
 *
 * @param argc   The number of arguments.
 * @param argv   The vector of arguments.
 *
 * @return 0 on success, 1 on error, or 2 if the output contains decode error colors.
 */
int main(
	int argc,
	char **argv
) {
	bool error = validate_cpu_isa();
	if (error)
	{
		return 1;
	}

	return astcenc_main_veneer(argc, argv);
}
