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

#if !defined(ASTCENC_DECOMPRESS_ONLY)

/**
 * @brief Functions for angular-sum algorithm for weight alignment.
 *
 * This algorithm works as follows:
 * - we compute a complex number P as (cos s*i, sin s*i) for each weight,
 *   where i is the input value and s is a scaling factor based on the spacing between the weights.
 * - we then add together complex numbers for all the weights.
 * - we then compute the length and angle of the resulting sum.
 *
 * This should produce the following results:
 * - perfect alignment results in a vector whose length is equal to the sum of lengths of all inputs
 * - even distribution results in a vector of length 0.
 * - all samples identical results in perfect alignment for every scaling.
 *
 * For each scaling factor within a given set, we compute an alignment factor from 0 to 1. This
 * should then result in some scalings standing out as having particularly good alignment factors;
 * we can use this to produce a set of candidate scale/shift values for various quantization levels;
 * we should then actually try them and see what happens.
 */

#include "astcenc_internal.h"
#include "astcenc_vecmathlib.h"

#include <cassert>
#include <cstring>
#include <cfloat>
#include <mutex>

static constexpr unsigned int MAX_ANGULAR_STEPS { 12 };
static constexpr unsigned int ANGULAR_STEPS { ASTCENC_SIMD_WIDTH > 16u ? ASTCENC_SIMD_WIDTH : 16u };

static_assert((ANGULAR_STEPS % ASTCENC_SIMD_WIDTH) == 0,
              "ANGULAR_STEPS must be multiple of ASTCENC_SIMD_WIDTH");

static_assert(ANGULAR_STEPS >= MAX_ANGULAR_STEPS,
              "ANGULAR_STEPS must cover TUNE_MAX_ANGULAR_QUANT");

// Store a reduced sin/cos table for 64 possible weight values; this causes slight quality loss
// compared to using sin() and cos() directly. Must be 2^N.
static constexpr unsigned int SINCOS_STEPS { 64 };

static constexpr uint8_t steps_for_quant_level[12] {
	2, 3, 4, 5, 6, 8, 10, 12, 16, 20, 24, 32
};

static_assert(steps_for_quant_level[TUNE_MAX_ANGULAR_QUANT] <= MAX_ANGULAR_STEPS,
              "MAX_ANGULAR_STEPS must be at least steps_for_quant_level[TUNE_MAX_ANGULAR_QUANT]");

/** @brief Packed Q9 cosine and biased sine values for integer angle accumulation. */
ASTCENC_ALIGNAS static int32_t sincos_table[SINCOS_STEPS][ANGULAR_STEPS];

/** @brief Precomputed reciprocal step sizes 1 / (i + 1) and their squares. */
ASTCENC_ALIGNAS static float stepsize_table[ANGULAR_STEPS];
ASTCENC_ALIGNAS static float errscale_table[ANGULAR_STEPS];

/** @brief Initialize the angular alignment lookup tables. */
static void fill_angular_tables()
{
	for (unsigned int i = 0; i < ANGULAR_STEPS; i++)
	{
		float angle_step = static_cast<float>(i + 1);
		float ssize = 1.0f / angle_step;
		stepsize_table[i] = ssize;
		errscale_table[i] = ssize * ssize;

		for (unsigned int j = 0; j < SINCOS_STEPS; j++)
		{
			float angle = (2.0f * astc::PI / (SINCOS_STEPS - 1.0f)) * angle_step * static_cast<float>(j);
			int sin_value = astc::flt2int_rtn((sinf(angle) + 1.0f) * 511.0f);
			int cos_value = astc::flt2int_rtn((cosf(angle) + 1.0f) * 511.0f) - 511;
			uint32_t packed = (static_cast<uint32_t>(cos_value) << 16)
			                | static_cast<uint32_t>(sin_value);
			sincos_table[j][i] = std::bit_cast<int32_t>(packed);
		}
	}
}

/* See header for documentation. */
void prepare_angular_tables()
{
	static std::once_flag filled;
	std::call_once(filled, fill_angular_tables);
}

/**
 * @brief Compute the angular alignment factors and offsets.
 *
 * @param      weight_count             The number of (decimated) weights.
 * @param      dec_weight_ideal_value   The ideal decimated unquantized weight values.
 * @param      max_angular_steps        The maximum number of steps to be tested.
 * @param[out] offsets                  The output angular offsets array.
 * @param[out] min_weight_out           The minimum ideal weight broadcast across all lanes.
 * @param[out] max_weight_out           The maximum ideal weight broadcast across all lanes.
 */
static void compute_angular_offsets(
	unsigned int weight_count,
	const float* dec_weight_ideal_value,
	unsigned int max_angular_steps,
	float* offsets,
	vfloat& min_weight_out,
	vfloat& max_weight_out
) {
	promise(weight_count > 0);
	promise(max_angular_steps > 0);

	ASTCENC_ALIGNAS int isamplev[BLOCK_MAX_WEIGHTS];

	// Precompute isample and min/max weights in a single pass; arrays are always 64 elements long
	vfloat min_weight(FLT_MAX);
	vfloat max_weight(-FLT_MAX);
	vint lane_id = vint::lane_id();

	for (unsigned int i = 0; i < weight_count; i += ASTCENC_SIMD_WIDTH)
	{
		vmask active = lane_id < vint(weight_count);
		lane_id += vint(ASTCENC_SIMD_WIDTH);

		vfloat raw_weight = loada(dec_weight_ideal_value + i);

		// Mask inputs using FLT_MAX rather than existing min/max to break register dependencies
		min_weight = min(select(vfloat(FLT_MAX), raw_weight, active), min_weight);
		max_weight = max(select(vfloat(-FLT_MAX), raw_weight, active), max_weight);

		// Ideal weight can be outside [0, 1] range, so clamp to fit table
		vfloat ideal_weight = clampzo(raw_weight);

		// Convert a weight to a sincos table index
		vfloat sample = ideal_weight * (SINCOS_STEPS - 1.0f);
		vint isample = float_to_int_rtn(sample);
		storea(isample, isamplev + i);
	}

	min_weight_out = hmin(min_weight);
	max_weight_out = hmax(max_weight);

	// Arrays are multiple of SIMD width (ANGULAR_STEPS), safe to overshoot max
	vfloat mult(1.0f / (2.0f * astc::PI));
	vint bias(511 * weight_count);
	vint low_mask(0xFFFF);

	auto finish_offsets = [&](vint anglesum, unsigned int dst_idx)
	{
		// Convert to floats, and unbias the sin value
		vfloat anglesum_x = int_to_float(asr<16>(anglesum));
		vfloat anglesum_y = int_to_float((anglesum & low_mask) - bias);
		vfloat angle = atan2_bounded(anglesum_y, anglesum_x);

		// Suppress NaNs generated if anglesums are both zero
		angle = select(vfloat::zero(), angle, angle == angle);

		vfloat ofs = angle * mult;
		storea(ofs, offsets + dst_idx);
	};

	// Fuse angular step vectors into a single pass over isamplev so each sincos_table row
	// cache line is touched once. Integer accumulation is exact and associative.
	if (max_angular_steps <= ASTCENC_SIMD_WIDTH)
	{
		vint sum0 = vint::zero();
		vint sum1 = vint::zero();
		unsigned int j = 0;
		for (; (j + 1) < weight_count; j += 2)
		{
			sum0 += vint::loada(sincos_table[isamplev[j]]);
			sum1 += vint::loada(sincos_table[isamplev[j + 1]]);
		}
		if (j < weight_count)
		{
			sum0 += vint::loada(sincos_table[isamplev[j]]);
		}
		finish_offsets(sum0 + sum1, 0);
	}
	else if constexpr (MAX_ANGULAR_STEPS > ASTCENC_SIMD_WIDTH)
	{
		if (max_angular_steps <= 2 * ASTCENC_SIMD_WIDTH)
		{
			vint sum0 = vint::zero();
			vint sum1 = vint::zero();
			for (unsigned int j = 0; j < weight_count; j++)
			{
				const int32_t* row = sincos_table[isamplev[j]];
				sum0 += vint::loada(row);
				sum1 += vint::loada(row + ASTCENC_SIMD_WIDTH);
			}
			finish_offsets(sum0, 0);
			finish_offsets(sum1, ASTCENC_SIMD_WIDTH);
		}
		else if constexpr (MAX_ANGULAR_STEPS > 2 * ASTCENC_SIMD_WIDTH)
		{
			assert(max_angular_steps <= 3 * ASTCENC_SIMD_WIDTH);
			vint sum0 = vint::zero();
			vint sum1 = vint::zero();
			vint sum2 = vint::zero();
			for (unsigned int j = 0; j < weight_count; j++)
			{
				const int32_t* row = sincos_table[isamplev[j]];
				sum0 += vint::loada(row);
				sum1 += vint::loada(row + ASTCENC_SIMD_WIDTH);
				sum2 += vint::loada(row + 2 * ASTCENC_SIMD_WIDTH);
			}
			finish_offsets(sum0, 0);
			finish_offsets(sum1, ASTCENC_SIMD_WIDTH);
			finish_offsets(sum2, 2 * ASTCENC_SIMD_WIDTH);
		}
	}
}

/**
 * @brief For a given step size compute the lowest and highest weight.
 *
 * Compute the lowest and highest weight that results from quantizing using the given stepsize and
 * offset, and then compute the resulting error. The cut errors indicate the error that results from
 * forcing samples that should have had one weight value one step up or down.
 *
 * @param      weight_count             The number of (decimated) weights.
 * @param      dec_weight_ideal_value   The ideal decimated unquantized weight values.
 * @param      max_angular_steps        The maximum number of steps to be tested.
 * @param      max_quant_steps          The maximum quantization level to be tested.
 * @param      offsets                  The angular offsets array.
 * @param      min_weight               The minimum weight value broadcast across all lanes.
 * @param      max_weight               The maximum weight value broadcast across all lanes.
 * @param[out] lowest_weight            Per angular step, the lowest weight.
 * @param[out] weight_span              Per angular step, the span between lowest and highest weight.
 * @param[out] error_bits               Per angular step, IEEE-754 bits of the keep-both error.
 * @param[out] error_cut_bits           Per angular step, IEEE-754 bits of the cheaper single-cut error.
 * @param[out] error_cut_both_bits      Per angular step, IEEE-754 bits of the cut-both error.
 *
 * @return Bitmask where bit @c i is 1 if cutting the low weight wins or ties at step @c i.
 */
static uint64_t compute_lowest_and_highest_weight(
	unsigned int weight_count,
	const float* dec_weight_ideal_value,
	unsigned int max_angular_steps,
	unsigned int max_quant_steps,
	const float* offsets,
	vfloat min_weight,
	vfloat max_weight,
	float* lowest_weight,
	int* weight_span,
	int32_t* error_bits,
	int32_t* error_cut_bits,
	int32_t* error_cut_both_bits
) {
	promise(weight_count > 0);
	promise(max_angular_steps > 0);

	vfloat rcp_stepsize = int_to_float(vint::lane_id()) + vfloat(1.0f);
	uint64_t cut_low_mask_bits = 0;

	// Arrays are ANGULAR_STEPS long, so always safe to run full vectors
	for (unsigned int sp = 0; sp < max_angular_steps; sp += ASTCENC_SIMD_WIDTH)
	{
		vfloat errval_even = vfloat::zero();
		vfloat cut_low_weight_err_even = vfloat::zero();
		vfloat cut_high_weight_err_even = vfloat::zero();

		vfloat errval_odd = vfloat::zero();
		vfloat cut_low_weight_err_odd = vfloat::zero();
		vfloat cut_high_weight_err_odd = vfloat::zero();

		vfloat offset = loada(offsets + sp);

		// Compute the minimum and maximum weight indices before the texel loop
		vfloat minidx = round(min_weight * rcp_stepsize - offset);
		vfloat maxidx = round(max_weight * rcp_stepsize - offset);

		// Interleave even and odd weight computation to shorten the three accumulation chains
		unsigned int j;
		for (j = 0; (j + 1) < weight_count; j += 2)
		{
			vfloat sval = load1(dec_weight_ideal_value + j) * rcp_stepsize - offset;
			vfloat svalrte = round(sval);
			vfloat diff = sval - svalrte;
			errval_even += diff * diff;

			// Accumulate errors for minimum index
			vmask mask = svalrte == minidx;
			vfloat accum = vfloat(0.5f) - diff;
			cut_low_weight_err_even += select(vfloat::zero(), accum, mask);

			// Accumulate errors for maximum index
			mask = svalrte == maxidx;
			accum = vfloat(0.5f) + diff;
			cut_high_weight_err_even += select(vfloat::zero(), accum, mask);

			sval = load1(dec_weight_ideal_value + j + 1) * rcp_stepsize - offset;
			svalrte = round(sval);
			diff = sval - svalrte;
			errval_odd += diff * diff;

			mask = svalrte == minidx;
			accum = vfloat(0.5f) - diff;
			cut_low_weight_err_odd += select(vfloat::zero(), accum, mask);

			mask = svalrte == maxidx;
			accum = vfloat(0.5f) + diff;
			cut_high_weight_err_odd += select(vfloat::zero(), accum, mask);
		}

		if (j < weight_count)
		{
			vfloat sval = load1(dec_weight_ideal_value + j) * rcp_stepsize - offset;
			vfloat svalrte = round(sval);
			vfloat diff = sval - svalrte;
			errval_even += diff * diff;

			vmask mask = svalrte == minidx;
			vfloat accum = vfloat(0.5f) - diff;
			cut_low_weight_err_even += select(vfloat::zero(), accum, mask);

			mask = svalrte == maxidx;
			accum = vfloat(0.5f) + diff;
			cut_high_weight_err_even += select(vfloat::zero(), accum, mask);
		}

		vfloat errval = errval_even + errval_odd;
		vfloat cut_low_weight_err = cut_low_weight_err_even + cut_low_weight_err_odd;
		vfloat cut_high_weight_err = cut_high_weight_err_even + cut_high_weight_err_odd;

		// Rescale errors to full range
		cut_low_weight_err = cut_low_weight_err * vfloat(2.0f);
		cut_high_weight_err = cut_high_weight_err * vfloat(2.0f);

		// Write out min weight and weight span; clamp span to a usable range
		vint span = float_to_int(maxidx - minidx + vfloat(1));
		span = min(span, vint(max_quant_steps + 3));
		span = max(span, vint(2));
		storea(minidx, lowest_weight + sp);
		storea(span, weight_span + sp);

		// The cut_(lowest/highest)_weight_error indicate the error that results from forcing
		// samples that should have had the weight value one step (up/down)
		vfloat errscale = loada(errscale_table + sp);
		vfloat err = errval * errscale;
		vfloat cut_low = cut_low_weight_err * errscale;
		vfloat cut_high = cut_high_weight_err * errscale;

		// Precompute the three candidate errors in SIMD; preserve the cut-low tie preference
		vfloat err_cut_low = err + cut_low;
		vfloat err_cut_high = err + cut_high;
		vfloat err_cut = min(err_cut_low, err_cut_high);
		vfloat err_cut_both = err_cut_low + cut_high;

		cut_low_mask_bits |= static_cast<uint64_t>(mask(err_cut == err_cut_low)) << sp;

		storea(float_as_int(err), error_bits + sp);
		storea(float_as_int(err_cut), error_cut_bits + sp);
		storea(float_as_int(err_cut_both), error_cut_both_bits + sp);

		rcp_stepsize = rcp_stepsize + vfloat(ASTCENC_SIMD_WIDTH);
	}

	return cut_low_mask_bits;
}

/**
 * @brief The main function for the angular algorithm.
 *
 * @param      weight_count             The number of (decimated) weights.
 * @param      dec_weight_ideal_value   The ideal decimated unquantized weight values.
 * @param      max_quant_level          The maximum quantization level to be tested.
 * @param[out] low_value                Per angular step, the lowest weight value.
 * @param[out] high_value               Per angular step, the highest weight value.
 */
static void compute_angular_endpoints_for_quant_levels(
	unsigned int weight_count,
	const float* dec_weight_ideal_value,
	unsigned int max_quant_level,
	float low_value[TUNE_MAX_ANGULAR_QUANT + 1],
	float high_value[TUNE_MAX_ANGULAR_QUANT + 1]
) {
	assert(max_quant_level <= TUNE_MAX_ANGULAR_QUANT);
	unsigned int max_quant_steps = steps_for_quant_level[max_quant_level];
	unsigned int max_angular_steps = steps_for_quant_level[max_quant_level];

	ASTCENC_ALIGNAS float angular_offsets[ANGULAR_STEPS];
	vfloat min_weight;
	vfloat max_weight;

	compute_angular_offsets(weight_count, dec_weight_ideal_value,
	                        max_angular_steps, angular_offsets,
	                        min_weight, max_weight);

	ASTCENC_ALIGNAS float lowest_weight[ANGULAR_STEPS];
	ASTCENC_ALIGNAS int32_t weight_span[ANGULAR_STEPS];
	ASTCENC_ALIGNAS int32_t error_bits[ANGULAR_STEPS];
	ASTCENC_ALIGNAS int32_t error_cut_bits[ANGULAR_STEPS];
	ASTCENC_ALIGNAS int32_t error_cut_both_bits[ANGULAR_STEPS];

	uint64_t cut_low_mask_bits = compute_lowest_and_highest_weight(
	    weight_count, dec_weight_ideal_value,
	    max_angular_steps, max_quant_steps,
	    angular_offsets, min_weight, max_weight,
	    lowest_weight, weight_span,
	    error_bits, error_cut_bits, error_cut_both_bits);

	// Each angular step describes a candidate grid with an inclusive span of N weights. A grid can
	// be made smaller by discarding the lowest weight, the highest weight, or both. This gives
	// three candidates using N, N-1, and N-2 quantized weights, respectively. Record the best
	// candidate found for every resulting weight count.
	//
	// All errors are non-negative (or NaN, whose IEEE-754 bit pattern exceeds ERROR_CALC_DEFAULT),
	// so packing (error_bits << 32) | (step << 1) | cut_low lets an unsigned 64-bit minimum update
	// both error and metadata branchlessly while preserving lowest-step tie-breaking and default
	// fallback (step = 0, cut_low = 0) when no candidate matches a span.
	uint64_t best_results[MAX_ANGULAR_STEPS + 4];
	const uint64_t default_result = static_cast<uint64_t>(std::bit_cast<uint32_t>(ERROR_CALC_DEFAULT)) << 32;

	// Initialize the array to safe defaults
	promise(max_quant_steps > 0);
	for (unsigned int i = 0; i < (max_quant_steps + 4); i++)
	{
		best_results[i] = default_result;
	}

	// Test each angular step against all three usable weight spans
	promise(max_angular_steps > 0);
	for (unsigned int i = 0; i < max_angular_steps; i++)
	{
		int idx_span = weight_span[i];

		uint64_t step_tag = static_cast<uint64_t>(i) << 1;
		uint64_t cut_low_bit = (cut_low_mask_bits >> i) & 1u;

		uint64_t cand_keep = (static_cast<uint64_t>(static_cast<uint32_t>(error_bits[i])) << 32) | step_tag;
		uint64_t cand_one = (static_cast<uint64_t>(static_cast<uint32_t>(error_cut_bits[i])) << 32) | step_tag | cut_low_bit;
		uint64_t cand_both = (static_cast<uint64_t>(static_cast<uint32_t>(error_cut_both_bits[i])) << 32) | step_tag | 1u;

		best_results[idx_span] = astc::min(best_results[idx_span], cand_keep);
		best_results[idx_span - 1] = astc::min(best_results[idx_span - 1], cand_one);
		best_results[idx_span - 2] = astc::min(best_results[idx_span - 2], cand_both);
	}

	// Convert the best candidate for each quantization level back into unquantized endpoints
	for (unsigned int i = 0; i <= max_quant_level; i++)
	{
		unsigned int q = steps_for_quant_level[i];
		uint32_t info = static_cast<uint32_t>(best_results[q]);
		unsigned int bsi = info >> 1;

		// If the low weight was discarded then the usable range starts one weight higher
		float lwi = lowest_weight[bsi] + static_cast<float>(info & 1u);
		float hwi = lwi + static_cast<float>(q) - 1.0f;

		float stepsize = stepsize_table[bsi];
		low_value[i]  = (angular_offsets[bsi] + lwi) * stepsize;
		high_value[i] = (angular_offsets[bsi] + hwi) * stepsize;
	}
}

/* See header for documentation. */
void compute_angular_endpoints_1plane(
	bool only_always,
	const block_size_descriptor& bsd,
	const float* dec_weight_ideal_value,
	unsigned int max_weight_quant,
	compression_working_buffers& tmpbuf
) {
	float (&low_value)[WEIGHTS_MAX_BLOCK_MODES] = tmpbuf.weight_low_value1;
	float (&high_value)[WEIGHTS_MAX_BLOCK_MODES] = tmpbuf.weight_high_value1;

	float (&low_values)[WEIGHTS_MAX_DECIMATION_MODES][TUNE_MAX_ANGULAR_QUANT + 1] = tmpbuf.weight_low_values1;
	float (&high_values)[WEIGHTS_MAX_DECIMATION_MODES][TUNE_MAX_ANGULAR_QUANT + 1] = tmpbuf.weight_high_values1;

	// Modes above the angular cutoff use fixed bounds and do not need a search
	unsigned int max_angular_quant = astc::min(max_weight_quant, TUNE_MAX_ANGULAR_QUANT);

	unsigned int max_decimation_modes = only_always ? bsd.decimation_mode_count_always
	                                                : bsd.decimation_mode_count_selected;
	promise(max_decimation_modes > 0);
	for (unsigned int i = 0; i < max_decimation_modes; i++)
	{
		const decimation_mode& dm = bsd.decimation_modes[i];
		if (!dm.is_ref_1plane(static_cast<quant_method>(max_angular_quant)))
		{
			continue;
		}

		unsigned int weight_count = bsd.get_decimation_info(i).weight_count;

		unsigned int max_precision = dm.maxprec_1plane;
		if (max_precision > TUNE_MAX_ANGULAR_QUANT)
		{
			max_precision = TUNE_MAX_ANGULAR_QUANT;
		}

		if (max_precision > max_weight_quant)
		{
			max_precision = max_weight_quant;
		}

		compute_angular_endpoints_for_quant_levels(
		    weight_count,
		    dec_weight_ideal_value + i * BLOCK_MAX_WEIGHTS,
		    max_precision, low_values[i], high_values[i]);
	}

	unsigned int max_block_modes = only_always ? bsd.block_mode_count_1plane_always
	                                           : bsd.block_mode_count_1plane_selected;
	promise(max_block_modes > 0);
	for (unsigned int i = 0; i < max_block_modes; i++)
	{
		const block_mode& bm = bsd.block_modes[i];
		assert(!bm.is_dual_plane);

		unsigned int quant_mode = bm.quant_mode;
		unsigned int decim_mode = bm.decimation_mode;

		if (quant_mode <= TUNE_MAX_ANGULAR_QUANT)
		{
			low_value[i] = low_values[decim_mode][quant_mode];
			high_value[i] = high_values[decim_mode][quant_mode];
		}
		else
		{
			low_value[i] = 0.0f;
			high_value[i] = 1.0f;
		}
	}
}

/* See header for documentation. */
void compute_angular_endpoints_2planes(
	const block_size_descriptor& bsd,
	const float* dec_weight_ideal_value,
	unsigned int max_weight_quant,
	compression_working_buffers& tmpbuf
) {
	float (&low_value1)[WEIGHTS_MAX_BLOCK_MODES] = tmpbuf.weight_low_value1;
	float (&high_value1)[WEIGHTS_MAX_BLOCK_MODES] = tmpbuf.weight_high_value1;
	float (&low_value2)[WEIGHTS_MAX_BLOCK_MODES] = tmpbuf.weight_low_value2;
	float (&high_value2)[WEIGHTS_MAX_BLOCK_MODES] = tmpbuf.weight_high_value2;

	float (&low_values1)[WEIGHTS_MAX_DECIMATION_MODES][TUNE_MAX_ANGULAR_QUANT + 1] = tmpbuf.weight_low_values1;
	float (&high_values1)[WEIGHTS_MAX_DECIMATION_MODES][TUNE_MAX_ANGULAR_QUANT + 1] = tmpbuf.weight_high_values1;
	float (&low_values2)[WEIGHTS_MAX_DECIMATION_MODES][TUNE_MAX_ANGULAR_QUANT + 1] = tmpbuf.weight_low_values2;
	float (&high_values2)[WEIGHTS_MAX_DECIMATION_MODES][TUNE_MAX_ANGULAR_QUANT + 1] = tmpbuf.weight_high_values2;

	// Modes above the angular cutoff use fixed bounds and do not need a search
	unsigned int max_angular_quant = astc::min(max_weight_quant, TUNE_MAX_ANGULAR_QUANT);

	promise(bsd.decimation_mode_count_selected > 0);
	for (unsigned int i = 0; i < bsd.decimation_mode_count_selected; i++)
	{
		const decimation_mode& dm = bsd.decimation_modes[i];
		if (!dm.is_ref_2plane(static_cast<quant_method>(max_angular_quant)))
		{
			continue;
		}

		unsigned int weight_count = bsd.get_decimation_info(i).weight_count;

		unsigned int max_precision = dm.maxprec_2planes;
		if (max_precision > TUNE_MAX_ANGULAR_QUANT)
		{
			max_precision = TUNE_MAX_ANGULAR_QUANT;
		}

		if (max_precision > max_weight_quant)
		{
			max_precision = max_weight_quant;
		}

		compute_angular_endpoints_for_quant_levels(
		    weight_count,
		    dec_weight_ideal_value + i * BLOCK_MAX_WEIGHTS,
		    max_precision, low_values1[i], high_values1[i]);

		compute_angular_endpoints_for_quant_levels(
		    weight_count,
		    dec_weight_ideal_value + i * BLOCK_MAX_WEIGHTS + WEIGHTS_PLANE2_OFFSET,
		    max_precision, low_values2[i], high_values2[i]);
	}

	unsigned int start = bsd.block_mode_count_1plane_selected;
	unsigned int end = bsd.block_mode_count_1plane_2plane_selected;
	for (unsigned int i = start; i < end; i++)
	{
		const block_mode& bm = bsd.block_modes[i];
		unsigned int quant_mode = bm.quant_mode;
		unsigned int decim_mode = bm.decimation_mode;

		if (quant_mode <= TUNE_MAX_ANGULAR_QUANT)
		{
			low_value1[i] = low_values1[decim_mode][quant_mode];
			high_value1[i] = high_values1[decim_mode][quant_mode];
			low_value2[i] = low_values2[decim_mode][quant_mode];
			high_value2[i] = high_values2[decim_mode][quant_mode];
		}
		else
		{
			low_value1[i] = 0.0f;
			high_value1[i] = 1.0f;
			low_value2[i] = 0.0f;
			high_value2[i] = 1.0f;
		}
	}
}

#endif
