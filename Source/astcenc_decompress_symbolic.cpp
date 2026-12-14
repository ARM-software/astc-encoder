// SPDX-License-Identifier: Apache-2.0
// ----------------------------------------------------------------------------
// Copyright 2011-2025 Arm Limited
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
 * @brief Functions to decompress a symbolic block.
 */

#include "astcenc_internal.h"

#include <stdio.h>
#include <assert.h>

/**
 * @brief Compute the integer linear interpolation of two color endpoints.
 *
 * @param u8_control   The control from prepare_unorm8_rounding().
 * @param color0       The endpoint0 color.
 * @param color1       The endpoint1 color.
 * @param weights      The interpolation weight (between 0 and 64).
 *
 * @return The interpolated color.
 */
static vint4 lerp_color_int(
	vint4 u8_control,
	vint4 color0,
	vint4 color1,
	vint4 weights
) {
	vint4 color_delta = color1 - color0;
	vint4 color = color0 + asr<6>(color_delta * weights + vint4(32));

	// For decode_unorm8 values force the codec to bit replicate. This allows the rest of the codec
	// to assume the full 0xFFFF range for everything and ignore the decode_mode setting
	return apply_unorm8_rounding(color, u8_control);
}

/**
 * @brief Convert integer color value into a float value for the decoder.
 *
 * @param data       The integer color value post-interpolation.
 * @param lns_mask   If set treat lane as HDR (LNS) else LDR (unorm16).
 *
 * @return The float color value.
 */
static inline vfloat4 decode_texel(
	vint4 data,
	vmask4 lns_mask
) {
	vint4 color_lns = vint4::zero();
	vint4 color_unorm = vint4::zero();

	if (any(lns_mask))
	{
		color_lns = lns_to_sf16(data);
	}

	if (!all(lns_mask))
	{
		color_unorm = unorm16_to_sf16(data);
	}

	// Pick components and then convert to FP16
	vint4 datai = select(color_unorm, color_lns, lns_mask);
	return float16_to_float(datai);
}

/* See header for documentation. */
void unpack_weights(
	const block_size_descriptor& bsd,
	const symbolic_compressed_block& scb,
	const decimation_info& di,
	bool is_dual_plane,
	int weights_plane1[BLOCK_MAX_TEXELS],
	int weights_plane2[BLOCK_MAX_TEXELS]
) {
	// Non-decimated weights are already stored in unquantized form
	if (di.weight_count == bsd.texel_count)
	{
		for (unsigned int i = 0; i < bsd.texel_count; i += ASTCENC_SIMD_WIDTH)
		{
			store(vint(scb.weights + i), weights_plane1 + i);
		}

		if (is_dual_plane)
		{
			for (unsigned int i = 0; i < bsd.texel_count; i += ASTCENC_SIMD_WIDTH)
			{
				store(vint(scb.weights + WEIGHTS_PLANE2_OFFSET + i), weights_plane2 + i);
			}
		}

		return;
	}

	// Safe to overshoot as all arrays are allocated to full size
	if (!is_dual_plane)
	{
		// Build full 64-entry weight lookup table
		vtable_64x8 table;
		vtable_prepare(table, scb.weights);

		for (unsigned int i = 0; i < bsd.texel_count; i += ASTCENC_SIMD_WIDTH)
		{
			vint indices = vint::load(di.texel_weights + i * 4);
			vint factors = vint::load(di.texel_weight_contribs_int + i * 4);
			vint weights = vtable_lookup_8bit(table, indices, di.weight_count);
			vint sum = udot4_bytes(weights, factors);
			store(lsr<4>(sum + vint(8)), weights_plane1 + i);
		}
	}
	else
	{
		// Build a 32-entry weight lookup table per plane
		// Plane 1
		vtable_32x8 tab_plane1;
		vtable_prepare(tab_plane1, scb.weights);

		// Plane 2
		vtable_32x8 tab_plane2;
		vtable_prepare(tab_plane2, scb.weights + WEIGHTS_PLANE2_OFFSET);

		for (unsigned int i = 0; i < bsd.texel_count; i += ASTCENC_SIMD_WIDTH)
		{
			vint indices = vint::load(di.texel_weights + i * 4);
			vint factors = vint::load(di.texel_weight_contribs_int + i * 4);
			vint weights1 = vtable_lookup_8bit(tab_plane1, indices, di.weight_count);
			vint weights2 = vtable_lookup_8bit(tab_plane2, indices, di.weight_count);
			vint sum_plane1 = udot4_bytes(weights1, factors);
			vint sum_plane2 = udot4_bytes(weights2, factors);
			store(lsr<4>(sum_plane1 + vint(8)), weights_plane1 + i);
			store(lsr<4>(sum_plane2 + vint(8)), weights_plane2 + i);
		}
	}
}

/**
 * @brief Return an FP32 NaN value for use in error colors.
 *
 * This NaN encoding will turn into 0xFFFF when converted to an FP16 NaN.
 *
 * @return The float color value.
 */
static float error_color_nan()
{
	return std::bit_cast<float>(0xFFFFE000u);
}

/* See header for documentation. */
bool decompress_symbolic_block(
	astcenc_profile decode_mode,
	const block_size_descriptor& bsd,
	const symbolic_compressed_block& scb,
	image_block& blk
) {
	blk.data_min = vfloat4::zero();
	blk.data_mean = vfloat4::zero();
	blk.data_max = vfloat4::zero();
	blk.is_grayscale_block = false;

	// Reject error blocks
	if (scb.block_type == SYM_BTYPE_ERROR)
	{
		for (unsigned int i = 0; i < bsd.texel_count; i++)
		{
			blk.data_r[i] = error_color_nan();
			blk.data_g[i] = error_color_nan();
			blk.data_b[i] = error_color_nan();
			blk.data_a[i] = error_color_nan();
			blk.data_rgba[i] = vfloat4(error_color_nan());
			blk.rgb_lns[i] = 0;
			blk.alpha_lns[i] = 0;
		}

		return false;
	}

	if ((scb.block_type == SYM_BTYPE_CONST_F16) ||
	    (scb.block_type == SYM_BTYPE_CONST_U16))
	{
		vfloat4 color;
		uint8_t use_lns = 0;
		bool is_valid = true;

		// UNORM16 constant color block
		if (scb.block_type == SYM_BTYPE_CONST_U16)
		{
			vint4 colori(scb.constant_color);

			// Determine the UNORM8 rounding on the decode
			vmask4 u8_mask = get_u8_component_mask(decode_mode, blk);
			vint4 u8_control = prepare_unorm8_rounding(u8_mask);

			// Real decoder uses top 8 bits, but rescale into 16-bits that rounds correctly
			colori = apply_unorm8_rounding(colori, u8_control);

			vint4 colorf16 = unorm16_to_sf16(colori);
			color = float16_to_float(colorf16);
		}
		// FLOAT16 constant color block
		else
		{
			switch (decode_mode)
			{
			case ASTCENC_PRF_LDR_SRGB:
			case ASTCENC_PRF_LDR:
				color = vfloat4(error_color_nan());
				is_valid = false;
				break;
			case ASTCENC_PRF_HDR_RGB_LDR_A:
			case ASTCENC_PRF_HDR:
				// Constant-color block; unpack from FP16 to FP32
				color = float16_to_float(vint4(scb.constant_color));
				use_lns = 1;
				break;
			}
		}

		for (unsigned int i = 0; i < bsd.texel_count; i++)
		{
			blk.data_r[i] = color.lane<0>();
			blk.data_g[i] = color.lane<1>();
			blk.data_b[i] = color.lane<2>();
			blk.data_a[i] = color.lane<3>();
			blk.data_rgba[i] = color;
			blk.rgb_lns[i] = use_lns;
			blk.alpha_lns[i] = use_lns;
		}

		return is_valid;
	}

	// Get the appropriate partition-table entry
	int partition_count = scb.partition_count;
	const auto& pi = bsd.get_partition_info(partition_count, scb.partition_index);

	// Get the appropriate block descriptors
	const auto& bm = bsd.get_block_mode(scb.block_mode);
	const auto& di = bsd.get_decimation_info(bm.decimation_mode);

	bool is_dual_plane = static_cast<bool>(bm.is_dual_plane);

	// Undecimate the weights
	int plane1_weights[BLOCK_MAX_TEXELS];
	int plane2_weights[BLOCK_MAX_TEXELS];
	unpack_weights(bsd, scb, di, is_dual_plane, plane1_weights, plane2_weights);

	// Interpolate texel colors from the endpoints and weights
	int plane2_component = scb.plane2_component;
	vmask4 plane2_mask = vint4::lane_id() == vint4(plane2_component);

	vmask4 u8_mask = get_u8_component_mask(decode_mode, blk);
	vint4 u8_control = prepare_unorm8_rounding(u8_mask);
	bool is_valid = true;

	for (int i = 0; i < partition_count; i++)
	{
		// Decode the color endpoints for this partition
		vint4 ep0;
		vint4 ep1;
		bool rgb_lns;
		bool a_lns;

		bool is_partition_valid = unpack_color_endpoints(decode_mode,
		                                                 scb.color_formats[i],
		                                                 scb.color_values[i],
		                                                 &rgb_lns, &a_lns,
		                                                 ep0, ep1);
		is_valid = is_valid && is_partition_valid;

		vmask4 lns_mask(rgb_lns, rgb_lns, rgb_lns, a_lns);

		int texel_count = pi.partition_texel_count[i];
		for (int j = 0; j < texel_count; j++)
		{
			int tix = pi.texels_of_partition[i][j];
			vint4 weight = select(vint4(plane1_weights[tix]), vint4(plane2_weights[tix]), plane2_mask);
			vint4 color = lerp_color_int(u8_control, ep0, ep1, weight);
			vfloat4 colorf = decode_texel(color, lns_mask);

			blk.data_r[tix] = colorf.lane<0>();
			blk.data_g[tix] = colorf.lane<1>();
			blk.data_b[tix] = colorf.lane<2>();
			blk.data_a[tix] = colorf.lane<3>();
			blk.data_rgba[tix] = colorf;
		}
	}

	return is_valid;
}

#if !defined(ASTCENC_DECOMPRESS_ONLY)

/**
 * @brief Score decoded endpoints against a block using previously undecimated weights.
 *
 * @tparam is_weighted   @c true to apply channel weights.
 *
 * @param bsd              The block size descriptor.
 * @param blk              The original image block.
 * @param ep0              The decoded first endpoint.
 * @param ep1              The decoded second endpoint.
 * @param plane1_weights   The undecimated weights.
 * @param u8_control       The replicated UNORM8 rounding control.
 *
 * @return The block's squared error.
 */
template<bool is_weighted>
static ASTCENC_SIMD_INLINE float compute_prepared_1plane_1partition_error(
	const block_size_descriptor& bsd,
	const image_block& blk,
	vint4 ep0,
	vint4 ep1,
	const int* plane1_weights,
	vint u8_control);

/**
 * @brief Score interpolated endpoint colors against the texels in a partition.
 *
 * @param u8_control       The control from prepare_unorm8_rounding().
 * @param ep0              The decoded first endpoint.
 * @param ep1              The decoded second endpoint.
 * @param texel_count      The number of texels in the partition.
 * @param source           The source colors in partition texel order.
 * @param weights          The decoded weights in partition texel order.
 * @param channel_weight   The block error weighting.
 *
 * @return The weighted squared error.
 */
static float compute_endpoint_color_error(
	vint4 u8_control,
	vint4 ep0,
	vint4 ep1,
	unsigned int texel_count,
	const vfloat4* source,
	const vint4* weights,
	vfloat4 channel_weight
) {
	vfloat4 sum = vfloat4::zero();
	for (unsigned int i = 0; i < texel_count; i++)
	{
		vint4 color = lerp_color_int(u8_control, ep0, ep1, weights[i]);
		vfloat4 error = source[i] - int_to_float(color);
		sum += error * error;
	}

	return dot_s(sum, channel_weight);
}

/**
 * @brief Compute a partition's weighted error for a trial set of endpoint values.
 *
 * @param profile          The decode profile.
 * @param bsd              The block size information.
 * @param blk              The source image block.
 * @param u8_control       The control from prepare_unorm8_rounding().
 * @param format           The encoded endpoint format.
 * @param values           The quantized endpoint values.
 * @param texel_count      The number of texels in the partition.
 * @param source           The source colors in partition texel order.
 * @param weights          The decoded weights in partition texel order.
 * @param plane1_weights   The undecimated weights, or nullptr for partition-order scoring.
 *
 * @return The weighted squared error.
 */
static float compute_endpoint_trial_error(
	astcenc_profile profile,
	const block_size_descriptor& bsd,
	const image_block& blk,
	vint4 u8_control,
	uint8_t format,
	const uint8_t* values,
	unsigned int texel_count,
	const vfloat4* source,
	const vint4* weights,
	const int* plane1_weights
) {
	vint4 ep0;
	vint4 ep1;
	unpack_color_endpoints(profile, format, values, nullptr, nullptr, ep0, ep1);

	if (plane1_weights)
	{
		vint u8_control_vla = broadcast_quad(u8_control);
		if (blk.is_unit_weight())
		{
			return compute_prepared_1plane_1partition_error<false>(
				bsd, blk, ep0, ep1, plane1_weights, u8_control_vla);
		}

		return compute_prepared_1plane_1partition_error<true>(
			bsd, blk, ep0, ep1, plane1_weights, u8_control_vla);
	}

	return compute_endpoint_color_error(u8_control, ep0, ep1, texel_count,
	                                    source, weights, blk.channel_weight);
}

/* See header for documentation. */
bool realign_final_endpoints(
	const astcenc_config& config,
	const block_size_descriptor& bsd,
	const partition_info& pi,
	const decimation_info& di,
	const image_block& blk,
	symbolic_compressed_block& scb,
	bool is_paired
) {
	bool is_dual_plane = scb.plane2_component >= 0;
	ASTCENC_ALIGNAS int plane1_weights[BLOCK_MAX_TEXELS];
	int plane2_weights[BLOCK_MAX_TEXELS];
	unpack_weights(bsd, scb, di, is_dual_plane, plane1_weights, plane2_weights);

	vmask4 plane2_mask = vint4::lane_id() == vint4(scb.plane2_component);
	vmask4 u8_mask = get_u8_component_mask(config.profile, blk);
	vint4 u8_control = prepare_unorm8_rounding(u8_mask);
	bool is_vla = !is_dual_plane && (scb.partition_count == 1) && all(u8_mask);
	const int* vla_weights = nullptr;
	if (is_vla)
	{
		vla_weights = plane1_weights;
	}

	const uint16_t* neighbors = get_color_value_neighbors(scb.quant_mode);
	const uint8_t* pack = color_uquant_to_scrambled_pquant_tables[scb.quant_mode - QUANT_6];
	bool is_adjusted = false;

	for (unsigned int p = 0; p < scb.partition_count; p++)
	{
		unsigned int texel_count = pi.partition_texel_count[p];
		vfloat4 source[BLOCK_MAX_TEXELS];
		vint4 weights[BLOCK_MAX_TEXELS];
		if (!is_vla)
		{
			for (unsigned int j = 0; j < texel_count; j++)
			{
				unsigned int texel = pi.texels_of_partition[p][j];
				source[j] = blk.texel(texel);
				weights[j] = vint4(plane1_weights[texel]);
				if (is_dual_plane)
				{
					weights[j] = select(weights[j], vint4(plane2_weights[texel]), plane2_mask);
				}
			}
		}

		uint8_t format = scb.color_formats[p];
		uint8_t* values = scb.color_values[p];
		float best_error = compute_endpoint_trial_error(config.profile, bsd, blk, u8_control,
		                                                format, values, texel_count, source,
		                                                weights, vla_weights);
		unsigned int value_count = 2 * ((format >> 2) + 1);
		if (!is_paired)
		{
			for (unsigned int j = 0; j < value_count; j++)
			{
				uint8_t original = values[j];
				uint8_t best_value = original;
				unsigned int packed = neighbors[pack[original]];
				uint8_t trials[2] { static_cast<uint8_t>(packed), static_cast<uint8_t>(packed >> 8) };
				for (uint8_t trial : trials)
				{
					if (trial == original)
					{
						continue;
					}

					values[j] = trial;
					float error = compute_endpoint_trial_error(config.profile, bsd, blk, u8_control,
					                                           format, values, texel_count, source,
					                                           weights, vla_weights);
					if (error < best_error)
					{
						best_error = error;
						best_value = trial;
					}
				}

				values[j] = best_value;
				is_adjusted |= best_value != original;
			}

			continue;
		}

		// Moving two fields together can improve the decoded ramp when either move alone loses
		for (unsigned int j = 0; j < value_count; j += 2)
		{
			uint8_t original0 = values[j];
			uint8_t original1 = values[j + 1];
			uint8_t best0 = original0;
			uint8_t best1 = original1;
			unsigned int packed0 = neighbors[pack[original0]];
			unsigned int packed1 = neighbors[pack[original1]];
			uint8_t trials0[3] {
				original0, static_cast<uint8_t>(packed0), static_cast<uint8_t>(packed0 >> 8)
			};
			uint8_t trials1[3] {
				original1, static_cast<uint8_t>(packed1), static_cast<uint8_t>(packed1 >> 8)
			};
			for (unsigned int a = 0; a < 3; a++)
			{
				if ((a > 0) && (trials0[a] == original0))
				{
					continue;
				}

				values[j] = trials0[a];
				for (unsigned int b = 0; b < 3; b++)
				{
					if (((a == 0) && (b == 0)) || ((b > 0) && (trials1[b] == original1)))
					{
						continue;
					}

					values[j + 1] = trials1[b];
					float error = compute_endpoint_trial_error(config.profile, bsd, blk, u8_control,
					                                           format, values, texel_count, source,
					                                           weights, vla_weights);
					if (error < best_error)
					{
						best_error = error;
						best0 = values[j];
						best1 = values[j + 1];
					}
				}
			}

			values[j] = best0;
			values[j + 1] = best1;
			is_adjusted |= (best0 != original0) || (best1 != original1);
		}
	}

	return is_adjusted;
}

/* See header for documentation. */
bool realign_final_weights_unorm8(
	astcenc_profile decode_mode,
	const block_mode& bm,
	const partition_info& pi,
	const decimation_info& di,
	const image_block& blk,
	symbolic_compressed_block& scb
) {
	vint4 endpnt0[BLOCK_MAX_PARTITIONS];
	vint4 endpnt1[BLOCK_MAX_PARTITIONS];
	for (unsigned int pa_idx = 0; pa_idx < pi.partition_count; pa_idx++)
	{
		unpack_color_endpoints(decode_mode, scb.color_formats[pa_idx], scb.color_values[pa_idx],
		                       nullptr, nullptr, endpnt0[pa_idx], endpnt1[pa_idx]);
	}

	const quant_and_transfer_table& qat = quant_and_xfer_tables[bm.quant_mode];
	vint4 u8_control = prepare_unorm8_rounding(true);
	vmask4 plane_mask = vint4::lane_id() == vint4(scb.plane2_component);
	bool is_adjusted = false;
	unsigned int weight_count = di.weight_count;

	for (unsigned int pl_idx = 0; pl_idx <= bm.is_dual_plane; pl_idx++)
	{
		uint8_t* dec_weights_uquant = scb.weights + pl_idx * WEIGHTS_PLANE2_OFFSET;
		vfloat4 error_weight = select(blk.channel_weight, vfloat4::zero(), plane_mask);
		plane_mask = ~plane_mask;

		// Keep the raw interpolation sums so each move uses the decoder's weight rounding
		int infilled_weights[BLOCK_MAX_TEXELS];
		for (unsigned int texel = 0; texel < di.texel_count; texel++)
		{
			unsigned int tap = 4 * texel;
			infilled_weights[texel] = 8;
			for (unsigned int i = tap; i < tap + 4; i++)
			{
				infilled_weights[texel] += dec_weights_uquant[di.texel_weights[i]] *
				                           di.texel_weight_contribs_int[i];
			}
		}

		for (unsigned int we_idx = 0; we_idx < weight_count; we_idx++)
		{
			int uqw = dec_weights_uquant[we_idx];
			int prev_and_next = qat.prev_next_values[uqw];
			int uqw_diffs[3] {
				0, (prev_and_next & 0xFF) - uqw, ((prev_and_next >> 8) & 0xFF) - uqw
			};
			vfloat4 error_sums[3] { vfloat4::zero(), vfloat4::zero(), vfloat4::zero() };
			unsigned int max_texel_count = di.max_weight_texel_count_simd[we_idx / ASTCENC_SIMD_WIDTH];
			unsigned int texels_evaluated = 0;
			for (; texels_evaluated < max_texel_count; texels_evaluated++)
			{
				unsigned int contrib_idx = texels_evaluated * weight_count + we_idx;
				int contrib = di.weights_texel_contribs_tr[contrib_idx];
				if (contrib == 0)
				{
					// Zero contributions mark the start of padding for this weight
					break;
				}

				unsigned int texel = di.weight_texels_tr[contrib_idx];
				unsigned int partition = pi.partition_of_texel[texel];
				vfloat4 orig_color = blk.texel(texel);
				for (unsigned int trial = 0; trial < 3; trial++)
				{
					int texel_weight = (infilled_weights[texel] + uqw_diffs[trial] * contrib) >> 4;
					vint4 color = lerp_color_int(u8_control, endpnt0[partition], endpnt1[partition],
					                             vint4(texel_weight));
					vfloat4 error = orig_color - int_to_float(color);
					error_sums[trial] += error * error;
				}
			}

			unsigned int best_trial = 0;
			float best_error = dot_s(error_sums[0], error_weight);
			for (unsigned int trial = 1; trial < 3; trial++)
			{
				float error = dot_s(error_sums[trial], error_weight);
				if (error < best_error)
				{
					best_trial = trial;
					best_error = error;
				}
			}

			if (best_trial != 0)
			{
				is_adjusted = true;
				dec_weights_uquant[we_idx] = static_cast<uint8_t>(uqw + uqw_diffs[best_trial]);
				for (unsigned int te_idx = 0; te_idx < texels_evaluated; te_idx++)
				{
					unsigned int contrib_idx = te_idx * weight_count + we_idx;
					unsigned int texel = di.weight_texels_tr[contrib_idx];
					infilled_weights[texel] += uqw_diffs[best_trial] *
					                           di.weights_texel_contribs_tr[contrib_idx];
				}
			}
		}
	}

	return is_adjusted;
}

/**
 * @brief Compute the squared Z implied by XY, before clamping at the unit circle.
 *
 * @tparam T   A scalar or vector float type.
 *
 * @param x                        The X component in UNORM16 sample units.
 * @param y                        The Y component in UNORM16 sample units.
 * @param is_unorm8_source_bound   Whether to bound source Z for a UNORM8 decode.
 *
 * @return The squared Z in centered UNORM16 units.
 */
template<typename T>
static ASTCENC_SIMD_INLINE T compute_nml_z_sq(
	T x,
	T y,
	bool is_unorm8_source_bound = false
) {
	constexpr float center = 32767.5f;
	x = x - T(center);
	y = y - T(center);

	// A half-code uncertainty in XY can make a horizon normal appear to have positive Z
	if (is_unorm8_source_bound)
	{
		using std::abs;
		constexpr float half_step = 128.5f;
		x = abs(x) + T(half_step);
		y = abs(y) + T(half_step);
	}

	return T(center * center) - (x * x + y * y);
}

/** @brief Squared XY radius beyond which a single-texel error is penalized. */
static constexpr float normal_peak_xy_threshold_squared = (32767.5f * 0.5f) * (32767.5f * 0.5f);

/**
 * @brief Penalize a single large XY miss beyond half the unit-circle radius.
 *
 * @param peak_error   The largest squared XY error in UNORM16 sample units.
 *
 * @return The weighted block penalty.
 */
static ASTCENC_SIMD_INLINE float compute_nml_peak_xy_penalty(
	float peak_error
) {
	return astc::max(0.0f, peak_error - normal_peak_xy_threshold_squared) * 2.0f;
}

/**
 * @brief Check whether a partition's decoded endpoint bounds can clip Z.
 *
 * @param ep0          The first endpoint.
 * @param ep1          The second endpoint.
 * @param u8_control   The control from prepare_unorm8_rounding().
 *
 * @return @c true if the XY rectangle can reach the unit circle.
 */
static ASTCENC_SIMD_INLINE bool can_clip_nml_z(
	vint4 ep0,
	vint4 ep1,
	vint4 u8_control
) {
	// Interpolation and UNORM8 rounding are monotone within each component
	constexpr float center = 32767.5f;
	vfloat4 low = int_to_float(apply_unorm8_rounding(ep0, u8_control)) - center;
	vfloat4 high = int_to_float(apply_unorm8_rounding(ep1, u8_control)) - center;
	vfloat4 bound = max(abs(low), abs(high));
	float x = bound.lane<0>();
	float y = bound.lane<3>();
	return x * x + y * y >= (center * center);
}

/**
 * @brief Decode a batch of one normal component from endpoints and weights.
 *
 * @param base         The replicated first endpoint.
 * @param delta        The replicated signed endpoint difference.
 * @param weights      The SIMD batch of interpolation weights.
 * @param u8_control   The replicated UNORM8 rounding control.
 *
 * @return The decoded component in UNORM16 sample units.
 */
static ASTCENC_SIMD_INLINE vfloat decode_nml_component(
	vint base,
	vint delta,
	vint weights,
	vint u8_control
) {
	vint color = base + asr<6>(delta * weights + vint(32));
	return int_to_float(apply_unorm8_rounding(color, u8_control));
}

/**
 * @brief Score a single-partition L+A normal candidate across texels.
 *
 * @tparam is_dual_plane   @c true if Y has a separate weight plane.
 *
 * @param config   The compressor configuration.
 * @param bsd      The block size information.
 * @param di       The selected weight grid decimation.
 * @param scb      The symbolic compressed encoding.
 * @param blk      The original image block.
 *
 * @return The XY sample error including the clipped-Z and peak-XY penalties.
 */
template<bool is_dual_plane>
static ASTCENC_SIMD_INLINE float compute_nml_la_error(
	const astcenc_config& config,
	const block_size_descriptor& bsd,
	const decimation_info& di,
	const symbolic_compressed_block& scb,
	const image_block& blk
) {
	ASTCENC_ALIGNAS int plane1_weights[BLOCK_MAX_TEXELS];
	ASTCENC_ALIGNAS int plane2_weights[BLOCK_MAX_TEXELS];
	unpack_weights(bsd, scb, di, is_dual_plane, plane1_weights, plane2_weights);

	const int* y_weights = plane1_weights;
	if constexpr (is_dual_plane)
	{
		// The grayscale dual-plane search only separates alpha
		y_weights = plane2_weights;
	}

	vint4 ep0;
	vint4 ep1;
	unpack_color_endpoints(config.profile, scb.color_formats[0], scb.color_values[0],
	                       nullptr, nullptr, ep0, ep1);
	vint4 u8_control4 = prepare_unorm8_rounding(get_u8_component_mask(config.profile, blk));
	vint u8_control = broadcast_quad(u8_control4);
	bool is_clip_possible = can_clip_nml_z(ep0, ep1, u8_control4);
	vint4 delta = ep1 - ep0;
	vint x_base(ep0.lane<0>());
	vint y_base(ep0.lane<3>());
	vint x_delta(delta.lane<0>());
	vint y_delta(delta.lane<3>());

	vfloatacc sum = vfloatacc::zero();

	for (unsigned int i = 0; i < bsd.texel_count; i += ASTCENC_SIMD_WIDTH)
	{
		vfloat decoded_x = decode_nml_component(x_base, x_delta, vint::loada(plane1_weights + i), u8_control);
		vfloat decoded_y = decode_nml_component(y_base, y_delta, vint::loada(y_weights + i), u8_control);
		vfloat source_x = loada(blk.data_r + i);
		vfloat source_y = loada(blk.data_a + i);
		vfloat dx = source_x - decoded_x;
		vfloat dy = source_y - decoded_y;
		vfloat dx_squared = dx * dx;
		vfloat dy_squared = dy * dy;
		vfloat error = dx_squared + dy_squared;

		if (is_clip_possible)
		{
			vmask is_clipped = compute_nml_z_sq(decoded_x, decoded_y) <= vfloat::zero();
			if (any(is_clipped))
			{
				vfloat source_z_squared = compute_nml_z_sq(source_x, source_y, blk.decode_unorm8);
				vfloat penalty = max(vfloat::zero(), source_z_squared);
				error += select(vfloat::zero(), penalty, is_clipped);
			}
		}

		vmask is_active = (vint(i) + vint::lane_id()) < vint(bsd.texel_count);
		haccumulate(sum, error, is_active);
	}

	// Clamped Z squared has a gradient of at most two in unit-normal coordinates
	float block_error = hadd_s(sum);
	if (block_error <= normal_peak_xy_threshold_squared * 0.2f)
	{
		return block_error;
	}

	vfloat peak_xy = vfloat::zero();
	for (unsigned int i = 0; i < bsd.texel_count; i += ASTCENC_SIMD_WIDTH)
	{
		vfloat decoded_x = decode_nml_component(x_base, x_delta, vint::loada(plane1_weights + i), u8_control);
		vfloat decoded_y = decode_nml_component(y_base, y_delta, vint::loada(y_weights + i), u8_control);

		vfloat source_x = loada(blk.data_r + i);
		vfloat source_y = loada(blk.data_a + i);
		vfloat dx = source_x - decoded_x;
		vfloat dy = source_y - decoded_y;

		vfloat source_z_sq = max(vfloat::zero(), compute_nml_z_sq(source_x, source_y));
		vfloat decoded_z_sq = max(vfloat::zero(), compute_nml_z_sq(decoded_x, decoded_y));
		vfloat overshoot = max(vfloat::zero(), decoded_z_sq - source_z_sq);
		constexpr float inv_radius_sq = 1.0f / (32767.5f * 32767.5f);
		vfloat peak_error = dx * dx + dy * dy + overshoot * overshoot * inv_radius_sq;

		vmask is_active = (vint(i) + vint::lane_id()) < vint(bsd.texel_count);
		peak_xy = max(peak_xy, select(vfloat::zero(), peak_error, is_active));
	}

	return block_error + compute_nml_peak_xy_penalty(hmax_s(peak_xy));
}

/**
 * @brief Compute two-plane block error with optional channel weighting.
 *
 * @tparam is_weighted   @c true to apply channel weights; @c false requires unit weights.
 * @tparam is_normal     @c true to score the loss of reconstructed Z.
 *
 * @param config   The compressor configuration.
 * @param bsd      The block size information.
 * @param di       The selected weight grid decimation.
 * @param scb      The symbolic compressed encoding.
 * @param blk      The original image block color data.
 *
 * @return The computed error, or a negative value for a rejected RGBM encoding.
 */
template<bool is_weighted, bool is_normal = false>
static ASTCENC_SIMD_INLINE float compute_symbolic_block_difference_2plane_impl(
	const astcenc_config& config,
	const block_size_descriptor& bsd,
	const decimation_info& di,
	const symbolic_compressed_block& scb,
	const image_block& blk
) {
	// Reject error blocks
	if (scb.block_type == SYM_BTYPE_ERROR)
	{
		return ERROR_CALC_DEFAULT;
	}

	assert(scb.block_mode >= 0);
	assert(scb.partition_count == 1);
	assert(bsd.get_block_mode(scb.block_mode).is_dual_plane == 1);

	// Undecimate the weights
	int plane1_weights[BLOCK_MAX_TEXELS];
	int plane2_weights[BLOCK_MAX_TEXELS];
	unpack_weights(bsd, scb, di, true, plane1_weights, plane2_weights);

	vmask4 plane2_mask = vint4::lane_id() == vint4(scb.plane2_component);

	vfloat4 error_weight = blk.channel_weight;
	if constexpr (is_normal)
	{
		error_weight = vfloat4(1.0f, 0.0f, 0.0f, 1.0f);
	}

	vfloat4 summa = vfloat4::zero();
	float peak_xy = 0.0f;

	// Decode the color endpoints for this partition
	vint4 ep0;
	vint4 ep1;

	unpack_color_endpoints(config.profile,
	                       scb.color_formats[0],
	                       scb.color_values[0],
	                       nullptr, nullptr,
	                       ep0, ep1);

	vmask4 u8_mask = get_u8_component_mask(config.profile, blk);
	vint4 u8_control = prepare_unorm8_rounding(u8_mask);

	bool is_clip_possible = false;
	if constexpr (is_normal)
	{
		is_clip_possible = can_clip_nml_z(ep0, ep1, u8_control);
	}

	// Unpack and compute error for each texel in the partition
	unsigned int texel_count = bsd.texel_count;
	for (unsigned int i = 0; i < texel_count; i++)
	{
		vint4 weight = select(vint4(plane1_weights[i]), vint4(plane2_weights[i]), plane2_mask);
		vint4 colori = lerp_color_int(u8_control, ep0, ep1, weight);

		vfloat4 color = int_to_float(colori);
		vfloat4 oldColor = blk.texel(i);
		vfloat4 error;

		if constexpr (is_normal)
		{
			error = oldColor - color;
		}
		else if (config.is_rgbm())
		{
			// Reject zero-M texels. Rejecting all useful encodings can force maximum-brightness
			// artifacts. Biasing input M to at least 16 or 32 reduces this risk, but cannot
			// eliminate it at low bit rates.
			if (color.lane<3>() == 0.0f)
			{
				return -ERROR_CALC_DEFAULT;
			}

			// Compute error based on decoded RGBM color
			color = vfloat4(
				color.lane<0>() * color.lane<3>() * config.rgbm_m_scale,
				color.lane<1>() * color.lane<3>() * config.rgbm_m_scale,
				color.lane<2>() * color.lane<3>() * config.rgbm_m_scale,
				1.0f
			);

			oldColor = vfloat4(
				oldColor.lane<0>() * oldColor.lane<3>() * config.rgbm_m_scale,
				oldColor.lane<1>() * oldColor.lane<3>() * config.rgbm_m_scale,
				oldColor.lane<2>() * oldColor.lane<3>() * config.rgbm_m_scale,
				1.0f
			);

			// Bound differences because the RGBM reconstruction scale is unbounded
			error = min(abs(oldColor - color), 1e15f);
		}
		else
		{
			error = oldColor - color;
		}

		error = error * error;

		vfloat4 metric;
		if constexpr (is_weighted)
		{
			metric = dot(error, error_weight);
		}
		else
		{
			metric = vfloat4(hadd_s(error));
		}

		if constexpr (is_normal)
		{
			peak_xy = astc::max(peak_xy, error.lane<0>() + error.lane<3>());

			if (is_clip_possible)
			{
				float decoded_z_squared = compute_nml_z_sq(color.lane<0>(), color.lane<3>());
				if (decoded_z_squared <= 0.0f)
				{
					float source_z_squared = compute_nml_z_sq(
						oldColor.lane<0>(), oldColor.lane<3>(), blk.decode_unorm8);
					metric += vfloat4(astc::max(0.0f, source_z_squared));
				}
			}
		}

		summa += min(metric, ERROR_CALC_DEFAULT);
	}

	if constexpr (is_normal)
	{
		return summa.lane<0>() + compute_nml_peak_xy_penalty(peak_xy);
	}
	else
	{
		return summa.lane<0>();
	}
}

/* See header for documentation. */
float compute_symbolic_block_difference_2plane_nml(
	const astcenc_config& config,
	const block_size_descriptor& bsd,
	const decimation_info& di,
	const symbolic_compressed_block& scb,
	const image_block& blk
) {
	if (blk.is_la_block())
	{
		return compute_nml_la_error<true>(config, bsd, di, scb, blk);
	}

	return compute_symbolic_block_difference_2plane_impl<true, true>(config, bsd, di, scb, blk);
}

/* See header for documentation. */
float compute_symbolic_block_difference_2plane(
	const astcenc_config& config,
	const block_size_descriptor& bsd,
	const decimation_info& di,
	const symbolic_compressed_block& scb,
	const image_block& blk
) {
	return compute_symbolic_block_difference_2plane_impl<true>(config, bsd, di, scb, blk);
}

/* See header for documentation. */
float compute_symbolic_block_difference_2plane_unweighted(
	const astcenc_config& config,
	const block_size_descriptor& bsd,
	const decimation_info& di,
	const symbolic_compressed_block& scb,
	const image_block& blk
) {
	assert(blk.is_unit_weight());

	return compute_symbolic_block_difference_2plane_impl<false>(config, bsd, di, scb, blk);
}

/**
 * @brief Compute single-plane block error with optional channel weighting.
 *
 * @tparam is_weighted   @c true to apply channel weights; @c false requires unit weights.
 *
 * @tparam is_normal     @c true to score the loss of reconstructed Z.
 * @param config   The compressor configuration.
 * @param bsd      The block size information.
 * @param pi       The selected partitioning.
 * @param di       The selected weight grid decimation.
 * @param scb      The symbolic compressed encoding.
 * @param blk      The original image block color data.
 *
 * @return The computed error, or a negative value for a rejected RGBM encoding.
 */
template<bool is_weighted, bool is_normal = false>
static ASTCENC_SIMD_INLINE float compute_symbolic_block_difference_1plane_impl(
	const astcenc_config& config,
	const block_size_descriptor& bsd,
	const partition_info& pi,
	const decimation_info& di,
	const symbolic_compressed_block& scb,
	const image_block& blk
) {
	assert(bsd.get_block_mode(scb.block_mode).is_dual_plane == 0);

	// Reject error blocks
	if (scb.block_type == SYM_BTYPE_ERROR)
	{
		return ERROR_CALC_DEFAULT;
	}

	assert(scb.block_mode >= 0);

	unsigned int partition_count = scb.partition_count;

	// Undecimate the weights
	int plane1_weights[BLOCK_MAX_TEXELS];
	unpack_weights(bsd, scb, di, false, plane1_weights, nullptr);

	vmask4 u8_mask = get_u8_component_mask(config.profile, blk);
	vint4 u8_control = prepare_unorm8_rounding(u8_mask);

	vfloat4 error_weight = blk.channel_weight;
	if constexpr (is_normal)
	{
		error_weight = vfloat4(1.0f, 0.0f, 0.0f, 1.0f);
	}

	vfloat4 summa = vfloat4::zero();
	float peak_xy = 0.0f;
	for (unsigned int i = 0; i < partition_count; i++)
	{
		// Decode the color endpoints for this partition
		vint4 ep0;
		vint4 ep1;

		unpack_color_endpoints(config.profile,
		                       scb.color_formats[i],
		                       scb.color_values[i],
		                       nullptr, nullptr,
		                       ep0, ep1);

		// Unpack and compute error for each texel in the partition
		unsigned int texel_count = pi.partition_texel_count[i];
		for (unsigned int j = 0; j < texel_count; j++)
		{
			unsigned int tix = pi.texels_of_partition[i][j];
			vint4 colori = lerp_color_int(u8_control, ep0, ep1, vint4(plane1_weights[tix]));

			vfloat4 color = int_to_float(colori);
			vfloat4 oldColor = blk.texel(tix);
			vfloat4 error;

			if constexpr (is_normal)
			{
				error = oldColor - color;
			}
			else if (config.is_rgbm())
			{
				// Reject zero-M texels. Rejecting all useful encodings can force maximum-brightness
				// artifacts. Biasing input M to at least 16 or 32 reduces this risk, but cannot
				// eliminate it at low bit rates.
				if (color.lane<3>() == 0.0f)
				{
					return -ERROR_CALC_DEFAULT;
				}

				// Compute error based on decoded RGBM color
				color = vfloat4(
					color.lane<0>() * color.lane<3>() * config.rgbm_m_scale,
					color.lane<1>() * color.lane<3>() * config.rgbm_m_scale,
					color.lane<2>() * color.lane<3>() * config.rgbm_m_scale,
					1.0f
				);

				oldColor = vfloat4(
					oldColor.lane<0>() * oldColor.lane<3>() * config.rgbm_m_scale,
					oldColor.lane<1>() * oldColor.lane<3>() * config.rgbm_m_scale,
					oldColor.lane<2>() * oldColor.lane<3>() * config.rgbm_m_scale,
					1.0f
				);

				// Bound differences because the RGBM reconstruction scale is unbounded
				error = min(abs(oldColor - color), 1e15f);
			}
			else
			{
				error = oldColor - color;
			}

			error = error * error;

			vfloat4 metric;
			if constexpr (is_weighted)
			{
				metric = dot(error, error_weight);
			}
			else
			{
				metric = vfloat4(hadd_s(error));
			}

			if constexpr (is_normal)
			{
				float decoded_z_sq = compute_nml_z_sq(color.lane<0>(), color.lane<3>());
				float source_z_sq = astc::max(0.0f, compute_nml_z_sq(oldColor.lane<0>(), oldColor.lane<3>()));
				float overshoot = astc::max(0.0f, decoded_z_sq - source_z_sq);
				constexpr float inv_radius_sq = 1.0f / (32767.5f * 32767.5f);
				float peak_error = error.lane<0>() + error.lane<3>() + overshoot * overshoot * inv_radius_sq;
				peak_xy = astc::max(peak_xy, peak_error);

				if (decoded_z_sq <= 0.0f)
				{
					float source_z_bound = compute_nml_z_sq(
						oldColor.lane<0>(), oldColor.lane<3>(), blk.decode_unorm8);
					metric += vfloat4(astc::max(0.0f, source_z_bound));
				}
			}

			summa += min(metric, ERROR_CALC_DEFAULT);
		}
	}

	if constexpr (is_normal)
	{
		return summa.lane<0>() + compute_nml_peak_xy_penalty(peak_xy);
	}
	else
	{
		return summa.lane<0>();
	}
}

/* See header for documentation. */
float compute_symbolic_block_difference_1plane_nml(
	const astcenc_config& config,
	const block_size_descriptor& bsd,
	const partition_info& pi,
	const decimation_info& di,
	const symbolic_compressed_block& scb,
	const image_block& blk
) {
	return compute_symbolic_block_difference_1plane_impl<true, true>(config, bsd, pi, di, scb, blk);
}

/* See header for documentation. */
float compute_symbolic_block_difference_1plane(
	const astcenc_config& config,
	const block_size_descriptor& bsd,
	const partition_info& pi,
	const decimation_info& di,
	const symbolic_compressed_block& scb,
	const image_block& blk
) {
	return compute_symbolic_block_difference_1plane_impl<true>(config, bsd, pi, di, scb, blk);
}

/* See header for documentation. */
float compute_symbolic_block_difference_1plane_unweighted(
	const astcenc_config& config,
	const block_size_descriptor& bsd,
	const partition_info& pi,
	const decimation_info& di,
	const symbolic_compressed_block& scb,
	const image_block& blk
) {
	assert(blk.is_unit_weight());

	return compute_symbolic_block_difference_1plane_impl<false>(config, bsd, pi, di, scb, blk);
}

/**
 * @brief Compute single-plane, single-partition error using known endpoints and weights.
 *
 * @tparam is_weighted   @c true to apply channel weights; @c false requires unit weights.
 * @tparam is_rgb        @c true if the source and both decoded endpoints have opaque alpha.
 * @tparam is_normal     @c true to score the loss of reconstructed Z.
 *
 * @param bsd                The block size information.
 * @param blk                The original image block color data.
 * @param ep0                The decoded first endpoint.
 * @param ep1                The decoded second endpoint.
 * @param plane1_weights     The undecimated interpolation weights.
 * @param u8_control         The replicated control from prepare_unorm8_rounding().
 * @param is_clip_possible   Whether decoded XY can clip Z.
 *
 * @return The computed error.
 */
template<bool is_weighted, bool is_rgb, bool is_normal = false>
static ASTCENC_SIMD_INLINE float compute_symbolic_block_difference_1plane_1partition_impl(
	const block_size_descriptor& bsd,
	const image_block& blk,
	vint4 ep0,
	vint4 ep1,
	const int* plane1_weights,
	vint u8_control,
	bool is_clip_possible = false
) {
	// Unpack and compute error for each texel in the partition
	vint4 ep_delta = ep1 - ep0;
	vint ep0_r(ep0.lane<0>());
	vint ep0_g(ep0.lane<1>());
	vint ep0_b(ep0.lane<2>());
	vint ep0_a(ep0.lane<3>());

	vint ep_delta_r(ep_delta.lane<0>());
	vint ep_delta_g(ep_delta.lane<1>());
	vint ep_delta_b(ep_delta.lane<2>());
	vint ep_delta_a(ep_delta.lane<3>());

	vfloat4 error_weight = blk.channel_weight;
	if constexpr (is_normal)
	{
		error_weight = vfloat4(1.0f, 0.0f, 0.0f, 1.0f);
	}

	vfloatacc error_sum = vfloatacc::zero();
	vfloat peak_xy = vfloat::zero();
	vint lane_id = vint::lane_id();
	unsigned int texel_count = bsd.texel_count;
	for (unsigned int i = 0; i < texel_count; i += ASTCENC_SIMD_WIDTH)
	{
		vmask mask = lane_id < vint(texel_count);
		vint weight = vint::loada(plane1_weights + i);

		vint colori_r = ep0_r + asr<6>(ep_delta_r * weight + vint(32));
		vint colori_g = ep0_g + asr<6>(ep_delta_g * weight + vint(32));
		vint colori_b = ep0_b + asr<6>(ep_delta_b * weight + vint(32));

		// If using U8 decode mode, replicate top 8 bits so rest of codec can assume 0xFFFF max
		colori_r = apply_unorm8_rounding(colori_r, u8_control);
		colori_g = apply_unorm8_rounding(colori_g, u8_control);
		colori_b = apply_unorm8_rounding(colori_b, u8_control);

		// Compute color diff
		vfloat source_r = loada(blk.data_r + i);
		vfloat decoded_r = int_to_float(colori_r);
		vfloat error_r = source_r - decoded_r;
		vfloat error_g = loada(blk.data_g + i) - int_to_float(colori_g);
		vfloat error_b = loada(blk.data_b + i) - int_to_float(colori_b);

		// Compute squared error metric
		error_r = error_r * error_r;
		error_g = error_g * error_g;
		error_b = error_b * error_b;

		vfloat metric;
		if constexpr (is_weighted)
		{
			metric = error_r * error_weight.lane<0>()
			       + error_g * error_weight.lane<1>()
			       + error_b * error_weight.lane<2>();
		}
		else
		{
			metric = error_r + error_g + error_b;
		}

		// Opaque source and endpoint alpha values contribute exactly zero error
		if constexpr (!is_rgb)
		{
			vint colori_a = ep0_a + asr<6>(ep_delta_a * weight + vint(32));
			colori_a = apply_unorm8_rounding(colori_a, u8_control);

			vfloat source_a = loada(blk.data_a + i);
			vfloat decoded_a = int_to_float(colori_a);
			vfloat error_a = source_a - decoded_a;
			error_a = error_a * error_a;
			if constexpr (is_weighted)
			{
				metric = metric + error_a * error_weight.lane<3>();
			}
			else
			{
				metric = metric + error_a;
			}

			if constexpr (is_normal)
			{
				peak_xy = max(peak_xy, select(vfloat::zero(), error_r + error_a, mask));

				if (is_clip_possible)
				{
					vmask is_clipped = compute_nml_z_sq(decoded_r, decoded_a) <= vfloat::zero();
					if (any(is_clipped))
					{
						vfloat source_z_squared = compute_nml_z_sq(source_r, source_a, blk.decode_unorm8);
						vfloat penalty = max(vfloat::zero(), source_z_squared);
						metric += select(vfloat::zero(), penalty, is_clipped);
					}
				}
			}
		}

		lane_id += vint(ASTCENC_SIMD_WIDTH);
		haccumulate(error_sum, metric, mask);
	}

	if constexpr (is_normal)
	{
		return hadd_s(error_sum) + compute_nml_peak_xy_penalty(hmax_s(peak_xy));
	}
	else
	{
		return hadd_s(error_sum);
	}
}

/** @brief The decoded color endpoints for a single partition. */
struct decoded_endpoint_pair
{
	/** @brief The first decoded endpoint. */
	vint4 color0;

	/** @brief The second decoded endpoint. */
	vint4 color1;

	/**
	 * @brief Check whether both endpoints have alpha exactly 1.0 in UNORM16.
	 *
	 * @return @c true if both decoded alpha values are 65535.
	 */
	bool is_opaque() const
	{
		return (color0.lane<3>() == 65535) && (color1.lane<3>() == 65535);
	}
};

/* See declaration for documentation. */
template<bool is_weighted>
static ASTCENC_SIMD_INLINE float compute_prepared_1plane_1partition_error(
	const block_size_descriptor& bsd,
	const image_block& blk,
	vint4 ep0,
	vint4 ep1,
	const int* plane1_weights,
	vint u8_control
) {
	decoded_endpoint_pair ep {
		.color0 = ep0,
		.color1 = ep1
	};

	// LNS source and endpoint encodings of 1.0 differ
	if (!blk.is_hdr_a() && blk.is_opaque() && ep.is_opaque())
	{
		return compute_symbolic_block_difference_1plane_1partition_impl<is_weighted, true>(
			bsd, blk, ep0, ep1, plane1_weights, u8_control);
	}

	return compute_symbolic_block_difference_1plane_1partition_impl<is_weighted, false>(
		bsd, blk, ep0, ep1, plane1_weights, u8_control);
}

/**
 * @brief Compute single-plane, single-partition block error with optional channel weighting.
 *
 * @tparam is_weighted   @c true to apply channel weights; @c false requires unit weights.
 * @tparam is_normal     @c true to score the loss of reconstructed Z.
 *
 * @param config   The compressor configuration.
 * @param bsd      The block size information.
 * @param di       The selected weight grid decimation.
 * @param scb      The symbolic compressed encoding.
 * @param blk      The original image block color data.
 *
 * @return The computed error, or ERROR_CALC_DEFAULT for an error block.
 */
template<bool is_weighted, bool is_normal = false>
static ASTCENC_SIMD_INLINE float compute_symbolic_block_difference_1plane_1partition_impl(
	const astcenc_config& config,
	const block_size_descriptor& bsd,
	const decimation_info& di,
	const symbolic_compressed_block& scb,
	const image_block& blk
) {
	// Reject error blocks before reading their mode or endpoint fields
	if (scb.block_type == SYM_BTYPE_ERROR)
	{
		return ERROR_CALC_DEFAULT;
	}

	assert(scb.block_mode >= 0);
	assert(scb.partition_count == 1);

	// Undecimate the weights
	ASTCENC_ALIGNAS int plane1_weights[BLOCK_MAX_TEXELS];
	unpack_weights(bsd, scb, di, false, plane1_weights, nullptr);

	// Decode the color endpoints for this partition
	decoded_endpoint_pair ep;

	unpack_color_endpoints(config.profile, scb.color_formats[0], scb.color_values[0],
	                       nullptr, nullptr, ep.color0, ep.color1);

	vmask4 u8_mask = get_u8_component_mask(config.profile, blk);
	vint4 u8_control4 = prepare_unorm8_rounding(all(u8_mask));
	vint u8_control = broadcast_quad(u8_control4);

	if constexpr (is_normal)
	{
		bool is_clip_possible = can_clip_nml_z(ep.color0, ep.color1, u8_control4);
		return compute_symbolic_block_difference_1plane_1partition_impl<is_weighted, false, true>(
			bsd, blk, ep.color0, ep.color1, plane1_weights, u8_control, is_clip_possible);
	}
	else
	{
		return compute_prepared_1plane_1partition_error<is_weighted>(
			bsd, blk, ep.color0, ep.color1, plane1_weights, u8_control);
	}
}

/* See header for documentation. */
float compute_symbolic_block_difference_1plane_1partition_nml(
	const astcenc_config& config,
	const block_size_descriptor& bsd,
	const partition_info&,
	const decimation_info& di,
	const symbolic_compressed_block& scb,
	const image_block& blk
) {
	if (blk.is_la_block())
	{
		return compute_nml_la_error<false>(config, bsd, di, scb, blk);
	}

	return compute_symbolic_block_difference_1plane_1partition_impl<true, true>(config, bsd, di, scb, blk);
}

/* See header for documentation. */
float compute_symbolic_block_difference_1plane_1partition(
	const astcenc_config& config,
	const block_size_descriptor& bsd,
	const partition_info&,
	const decimation_info& di,
	const symbolic_compressed_block& scb,
	const image_block& blk
) {
	return compute_symbolic_block_difference_1plane_1partition_impl<true>(config, bsd, di, scb, blk);
}

/* See header for documentation. */
float compute_symbolic_block_difference_1plane_1partition_unweighted(
	const astcenc_config& config,
	const block_size_descriptor& bsd,
	const partition_info&,
	const decimation_info& di,
	const symbolic_compressed_block& scb,
	const image_block& blk
) {
	assert(blk.is_unit_weight());

	return compute_symbolic_block_difference_1plane_1partition_impl<false>(config, bsd, di, scb, blk);
}

/**
 * @brief Compute weighted single-plane, single-partition LDR error.
 *
 * @tparam is_rgb   @c true if the source and both decoded endpoints have opaque alpha.
 *
 * @param config        The compressor configuration.
 * @param bsd           The block size information.
 * @param di            The weight grid decimation table.
 * @param scb           The symbolic compressed encoding.
 * @param blk           The original image block color data.
 * @param ep0           The decoded first endpoint.
 * @param ep1           The decoded second endpoint.
 * @param weights       The per-texel importance weights.
 * @param error_limit   The partial error at which further scoring can be skipped.
 *
 * @return The computed error, or a partial error at least @c error_limit.
 */
template<bool is_rgb>
static float compute_symbolic_block_difference_1plane_1partition_weighted_impl(
	const astcenc_config& config,
	const block_size_descriptor& bsd,
	const decimation_info& di,
	const symbolic_compressed_block& scb,
	const image_block& blk,
	vint4 ep0,
	vint4 ep1,
	const float* weights,
	float error_limit
) {
	assert(config.is_ldr());
	assert(scb.block_type == SYM_BTYPE_NONCONST);
	assert(scb.partition_count == 1);
	assert(scb.plane2_component == -1);

	// Undecimate the weights
	ASTCENC_ALIGNAS int plane1_weights[BLOCK_MAX_TEXELS];
	unpack_weights(bsd, scb, di, false, plane1_weights, nullptr);

	vmask4 u8_mask = get_u8_component_mask(config.profile, blk);
	vint u8_control = broadcast_quad(prepare_unorm8_rounding(all(u8_mask)));

	// Unpack and compute error for each texel in the partition
	vint4 ep_delta = ep1 - ep0;
	vint ep0_r(ep0.lane<0>());
	vint ep0_g(ep0.lane<1>());
	vint ep0_b(ep0.lane<2>());
	vint ep0_a(ep0.lane<3>());

	vint ep_delta_r(ep_delta.lane<0>());
	vint ep_delta_g(ep_delta.lane<1>());
	vint ep_delta_b(ep_delta.lane<2>());
	vint ep_delta_a(ep_delta.lane<3>());

	vfloatacc error_sum = vfloatacc::zero();
	vint lane_id = vint::lane_id();
	unsigned int texel_count = bsd.texel_count;
	for (unsigned int i = 0; i < texel_count; i += ASTCENC_SIMD_WIDTH)
	{
		vint weight = vint::loada(plane1_weights + i);

		vint colori_r = ep0_r + asr<6>(ep_delta_r * weight + vint(32));
		vint colori_g = ep0_g + asr<6>(ep_delta_g * weight + vint(32));
		vint colori_b = ep0_b + asr<6>(ep_delta_b * weight + vint(32));

		// If using U8 decode mode, replicate top 8 bits so rest of codec can assume 0xFFFF max
		colori_r = apply_unorm8_rounding(colori_r, u8_control);
		colori_g = apply_unorm8_rounding(colori_g, u8_control);
		colori_b = apply_unorm8_rounding(colori_b, u8_control);

		// Compute color diff
		vfloat error_r = loada(blk.data_r + i) - int_to_float(colori_r);
		vfloat error_g = loada(blk.data_g + i) - int_to_float(colori_g);
		vfloat error_b = loada(blk.data_b + i) - int_to_float(colori_b);

		// Compute squared error metric
		error_r = error_r * error_r;
		error_g = error_g * error_g;
		error_b = error_b * error_b;

		vfloat metric = error_r * blk.channel_weight.lane<0>()
		              + error_g * blk.channel_weight.lane<1>()
		              + error_b * blk.channel_weight.lane<2>();

		// Opaque source and endpoint alpha values contribute exactly zero error
		if constexpr (!is_rgb)
		{
			vint colori_a = ep0_a + asr<6>(ep_delta_a * weight + vint(32));
			colori_a = apply_unorm8_rounding(colori_a, u8_control);

			vfloat error_a = loada(blk.data_a + i) - int_to_float(colori_a);
			error_a = error_a * error_a;
			metric = metric + error_a * blk.channel_weight.lane<3>();
		}

		metric = metric * vfloat(weights + i);

		// Mask off bad lanes
		vmask mask = lane_id < vint(texel_count);
		lane_id += vint(ASTCENC_SIMD_WIDTH);
		haccumulate(error_sum, metric, mask);

		// Early checkpoint to skip checking if it's a clear fail already
		if ((i + ASTCENC_SIMD_WIDTH) == 16)
		{
			float partial_error = hadd_s(error_sum);
			if (partial_error >= error_limit)
			{
				return partial_error;
			}
		}
	}

	return hadd_s(error_sum);
}

/* See header for documentation. */
float compute_symbolic_block_difference_1plane_1partition_weighted(
	const astcenc_config& config,
	const block_size_descriptor& bsd,
	const decimation_info& di,
	const symbolic_compressed_block& scb,
	const image_block& blk,
	vint4 ep0,
	vint4 ep1,
	const float* weights,
	float error_limit
) {
	decoded_endpoint_pair ep {
		.color0 = ep0,
		.color1 = ep1
	};

	// LNS source and endpoint encodings of 1.0 differ
	if (!blk.is_hdr_a() && blk.is_opaque() && ep.is_opaque())
	{
		return compute_symbolic_block_difference_1plane_1partition_weighted_impl<true>(
			config, bsd, di, scb, blk, ep0, ep1, weights, error_limit);
	}

	return compute_symbolic_block_difference_1plane_1partition_weighted_impl<false>(
		config, bsd, di, scb, blk, ep0, ep1, weights, error_limit);
}

#endif
