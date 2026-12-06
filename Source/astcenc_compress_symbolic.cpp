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
 * @brief Functions to compress a symbolic block.
 */

#include "astcenc_internal.h"
#include "astcenc_diagnostic_trace.h"

#include <cassert>

/**
 * @brief Merge two planes of endpoints into a single vector.
 *
 * @param      ep_plane1          The endpoints for plane 1.
 * @param      ep_plane2          The endpoints for plane 2.
 * @param      component_plane2   The color component for plane 2.
 * @param[out] result             The merged output.
 */
static void merge_endpoints(
	const endpoints& ep_plane1,
	const endpoints& ep_plane2,
	unsigned int component_plane2,
	endpoints& result
) {
	unsigned int partition_count = ep_plane1.partition_count;
	assert(partition_count == 1);

	vmask4 sep_mask = vint4::lane_id() == vint4(component_plane2);

	result.partition_count = partition_count;
	result.endpt0[0] = select(ep_plane1.endpt0[0], ep_plane2.endpt0[0], sep_mask);
	result.endpt1[0] = select(ep_plane1.endpt1[0], ep_plane2.endpt1[0], sep_mask);
}

/**
 * @brief Refine undecimated weights for a single-partition block.
 *
 * Single partition blocks can have one or two weight planes, so we need to process
 * both scenarios. Specializing these into separate functions has no measurable benefit.
 *
 * @param         decode_mode   The decode mode (LDR, HDR).
 * @param         bm            The selected block mode.
 * @param         blk           The image block color data to compress.
 * @param[in,out] scb           The symbolic block with initialized SIMD weight padding.
 *
 * @return @c true if any weight was adjusted.
 */
static bool realign_weights_undecimated_1partition(
	astcenc_profile decode_mode,
	const block_mode& bm,
	const image_block& blk,
	symbolic_compressed_block& scb
) {
	assert(scb.partition_count == 1);

	// One endpoint pair is shared by all weight planes
	const quant_and_transfer_table& qat = quant_and_xfer_tables[bm.quant_mode];

	vint4 endpnt0;
	vint4 endpnt1;
	unpack_color_endpoints(decode_mode,
	                       scb.color_formats[0],
	                       scb.color_values[0],
	                       nullptr, nullptr,
	                       endpnt0, endpnt1);

	vfloat4 color_base = int_to_float(endpnt0);
	vfloat4 endpoint_delta = int_to_float(endpnt1 - endpnt0) * (1.0f / 64.0f);

	promise(blk.texel_count > 0);

	uint8_t* dec_weights_uquant = scb.weights;
	bool is_adjusted = false;
	vfloat4 error_weight = blk.channel_weight;

	unsigned int max_plane = bm.is_dual_plane;
	vmask4 plane_mask = vint4::lane_id() == vint4(scb.plane2_component);

	// Refine each plane independently using the shared endpoint base and delta
	for (unsigned int pl_idx = 0; pl_idx <= max_plane; pl_idx++)
	{
		vfloat4 color_offset = select(endpoint_delta, vfloat4::zero(), plane_mask);

		vfloat base_r(color_base.lane<0>());
		vfloat base_g(color_base.lane<1>());
		vfloat base_b(color_base.lane<2>());
		vfloat base_a(color_base.lane<3>());

		vfloat offset_r(color_offset.lane<0>());
		vfloat offset_g(color_offset.lane<1>());
		vfloat offset_b(color_offset.lane<2>());
		vfloat offset_a(color_offset.lane<3>());

		// Channel error weights are shared by every texel in this plane
		vfloat4 weighted_offset = color_offset * error_weight;

		vfloat weighted_offset_r(weighted_offset.lane<0>());
		vfloat weighted_offset_g(weighted_offset.lane<1>());
		vfloat weighted_offset_b(weighted_offset.lane<2>());
		vfloat weighted_offset_a(weighted_offset.lane<3>());

		vfloat error_quadratic(dot_s(color_offset * color_offset, error_weight));
		vmask is_adjusted_batch(false);

		// Color and weight padding allow full SIMD batches for the final texels
		for (unsigned int texel = 0; texel < blk.texel_count; texel += ASTCENC_SIMD_WIDTH)
		{
			vint uqw(dec_weights_uquant + texel);
			vfloat uqw_base = int_to_float(uqw);

			// Accumulate channel pairs to limit live vectors and preserve the dot product order
			vfloat residual_r = (base_r + offset_r * uqw_base) - loada(blk.data_r + texel);
			vfloat linear_rb = residual_r * weighted_offset_r;
			vfloat residual_b = (base_b + offset_b * uqw_base) - loada(blk.data_b + texel);
			linear_rb = linear_rb + residual_b * weighted_offset_b;

			vfloat residual_g = (base_g + offset_g * uqw_base) - loada(blk.data_g + texel);
			vfloat linear_ga = residual_g * weighted_offset_g;
			vfloat residual_a = (base_a + offset_a * uqw_base) - loada(blk.data_a + texel);
			linear_ga = linear_ga + residual_a * weighted_offset_a;
			vfloat error_linear = linear_rb + linear_ga;

			vint prev_and_next = gatheri(qat.prev_next_values, uqw);
			vint uqw_down = prev_and_next & vint(0xFF);
			vint uqw_up = lsr<8>(prev_and_next);
			vfloat diff_down = int_to_float(uqw_down) - uqw_base;
			vfloat diff_up = int_to_float(uqw_up) - uqw_base;

			vfloat error_linear2 = error_linear + error_linear;
			vfloat error_down = diff_down * (error_linear2 + diff_down * error_quadratic);
			vfloat error_up = diff_up * (error_linear2 + diff_up * error_quadratic);

			// Compare float weights to avoid byte-mask conversions
			// Preserve the scalar branch precedence when the selection masks overlap
			vmask is_down = error_down < vfloat::zero();

			vmask is_up = (error_up < vfloat::zero()) & (error_up < error_down);

			vint result = select(uqw, uqw_down, is_down);
			result = select(result, uqw_up, is_up);

			pack_and_store_low_bytes(result, dec_weights_uquant + texel);

			// Padding changes must not trigger another refinement iteration
			vmask is_active = (vint(texel) + vint::lane_id()) < vint(blk.texel_count);
			is_adjusted_batch = is_adjusted_batch | ((is_up | is_down) & is_active);
		}

		is_adjusted |= any(is_adjusted_batch);

		// Prepare iteration for plane 2
		dec_weights_uquant += WEIGHTS_PLANE2_OFFSET;
		plane_mask = ~plane_mask;
	}

	return is_adjusted;
}

/**
 * @brief Refine undecimated weights for a multi-partition block.
 *
 * Multi-partition blocks are limited to have a single weight plane, which allows some
 * simplification of this function compared to the single-partition implementation.
 *
 * @param         decode_mode   The decode mode (LDR, HDR).
 * @param         pi            The selected partitioning.
 * @param         bm            The selected block mode.
 * @param         blk           The image block color data to compress.
 * @param[in,out] scb           The symbolic block whose weights are refined.
 *
 * @return @c true if any weight was adjusted.
 */
static bool realign_weights_undecimated_multipartition(
	astcenc_profile decode_mode,
	const partition_info& pi,
	const block_mode& bm,
	const image_block& blk,
	symbolic_compressed_block& scb
) {
	unsigned int partition_count = scb.partition_count;
	assert(partition_count > 1);
	promise(partition_count > 1);
	assert(!bm.is_dual_plane);
	const quant_and_transfer_table& qat = quant_and_xfer_tables[bm.quant_mode];

	// Multipartition blocks use every endpoint component in a single plane
	vfloat4 error_weight = blk.channel_weight;
	vfloat4 endpnt0f[BLOCK_MAX_PARTITIONS];
	vfloat4 offset[BLOCK_MAX_PARTITIONS];
	float error_quadratics[BLOCK_MAX_PARTITIONS];
	for (unsigned int pa_idx = 0; pa_idx < partition_count; pa_idx++)
	{
		vint4 endpnt0;
		vint4 endpnt1;
		unpack_color_endpoints(decode_mode,
		                       scb.color_formats[pa_idx],
		                       scb.color_values[pa_idx],
		                       nullptr, nullptr,
		                       endpnt0, endpnt1);

		endpnt0f[pa_idx] = int_to_float(endpnt0);
		offset[pa_idx] = int_to_float(endpnt1 - endpnt0) * (1.0f / 64.0f);
		error_quadratics[pa_idx] = dot_s(offset[pa_idx] * offset[pa_idx], error_weight);
	}

	uint8_t* dec_weights_uquant = scb.weights;
	bool is_adjusted = false;

	promise(blk.texel_count > 0);

	for (unsigned int texel = 0; texel < blk.texel_count; texel++)
	{
		int uqw = dec_weights_uquant[texel];
		uint32_t prev_and_next = qat.prev_next_values[uqw];

		float uqw_base = static_cast<float>(uqw);
		int uqw_down = static_cast<int>(prev_and_next & 0xFF);
		int uqw_up = static_cast<int>((prev_and_next >> 8) & 0xFF);

		float uqw_diff_down = static_cast<float>(uqw_down - uqw);
		float uqw_diff_up = static_cast<float>(uqw_up - uqw);

		// Squared error is quadratic in the weight adjustment d:
		//   E(d) - E(0) = 2 * d * A + d * d * B

		// Interpolate the colors to create the diffs
		unsigned int partition = pi.partition_of_texel[texel];
		vfloat4 color_offset = offset[partition];
		vfloat4 color_base   = endpnt0f[partition];

		vfloat4 color = color_base + color_offset * uqw_base;
		vfloat4 orig_color = blk.texel(texel);

		// Current color residual before applying either candidate weight adjustment
		vfloat4 color_diff = color - orig_color;

		// Color change caused by a unit change to this grid weight
		vfloat4 color_delta = color_offset;

		// Compute coefficients and apply the channel weights
		float error_linear = dot_s(color_diff * color_delta, error_weight);
		float error_quadratic = error_quadratics[partition];

		// Evaluate the polynomial for each candidate
		// Current weight has d = 0 and therefore an error delta of zero
		float error_linear2 = error_linear + error_linear;
		float error_down = uqw_diff_down * (error_linear2 + uqw_diff_down * error_quadratic);
		float error_up = uqw_diff_up * (error_linear2 + uqw_diff_up * error_quadratic);

		// Clamped table neighbors give zero error deltas at the weight bounds so uqw_new will
		// not actually change in this scenario; ifs usually compile into conditional moves.
		int uqw_new = uqw;
		if (error_down < 0.0f)
		{
			uqw_new = uqw_down;
		}

		if ((error_up < 0.0f) && (error_up < error_down))
		{
			uqw_new = uqw_up;
		}

		if (uqw != uqw_new)
		{
			dec_weights_uquant[texel] = static_cast<uint8_t>(uqw_new);
			is_adjusted = true;
		}
	}

	return is_adjusted;
}

/**
 * @brief Compute raw interpolation sums for a decimated weight grid.
 *
 * @tparam T                  The byte-table type, sized for one weight plane.
 * @tparam max_weight_count   The maximum weight count, rounded up to a multiple of 16.
 *
 * @param      di                   The weight grid decimation to use.
 * @param      dec_weights_uquant   The unquantized integer grid weights.
 * @param[out] infilled_weights     The raw interpolation sums in [0, 1024], with SIMD padding.
 */
template<typename T, unsigned int max_weight_count>
static void infill_weights_decimated(
	const decimation_info& di,
	const uint8_t* dec_weights_uquant,
	float* infilled_weights
) {
	T table;
	vtable_prepare(table, dec_weights_uquant);

	for (unsigned int texel = 0; texel < di.texel_count; texel += ASTCENC_SIMD_WIDTH)
	{
		vint indices = vint::load(di.texel_weights + texel * 4);
		vint contribs = vint::load(di.texel_weight_contribs_int + texel * 4);
		vint weights = vtable_lookup_8bit(table, indices, max_weight_count);
		vint sum = udot4_bytes(weights, contribs);
		storea(int_to_float(sum), infilled_weights + texel);
	}
}

/**
 * @brief Refine the weights for the current configuration.
 *
 * Given a fixed weight grid decimation and weight value quantization, iterate over all weights (per
 * partition and per plane) and attempt to improve image quality by moving each weight up by one or
 * down by one quantization step.
 *
 * @param         decode_mode   The decode mode (LDR, HDR).
 * @param         pi            The selected partitioning.
 * @param         bm            The selected block mode.
 * @param         di            The selected weight grid decimation.
 * @param         blk           The image block color data to compress.
 * @param[in,out] scb           The symbolic block whose weights are refined.
 *
 * @return @c true if any weight was adjusted.
 */
static bool realign_weights_decimated(
	astcenc_profile decode_mode,
	const partition_info& pi,
	const block_mode& bm,
	const decimation_info& di,
	const image_block& blk,
	symbolic_compressed_block& scb
) {
	unsigned int partition_count = scb.partition_count;

	// Get the quantization table
	unsigned int weight_quant_level = bm.quant_mode;
	const quant_and_transfer_table& qat = quant_and_xfer_tables[weight_quant_level];

	unsigned int weight_count = di.weight_count;
	assert(weight_count != blk.texel_count);

	unsigned int max_plane = bm.is_dual_plane;
	int plane2_component = scb.plane2_component;
	vmask4 plane_mask = vint4::lane_id() == vint4(plane2_component);

	// Decode the color endpoints
	vint4 endpnt0[BLOCK_MAX_PARTITIONS];
	vint4 endpnt1[BLOCK_MAX_PARTITIONS];
	vfloat4 endpnt0f[BLOCK_MAX_PARTITIONS];
	vfloat4 offset[BLOCK_MAX_PARTITIONS];

	promise(partition_count > 0);
	promise(weight_count > 0);

	for (unsigned int pa_idx = 0; pa_idx < partition_count; pa_idx++)
	{
		unpack_color_endpoints(decode_mode,
		                       scb.color_formats[pa_idx],
		                       scb.color_values[pa_idx],
		                       nullptr, nullptr,
		                       endpnt0[pa_idx],
		                       endpnt1[pa_idx]);
	}

	uint8_t* dec_weights_uquant = scb.weights;
	bool is_adjusted = false;
	vfloat4 error_weight = blk.channel_weight;

	// For each plane and partition
	for (unsigned int pl_idx = 0; pl_idx <= max_plane; pl_idx++)
	{
		for (unsigned int pa_idx = 0; pa_idx < partition_count; pa_idx++)
		{
			// Compute the endpoint delta for all components in current plane
			vint4 epd = endpnt1[pa_idx] - endpnt0[pa_idx];
			epd = select(epd, vint4::zero(), plane_mask);

			endpnt0f[pa_idx] = int_to_float(endpnt0[pa_idx]);
			// Normalize both the grid weights and the raw interpolation sums
			offset[pa_idx] = int_to_float(epd) * (1.0f / 1024.0f);
		}

		// Keep raw interpolation sums in [0, 1024] to match the coefficient scale
		ASTCENC_ALIGNAS float infilled_weights[BLOCK_MAX_TEXELS];

		// Dispatch once so lookup row selection is constant inside the SIMD loop
		if (weight_count <= 16)
		{
			infill_weights_decimated<vtable_32x8, 16>(di, dec_weights_uquant, infilled_weights);
		}
		else if (weight_count <= 32)
		{
			infill_weights_decimated<vtable_32x8, 32>(di, dec_weights_uquant, infilled_weights);
		}
		else if (weight_count <= 48)
		{
			infill_weights_decimated<vtable_64x8, 48>(di, dec_weights_uquant, infilled_weights);
		}
		else
		{
			infill_weights_decimated<vtable_64x8, 64>(di, dec_weights_uquant, infilled_weights);
		}

		// A single partition shares its endpoint delta across every contributing texel
		float error_quadratic_scale = 0.0f;
		if (partition_count == 1)
		{
			error_quadratic_scale = hadd_s((offset[0] * offset[0]) * error_weight);
		}

		// For each weight compute the error delta for the previous and next values
		for (unsigned int we_idx = 0; we_idx < weight_count; we_idx++)
		{
			int uqw = dec_weights_uquant[we_idx];
			uint32_t prev_and_next = qat.prev_next_values[uqw];

			int uqw_down = static_cast<int>(prev_and_next & 0xFF);
			int uqw_up = static_cast<int>((prev_and_next >> 8) & 0xFF);

			// Verify that all weights stay in range
			assert((uqw_down >= 0) && (uqw_down <= uqw));
			assert((uqw_up >= uqw) && (uqw_up <= 64));

			float uqw_diff_down = static_cast<float>(uqw_down - uqw);
			float uqw_diff_up = static_cast<float>(uqw_up - uqw);

			// Squared error is quadratic in the weight adjustment d:
			//   E(d) - E(0) = 2 * d * A + d * d * B
			// Accumulate linear coefficient A and quadratic coefficient B once
			vfloat4 error_linearv = vfloat4::zero();
			vfloat4 error_quadraticv = vfloat4::zero();

			// Interpolate the colors to create the diffs
			unsigned int texels_to_evaluate = di.weight_texel_count[we_idx];
			promise(texels_to_evaluate > 0);
			for (unsigned int te_idx = 0; te_idx < texels_to_evaluate; te_idx++)
			{
				unsigned int texel = di.weight_texels_tr[te_idx][we_idx];

				float tw_base = static_cast<float>(di.weights_texel_contribs_tr[te_idx][we_idx]);

				float weight_base = infilled_weights[texel];

				unsigned int partition = pi.partition_of_texel[texel];
				vfloat4 color_offset = offset[partition];
				vfloat4 color_base   = endpnt0f[partition];

				vfloat4 color = color_base + color_offset * weight_base;
				vfloat4 orig_color = blk.texel(texel);

				// Current color residual before applying either candidate weight adjustment
				vfloat4 color_diff = color - orig_color;

				// Color change caused by a unit change to this grid weight
				vfloat4 color_delta = color_offset * tw_base;

				// Accumulate coefficients
				error_linearv += color_diff * color_delta;
				if (partition_count > 1)
				{
					error_quadraticv += color_delta * color_delta;
				}
			}

			// Apply the channel weights to scale coefficients
			float error_linear = hadd_s(error_linearv * error_weight);
			float error_quadratic;
			if (partition_count == 1)
			{
				error_quadratic = error_quadratic_scale * di.weight_contrib_squared_sums[we_idx];
			}
			else
			{
				error_quadratic = hadd_s(error_quadraticv * error_weight);
			}

			// Evaluate the polynomial for each candidate
			// Current weight has d = 0 and therefore an error delta of zero
			float error_linear2 = error_linear + error_linear;
			float error_down = uqw_diff_down * (error_linear2 + uqw_diff_down * error_quadratic);
			float error_up = uqw_diff_up * (error_linear2 + uqw_diff_up * error_quadratic);

			// Clamped table neighbors give zero error deltas at the weight bounds so uqw_new will
			// not actually change in this scenario; ifs usually compile into conditional moves.
			int uqw_new = uqw;
			if (error_down < 0.0f)
			{
				uqw_new = uqw_down;
			}

			if ((error_up < 0.0f) && (error_up < error_down))
			{
				uqw_new = uqw_up;
			}

			if (uqw_new != uqw)
			{
				is_adjusted = true;

				dec_weights_uquant[we_idx] = static_cast<uint8_t>(uqw_new);
				float weight_delta = static_cast<float>(uqw_new - uqw);

				// Integer weights and interpolation coefficients make this update exact
				for (unsigned int te_idx = 0; te_idx < texels_to_evaluate; te_idx++)
				{
					unsigned int texel = di.weight_texels_tr[te_idx][we_idx];
					float contrib = static_cast<float>(di.weights_texel_contribs_tr[te_idx][we_idx]);
					infilled_weights[texel] += weight_delta * contrib;
				}
			}
		}

		// Prepare iteration for plane 2
		dec_weights_uquant += WEIGHTS_PLANE2_OFFSET;
		plane_mask = ~plane_mask;
	}

	return is_adjusted;
}

/* See header for documentation. */
symbolic_compressed_block* symbolic_compressed_results::insert_result(
	const symbolic_compressed_block& trial
) {
	if ((trial.block_type != SYM_BTYPE_NONCONST) || !(trial.errorval < ERROR_CALC_DEFAULT) ||
	    ((m_count == m_limit) && !(trial.errorval < get_result(m_count - 1).errorval)))
	{
		return nullptr;
	}

	// Rank the trial against all retained entries, keeping one result per search layout
	unsigned int insert_index = 0;
	unsigned int replace_index = m_count;
	for (unsigned int i = 0; i < m_count; i++)
	{
		const auto& entry = get_result(i);
		if (entry.errorval <= trial.errorval)
		{
			insert_index = i + 1;
		}

		if ((entry.block_mode == trial.block_mode) &&
		    (entry.partition_count == trial.partition_count) &&
		    (entry.partition_index == trial.partition_index) &&
		    (entry.plane2_component == trial.plane2_component))
		{
			if (!(trial.errorval < entry.errorval))
			{
				return nullptr;
			}

			replace_index = i;
			break;
		}
	}

	// When the winner changes, give existing alternates priority over a tied former winner
	if ((replace_index == m_count) && (insert_index == 0) && (m_count > 1) &&
	    (get_result(0).errorval == get_result(1).errorval))
	{
		unsigned int previous_winner_slot = m_rank[0];
		float previous_winner_error = m_entries[previous_winner_slot].errorval;
		unsigned int i = 0;
		while ((i + 1 < m_count) && (get_result(i + 1).errorval == previous_winner_error))
		{
			m_rank[i] = m_rank[i + 1];
			i++;
		}

		m_rank[i] = previous_winner_slot;
	}

	// New entries use free slots until the shortlist fills
	unsigned int slot;
	if ((replace_index == m_count) && (m_count < m_limit))
	{
		slot = m_count++;
	}
	else
	{
		replace_index = astc::min(replace_index, m_count - 1);
		slot = m_rank[replace_index];
	}

	for (unsigned int i = replace_index; i > insert_index; i--)
	{
		m_rank[i] = m_rank[i - 1];
	}

	m_rank[insert_index] = slot;
	m_entries[slot] = trial;
	return &m_entries[slot];
}

/* See header for documentation. */
void symbolic_compressed_results::rerank()
{
	for (unsigned int i = 1; i < m_count; i++)
	{
		unsigned int slot = m_rank[i];
		float error = m_entries[slot].errorval;
		unsigned int index = i;
		while ((index > 0) && (error < get_result(index - 1).errorval))
		{
			m_rank[index] = m_rank[index - 1];
			index--;
		}

		m_rank[index] = slot;
	}
}

/**
 * @brief Compress a block using a chosen partitioning and 1 plane of weights.
 *
 * @param         config                    The compressor configuration.
 * @param         bsd                       The block size information.
 * @param         blk                       The image block color data to compress.
 * @param         only_always               @c true if we only use "always" percentile block modes.
 * @param         tune_errorval_threshold   The error value threshold.
 * @param         partition_count           The partition count.
 * @param         partition_index           The partition index if @c partition_count is 2-4.
 * @param[in,out] results                   The scored symbolic encodings.
 * @param[out]    tmpbuf                    Preallocated scratch buffers for the compressor.
 * @param         quant_limit               The maximum allowed weight quantization method.
 *
 * @return The lowest error found for the selected partitioning and weight plane count.
 */
static float compress_symbolic_block_for_partition_1plane(
	const astcenc_config& config,
	const block_size_descriptor& bsd,
	const image_block& blk,
	bool only_always,
	float tune_errorval_threshold,
	unsigned int partition_count,
	unsigned int partition_index,
	symbolic_compressed_results& results,
	compression_working_buffers& tmpbuf,
	int quant_limit
) {
	promise(partition_count > 0);
	promise(config.tune_candidate_limit > 0);
	promise(config.tune_refinement_limit > 0);

	int max_weight_quant = astc::min(static_cast<int>(QUANT_32), quant_limit);

	// Select channel weighting once for all candidate scores
	bool is_unweighted = blk.is_unit_weight();
	auto compute_difference = &compute_symbolic_block_difference_1plane;
	if ((partition_count == 1) && !config.is_rgbm())
	{
		compute_difference = &compute_symbolic_block_difference_1plane_1partition;
		if (is_unweighted)
		{
			compute_difference = &compute_symbolic_block_difference_1plane_1partition_unweighted;
		}
	}
	else if (is_unweighted)
	{
		compute_difference = &compute_symbolic_block_difference_1plane_unweighted;
	}

	const auto& pi = bsd.get_partition_info(partition_count, partition_index);

	// Compute ideal weights and endpoint colors, with no quantization or decimation
	endpoints_and_weights& ei = tmpbuf.ei1;
	partition_metrics rgb_metrics[BLOCK_MAX_PARTITIONS];
	bool rgb_metrics_valid = compute_ideal_colors_and_weights_1plane(blk, pi, ei, rgb_metrics);
	const partition_metrics* endpoint_rgb_metrics = nullptr;
	if (rgb_metrics_valid)
	{
		endpoint_rgb_metrics = rgb_metrics;
	}

	// Compute ideal weights and endpoint colors for every decimation
	float* dec_weights_ideal = tmpbuf.dec_weights_ideal;
	uint8_t* dec_weights_uquant = tmpbuf.dec_weights_uquant;

	// For each decimation mode, compute an ideal set of weights with no quantization
	unsigned int max_decimation_modes = only_always ? bsd.decimation_mode_count_always
	                                                : bsd.decimation_mode_count_selected;
	promise(max_decimation_modes > 0);
	for (unsigned int i = 0; i < max_decimation_modes; i++)
	{
		const auto& dm = bsd.get_decimation_mode(i);
		if (!dm.is_ref_1plane(static_cast<quant_method>(max_weight_quant)))
		{
			continue;
		}

		const auto& di = bsd.get_decimation_info(i);

		compute_ideal_weights_for_decimation(
		    ei,
		    di,
		    dec_weights_ideal + i * BLOCK_MAX_WEIGHTS);
	}

	// Find the smallest weight that exceeds the color range; endpoints use the 0-65535 scale
	vfloat4 min_ep(10.0f);
	for (unsigned int i = 0; i < partition_count; i++)
	{
		vfloat4 ep = (vfloat4(65535.0f) - ei.ep.endpt0[i]) / (ei.ep.endpt1[i] - ei.ep.endpt0[i]);

		vmask4 use_ep = ep > vfloat4(0.5f);
		min_ep = min(select(vfloat4(10.0f), ep, use_ep), min_ep);
	}

	float min_wt_cutoff = hmin_s(min_ep);

	// For each mode, use the angular method to compute a shift
	compute_angular_endpoints_1plane(
	    only_always, bsd, dec_weights_ideal, max_weight_quant, tmpbuf);

	float* weight_low_value = tmpbuf.weight_low_value1;
	float* weight_high_value = tmpbuf.weight_high_value1;
	int8_t* qwt_bitcounts = tmpbuf.qwt_bitcounts;
	float* qwt_errors = tmpbuf.qwt_errors;

	// For each mode (which specifies a decimation and a quantization):
	//     * Compute number of bits needed for the quantized weights
	//     * Generate an optimized set of quantized weights
	//     * Compute quantization errors for the mode

	static const int8_t free_bits_for_partition_count[4] {
		115 - 4, 111 - 4 - PARTITION_INDEX_BITS, 108 - 4 - PARTITION_INDEX_BITS, 105 - 4 - PARTITION_INDEX_BITS
	};

	unsigned int max_block_modes = only_always ? bsd.block_mode_count_1plane_always
	                                           : bsd.block_mode_count_1plane_selected;
	promise(max_block_modes > 0);
	for (unsigned int i = 0; i < max_block_modes; i++)
	{
		const block_mode& bm = bsd.block_modes[i];

		if (bm.quant_mode > max_weight_quant)
		{
			qwt_errors[i] = 1e38f;
			continue;
		}

		assert(!bm.is_dual_plane);
		int bitcount = free_bits_for_partition_count[partition_count - 1] - bm.weight_bits;
		if (bitcount <= 0)
		{
			qwt_errors[i] = 1e38f;
			continue;
		}

		if (weight_high_value[i] > 1.02f * min_wt_cutoff)
		{
			weight_high_value[i] = 1.0f;
		}

		int decimation_mode = bm.decimation_mode;
		const auto& di = bsd.get_decimation_info(decimation_mode);

		qwt_bitcounts[i] = static_cast<int8_t>(bitcount);

		float dec_weight_scale;
		float dec_weight_bias;

		// Generate the optimized set of weights for the weight mode
		compute_quantized_weights_for_decimation(
		    di,
		    weight_low_value[i], weight_high_value[i],
		    dec_weights_ideal + BLOCK_MAX_WEIGHTS * decimation_mode,
		    dec_weights_uquant + BLOCK_MAX_WEIGHTS * i,
			dec_weight_scale,
			dec_weight_bias,
		    bm.get_weight_quant_mode());

		// Compute weight quantization errors for the block mode
		qwt_errors[i] = compute_error_of_weight_set_1plane(
		    ei,
		    di,
		    dec_weights_uquant + BLOCK_MAX_WEIGHTS * i,
			dec_weight_scale,
			dec_weight_bias);
	}

	// Decide the optimal combination of color endpoint encodings and weight encodings
	uint8_t partition_format_specifiers[TUNE_MAX_TRIAL_CANDIDATES][BLOCK_MAX_PARTITIONS];
	int block_mode_index[TUNE_MAX_TRIAL_CANDIDATES];

	quant_method color_quant_level[TUNE_MAX_TRIAL_CANDIDATES];
	quant_method color_quant_level_mod[TUNE_MAX_TRIAL_CANDIDATES];

	unsigned int candidate_count = compute_ideal_endpoint_formats(
	    pi, blk, ei.ep, endpoint_rgb_metrics, qwt_bitcounts, qwt_errors,
	    config.tune_candidate_limit, 0, max_block_modes,
	    partition_format_specifiers, block_mode_index,
	    color_quant_level, color_quant_level_mod, tmpbuf);

	// Evaluate the shortlisted modes to find the lowest error
	float best_errorval_in_mode = ERROR_CALC_DEFAULT;

	for (unsigned int i = 0; i < candidate_count; i++)
	{
		TRACE_NODE(node0, "candidate");

		const int bm_packed_index = block_mode_index[i];
		assert(bm_packed_index >= 0 && bm_packed_index < static_cast<int>(bsd.block_mode_count_1plane_selected));
		const block_mode& qw_bm = bsd.block_modes[bm_packed_index];

		int decimation_mode = qw_bm.decimation_mode;
		const auto& di = bsd.get_decimation_info(decimation_mode);
		promise(di.weight_count > 0);

		trace_add_data("weight_x", di.weight_x);
		trace_add_data("weight_y", di.weight_y);
		trace_add_data("weight_z", di.weight_z);
		trace_add_data("weight_quant", qw_bm.quant_mode);

		// Recompute the ideal color endpoints before storing them
		vfloat4 rgbs_colors[BLOCK_MAX_PARTITIONS];
		vfloat4 rgbo_colors[BLOCK_MAX_PARTITIONS];

		symbolic_compressed_block workscb;
		endpoints workep = ei.ep;

		uint8_t* u8_weight_src = dec_weights_uquant + BLOCK_MAX_WEIGHTS * bm_packed_index;

		// Preserve the quantized SIMD padding for undecimated weight refinement
		size_t weight_count_simd = round_up_to_simd_multiple_vla(di.weight_count);
		for (size_t j = 0; j < weight_count_simd; j++)
		{
			workscb.weights[j] = u8_weight_src[j];
		}

		for (unsigned int l = 0; l < config.tune_refinement_limit; l++)
		{
			recompute_ideal_colors_1plane(
			    blk, pi, di, workscb.weights, partition_format_specifiers[i],
			    workep, rgbs_colors, rgbo_colors);

			// Delta choices can change with precision, so use base formats to enable the mod trial
			bool is_matched_format_candidate = color_quant_level[i] != color_quant_level_mod[i];
			for (unsigned int j = 0; j < partition_count; j++)
			{
				workscb.color_formats[j] = pack_color_endpoints(
				    workep.endpt0[j],
				    workep.endpt1[j],
				    rgbs_colors[j],
				    rgbo_colors[j],
				    partition_format_specifiers[i][j],
				    workscb.color_values[j],
				    color_quant_level[i]);

				is_matched_format_candidate = is_matched_format_candidate &&
				    (partition_format_specifiers[i][j] == partition_format_specifiers[i][0]);
			}

			// Matching endpoint modes free extra color bits; try requantizing at higher precision
			workscb.color_formats_matched = 0;
			if ((partition_count >= 2) && is_matched_format_candidate)
			{
				uint8_t colorvals[BLOCK_MAX_PARTITIONS][8];
				uint8_t color_formats_mod[BLOCK_MAX_PARTITIONS] { 0 };
				bool all_same_mod = true;
				for (unsigned int j = 0; j < partition_count; j++)
				{
					color_formats_mod[j] = pack_color_endpoints(
					    workep.endpt0[j],
					    workep.endpt1[j],
					    rgbs_colors[j],
					    rgbo_colors[j],
					    partition_format_specifiers[i][j],
					    colorvals[j],
					    color_quant_level_mod[i]);

					// Early out as soon as it's no longer possible to use mod
					if (color_formats_mod[j] != color_formats_mod[0])
					{
						all_same_mod = false;
						break;
					}
				}

				if (all_same_mod)
				{
					workscb.color_formats_matched = 1;
					for (unsigned int j = 0; j < BLOCK_MAX_PARTITIONS; j++)
					{
						for (unsigned int k = 0; k < 8; k++)
						{
							workscb.color_values[j][k] = colorvals[j][k];
						}

						workscb.color_formats[j] = color_formats_mod[j];
					}
				}
			}

			// Store header fields
			workscb.partition_count = static_cast<uint8_t>(partition_count);
			workscb.partition_index = static_cast<uint16_t>(partition_index);
			workscb.plane2_component = -1;
			workscb.quant_mode = workscb.color_formats_matched ? color_quant_level_mod[i] : color_quant_level[i];
			workscb.block_mode = qw_bm.mode_index;
			workscb.block_type = SYM_BTYPE_NONCONST;

			symbolic_compressed_block* prerealign_result = nullptr;

			// Pre-realign test
			if (l == 0)
			{
				float errorval = compute_difference(config, bsd, pi, di, workscb, blk);
				if (errorval == -ERROR_CALC_DEFAULT)
				{
					errorval = -errorval;
					workscb.block_type = SYM_BTYPE_ERROR;
				}

				trace_add_data("error_prerealign", errorval);
				best_errorval_in_mode = astc::min(errorval, best_errorval_in_mode);
				float best_error = results.get_best_error();
				workscb.errorval = errorval;
				workscb.is_weight_refinement_converged = false;
				prerealign_result = results.insert_result(workscb);

				// Allow extra headroom before the first weight refinement
				unsigned int iters_remaining = config.tune_refinement_limit - l;
				float entry_factor = 1.0f + config.tune_refinement_entry_margin;
				float threshold = config.tune_refinement_iteration_margin *
				                  static_cast<float>(iters_remaining) + entry_factor;
				if (errorval > (threshold * best_error))
				{
					break;
				}

				if (prerealign_result && (errorval < best_error) && (errorval < tune_errorval_threshold))
				{
					// Skip remaining candidates - this is "good enough"
					i = candidate_count;
					break;
				}
			}

			bool is_adjusted;
			if (di.weight_count != bsd.texel_count)
			{
				is_adjusted = realign_weights_decimated(
					config.profile, pi, qw_bm, di, blk, workscb);
			}
			else
			{
				if (partition_count == 1)
				{
					is_adjusted = realign_weights_undecimated_1partition(
						config.profile, qw_bm, blk, workscb);
				}
				else
				{
					is_adjusted = realign_weights_undecimated_multipartition(
						config.profile, pi, qw_bm, blk, workscb);
				}
			}

			// The unchanged first-pass candidate was already scored before weight refinement
			if ((l == 0) && !is_adjusted)
			{
				if (prerealign_result)
				{
					prerealign_result->is_weight_refinement_converged = true;
				}

				break;
			}

			// Post-realign test
			float errorval = compute_difference(config, bsd, pi, di, workscb, blk);
			if (errorval == -ERROR_CALC_DEFAULT)
			{
				errorval = -errorval;
				workscb.block_type = SYM_BTYPE_ERROR;
			}

			trace_add_data("error_postrealign", errorval);
			best_errorval_in_mode = astc::min(errorval, best_errorval_in_mode);
			float best_error = results.get_best_error();
			workscb.errorval = errorval;
			workscb.is_weight_refinement_converged = !is_adjusted;
			auto* result = results.insert_result(workscb);

			// Allow for improvement only in the iterations that remain after this pass
			unsigned int iters_remaining = config.tune_refinement_limit - 1 - l;
			float threshold = config.tune_refinement_iteration_margin *
			                  static_cast<float>(iters_remaining) + 1.0f;
			if (errorval > (threshold * best_error))
			{
				break;
			}

			if (result && (errorval < best_error) && (errorval < tune_errorval_threshold))
			{
				// Skip remaining candidates - this is "good enough"
				i = candidate_count;
				break;
			}

			if (!is_adjusted)
			{
				break;
			}
		}
	}

	return best_errorval_in_mode;
}

/**
 * @brief Compress a block using a chosen partitioning and 2 planes of weights.
 *
 * @param         config                    The compressor configuration.
 * @param         bsd                       The block size information.
 * @param         blk                       The image block color data to compress.
 * @param         tune_errorval_threshold   The error value threshold.
 * @param         plane2_component          The component index for the second plane of weights.
 * @param[in,out] results                   The scored symbolic encodings.
 * @param[out]    tmpbuf                    Preallocated scratch buffers for the compressor.
 * @param         quant_limit               The maximum allowed weight quantization method.
 *
 * @return The lowest error found for the selected partitioning and weight plane count.
 */
static float compress_symbolic_block_for_partition_2planes(
	const astcenc_config& config,
	const block_size_descriptor& bsd,
	const image_block& blk,
	float tune_errorval_threshold,
	unsigned int plane2_component,
	symbolic_compressed_results& results,
	compression_working_buffers& tmpbuf,
	int quant_limit
) {
	promise(config.tune_candidate_limit > 0);
	promise(config.tune_refinement_limit > 0);
	promise(bsd.decimation_mode_count_selected > 0);

	int max_weight_quant = astc::min(static_cast<int>(QUANT_32), quant_limit);

	// Select channel weighting once for all candidate scores
	auto compute_difference = &compute_symbolic_block_difference_2plane;
	bool is_unweighted = blk.is_unit_weight();
	if (is_unweighted)
	{
		compute_difference = &compute_symbolic_block_difference_2plane_unweighted;
	}

	// Compute ideal weights and endpoint colors, with no quantization or decimation
	endpoints_and_weights& ei1 = tmpbuf.ei1;
	endpoints_and_weights& ei2 = tmpbuf.ei2;

	const auto& pi = bsd.get_partition_info(1, 0);
	compute_ideal_colors_and_weights_2planes(pi, blk, plane2_component, ei1, ei2);

	// Compute ideal weights and endpoint colors for every decimation
	float* dec_weights_ideal = tmpbuf.dec_weights_ideal;
	uint8_t* dec_weights_uquant = tmpbuf.dec_weights_uquant;

	// For each decimation mode, compute an ideal set of weights with no quantization
	for (unsigned int i = 0; i < bsd.decimation_mode_count_selected; i++)
	{
		const auto& dm = bsd.get_decimation_mode(i);
		if (!dm.is_ref_2plane(static_cast<quant_method>(max_weight_quant)))
		{
			continue;
		}

		const auto& di = bsd.get_decimation_info(i);

		compute_ideal_weights_for_decimation(
		    ei1,
		    di,
		    dec_weights_ideal + i * BLOCK_MAX_WEIGHTS);

		compute_ideal_weights_for_decimation(
		    ei2,
		    di,
		    dec_weights_ideal + i * BLOCK_MAX_WEIGHTS + WEIGHTS_PLANE2_OFFSET);
	}

	// Find the smallest weight that exceeds the color range; endpoints use the 0-65535 scale
	vfloat4 min_ep1(10.0f);
	vfloat4 min_ep2(10.0f);

	vfloat4 ep1 = (vfloat4(65535.0f) - ei1.ep.endpt0[0]) / (ei1.ep.endpt1[0] - ei1.ep.endpt0[0]);
	vmask4 use_ep1 = ep1 > vfloat4(0.5f);
	min_ep1 = min(select(vfloat4(10.0f), ep1, use_ep1), min_ep1);

	vfloat4 ep2 = (vfloat4(65535.0f) - ei2.ep.endpt0[0]) / (ei2.ep.endpt1[0] - ei2.ep.endpt0[0]);
	vmask4 use_ep2 = ep2 > vfloat4(0.5f);
	min_ep2 = min(select(vfloat4(10.0f), ep2, use_ep2), min_ep2);

	vfloat4 err_max(ERROR_CALC_DEFAULT);
	vmask4 err_mask = vint4::lane_id() == vint4(plane2_component);

	// Set the plane2 component to max error in ep1
	min_ep1 = select(min_ep1, err_max, err_mask);

	float min_wt_cutoff1 = hmin_s(min_ep1);

	// Set the minwt2 to the plane2 component min in ep2
	float min_wt_cutoff2 = hmin_s(select(err_max, min_ep2, err_mask));

	compute_angular_endpoints_2planes(
	    bsd, dec_weights_ideal, max_weight_quant, tmpbuf);

	// For each mode (which specifies a decimation and a quantization):
	//     * Compute number of bits needed for the quantized weights
	//     * Generate an optimized set of quantized weights
	//     * Compute quantization errors for the mode

	float* weight_low_value1 = tmpbuf.weight_low_value1;
	float* weight_high_value1 = tmpbuf.weight_high_value1;
	float* weight_low_value2 = tmpbuf.weight_low_value2;
	float* weight_high_value2 = tmpbuf.weight_high_value2;

	int8_t* qwt_bitcounts = tmpbuf.qwt_bitcounts;
	float* qwt_errors = tmpbuf.qwt_errors;

	unsigned int start_2plane = bsd.block_mode_count_1plane_selected;
	unsigned int end_2plane = bsd.block_mode_count_1plane_2plane_selected;

	for (unsigned int i = start_2plane; i < end_2plane; i++)
	{
		const block_mode& bm = bsd.block_modes[i];
		assert(bm.is_dual_plane);

		if (bm.quant_mode > max_weight_quant)
		{
			qwt_errors[i] = 1e38f;
			continue;
		}

		qwt_bitcounts[i] = static_cast<int8_t>(109 - bm.weight_bits);

		if (weight_high_value1[i] > 1.02f * min_wt_cutoff1)
		{
			weight_high_value1[i] = 1.0f;
		}

		if (weight_high_value2[i] > 1.02f * min_wt_cutoff2)
		{
			weight_high_value2[i] = 1.0f;
		}

		unsigned int decimation_mode = bm.decimation_mode;
		const auto& di = bsd.get_decimation_info(decimation_mode);

		float dec_weight_scale1, dec_weight_scale2;
		float dec_weight_bias1, dec_weight_bias2;

		// Generate the optimized set of weights for the mode
		compute_quantized_weights_for_decimation(
		    di,
		    weight_low_value1[i],
		    weight_high_value1[i],
		    dec_weights_ideal + BLOCK_MAX_WEIGHTS * decimation_mode,
		    dec_weights_uquant + BLOCK_MAX_WEIGHTS * i,
			dec_weight_scale1,
			dec_weight_bias1,
		    bm.get_weight_quant_mode());

		compute_quantized_weights_for_decimation(
		    di,
		    weight_low_value2[i],
		    weight_high_value2[i],
		    dec_weights_ideal + BLOCK_MAX_WEIGHTS * decimation_mode + WEIGHTS_PLANE2_OFFSET,
		    dec_weights_uquant + BLOCK_MAX_WEIGHTS * i + WEIGHTS_PLANE2_OFFSET,
			dec_weight_scale2,
			dec_weight_bias2,
		    bm.get_weight_quant_mode());

		// Compute weight quantization errors for the block mode
		qwt_errors[i] = compute_error_of_weight_set_2planes(
		    ei1,
		    ei2,
		    di,
		    dec_weights_uquant + BLOCK_MAX_WEIGHTS * i,
			dec_weight_scale1,
			dec_weight_bias1,
		    dec_weights_uquant + BLOCK_MAX_WEIGHTS * i + WEIGHTS_PLANE2_OFFSET,
			dec_weight_scale2,
			dec_weight_bias2);
	}

	// Decide the optimal combination of color endpoint encodings and weight encodings
	uint8_t partition_format_specifiers[TUNE_MAX_TRIAL_CANDIDATES][BLOCK_MAX_PARTITIONS];
	int block_mode_index[TUNE_MAX_TRIAL_CANDIDATES];

	quant_method color_quant_level[TUNE_MAX_TRIAL_CANDIDATES];
	quant_method color_quant_level_mod[TUNE_MAX_TRIAL_CANDIDATES];

	endpoints epm;
	merge_endpoints(ei1.ep, ei2.ep, plane2_component, epm);

	unsigned int candidate_count = compute_ideal_endpoint_formats(
	    pi, blk, epm, nullptr, qwt_bitcounts, qwt_errors,
	    config.tune_candidate_limit,
		bsd.block_mode_count_1plane_selected, bsd.block_mode_count_1plane_2plane_selected,
	    partition_format_specifiers, block_mode_index,
	    color_quant_level, color_quant_level_mod, tmpbuf);

	// Evaluate the shortlisted modes to find the lowest error
	float best_errorval_in_mode = ERROR_CALC_DEFAULT;

	for (unsigned int i = 0; i < candidate_count; i++)
	{
		TRACE_NODE(node0, "candidate");

		const int bm_packed_index = block_mode_index[i];
		assert(bm_packed_index >= static_cast<int>(bsd.block_mode_count_1plane_selected) &&
		       bm_packed_index < static_cast<int>(bsd.block_mode_count_1plane_2plane_selected));
		const block_mode& qw_bm = bsd.block_modes[bm_packed_index];

		// The RGB-scale penalty compares a line through the origin with a line through the mean.
		// Both fits assume one RGB weight per texel, which can hide the benefit of direct RGB
		// endpoints when one color channel is assigned to the second weight plane.
		int endpoint_format = partition_format_specifiers[i][0];
		quant_method color_quant = color_quant_level[i];
		if ((i == 0) && (plane2_component < 3) && (endpoint_format == FMT_RGB_SCALE))
		{
			int direct_rgb_quant = quant_mode_table[3][qwt_bitcounts[bm_packed_index]];
			if (direct_rgb_quant >= QUANT_12)
			{
				endpoint_format = FMT_RGB;
				color_quant = static_cast<quant_method>(direct_rgb_quant);
			}
		}

		int decimation_mode = qw_bm.decimation_mode;
		const auto& di = bsd.get_decimation_info(decimation_mode);
		promise(di.weight_count > 0);

		trace_add_data("weight_x", di.weight_x);
		trace_add_data("weight_y", di.weight_y);
		trace_add_data("weight_z", di.weight_z);
		trace_add_data("weight_quant", qw_bm.quant_mode);

		vfloat4 rgbs_color;
		vfloat4 rgbo_color;

		symbolic_compressed_block workscb;
		endpoints workep = epm;

		uint8_t* u8_weight1_src = dec_weights_uquant + BLOCK_MAX_WEIGHTS * bm_packed_index;
		uint8_t* u8_weight2_src = dec_weights_uquant + BLOCK_MAX_WEIGHTS * bm_packed_index + WEIGHTS_PLANE2_OFFSET;

		// Preserve the quantized SIMD padding for undecimated weight refinement
		size_t weight_count_simd = round_up_to_simd_multiple_vla(di.weight_count);
		for (size_t j = 0; j < weight_count_simd; j++)
		{
			workscb.weights[j] = u8_weight1_src[j];
			workscb.weights[j + WEIGHTS_PLANE2_OFFSET] = u8_weight2_src[j];
		}

		for (unsigned int l = 0; l < config.tune_refinement_limit; l++)
		{
			recompute_ideal_colors_2planes(
			    blk, pi, di,
			    workscb.weights, workscb.weights + WEIGHTS_PLANE2_OFFSET,
			    endpoint_format,
			    workep, rgbs_color, rgbo_color, plane2_component);

			// Quantize the chosen color
			workscb.color_formats[0] = pack_color_endpoints(
			                               workep.endpt0[0],
			                               workep.endpt1[0],
			                               rgbs_color, rgbo_color,
			                               endpoint_format,
			                               workscb.color_values[0],
			                               color_quant);

			// Store header fields
			workscb.partition_count = 1;
			workscb.partition_index = 0;
			workscb.quant_mode = color_quant;
			workscb.color_formats_matched = 0;
			workscb.block_mode = qw_bm.mode_index;
			workscb.plane2_component = static_cast<int8_t>(plane2_component);
			workscb.block_type = SYM_BTYPE_NONCONST;

			symbolic_compressed_block* prerealign_result = nullptr;

			// Pre-realign test
			if (l == 0)
			{
				float errorval = compute_difference(config, bsd, di, workscb, blk);
				if (errorval == -ERROR_CALC_DEFAULT)
				{
					errorval = -errorval;
					workscb.block_type = SYM_BTYPE_ERROR;
				}

				trace_add_data("error_prerealign", errorval);
				best_errorval_in_mode = astc::min(errorval, best_errorval_in_mode);
				float best_error = results.get_best_error();
				workscb.errorval = errorval;
				workscb.is_weight_refinement_converged = false;
				prerealign_result = results.insert_result(workscb);

				// Allow extra headroom before the first weight refinement
				unsigned int iters_remaining = config.tune_refinement_limit - l;
				float entry_factor = 1.0f + config.tune_refinement_entry_margin;
				float threshold = config.tune_refinement_iteration_margin *
				                  static_cast<float>(iters_remaining) + entry_factor;
				if (errorval > (threshold * best_error))
				{
					break;
				}

				if (prerealign_result && (errorval < best_error) && (errorval < tune_errorval_threshold))
				{
					// Skip remaining candidates - this is "good enough"
					i = candidate_count;
					break;
				}
			}

			// Perform a final pass over the weights to try to improve them
			bool is_adjusted;
			if (di.weight_count != bsd.texel_count)
			{
				is_adjusted = realign_weights_decimated(
					config.profile, pi, qw_bm, di, blk, workscb);
			}
			else
			{
				is_adjusted = realign_weights_undecimated_1partition(
					config.profile, qw_bm, blk, workscb);
			}

			// The unchanged first-pass candidate was already scored before weight refinement
			if ((l == 0) && !is_adjusted)
			{
				if (prerealign_result)
				{
					prerealign_result->is_weight_refinement_converged = true;
				}

				break;
			}

			// Post-realign test
			float errorval = compute_difference(config, bsd, di, workscb, blk);
			if (errorval == -ERROR_CALC_DEFAULT)
			{
				errorval = -errorval;
				workscb.block_type = SYM_BTYPE_ERROR;
			}

			trace_add_data("error_postrealign", errorval);
			best_errorval_in_mode = astc::min(errorval, best_errorval_in_mode);
			float best_error = results.get_best_error();
			workscb.errorval = errorval;
			workscb.is_weight_refinement_converged = !is_adjusted;
			auto* result = results.insert_result(workscb);

			// Allow for improvement only in the iterations that remain after this pass
			unsigned int iters_remaining = config.tune_refinement_limit - 1 - l;
			float threshold = config.tune_refinement_iteration_margin *
			                  static_cast<float>(iters_remaining) + 1.0f;
			if (errorval > (threshold * best_error))
			{
				break;
			}

			if (result && (errorval < best_error) && (errorval < tune_errorval_threshold))
			{
				// Skip remaining candidates - this is "good enough"
				i = candidate_count;
				break;
			}

			if (!is_adjusted)
			{
				break;
			}
		}
	}

	return best_errorval_in_mode;
}

/**
 * @brief Estimate line-fitting errors for four three-component covariance matrices.
 *
 * Each SIMD lane evaluates the channels left after separating one component. Power iteration from
 * all three covariance columns avoids missing a dominant direction orthogonal to a single seed.
 * These estimates rank the components to select for full dual-plane searches.
 *
 * @param diag0   The first diagonal entries.
 * @param diag1   The second diagonal entries.
 * @param diag2   The third diagonal entries.
 * @param cov01   The first and second component covariances.
 * @param cov02   The first and third component covariances.
 * @param cov12   The second and third component covariances.
 *
 * @return The estimated squared errors of the best-fitting lines.
 */
static vfloat4 estimate_3comp_line_error(
	vfloat4 diag0,
	vfloat4 diag1,
	vfloat4 diag2,
	vfloat4 cov01,
	vfloat4 cov02,
	vfloat4 cov12
) {
	// Scale each matrix independently to keep power iteration in a useful numeric range
	// Include off-diagonal entries in case covariance cancellation makes the matrix indefinite
	vfloat4 cov_scale = max(abs(cov01), max(abs(cov02), abs(cov12)));
	vfloat4 scale = max(max(diag0, diag1), max(diag2, max(cov_scale, vfloat4(1e-20f))));
	vfloat4 rscale = vfloat4(1.0f) / scale;
	diag0 = diag0 * rscale;
	diag1 = diag1 * rscale;
	diag2 = diag2 * rscale;
	cov01 = cov01 * rscale;
	cov02 = cov02 * rscale;
	cov12 = cov12 * rscale;

	vfloat4 seeds0[3] { diag0, cov01, cov02 };
	vfloat4 seeds1[3] { cov01, diag1, cov12 };
	vfloat4 seeds2[3] { cov02, cov12, diag2 };
	vfloat4 best_variance = vfloat4::zero();

	for (unsigned int i = 0; i < 3; i++)
	{
		vfloat4 x = seeds0[i];
		vfloat4 y = seeds1[i];
		vfloat4 z = seeds2[i];

		for (unsigned int j = 0; j < 3; j++)
		{
			vfloat4 next_x = (diag0 * x + cov01 * y) + cov02 * z;
			vfloat4 next_y = (cov01 * x + diag1 * y) + cov12 * z;
			vfloat4 next_z = (cov02 * x + cov12 * y) + diag2 * z;
			x = next_x;
			y = next_y;
			z = next_z;
		}

		// The Rayleigh quotient measures variance captured by this direction
		vfloat4 cx = (diag0 * x + cov01 * y) + cov02 * z;
		vfloat4 cy = (cov01 * x + diag1 * y) + cov12 * z;
		vfloat4 cz = (cov02 * x + cov12 * y) + diag2 * z;

		vfloat4 norm = (x * x + y * y) + z * z;
		vfloat4 variance = ((x * cx + y * cy) + z * cz) / max(norm, vfloat4(1e-20f));

		best_variance = max(best_variance, variance);
	}

	return max((diag0 + diag1) + diag2 - best_variance, vfloat4::zero()) * scale;
}

/**
 * @brief Rank and select dual-plane components using predicted line-fitting error reductions.
 *
 * @param      blk                The image block color data to compress.
 * @param      covariance         The diagonal and packed off-diagonal covariance entries.
 * @param      ideal_ep           The ideal endpoints from the single-plane search.
 * @param      min_gain_factor    The minimum fraction of the best predicted error reduction.
 * @param[out] plane_components   The selected component search order.
 *
 * @return The number of selected components.
 */
static unsigned int select_dual_plane_components(
	const image_block& blk,
	const vfloat4 covariance[3],
	const endpoints& ideal_ep,
	float min_gain_factor,
	unsigned int plane_components[BLOCK_MAX_COMPONENTS]
) {
	vfloat4 diag = covariance[0] * blk.channel_weight;
	vfloat4 cov0 = covariance[1];
	vfloat4 cov1 = covariance[2];
	vfloat4 channel_scale = sqrt(blk.channel_weight);
	float r = diag.lane<0>();
	float g = diag.lane<1>();
	float b = diag.lane<2>();
	float a = diag.lane<3>();
	float sr = channel_scale.lane<0>();
	float sg = channel_scale.lane<1>();
	float sb = channel_scale.lane<2>();
	float sa = channel_scale.lane<3>();

	// Lane C holds the covariance of the channels remaining when C uses the second plane
	vfloat4 diag0(g, r, r, r);
	vfloat4 diag1(b, b, g, g);
	vfloat4 cov01 = cov0.swz<3, 1, 0, 0>() * vfloat4(sg * sb, sr * sb, sr * sg, sr * sg);
	vfloat4 errors;

	if (blk.is_constant_channel(3))
	{
		// With constant alpha, the remaining two-channel line error has a closed form
		vfloat4 diff = diag0 - diag1;
		vfloat4 root = sqrt(diff * diff + vfloat4(4.0f) * cov01 * cov01);
		errors = max(vfloat4(0.5f) * (diag0 + diag1 - root), vfloat4::zero());
	}
	else
	{
		vfloat4 diag2(a, a, a, b);
		vfloat4 cov02(cov1.lane<0>() * sg * sa, cov0.lane<2>() * sr * sa,
		              cov0.lane<2>() * sr * sa, cov0.lane<1>() * sr * sb);
		vfloat4 cov12(cov1.lane<1>() * sb * sa, cov1.lane<1>() * sb * sa,
		              cov1.lane<0>() * sg * sa, cov0.lane<3>() * sg * sb);
		errors = estimate_3comp_line_error(diag0, diag1, diag2, cov01, cov02, cov12);
	}

	ASTCENC_ALIGNAS float scores[BLOCK_MAX_COMPONENTS];
	store(errors, scores);

	unsigned int component_count = BLOCK_MAX_COMPONENTS;
	for (unsigned int i = 0; i < BLOCK_MAX_COMPONENTS; i++)
	{
		if (blk.is_constant_channel(i))
		{
			scores[i] = ERROR_CALC_DEFAULT;
			component_count--;
		}
	}

	// The single-plane error is common to every split, so rank by remaining fit error
	for (unsigned int i = 1; i < BLOCK_MAX_COMPONENTS; i++)
	{
		unsigned int component = plane_components[i];
		unsigned int j = i;
		while ((j > 0) && (scores[component] < scores[plane_components[j - 1]]))
		{
			plane_components[j] = plane_components[j - 1];
			j--;
		}

		plane_components[j] = component;
	}

	// Reuse the single-plane fit direction to estimate its error in the same weighted metric
	float rg = cov0.lane<0>() * sr * sg;
	float rb = cov0.lane<1>() * sr * sb;
	float ra = cov0.lane<2>() * sr * sa;
	float gb = cov0.lane<3>() * sg * sb;
	float ga = cov1.lane<0>() * sg * sa;
	float ba = cov1.lane<1>() * sb * sa;

	vfloat4 row0(r, rg, rb, ra);
	vfloat4 row1(rg, g, gb, ga);
	vfloat4 row2(rb, gb, b, ba);
	vfloat4 row3(ra, ga, ba, a);

	vfloat4 dir = (ideal_ep.endpt1[0] - ideal_ep.endpt0[0]) * channel_scale;
	vfloat4 projected = (row0 * dir.swz<0, 0, 0, 0>() + row1 * dir.swz<1, 1, 1, 1>())
	                  + (row2 * dir.swz<2, 2, 2, 2>() + row3 * dir.swz<3, 3, 3, 3>());

	float variance = dot_s(dir, projected) / astc::max(dot_s(dir, dir), 1e-20f);
	float total_variance = hadd_s(diag);
	float single_error = astc::max(total_variance - variance, 0.0f);
	float best_gain = single_error - scores[plane_components[0]];

	// Keep ambiguous choices; only prune when the predicted benefit is above numeric noise
	if ((min_gain_factor > 0.0f) && (best_gain > (total_variance * 1e-4f)))
	{
		float error_limit = single_error - min_gain_factor * best_gain;
		while ((component_count > 1) &&
		       (scores[plane_components[component_count - 1]] > error_limit))
		{
			component_count--;
		}
	}

	return component_count;
}

/**
 * @brief Determine the lowest cross-channel correlation and retain covariance data.
 *
 * @param      texels_per_block   The number of texels in a block.
 * @param      blk                The image block color data to compress.
 * @param[out] covariance         The diagonal and packed off-diagonal covariance entries.
 *
 * @return The lowest correlation factor.
 */
static float prepare_block_statistics(
	int texels_per_block,
	const image_block& blk,
	vfloat4 covariance[3]
) {
	// Each lane retains texel order, keeping the moments independent of SIMD width
	vfloat4 color_sum = vfloat4::zero();
	vfloat4 diagonal_sum = vfloat4::zero();
	vfloat4 cross_sum0 = vfloat4::zero();
	vfloat4 cross_sum1 = vfloat4::zero();

	float weight = hadd_s(blk.channel_weight) / 4.0f;
	assert(weight >= 0.0f);
	float weight_sum = 0.0f;

	promise(texels_per_block > 0);
	for (int i = 0; i < texels_per_block; i++)
	{
		weight_sum += weight;

		vfloat4 color = blk.texel(i);
		vfloat4 color_weighted = color * weight;
		color_sum += color_weighted;
		diagonal_sum += color * color_weighted;

		// Cross-moment layouts are (rg, rb, ra, gb) and (ga, ba, ga, ba)
		cross_sum0 += color.swz<1, 2, 3, 2>() * color_weighted.swz<0, 0, 0, 1>();
		cross_sum1 += color.swz<3, 3, 3, 3>() * color_weighted.swz<1, 2, 1, 2>();
	}

	// Center each moment using the original multiplication order
	float rpt = 1.0f / astc::max(weight_sum, 1e-7f);
	vfloat4 mean = color_sum * rpt;
	vfloat4 diagonal = diagonal_sum - color_sum * mean;
	vfloat4 cross0 = cross_sum0 - color_sum.swz<1, 2, 3, 2>() * mean.swz<0, 0, 0, 1>();
	vfloat4 cross1 = cross_sum1 - color_sum.swz<3, 3, 3, 3>() * mean.swz<1, 2, 1, 2>();

	// Retain the covariance magnitudes before converting to correlation coefficients
	covariance[0] = max(diagonal, vfloat4::zero());
	covariance[1] = cross0;
	covariance[2] = vfloat4(cross1.lane<0>(), cross1.lane<1>(), 0.0f, 0.0f);

	// Preserve raw pairwise variance products; cancellation can make variances negative
	vfloat4 variance0 = diagonal.swz<0, 0, 0, 1>() * diagonal.swz<1, 2, 3, 2>();
	vfloat4 variance1 = diagonal.swz<1, 2, 1, 2>() * diagonal.swz<3, 3, 3, 3>();
	vfloat4 correlation0 = abs(cross0 / sqrt(variance0));
	vfloat4 correlation1 = abs(cross1 / sqrt(variance1));

	// Fix constant-channel NaNs before reducing; spare lanes duplicate real correlations
	correlation0 = select(vfloat4(1.0f), correlation0, correlation0 == correlation0);
	correlation1 = select(vfloat4(1.0f), correlation1, correlation1 == correlation1);
	float lowest_correlation = astc::min(hmin_s(correlation0), hmin_s(correlation1));

	// Diagnostic trace points
	trace_add_data("min_r", blk.data_min.lane<0>());
	trace_add_data("max_r", blk.data_max.lane<0>());
	trace_add_data("min_g", blk.data_min.lane<1>());
	trace_add_data("max_g", blk.data_max.lane<1>());
	trace_add_data("min_b", blk.data_min.lane<2>());
	trace_add_data("max_b", blk.data_max.lane<2>());
	trace_add_data("min_a", blk.data_min.lane<3>());
	trace_add_data("max_a", blk.data_max.lane<3>());
	trace_add_data("cov_rg", correlation0.lane<0>());
	trace_add_data("cov_rb", correlation0.lane<1>());
	trace_add_data("cov_ra", correlation0.lane<2>());
	trace_add_data("cov_gb", correlation0.lane<3>());
	trace_add_data("cov_ga", correlation1.lane<0>());
	trace_add_data("cov_ba", correlation1.lane<1>());

	return lowest_correlation;
}

/**
 * @brief Encode a luminance block if it can be reconstructed exactly in UNORM8.
 *
 * This is a fast-path specifically for high bitrate LDR luminance when using decode_mode=unorm8
 * where we can often store exact block matches with QUANT_256 colors and undecimated weights if
 * we do a good job of fitting the colors, bypassing the rest of the compressor. Helps most for
 * 4x4, rolling off relatively quickly, but still helps 5x5 and 6x5 blocks.
 *
 * @param      bsd   The block size descriptor.
 * @param      blk   The opaque LDR luminance block.
 * @param[out] pcb   The physical block to write on success.
 *
 * @return @c true if an exact encoding was found, or @c false to continue searching.
 */
static bool try_encode_exact_luminance(
	const block_size_descriptor& bsd,
	const image_block& blk,
	uint8_t pcb[16]
) {
	// Only try up for 2D and up to 6x5 - anything higher lacks bitrate to do this
	if ((bsd.texel_count > 30) || !bsd.is_2d())
	{
		return false;
	}

	// The full-resolution modes leave room for two 8-bit luminance endpoints
	unsigned int block_mode;
	if (bsd.dim_x == 4)
	{
		block_mode = 595;  // QUANT_32 (4x4)
	}
	else if (bsd.dim_y == 4)
	{
		block_mode = 707;  // QUANT_24 (5x4)
	}
	else if (bsd.dim_x == 5)
	{
		block_mode = 753;  // QUANT_12 (5x5)
	}
	else
	{
		block_mode = 371;  // QUANT_8 (6x5)
	}

	unsigned int packed_mode = bsd.block_mode_packed_index[block_mode];
	if (packed_mode >= bsd.block_mode_count_1plane_selected)
	{
		return false;
	}

	static constexpr int unorm16_per_byte { 257 };
	static constexpr int weight_scale { 64 };
	static constexpr int decode_shift { 14 };
	static constexpr int max_span { 32 };
	static constexpr float byte_scale { 1.0f / unorm16_per_byte };

	int low = astc::flt2int_rtn(blk.data_min.lane<0>() * byte_scale);
	int high = astc::flt2int_rtn(blk.data_max.lane<0>() * byte_scale);
	int span = high - low;
	if ((span <= 0) || (span > max_span))
	{
		return false;
	}

	symbolic_compressed_block candidate {};

	// The decoder interpolates 16-bit endpoints with six fractional bits, then drops eight bits
	int intercept = low * unorm16_per_byte * weight_scale + weight_scale / 2;
	int slope = span * unorm16_per_byte;

	// Intialize the inverse palette with invalid weights (0xFF)
	static constexpr uint8_t no_weight { 0xFF };
	uint8_t weight_for_sample[max_span + 1];
	std::fill_n(weight_for_sample, span + 1, no_weight);

	// Sparsely populate the inverse palette with the exactly representable values
	auto quant = bsd.block_modes[packed_mode].get_weight_quant_mode();
	auto& weights = quant_and_xfer_tables[quant].quant_to_unquant;
	unsigned int weight_count = get_quant_level(quant);
	for (unsigned int i = 0; i < weight_count; i++)
	{
		uint8_t weight = weights[i];
		int pixel = (intercept + slope * weight) >> decode_shift;
		weight_for_sample[pixel - low] = weight;
	}

	// For each texel get its quantized weight from the palette
	for (unsigned int i = 0; i < bsd.texel_count; i++)
	{
		float input = blk.data_r[i];
		int pixel = astc::flt2int_rtn(input * byte_scale);

		// Allow small floating-point errors to snap to unorm8 grid
		if (std::abs(input - pixel * static_cast<float>(unorm16_per_byte)) > 0.05f)
		{
			return false;
		}

		// If the palette is 0xFF then exit, this value is not exactly representable
		uint8_t weight = weight_for_sample[pixel - low];
		if (weight == no_weight)
		{
			return false;
		}

		candidate.weights[i] = weight;
	}

	candidate.block_type = SYM_BTYPE_NONCONST;
	candidate.block_mode = static_cast<uint16_t>(block_mode);
	candidate.partition_count = 1;
	candidate.plane2_component = -1;
	candidate.quant_mode = QUANT_256;
	candidate.color_formats[0] = FMT_LUMINANCE;
	candidate.color_values[0][0] = static_cast<uint8_t>(low);
	candidate.color_values[0][1] = static_cast<uint8_t>(high);

	symbolic_to_physical(bsd, candidate, pcb);

	return true;
}

/**
 * @brief Score a final refinement candidate using the main search's error metric.
 *
 * @param config          The compressor configuration.
 * @param bsd             The block size descriptor.
 * @param blk             The source image block.
 * @param bm              The selected block mode.
 * @param di              The selected weight grid decimation.
 * @param pi              The selected partitioning.
 * @param scb             The symbolic block to score.
 * @param is_unweighted   Whether all channel weights are one.
 *
 * @return The squared error, or ERROR_CALC_DEFAULT for an invalid block.
 */
static float compute_symbolic_block_difference_final(
	const astcenc_config& config,
	const block_size_descriptor& bsd,
	const image_block& blk,
	const block_mode& bm,
	const decimation_info& di,
	const partition_info& pi,
	const symbolic_compressed_block& scb,
	bool is_unweighted
) {
	if (bm.is_dual_plane)
	{
		auto compute_difference = &compute_symbolic_block_difference_2plane;
		if (is_unweighted)
		{
			compute_difference = &compute_symbolic_block_difference_2plane_unweighted;
		}

		return compute_difference(config, bsd, di, scb, blk);
	}

	if (pi.partition_count == 1)
	{
		auto compute_difference = &compute_symbolic_block_difference_1plane_1partition;
		if (is_unweighted)
		{
			compute_difference = &compute_symbolic_block_difference_1plane_1partition_unweighted;
		}

		return compute_difference(config, bsd, pi, di, scb, blk);
	}

	auto compute_difference = &compute_symbolic_block_difference_1plane;
	if (is_unweighted)
	{
		compute_difference = &compute_symbolic_block_difference_1plane_unweighted;
	}

	return compute_difference(config, bsd, pi, di, scb, blk);
}

/**
 * @brief Try to reduce the decoded error by adjusting the block weights.
 *
 * @param         config          The compressor configuration.
 * @param         bsd             The block size descriptor.
 * @param         blk             The source image block.
 * @param         bm              The selected block mode.
 * @param         di              The selected weight grid decimation.
 * @param         pi              The selected partitioning.
 * @param[in,out] scb             The best symbolic block.
 * @param         is_unweighted   Whether all channel weights are one.
 */
static void realign_weights_final(
	const astcenc_config& config,
	const block_size_descriptor& bsd,
	const image_block& blk,
	const block_mode& bm,
	const decimation_info& di,
	const partition_info& pi,
	symbolic_compressed_block& scb,
	bool is_unweighted
) {
	symbolic_compressed_block trial = scb;
	bool is_adjusted;
	if (di.weight_count != bsd.texel_count)
	{
		is_adjusted = realign_weights_decimated(config.profile, pi, bm, di, blk, trial);
	}
	else if (pi.partition_count == 1)
	{
		is_adjusted = realign_weights_undecimated_1partition(config.profile, bm, blk, trial);
	}
	else
	{
		is_adjusted = realign_weights_undecimated_multipartition(
		    config.profile, pi, bm, blk, trial);
	}

	if (is_adjusted)
	{
		float error = compute_symbolic_block_difference_final(config, bsd, blk, bm, di, pi,
		                                                      trial, is_unweighted);
		if (error < scb.errorval)
		{
			trial.errorval = error;
			scb = trial;
		}
	}
}

/**
 * @brief Refine a retained candidate at fixed partitioning and bit allocation.
 *
 * @param         config   The compressor configuration.
 * @param         bsd      The block size descriptor.
 * @param         blk      The source image block.
 * @param[in,out] scb      The symbolic block to refine.
 */
static ASTCENC_NO_INLINE void final_refine_block(
	const astcenc_config& config,
	const block_size_descriptor& bsd,
	const image_block& blk,
	symbolic_compressed_block& scb
) {
	const auto& bm = bsd.get_block_mode(scb.block_mode);
	const auto& di = bsd.get_decimation_info(bm.decimation_mode);
	const auto& pi = bsd.get_partition_info(scb.partition_count, scb.partition_index);
	bool is_unweighted = blk.is_unit_weight();
	bool is_converged = scb.is_weight_refinement_converged;
	bool is_unorm8 = any(get_u8_component_mask(config.profile, blk));

	for (unsigned int pass = 0; (pass < config.tune_final_refinement_limit) && (scb.errorval > 0.0f); pass++)
	{
		symbolic_compressed_block trial = scb;
		bool is_paired = pass == 1;
		bool is_endpoint_improved = false;
		if (final_refine_endpoints(config, bsd, pi, di, blk, trial, is_paired))
		{
			float error = compute_symbolic_block_difference_final(config, bsd, blk, bm, di, pi,
			                                                      trial, is_unweighted);
			if (error < scb.errorval)
			{
				trial.errorval = error;
				scb = trial;
				is_endpoint_improved = true;
			}
		}

		bool is_weight_pass_needed = is_endpoint_improved || ((pass == 0) && !is_converged);
		if (is_weight_pass_needed && (scb.errorval > 0.0f))
		{
			realign_weights_final(config, bsd, blk, bm, di, pi, scb, is_unweighted);
		}
	}

	if (is_unorm8 && (scb.errorval > 0.0f))
	{
		symbolic_compressed_block trial = scb;
		if (final_refine_weights_unorm8(config.profile, bm, pi, di, blk, trial))
		{
			float error = compute_symbolic_block_difference_final(config, bsd, blk, bm, di, pi,
			                                                      trial, is_unweighted);
			if (error < scb.errorval)
			{
				trial.errorval = error;
				scb = trial;
			}
		}
	}
}

/* See header for documentation. */
void compress_block(
	const astcenc_contexti& ctx,
	const image_block& blk,
	uint8_t pcb[16],
	uint8_t* restricted_pcb,
	compression_working_buffers& tmpbuf)
{
	astcenc_profile decode_mode = ctx.config.profile;
	const block_size_descriptor& bsd = *ctx.bsd;
	float lowest_correl = 0.0f;
	unsigned int plane_components[BLOCK_MAX_COMPONENTS] { 3, 2, 1, 0 };
	unsigned int plane_component_count = 0;
	vfloat4 covariance[3];

	TRACE_NODE(node0, "block");
	trace_add_data("pos_x", blk.pos_x);
	trace_add_data("pos_y", blk.pos_y);
	trace_add_data("pos_z", blk.pos_z);

	// Use stricter error targets for luminance blocks, which need fewer endpoint bits
	bool block_is_l = blk.is_luminance();
	float block_is_l_scale = block_is_l ? 1.0f / 1.5f : 1.0f;

	// Use stricter error targets for luminance-alpha blocks, which need fewer endpoint bits
	bool block_is_la = blk.is_luminancealpha();
	float block_is_la_scale = block_is_la ? 1.0f / 1.05f : 1.0f;

	// Grayscale blocks can only separate alpha, so constant alpha needs no dual-plane search
	bool block_skip_two_plane = blk.is_grayscale_with_const_alpha();
	int max_partitions = ctx.config.tune_partition_count_limit;

	unsigned int requested_partition_indices[3] {
		ctx.config.tune_2partition_index_limit,
		ctx.config.tune_3partition_index_limit,
		ctx.config.tune_4partition_index_limit
	};

	unsigned int requested_partition_trials[3] {
		ctx.config.tune_2partitioning_candidate_limit,
		ctx.config.tune_3partitioning_candidate_limit,
		ctx.config.tune_4partitioning_candidate_limit
	};

#if defined(ASTCENC_DIAGNOSTICS)
	// Always compute metrics in diagnostic builds; defer in release builds to avoid redundant work
	float error_weight_sum = hadd_s(blk.channel_weight) * bsd.texel_count;
	float error_threshold = ctx.config.tune_db_limit
	                      * error_weight_sum
	                      * block_is_l_scale
	                      * block_is_la_scale;

	lowest_correl = prepare_block_statistics(bsd.texel_count, blk, covariance);
	trace_add_data("lowest_correl", lowest_correl);
	trace_add_data("tune_error_threshold", error_threshold);
#endif

	// Detected a constant-color block
	if (all(blk.data_min == blk.data_max))
	{
		TRACE_NODE(node1, "pass");
		trace_add_data("partition_count", 0);
		trace_add_data("plane_count", 1);

		symbolic_compressed_block scb;
		scb.partition_count = 0;

		// Encode as FP16 if using HDR
		if (ctx.config.is_hdr())
		{
			scb.block_type = SYM_BTYPE_CONST_F16;
			vint4 color_f16 = float_to_float16(blk.origin_texel);
			store(color_f16, scb.constant_color);
		}
		// Encode as UNORM16 if NOT using HDR
		else
		{
			scb.block_type = SYM_BTYPE_CONST_U16;
			vfloat4 color_f32 = clamp(0.0f, 1.0f, blk.origin_texel) * 65535.0f;
			vint4 color_u16 = float_to_int_rtn(color_f32);
			store(color_u16, scb.constant_color);
		}

		trace_add_data("exit", "quality hit");

		symbolic_to_physical(bsd, scb, pcb);
		if (restricted_pcb)
		{
			memcpy(restricted_pcb, pcb, 16);
		}

		return;
	}

#if !defined(ASTCENC_DIAGNOSTICS)
	float error_weight_sum = hadd_s(blk.channel_weight) * bsd.texel_count;
	float error_threshold = ctx.config.tune_db_limit
	                      * error_weight_sum
	                      * block_is_l_scale
	                      * block_is_la_scale;
#endif

	// TODO: Generalize this to all endpoint types, but unorm8 gets the most benefit
	unsigned int result_limit = 1;
	bool is_final_refinement_supported = ctx.config.is_ldr() && !ctx.config.is_rgbm();
	if (is_final_refinement_supported && any(get_u8_component_mask(decode_mode, blk)))
	{
		result_limit = ctx.config.tune_final_candidate_limit;
	}

	symbolic_compressed_results results(result_limit);

	float best_errorvals_for_pcount[BLOCK_MAX_PARTITIONS] {
		ERROR_CALC_DEFAULT, ERROR_CALC_DEFAULT, ERROR_CALC_DEFAULT, ERROR_CALC_DEFAULT
	};

	float exit_thresholds_for_pcount[BLOCK_MAX_PARTITIONS] {
		0.0f,
		ctx.config.tune_2partition_early_out_limit_factor,
		ctx.config.tune_3partition_early_out_limit_factor,
		// Four-partition searches do not use this threshold
		0.0f
	};

	// Trial using 1 plane of weights and 1 partition

	// Try mode cutoff 0 first to exit early for easy blocks, then use the configured cutoff. Skip
	// this fast pass for 4x4 and 5x4 blocks, where it costs time and slightly reduces quality.

	float errorval_mult[2] {
		1.0f / ctx.config.tune_mse_overshoot,
		1.0f
	};

	const float errorval_overshoot = 1.0f / ctx.config.tune_mse_overshoot;

	// If restricted encoding was requested, do an extra encode with the most
	// likely candidate mode, and write it to restricted_pcb.
	//
	// This is basically the same as the restricted MODE0 fast path trial when enabled,
	// but we run it with slightly different parameters and a different purpose.
	// LZ-RDO encoding is a relatively expensive feature anyway that does not make much
	// sense to combine with fast encode levels; at the quality levels it's likely to get
	// used at, one extra trial here isn't a major expense, and it keeps concerns separated.
	if (restricted_pcb)
	{
		symbolic_compressed_results restricted_results(1);

		// Can't enable "only_always" for 3D blocks since no "always" block modes are available
		(void)compress_symbolic_block_for_partition_1plane(
		    ctx.config, bsd, blk, bsd.is_2d(),
		    error_threshold * errorval_mult[1] * errorval_overshoot,
		    1, 0, restricted_results, tmpbuf, QUANT_32);

		if (restricted_results.get_count() != 0)
		{
			symbolic_to_physical(bsd, restricted_results.get_result(0), restricted_pcb);
		}
		else
		{
			symbolic_compressed_block scb;
			scb.block_type = SYM_BTYPE_ERROR;
			symbolic_to_physical(bsd, scb, restricted_pcb);
		}
	}

	// For luminance first try an exact fit fast path - only triggers for high bitrate blocks
	if (block_is_l && blk.decode_unorm8 && (decode_mode == ASTCENC_PRF_LDR))
	{
		if (try_encode_exact_luminance(bsd, blk, pcb))
		{
			trace_add_data("exit", "exact luminance");
			return;
		}
	}

	// Only enable MODE0 fast path if enabled
	// Never enable for 3D blocks as no "always" block modes are available
	int start_trial = 1;
	if ((ctx.config.tune_search_mode0_enable >= TUNE_MIN_SEARCH_MODE0) && bsd.is_2d())
	{
		start_trial = 0;
	}

	int quant_limit = QUANT_32;
	for (int i = start_trial; i < 2; i++)
	{
		TRACE_NODE(node1, "pass");
		trace_add_data("partition_count", 1);
		trace_add_data("plane_count", 1);
		trace_add_data("search_mode", i);

		float errorval = compress_symbolic_block_for_partition_1plane(
		    ctx.config, bsd, blk, i == 0,
		    error_threshold * errorval_mult[i] * errorval_overshoot,
		    1, 0, results, tmpbuf, QUANT_32);

		// Record the quantization level to filter later searches
		if (results.get_count() != 0)
		{
			const auto& bm = bsd.get_block_mode(results.get_result(0).block_mode);
			quant_limit = bm.get_weight_quant_mode();
		}

		best_errorvals_for_pcount[0] = astc::min(best_errorvals_for_pcount[0], errorval);
		if (errorval < (error_threshold * errorval_mult[i]))
		{
			trace_add_data("exit", "quality hit");
			goto END_OF_TESTS;
		}
	}

#if !defined(ASTCENC_DIAGNOSTICS)
	if (!block_skip_two_plane)
	{
		lowest_correl = prepare_block_statistics(bsd.texel_count, blk, covariance);
	}
#endif

	block_skip_two_plane |= lowest_correl >= ctx.config.tune_2plane_early_out_limit_correlation;

	if (!block_skip_two_plane)
	{
		if (blk.is_grayscale())
		{
			plane_component_count = 1;
		}
		else
		{
			plane_component_count = select_dual_plane_components(
			    blk, covariance, tmpbuf.ei1.ep, ctx.config.tune_2plane_component_limit_factor,
			    plane_components);
		}
	}

	// Test only components with competitive predicted error reductions
	for (unsigned int trial = 0; trial < plane_component_count; trial++)
	{
		unsigned int i = plane_components[trial];
		TRACE_NODE(node1, "pass");
		trace_add_data("partition_count", 1);
		trace_add_data("plane_count", 2);
		trace_add_data("plane_component", i);

		if (block_skip_two_plane)
		{
			trace_add_data("skip", "tune_2plane_early_out_limit_correlation");
			continue;
		}

		if (blk.is_grayscale() && i != 3)
		{
			trace_add_data("skip", "grayscale block");
			continue;
		}

		if (blk.is_constant_channel(i))
		{
			trace_add_data("skip", "constant component");
			continue;
		}

		float errorval = compress_symbolic_block_for_partition_2planes(
		    ctx.config, bsd, blk, error_threshold * errorval_overshoot,
		    i, results, tmpbuf, quant_limit);

		// If attempting two planes is much worse than the best one plane result then further two
		// plane searches are unlikely to help, so move on
		if (errorval > (best_errorvals_for_pcount[0] * 1.85f))
		{
			break;
		}

		if (errorval < error_threshold)
		{
			trace_add_data("exit", "quality hit");
			goto END_OF_TESTS;
		}
	}

	// Find best blocks for 2, 3 and 4 partitions
	for (int partition_count = 2; partition_count <= max_partitions; partition_count++)
	{
		unsigned int partition_indices[TUNE_MAX_PARTITIONING_CANDIDATES];
		unsigned int requested_indices = requested_partition_indices[partition_count - 2];

		// Try a perpendicular color split to select partitionings when one-partition fit is poor
		// This tries to partition across the line of the PCA axis rather than along it
		bool use_perp_split_search = false;
		float perp_split_search_error = error_threshold * ctx.config.tune_perp_split_error_factor;
		float perp_split_search_correl = 0.99f;

		// Only supported for 2D two-partition searches that use every texel
		if (bsd.is_2d() && (partition_count == 2) && (bsd.texel_count <= BLOCK_MAX_KMEANS_TEXELS))
		{
			bool is_perc_rgb =  ctx.config.is_ldr() && ctx.config.is_perceptual()
			                 && !blk.is_grayscale();

			bool is_blk_supported =  (blk.is_unit_weight() || blk.is_la_block() || is_perc_rgb)
			                      && !blk.is_grayscale_with_const_alpha();

			bool is_triggered =  (results.get_best_error() > perp_split_search_error)
			                  && (lowest_correl < perp_split_search_correl);

			use_perp_split_search = is_blk_supported && is_triggered;
		}

		// Strongly correlated colors with a good one-partition fit need fewer partitionings
		// This frees up performance for -thorough that we can spend on residual search instead
		constexpr unsigned int simple_block_texel_threshold = 36;
		float simple_block_error_threshold = error_threshold * 40.0f;

		bool is_simple_block =  results.get_best_error() <= simple_block_error_threshold
		                     && blk.texel_count <= simple_block_texel_threshold;
		if (is_simple_block)
		{
			requested_indices = astc::min(requested_indices,
			                              ctx.config.tune_simple_block_partition_index_limit);
		}

		unsigned int requested_trials = requested_partition_trials[partition_count - 2];
		requested_trials = astc::min(requested_trials, requested_indices);

		unsigned int actual_trials = find_best_partition_candidates(
		    bsd, blk, partition_count, requested_indices, partition_indices, requested_trials,
		    use_perp_split_search);

		float best_error_in_prev = best_errorvals_for_pcount[partition_count - 2];

		for (unsigned int i = 0; i < actual_trials; i++)
		{
			TRACE_NODE(node1, "pass");
			trace_add_data("partition_count", partition_count);
			trace_add_data("partition_index", partition_indices[i]);
			trace_add_data("plane_count", 1);
			trace_add_data("search_mode", i);

			float errorval = compress_symbolic_block_for_partition_1plane(
			    ctx.config, bsd, blk, false,
			    error_threshold * errorval_overshoot,
			    partition_count, partition_indices[i],
			    results, tmpbuf, quant_limit);

			best_errorvals_for_pcount[partition_count - 1] = astc::min(best_errorvals_for_pcount[partition_count - 1], errorval);

			// Skip N+1 partitions if N barely improves on N-1. Allow extra margin inside this loop
			// because the other correlation trial may fit the partitioning much better.
			float best_error = best_errorvals_for_pcount[partition_count - 1];
			float best_error_scale = exit_thresholds_for_pcount[partition_count - 1] * 1.85f;

			// No four-partition pruning threshold is defined; evaluate all requested candidates
			if ((partition_count < 4) &&
			    (best_error > (best_error_in_prev * best_error_scale)))
			{
				trace_add_data("skip", "tune_partition_early_out_limit_factor");
				goto END_OF_TESTS;
			}

			if (errorval < error_threshold)
			{
				trace_add_data("exit", "quality hit");
				goto END_OF_TESTS;
			}
		}

		// If using N partitions doesn't improve much over using N-1 partitions then skip trying N+1
		float best_error = best_errorvals_for_pcount[partition_count - 1];
		float best_error_scale = exit_thresholds_for_pcount[partition_count - 1];
		if ((partition_count < 4) &&
		    (best_error > (best_error_in_prev * best_error_scale)))
		{
			trace_add_data("skip", "tune_partition_early_out_limit_factor");
			goto END_OF_TESTS;
		}
	}

	trace_add_data("exit", "quality not hit");

END_OF_TESTS:
	// Replace any remaining error block with the mean color in the compression color space
	if (results.get_count() == 0)
	{
#if defined(ASTCENC_DIAGNOSTICS)
		static bool printed_once = false;
		if (!printed_once)
		{
			printed_once = true;
			printf("WARN: At least one block failed to find a valid encoding.\n"
			       "      Try increasing compression quality settings.\n\n");
		}
#endif

		symbolic_compressed_block scb;
		vfloat4 color = clamp(0.0f, 65535.0f, blk.data_mean);
		if (ctx.config.is_hdr())
		{
			// Convert the LNS mean back to FP16, keeping LDR alpha in linear space
			vint4 color_f16 = lns_to_sf16(float_to_int(color));
			if (decode_mode == ASTCENC_PRF_HDR_RGB_LDR_A)
			{
				vint4 alpha_f16 = float_to_float16(color / 65535.0f);
				color_f16.set_lane<3>(alpha_f16.lane<3>());
			}

			scb.block_type = SYM_BTYPE_CONST_F16;
			store(color_f16, scb.constant_color);
		}
		else
		{
			scb.block_type = SYM_BTYPE_CONST_U16;
			vint4 color_u16 = float_to_int_rtn(color);
			store(color_u16, scb.constant_color);
		}

		symbolic_to_physical(bsd, scb, pcb);
		return;
	}

	if (is_final_refinement_supported &&
	    ((ctx.config.tune_final_refinement_limit > 0) || (result_limit > 1)))
	{
		for (unsigned int i = 0; i < results.get_count(); i++)
		{
			final_refine_block(ctx.config, bsd, blk, results.get_result(i));
		}

		results.rerank();
	}

	symbolic_to_physical(bsd, results.get_result(0), pcb);
}

#endif
