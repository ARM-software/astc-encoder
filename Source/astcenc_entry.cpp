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
 * @brief Functions for the library entrypoint.
 */

#include <array>
#include <bit>
#include <cmath>
#include <cstring>
#include <new>

#include "astcenc.h"
#include "astcenc_internal_entry.h"
#include "astcenc_mathlib.h"
#include "astcenc_preset_configs.h"

/**
 * @brief Validate image storage and resolve the default row stride.
 *
 * @param[in,out] image     The image descriptor.
 * @param         block_z   The configured block depth.
 *
 * @return The texel count, or zero for invalid dimensions, data type, or byte size.
 */
static size_t validate_image(
	astcenc_image& image,
	unsigned int block_z
) {
	// Volumetric images require a three-dimensional block size
	if ((image.dim_z > 1) && (block_z == 1))
	{
		return 0;
	}

	size_t component_size;
	switch (image.data_type)
	{
	case ASTCENC_TYPE_U8:
		component_size = sizeof(uint8_t);
		break;
	case ASTCENC_TYPE_F16:
		component_size = sizeof(uint16_t);
		break;
	case ASTCENC_TYPE_F32:
		component_size = sizeof(float);
		break;
	default:
		return 0;
	}

	bool overflow { false };
	size_t texels_count = astc::mul_safe(image.dim_x, image.dim_y, overflow);
	texels_count = astc::mul_safe(texels_count, image.dim_z, overflow);

	// Validate the row pitch before computing the extent of each slice
	size_t row_bytes = astc::mul_safe(image.dim_x, 4 * component_size, overflow);
	if (image.row_stride == 0)
	{
		image.row_stride = row_bytes;
	}

	size_t row_stride = image.row_stride;
	if ((image.dim_y == 0) || (row_stride < row_bytes) || (row_stride % component_size != 0))
	{
		return 0;
	}

	size_t slice_bytes = astc::mul_safe(image.dim_y - 1, row_stride, overflow);
	if (slice_bytes > SIZE_MAX - row_bytes)
	{
		return 0;
	}

	// The final row need not include padding
	astc::mul_safe(slice_bytes + row_bytes, image.dim_z, overflow);
	astc::mul_safe(image.dim_z, sizeof(void*), overflow);

	if (overflow)
	{
		return 0;
	}

	return texels_count;
}

/**
 * @brief Get the total number of blocks in an image.
 *
 * This function also validates that the total size of the compressed image,
 * in bytes, would fit in a size_t.
 *
 * @param blocks_x   Number of blocks in the X axis.
 * @param blocks_y   Number of blocks in the Y axis.
 * @param blocks_z   Number of blocks in the Z axis.
 *
 * @return The number of blocks in the image, or zero if total size would not
 *         fit into a size_t.
 */
static size_t get_blocks_count(
	size_t blocks_x,
	size_t blocks_y,
	size_t blocks_z
) {
	bool overflow { false };

	// Compute block count
	size_t blocks_count = astc::mul_safe(blocks_x, blocks_y, overflow);
	blocks_count = astc::mul_safe(blocks_count, blocks_z, overflow);

	// Check byte-count overflow without retaining the result
	astc::mul_safe(blocks_count, 16, overflow);

	if (overflow)
	{
		return 0;
	}

	return blocks_count;
}

/**
 * @brief Validate CPU floating point meets assumptions made in the codec.
 *
 * The codec is written with the assumption that float bit patterns are valid
 * IEEE754 values that are stored and reloaded with round-to-nearest rounding.
 * This is always the case in an IEEE-754 compliant system, however not every
 * system or compilation mode is actually IEEE-754 compliant. This normally
 * fails if the code is compiled with fast math enabled, for example.
 *
 * @return Return @c ASTCENC_SUCCESS if validated, an error on failure.
 */
static astcenc_error validate_cpu_float()
{
	volatile float xprec_testval = 2.51f;
	float store = xprec_testval + 12582912.0f;
	float q = store - 12582912.0f;

	if (q != 3.0f)
	{
		return ASTCENC_ERR_BAD_CPU_FLOAT;
	}

	return ASTCENC_SUCCESS;
}

/**
 * @brief Validate config profile.
 *
 * @param profile   The profile to check.
 *
 * @return Return @c ASTCENC_SUCCESS if validated, otherwise an error on failure.
 */
static astcenc_error validate_profile(
	astcenc_profile profile
) {
	// Values from an external user, so not guaranteed to be bounded to the enum values
	switch (static_cast<int>(profile))
	{
	case ASTCENC_PRF_LDR_SRGB:
	case ASTCENC_PRF_LDR:
	case ASTCENC_PRF_HDR_RGB_LDR_A:
	case ASTCENC_PRF_HDR:
		return ASTCENC_SUCCESS;
	default:
		return ASTCENC_ERR_BAD_PROFILE;
	}
}

/**
 * @brief Validate block size.
 *
 * @param block_x   The block x dimensions.
 * @param block_y   The block y dimensions.
 * @param block_z   The block z dimensions.
 *
 * @return Return @c ASTCENC_SUCCESS if validated, otherwise an error on failure.
 */
static astcenc_error validate_block_size(
	unsigned int block_x,
	unsigned int block_y,
	unsigned int block_z
) {
	// Test if this is a legal block size at all
	bool is_legal = (((block_z <= 1) && is_legal_2d_block_size(block_x, block_y)) ||
	                 ((block_z >= 2) && is_legal_3d_block_size(block_x, block_y, block_z)));
	if (!is_legal)
	{
		return ASTCENC_ERR_BAD_BLOCK_SIZE;
	}

	// Test if this build has sufficient capacity for this block size
	bool have_capacity = (block_x * block_y * block_z) <= BLOCK_MAX_TEXELS;
	if (!have_capacity)
	{
		return ASTCENC_ERR_NOT_IMPLEMENTED;
	}

	return ASTCENC_SUCCESS;
}

/**
 * @brief Validate flags.
 *
 * @param profile   The profile to check.
 * @param flags     The flags to check.
 *
 * @return Return @c ASTCENC_SUCCESS if validated, otherwise an error on failure.
 */
static astcenc_error validate_flags(
	astcenc_profile profile,
	unsigned int flags
) {
	// Flags field must not contain any unknown flag bits
	unsigned int exMask = ~ASTCENC_ALL_FLAGS;
	if (std::popcount(flags & exMask) != 0)
	{
		return ASTCENC_ERR_BAD_FLAGS;
	}

	// Flags field must only contain at most a single map type
	exMask = ASTCENC_FLG_MAP_NORMAL
	       | ASTCENC_FLG_MAP_RGBM;
	if (std::popcount(flags & exMask) > 1)
	{
		return ASTCENC_ERR_BAD_FLAGS;
	}

	// Normal-map scoring expects linear normal components on the LDR sample scale
	if ((profile != ASTCENC_PRF_LDR) && (flags & ASTCENC_FLG_MAP_NORMAL))
	{
		return ASTCENC_ERR_BAD_FLAGS;
	}

	// Decode_unorm8 must only be used with an LDR profile
	bool is_unorm8 = flags & ASTCENC_FLG_USE_DECODE_UNORM8;
	bool is_hdr = (profile == ASTCENC_PRF_HDR) || (profile == ASTCENC_PRF_HDR_RGB_LDR_A);
	if (is_unorm8 && is_hdr)
	{
		return ASTCENC_ERR_BAD_DECODE_MODE;
	}

	// LZ-RDO mode is only supported for LDR data
	bool is_lz_rdo = flags & ASTCENC_FLG_USE_LZ_RDO;
	if (is_lz_rdo && is_hdr)
	{
		return ASTCENC_ERR_NOT_IMPLEMENTED;
	}

	return ASTCENC_SUCCESS;
}

#if !defined(ASTCENC_DECOMPRESS_ONLY)

/**
 * @brief Validate single channel compression swizzle.
 *
 * @param swizzle   The swizzle to check.
 *
 * @return Return @c ASTCENC_SUCCESS if validated, otherwise an error on failure.
 */
static astcenc_error validate_compression_swz(
	astcenc_swz swizzle
) {
	// Not all enum values are handled; SWZ_Z is invalid for compression
	switch (static_cast<int>(swizzle))
	{
	case ASTCENC_SWZ_R:
	case ASTCENC_SWZ_G:
	case ASTCENC_SWZ_B:
	case ASTCENC_SWZ_A:
	case ASTCENC_SWZ_0:
	case ASTCENC_SWZ_1:
		return ASTCENC_SUCCESS;
	default:
		return ASTCENC_ERR_BAD_SWIZZLE;
	}
}

/**
 * @brief Validate overall compression swizzle.
 *
 * @param swizzle   The swizzle to check.
 *
 * @return Return @c ASTCENC_SUCCESS if validated, otherwise an error on failure.
 */
static astcenc_error validate_compression_swizzle(
	const astcenc_swizzle& swizzle
) {
	if (validate_compression_swz(swizzle.r) ||
	    validate_compression_swz(swizzle.g) ||
	    validate_compression_swz(swizzle.b) ||
	    validate_compression_swz(swizzle.a))
	{
		return ASTCENC_ERR_BAD_SWIZZLE;
	}

	return ASTCENC_SUCCESS;
}
#endif

/**
 * @brief Validate single channel decompression swizzle.
 *
 * @param swizzle   The swizzle to check.
 *
 * @return Return @c ASTCENC_SUCCESS if validated, otherwise an error on failure.
 */
static astcenc_error validate_decompression_swz(
	astcenc_swz swizzle
) {
	// Values from an external user, so not guaranteed to be bounded to the enum values
	switch (static_cast<int>(swizzle))
	{
	case ASTCENC_SWZ_R:
	case ASTCENC_SWZ_G:
	case ASTCENC_SWZ_B:
	case ASTCENC_SWZ_A:
	case ASTCENC_SWZ_0:
	case ASTCENC_SWZ_1:
	case ASTCENC_SWZ_Z:
		return ASTCENC_SUCCESS;
	default:
		return ASTCENC_ERR_BAD_SWIZZLE;
	}
}

/**
 * @brief Validate overall decompression swizzle.
 *
 * @param swizzle   The swizzle to check.
 *
 * @return Return @c ASTCENC_SUCCESS if validated, otherwise an error on failure.
 */
static astcenc_error validate_decompression_swizzle(
	const astcenc_swizzle& swizzle
) {
	if (validate_decompression_swz(swizzle.r) ||
	    validate_decompression_swz(swizzle.g) ||
	    validate_decompression_swz(swizzle.b) ||
	    validate_decompression_swz(swizzle.a))
	{
		return ASTCENC_ERR_BAD_SWIZZLE;
	}

	return ASTCENC_SUCCESS;
}

/**
 * Validate that an incoming configuration is in-spec.
 *
 * This function can respond in two ways:
 *
 *   * Numerical inputs that have valid ranges are clamped to those valid ranges. No error is thrown
 *     for out-of-range inputs in this case.
 *   * Numerical inputs and logic inputs are are logically invalid and which make no sense
 *     algorithmically will return an error.
 *
 * @param[in,out] config   The input compressor configuration.
 *
 * @return Return @c ASTCENC_SUCCESS if validated, otherwise an error on failure.
 */
static astcenc_error validate_config(
	astcenc_config &config
) {
	astcenc_error status;

	status = validate_profile(config.profile);
	if (status != ASTCENC_SUCCESS)
	{
		return status;
	}

	status = validate_flags(config.profile, config.flags);
	if (status != ASTCENC_SUCCESS)
	{
		return status;
	}

	// A block_z of 0 is accepted to mean 2D, normalize to 1 to avoid div-by-zero later
	config.block_z = astc::max(config.block_z, 1u);

	status = validate_block_size(config.block_x, config.block_y, config.block_z);
	if (status != ASTCENC_SUCCESS)
	{
		return status;
	}

#if defined(ASTCENC_DECOMPRESS_ONLY)
	// Decompress-only builds only support decompress-only contexts
	if (!config.is_decompress_only())
	{
		return ASTCENC_ERR_BAD_PARAM;
	}
#endif

	config.rgbm_m_scale = astc::max(config.rgbm_m_scale, 1.0f);

	// Clamp alpha-scale kernel radius to put an upper bound on memory use
	config.a_scale_radius = astc::min(config.a_scale_radius, ALPHASCALE_MAX_RADIUS);

	config.tune_partition_count_limit = astc::clamp(config.tune_partition_count_limit, 1u, 4u);
	config.tune_2partition_index_limit = astc::clamp(config.tune_2partition_index_limit, 1u, BLOCK_MAX_PARTITIONINGS);
	config.tune_3partition_index_limit = astc::clamp(config.tune_3partition_index_limit, 1u, BLOCK_MAX_PARTITIONINGS);
	config.tune_4partition_index_limit = astc::clamp(config.tune_4partition_index_limit, 1u, BLOCK_MAX_PARTITIONINGS);
	config.tune_simple_block_partition_index_limit =
	    astc::clamp(config.tune_simple_block_partition_index_limit, 1u, BLOCK_MAX_PARTITIONINGS);
	config.tune_block_mode_limit = astc::clamp(config.tune_block_mode_limit, 1u, 100u);
	config.tune_angular_search_limit = astc::min(config.tune_angular_search_limit, TUNE_MAX_ANGULAR_QUANT);
	config.tune_refinement_limit = astc::max(config.tune_refinement_limit, 1u);
	config.tune_final_refinement_limit = astc::min(config.tune_final_refinement_limit, 2u);
	config.tune_final_candidate_limit = astc::clamp(
	    config.tune_final_candidate_limit, 1u, TUNE_MAX_SCB_CANDIDATES);
	config.tune_refinement_entry_margin = astc::max(config.tune_refinement_entry_margin, 0.0f);
	config.tune_refinement_iteration_margin = astc::max(config.tune_refinement_iteration_margin, 0.0f);
	config.tune_candidate_limit = astc::clamp(config.tune_candidate_limit, 1u, TUNE_MAX_TRIAL_CANDIDATES);
	config.tune_2partitioning_candidate_limit = astc::clamp(config.tune_2partitioning_candidate_limit, 1u, TUNE_MAX_PARTITIONING_CANDIDATES);
	config.tune_3partitioning_candidate_limit = astc::clamp(config.tune_3partitioning_candidate_limit, 1u, TUNE_MAX_PARTITIONING_CANDIDATES);
	config.tune_4partitioning_candidate_limit = astc::clamp(config.tune_4partitioning_candidate_limit, 1u, TUNE_MAX_PARTITIONING_CANDIDATES);
	config.tune_db_limit = astc::max(config.tune_db_limit, 0.0f);
	config.tune_mse_overshoot = astc::max(config.tune_mse_overshoot, 1.0f);
	config.tune_perp_split_error_factor = astc::max(config.tune_perp_split_error_factor, 0.0f);
	config.tune_2partition_early_out_limit_factor = astc::max(config.tune_2partition_early_out_limit_factor, 0.0f);
	config.tune_3partition_early_out_limit_factor = astc::max(config.tune_3partition_early_out_limit_factor, 0.0f);
	config.tune_2plane_early_out_limit_correlation = astc::max(config.tune_2plane_early_out_limit_correlation, 0.0f);
	config.tune_2plane_component_limit_factor = astc::clamp(config.tune_2plane_component_limit_factor, 0.0f, 1.0f);

	// Specifying a zero weight color component is not allowed; force to small value
	float max_weight = astc::max(astc::max(config.cw_r_weight, config.cw_g_weight),
	                             astc::max(config.cw_b_weight, config.cw_a_weight));
	if (max_weight > 0.0f)
	{
		max_weight /= 1000.0f;
		config.cw_r_weight = astc::max(config.cw_r_weight, max_weight);
		config.cw_g_weight = astc::max(config.cw_g_weight, max_weight);
		config.cw_b_weight = astc::max(config.cw_b_weight, max_weight);
		config.cw_a_weight = astc::max(config.cw_a_weight, max_weight);
	}
	// If all color components error weights are zero then return an error
	else
	{
		return ASTCENC_ERR_BAD_PARAM;
	}

	config.lz_rdo_lambda = astc::max(config.lz_rdo_lambda, 0.0f);
	config.tune_lz_rdo_endpoint_history_size = astc::max(config.tune_lz_rdo_endpoint_history_size, 1u);
	config.tune_lz_rdo_weight_history_size = astc::max(config.tune_lz_rdo_weight_history_size, 1u);
	config.tune_lz_rdo_num_passes = astc::max(config.tune_lz_rdo_num_passes, 1u);

	return ASTCENC_SUCCESS;
}

/* See header for documentation. */
astcenc_error astcenc_config_init(
	astcenc_profile profile,
	unsigned int block_x,
	unsigned int block_y,
	unsigned int block_z,
	float quality,
	unsigned int flags,
	astcenc_config* configp
) {
	astcenc_error status;

	status = validate_cpu_float();
	if (status != ASTCENC_SUCCESS)
	{
		return status;
	}

	// Zero init all config fields; although most of will be overwritten
	astcenc_config& config = *configp;
	std::memset(&config, 0, sizeof(config));

	// Process the block size
	// For 2D blocks Z==0 is accepted, but convert to 1
	block_z = astc::max(block_z, 1u);
	status = validate_block_size(block_x, block_y, block_z);
	if (status != ASTCENC_SUCCESS)
	{
		return status;
	}

	config.block_x = block_x;
	config.block_y = block_y;
	config.block_z = block_z;

	float texels = static_cast<float>(block_x * block_y * block_z);
	float ltexels = logf(texels) / logf(10.0f);

	// Apply the quality preset before profile and flag adjustments, which may override its settings
	// Require an ordered value so NaNs cannot reach the preset lookup
	if (!((quality >= ASTCENC_PRE_FASTEST) && (quality <= ASTCENC_PRE_EXHAUSTIVE)))
	{
		return ASTCENC_ERR_BAD_QUALITY;
	}

	const std::array<astcenc_preset_config, 6>* preset_configs;
	size_t texels_int = block_x * block_y * block_z;

	if (texels_int < 25)
	{
		preset_configs = &preset_configs_high;
	}
	else if (texels_int < 64)
	{
		preset_configs = &preset_configs_mid;
	}
	else
	{
		preset_configs = &preset_configs_low;
	}

	// Determine which preset to use, or which pair to interpolate
	size_t start;
	size_t end;
	for (end = 0; end < preset_configs->size(); end++)
	{
		if ((*preset_configs)[end].quality >= quality)
		{
			break;
		}
	}

	start = end == 0 ? 0 : end - 1;

	// Copy values directly when the preset nodes match
	if (start == end)
	{
		config.tune_partition_count_limit = (*preset_configs)[start].tune_partition_count_limit;
		config.tune_2partition_index_limit = (*preset_configs)[start].tune_2partition_index_limit;
		config.tune_3partition_index_limit = (*preset_configs)[start].tune_3partition_index_limit;
		config.tune_4partition_index_limit = (*preset_configs)[start].tune_4partition_index_limit;
		config.tune_simple_block_partition_index_limit =
		    (*preset_configs)[start].tune_simple_block_partition_index_limit;
		config.tune_block_mode_limit = (*preset_configs)[start].tune_block_mode_limit;
		config.tune_angular_search_limit = (*preset_configs)[start].tune_angular_search_limit;
		config.tune_refinement_limit = (*preset_configs)[start].tune_refinement_limit;
		config.tune_final_refinement_limit = (*preset_configs)[start].tune_final_refinement_limit;
		config.tune_refinement_entry_margin = (*preset_configs)[start].tune_refinement_entry_margin;
		config.tune_refinement_iteration_margin =
		    (*preset_configs)[start].tune_refinement_iteration_margin;
		config.tune_candidate_limit = (*preset_configs)[start].tune_candidate_limit;
		config.tune_final_candidate_limit = (*preset_configs)[start].tune_final_candidate_limit;
		config.tune_2partitioning_candidate_limit = (*preset_configs)[start].tune_2partitioning_candidate_limit;
		config.tune_3partitioning_candidate_limit = (*preset_configs)[start].tune_3partitioning_candidate_limit;
		config.tune_4partitioning_candidate_limit = (*preset_configs)[start].tune_4partitioning_candidate_limit;
		config.tune_db_limit = astc::max((*preset_configs)[start].tune_db_limit_a_base - 35 * ltexels,
		                                 (*preset_configs)[start].tune_db_limit_b_base - 19 * ltexels);

		config.tune_mse_overshoot = (*preset_configs)[start].tune_mse_overshoot;
		config.tune_perp_split_error_factor = (*preset_configs)[start].tune_perp_split_error_factor;

		config.tune_2partition_early_out_limit_factor = (*preset_configs)[start].tune_2partition_early_out_limit_factor;
		config.tune_3partition_early_out_limit_factor = (*preset_configs)[start].tune_3partition_early_out_limit_factor;
		config.tune_2plane_early_out_limit_correlation = (*preset_configs)[start].tune_2plane_early_out_limit_correlation;
		config.tune_2plane_component_limit_factor = (*preset_configs)[start].tune_2plane_component_limit_factor;
		config.tune_search_mode0_enable = (*preset_configs)[start].tune_search_mode0_enable;

		config.tune_lz_rdo_endpoint_history_size = (*preset_configs)[start].tune_lz_rdo_endpoint_history_size;
		config.tune_lz_rdo_weight_history_size = (*preset_configs)[start].tune_lz_rdo_weight_history_size;
		config.tune_lz_rdo_num_passes = (*preset_configs)[start].tune_lz_rdo_num_passes;
	}
	// Start and end node are not the same - so interpolate between them
	else
	{
		auto& node_a = (*preset_configs)[start];
		auto& node_b = (*preset_configs)[end];

		float wt_range = node_b.quality - node_a.quality;
		assert(wt_range > 0);

		// Compute interpolation factors
		float wt_node_a = (node_b.quality - quality) / wt_range;
		float wt_node_b = (quality - node_a.quality) / wt_range;

		#define LERP(param) ((node_a.param * wt_node_a) + (node_b.param * wt_node_b))
		#define LERPI(param) astc::flt2int_rtn(\
		                         (static_cast<float>(node_a.param) * wt_node_a) + \
		                         (static_cast<float>(node_b.param) * wt_node_b))
		#define LERPUI(param) static_cast<unsigned int>(LERPI(param))

		config.tune_partition_count_limit = LERPI(tune_partition_count_limit);
		config.tune_2partition_index_limit = LERPI(tune_2partition_index_limit);
		config.tune_3partition_index_limit = LERPI(tune_3partition_index_limit);
		config.tune_4partition_index_limit = LERPI(tune_4partition_index_limit);
		config.tune_simple_block_partition_index_limit = LERPUI(tune_simple_block_partition_index_limit);
		config.tune_block_mode_limit = LERPI(tune_block_mode_limit);
		config.tune_angular_search_limit = LERPUI(tune_angular_search_limit);
		config.tune_refinement_limit = LERPI(tune_refinement_limit);
		config.tune_final_refinement_limit = LERPUI(tune_final_refinement_limit);
		config.tune_refinement_entry_margin = std::lerp(
		    node_a.tune_refinement_entry_margin, node_b.tune_refinement_entry_margin, wt_node_b);
		config.tune_refinement_iteration_margin = std::lerp(
		    node_a.tune_refinement_iteration_margin, node_b.tune_refinement_iteration_margin, wt_node_b);
		config.tune_candidate_limit = LERPUI(tune_candidate_limit);
		config.tune_final_candidate_limit = LERPUI(tune_final_candidate_limit);
		config.tune_2partitioning_candidate_limit = LERPUI(tune_2partitioning_candidate_limit);
		config.tune_3partitioning_candidate_limit = LERPUI(tune_3partitioning_candidate_limit);
		config.tune_4partitioning_candidate_limit = LERPUI(tune_4partitioning_candidate_limit);
		config.tune_db_limit = astc::max(LERP(tune_db_limit_a_base) - 35 * ltexels,
		                                 LERP(tune_db_limit_b_base) - 19 * ltexels);

		config.tune_mse_overshoot = LERP(tune_mse_overshoot);
		config.tune_perp_split_error_factor = LERP(tune_perp_split_error_factor);

		config.tune_2partition_early_out_limit_factor = LERP(tune_2partition_early_out_limit_factor);
		config.tune_3partition_early_out_limit_factor = LERP(tune_3partition_early_out_limit_factor);
		config.tune_2plane_early_out_limit_correlation = LERP(tune_2plane_early_out_limit_correlation);
		config.tune_2plane_component_limit_factor = LERP(tune_2plane_component_limit_factor);
		config.tune_search_mode0_enable = LERP(tune_search_mode0_enable);

		config.tune_lz_rdo_endpoint_history_size = LERPUI(tune_lz_rdo_endpoint_history_size);
		config.tune_lz_rdo_weight_history_size = LERPUI(tune_lz_rdo_weight_history_size);
		config.tune_lz_rdo_num_passes = LERPUI(tune_lz_rdo_num_passes);

		#undef LERP
		#undef LERPI
		#undef LERPUI
	}

	// Set heuristics to the defaults for each color profile
	config.cw_r_weight = 1.0f;
	config.cw_g_weight = 1.0f;
	config.cw_b_weight = 1.0f;
	config.cw_a_weight = 1.0f;

	config.a_scale_radius = 0;

	config.rgbm_m_scale = 0.0f;

	config.profile = profile;
	config.lz_rdo_lambda = 0.0f;

	// Values from an external user, so not guaranteed to be bounded to the enum values
	switch (static_cast<int>(profile))
	{
	case ASTCENC_PRF_LDR:
	case ASTCENC_PRF_LDR_SRGB:
		break;
	case ASTCENC_PRF_HDR_RGB_LDR_A:
	case ASTCENC_PRF_HDR:
		config.tune_db_limit = 999.0f;
		config.tune_search_mode0_enable = 0.0f;
		break;
	default:
		return ASTCENC_ERR_BAD_PROFILE;
	}

	// Flags field must not contain any unknown flag bits
	status = validate_flags(profile, flags);
	if (status != ASTCENC_SUCCESS)
	{
		return status;
	}

	if (flags & ASTCENC_FLG_MAP_NORMAL)
	{
		// Allow an extra partition for normal maps; L+A endpoints need fewer bits, leaving more
		// room for partitions
		config.tune_partition_count_limit = astc::min(config.tune_partition_count_limit + 1u, 4u);

		config.cw_g_weight = 0.0f;
		config.cw_b_weight = 0.0f;
		config.tune_2partition_early_out_limit_factor *= 1.5f;
		config.tune_3partition_early_out_limit_factor *= 1.5f;
		config.tune_2plane_early_out_limit_correlation = 0.99f;

		// Raise the quality target to reduce blocking artifacts on smooth normal-map curves
		config.tune_db_limit *= 1.03f;
	}
	else if (flags & ASTCENC_FLG_MAP_RGBM)
	{
		config.rgbm_m_scale = 5.0f;
		config.cw_a_weight = 2.0f * config.rgbm_m_scale;
	}
	else  // Color data
	{
		// Weight RGB error by each channel's contribution to linear luminance:
		//     l = r * 0.3 + g * 0.59 + b * 0.11
		// Scale these weights to balance color and alpha error.
		if (flags & ASTCENC_FLG_USE_PERCEPTUAL)
		{
			config.cw_r_weight = 0.30f * 2.25f;
			config.cw_g_weight = 0.59f * 2.25f;
			config.cw_b_weight = 0.11f * 2.25f;
		}
	}

	config.flags = flags;

	return ASTCENC_SUCCESS;
}

/* See header for documentation. */
astcenc_error astcenc_context_alloc(
	const astcenc_config* configp,
	size_t thread_count,
	astcenc_context** context,
	const astcenc_context* parent_context
) {
	astcenc_error status;

	status = validate_cpu_float();
	if (status != ASTCENC_SUCCESS)
	{
		return status;
	}

	if (thread_count == 0)
	{
		return ASTCENC_ERR_BAD_PARAM;
	}

	// Exactly one of config or parent_context must be set
	bool has_config = configp != nullptr;
	bool has_parent = parent_context != nullptr;
	if (!(has_config ^ has_parent))
	{
		return ASTCENC_ERR_BAD_PARAM;
	}

	if (has_parent)
	{
		configp = &parent_context->context.config;
	}

	const astcenc_config& config = *configp;
	astcenc_context* ctxo = new astcenc_context;
	astcenc_contexti* ctx = &ctxo->context;
	ctx->thread_count = thread_count;
	ctx->config = *configp;

	// Build the active-channel mask for zero-weight specializations
	if (has_parent)
	{
		ctx->active_channel_mask = parent_context->context.active_channel_mask;
	}
	else
	{
		ctx->active_channel_mask = 0;
		if (config.cw_r_weight > 0.0f)
		{
			ctx->active_channel_mask |= 1u;
		}

		if (config.cw_g_weight > 0.0f)
		{
			ctx->active_channel_mask |= 2u;
		}

		if (config.cw_b_weight > 0.0f)
		{
			ctx->active_channel_mask |= 4u;
		}

		if (config.cw_a_weight > 0.0f)
		{
			ctx->active_channel_mask |= 8u;
		}
	}
	ctx->working_buffers = nullptr;

	// These are allocated per-compress, as they depend on image size
	ctx->input_alpha_averages = nullptr;

	// Validate a config copy because validation may modify it
	status = validate_config(ctx->config);
	if (status != ASTCENC_SUCCESS)
	{
		delete ctxo;
		return status;
	}

#if !defined(ASTCENC_DECOMPRESS_ONLY)
	bool overflow { false };
	size_t worksize = astc::mul_safe(sizeof(compression_working_buffers), thread_count, overflow);
	if (overflow)
	{
		delete ctxo;
		return ASTCENC_ERR_BAD_PARAM;
	}
#endif

	if (!parent_context)
	{
		block_size_descriptor* bsd = new block_size_descriptor();
		if (!bsd)
		{
			delete ctxo;
			return ASTCENC_ERR_OUT_OF_MEM;
		}

		bool can_omit_modes = config.is_self_decompress_only();
		bool is_initialized = init_block_size_descriptor(
		    config.block_x, config.block_y, config.block_z,
		    can_omit_modes, config.tune_partition_count_limit,
		    static_cast<float>(config.tune_block_mode_limit) / 100.0f, *bsd);
		if (!is_initialized)
		{
			delete bsd;
			delete ctxo;
			return ASTCENC_ERR_OUT_OF_MEM;
		}

		ctx->owns_bsd = true;
		ctx->bsd = bsd;
	}
	else
	{
		ctx->owns_bsd = false;
		ctx->bsd = parent_context->context.bsd;
	}

#if !defined(ASTCENC_DECOMPRESS_ONLY)
	ctx->lz_rdo_restricted_blocks = nullptr;
	ctx->lz_rdo_per_texel_weights = nullptr;

	// Do setup only needed by compression
	if (!ctx->config.is_decompress_only())
	{
		// Turn a dB limit into a per-texel error for faster use later, but not if copying from a
		// parent context which has already done it
		if (!parent_context)
		{
			if (ctx->config.is_ldr())
			{
				ctx->config.tune_db_limit = astc::pow(0.1f, ctx->config.tune_db_limit * 0.1f)
				                          * 65535.0f * 65535.0f;
			}
			else
			{
				ctx->config.tune_db_limit = 0.0f;
			}
		}

		ctx->working_buffers = aligned_malloc<compression_working_buffers>(worksize, ASTCENC_VECALIGN);
		static_assert((ASTCENC_VECALIGN == 0) || ((sizeof(compression_working_buffers) % ASTCENC_VECALIGN) == 0),
		              "compression_working_buffers size must be multiple of vector alignment");
		if (!ctx->working_buffers)
		{
			if (ctx->owns_bsd)
			{
				delete ctx->bsd;
			}
			delete ctxo;
			*context = nullptr;
			return ASTCENC_ERR_OUT_OF_MEM;
		}
	}
#endif

	*context = ctxo;

#if !defined(ASTCENC_DECOMPRESS_ONLY)
	prepare_angular_tables();
#endif

	return ASTCENC_SUCCESS;
}

/* See header for documentation. */
void astcenc_context_free(
	astcenc_context* ctxo
) {
	if (ctxo)
	{
		astcenc_contexti* ctx = &ctxo->context;
		aligned_free<compression_working_buffers>(ctx->working_buffers, ASTCENC_VECALIGN);
		if (ctx->owns_bsd)
		{
			delete ctx->bsd;
		}

		delete ctxo;
	}
}

#if !defined(ASTCENC_DECOMPRESS_ONLY)

/**
 * @brief Compress an image, after any preflight has completed.
 *
 * @param[in,out] ctxo             The compressor context.
 * @param         thread_index     The thread index.
 * @param         image            The input image.
 * @param         swizzle          The input swizzle.
 * @param         compression_pct  The percentage of encode time expected to be spent in this pass. (For progress reporting only.)
 * @param[out]    buffer           The output array for the compressed data.
 */
static void compress_image(
	astcenc_context& ctxo,
	size_t thread_index,
	const astcenc_image& image,
	const astcenc_swizzle& swizzle,
	float compression_pct,
	uint8_t* buffer
) {
	astcenc_contexti& ctx = ctxo.context;
	const block_size_descriptor& bsd = *ctx.bsd;
	astcenc_profile decode_mode = ctx.config.profile;

	image_block blk {};

	size_t block_x = bsd.dim_x;
	size_t block_y = bsd.dim_y;
	size_t block_z = bsd.dim_z;
	blk.texel_count = static_cast<uint8_t>(block_x * block_y * block_z);

	size_t dim_x = image.dim_x;
	size_t dim_y = image.dim_y;
	size_t dim_z = image.dim_z;

	size_t blocks_x = astc::get_block_count_safe(dim_x, block_x);
	size_t blocks_y = astc::get_block_count_safe(dim_y, block_y);
	size_t blocks_z = astc::get_block_count_safe(dim_z, block_z);

	size_t block_count = get_blocks_count(blocks_x, blocks_y, blocks_z);
	// Should never fail here - tested in caller before calling here
	assert(block_count > 0);


	size_t row_blocks = blocks_x;
	size_t plane_blocks = blocks_x * blocks_y;

	blk.decode_unorm8 = ctx.config.uses_decode_unorm8();

	// The L+A refit skips the RGB+offset endpoint calculation needed for HDR mode 7
	if (ctx.config.is_ldr())
	{
		blk.active_channel_mask = ctx.active_channel_mask;
	}
	else
	{
		blk.active_channel_mask = 0xF;
	}

	// Preserve the configured weights before applying per-block adjustments
	const vfloat4 channel_weight(ctx.config.cw_r_weight,
	                             ctx.config.cw_g_weight,
	                             ctx.config.cw_b_weight,
	                             ctx.config.cw_a_weight);

	// Use preallocated scratch buffer
	auto& temp_buffers = ctx.working_buffers[thread_index];

	// Only the first thread runs initialization
	ctxo.manage_compress.init(block_count, ctx.config.progress_callback, 0.0f, compression_pct);

	// Select the optimized loader when supported
	bool needs_swz = (swizzle.r != ASTCENC_SWZ_R) || (swizzle.g != ASTCENC_SWZ_G) ||
	                 (swizzle.b != ASTCENC_SWZ_B) || (swizzle.a != ASTCENC_SWZ_A);

	bool is_hdr = ctx.config.is_hdr();

	bool use_fast_load = !needs_swz && !is_hdr &&
	                     block_z == 1 && image.data_type == ASTCENC_TYPE_U8;

	auto load_func = load_image_block;
	if (use_fast_load)
	{
		load_func = load_image_block_fast_ldr;
	}

	// Each thread claims tasks until none remain
	while (true)
	{
		size_t count;
		size_t base = ctxo.manage_compress.get_task_assignment(16, count);
		if (!count)
		{
			break;
		}

		for (size_t i = base; i < base + count; i++)
		{
			// Decode i into x, y, z block indices
			size_t z = i / plane_blocks;
			size_t rem = i - (z * plane_blocks);
			size_t y = rem / row_blocks;
			size_t x = rem - (y * row_blocks);

			// Check for blocks with negligible alpha contribution
			bool use_full_block = true;
			if (ctx.config.a_scale_radius != 0 && block_z == 1)
			{
				size_t start_x = x * block_x;
				size_t end_x = astc::min(dim_x, start_x + block_x);

				size_t start_y = y * block_y;
				size_t end_y = astc::min(dim_y, start_y + block_y);

				// SATs accumulate error, so don't test exactly zero. Test for less than 1 alpha in
				// the expanded block footprint that includes the alpha radius.
				size_t x_footprint = block_x + 2 * (ctx.config.a_scale_radius - 1);
				size_t y_footprint = block_y + 2 * (ctx.config.a_scale_radius - 1);

				float footprint = static_cast<float>(x_footprint * y_footprint);
				float threshold = 0.9f / (255.0f * footprint);

				// Check for alpha values above the threshold
				use_full_block = false;
				for (size_t ay = start_y; ay < end_y; ay++)
				{
					for (size_t ax = start_x; ax < end_x; ax++)
					{
						float a_avg = ctx.input_alpha_averages[ay * dim_x + ax];
						if (a_avg > threshold)
						{
							use_full_block = true;
							ax = end_x;
							ay = end_y;
						}
					}
				}
			}

			// Fetch the full block for compression
			blk.channel_weight = channel_weight;
			if (use_full_block)
			{
				load_func(decode_mode, image, blk, bsd, x * block_x, y * block_y, z * block_z, swizzle);

				if (is_hdr && ctx.config.is_perceptual())
				{
					// Approximate display-space error by weighting logarithmic channels by their
					// geometric brightness
					vfloat4 mean = blk.data_mean;
					mean.set_lane<3>(0.0f);
					vfloat4 geometric_mean = float16_to_float(lns_to_sf16(float_to_int(mean)));
					float maximum = astc::max(hmax_s(geometric_mean), 1e-20f);

					// Retain at least 1% weight for dim channels
					vfloat4 weights = max(geometric_mean / maximum, vfloat4(0.01f));
					weights.set_lane<3>(1.0f);
					blk.channel_weight = weights * blk.channel_weight;
				}

				// Scale RGB error contribution by the maximum alpha in the block. This encourages
				// alpha accuracy in regions with high transparency, and can gain up to 0.5 dB.
				if (ctx.config.uses_alpha_weighting())
				{
					float alpha_scale = blk.data_max.lane<3>() * (1.0f / 65535.0f);
					if (decode_mode == ASTCENC_PRF_HDR)
					{
						// Transparency uses linear alpha, even when the endpoints use LNS
						vint4 alpha_lns = float_to_int(blk.data_max);
						vfloat4 alpha = float16_to_float(lns_to_sf16(alpha_lns));
						alpha_scale = astc::clamp1f(alpha.lane<3>());
					}

					blk.channel_weight = blk.channel_weight
					                   * vfloat4(alpha_scale, alpha_scale, alpha_scale, 1.0f);
				}
			}
			// Apply alpha scale RDO - substitute constant color block
			else
			{
				blk.origin_texel = vfloat4::zero();
				blk.data_min = vfloat4::zero();
				blk.data_mean = vfloat4::zero();
				blk.data_max = vfloat4::zero();
				blk.is_grayscale_block = true;
			}

			size_t offset = ((z * blocks_y + y) * blocks_x + x) * 16;
			uint8_t *bp = buffer + offset;
			uint8_t *restricted_bp = nullptr;

			if (ctx.lz_rdo_restricted_blocks)
			{
				restricted_bp = ctx.lz_rdo_restricted_blocks + offset;
			}

			compress_block(ctx, blk, bp, restricted_bp, temp_buffers);
		}

		ctxo.manage_compress.complete_task_assignment(count);
	}
}

/**
 * @brief Compute regional averages in an image.
 *
 * This function can be called by multiple threads, but only after a single
 * thread calls the setup function @c init_compute_averages().
 *
 * Results are written back into @c ctx.context.input_alpha_averages.
 *
 * @param[in,out] ctx   The context.
 * @param         ag    The regional averaging arguments created during setup.
 */
static void compute_averages(
	astcenc_context& ctx,
	const avg_args &ag
) {
	pixel_region_args arg = ag.arg;
	arg.work_memory = new vfloat4[ag.work_memory_size];

	size_t size_x = ag.img_size_x;
	size_t size_y = ag.img_size_y;
	size_t size_z = ag.img_size_z;

	size_t step_xy = ag.blk_size_xy;
	size_t step_z = ag.blk_size_z;

	size_t tasks_y = (size_y + step_xy - 1) / step_xy;

	// Each thread claims tasks until none remain
	while (true)
	{
		size_t count;
		size_t base = ctx.manage_avg.get_task_assignment(16, count);
		if (!count)
		{
			break;
		}

		for (size_t i = base; i < base + count; i++)
		{
			size_t z_task = i / tasks_y;
			size_t y_task = i - (z_task * tasks_y);

			size_t z = z_task * step_z;
			size_t y = y_task * step_xy;

			arg.size_z = astc::min(step_z, size_z - z);
			arg.offset_z = z;

			arg.size_y = astc::min(step_xy, size_y - y);
			arg.offset_y = y;

			for (size_t x = 0; x < size_x; x += step_xy)
			{
				arg.size_x = astc::min(step_xy, size_x - x);
				arg.offset_x = x;
				compute_pixel_region_variance(ctx.context, arg);
			}
		}

		ctx.manage_avg.complete_task_assignment(count);
	}

	delete[] arg.work_memory;
}

#endif

/* See header for documentation. */
astcenc_error astcenc_compress_image(
	astcenc_context* ctxo,
	astcenc_image* imagep,
	const astcenc_swizzle* swizzle,
	uint8_t* data_out,
	size_t data_len,
	size_t thread_index
) {
#if defined(ASTCENC_DECOMPRESS_ONLY)
	(void)ctxo;
	(void)imagep;
	(void)swizzle;
	(void)data_out;
	(void)data_len;
	(void)thread_index;
	return ASTCENC_ERR_BAD_CONTEXT;
#else
	astcenc_contexti* ctx = &ctxo->context;
	astcenc_error status;

	// Normalize a local descriptor so codec threads do not write to shared caller data
	astcenc_image image = *imagep;

	if (ctx->config.is_decompress_only())
	{
		return ASTCENC_ERR_BAD_CONTEXT;
	}

	status = validate_compression_swizzle(*swizzle);
	if (status != ASTCENC_SUCCESS)
	{
		return status;
	}

	if (thread_index >= ctx->thread_count)
	{
		return ASTCENC_ERR_BAD_PARAM;
	}

	bool enable_lz_rdo = ctx->config.uses_lz_rdo() && (ctx->config.lz_rdo_lambda > 0.0f);

	// When LZ-RDO is enabled, rescale progress reporting so the initial encode occupies 33%
	float compression_pct = 100.0f;
	if (enable_lz_rdo)
	{
		compression_pct = 33.0f;
	}

	size_t dim_x = image.dim_x;
	size_t dim_y = image.dim_y;
	size_t dim_z = image.dim_z;

	size_t texel_count = validate_image(image, ctx->config.block_z);

	// Image storage must fit in a size_t and pass other validation
	if (texel_count == 0)
	{
		return ASTCENC_ERR_BAD_PARAM;
	}

	size_t block_x = ctx->config.block_x;
	size_t block_y = ctx->config.block_y;
	size_t block_z = ctx->config.block_z;

	size_t blocks_x = astc::get_block_count_safe(dim_x, block_x);
	size_t blocks_y = astc::get_block_count_safe(dim_y, block_y);
	size_t blocks_z = astc::get_block_count_safe(dim_z, block_z);

	size_t block_count = get_blocks_count(blocks_x, blocks_y, blocks_z);
	// Cumulative block sizes would overflow a size_t
	if (block_count == 0)
	{
		return ASTCENC_ERR_BAD_PARAM;
	}

	// Check output capacity; get_blocks_count() already ruled out byte-count overflow
	size_t size_needed = block_count * 16;
	if (data_len < size_needed)
	{
		return ASTCENC_ERR_OUT_OF_MEM;
	}

	// If context thread count is one then implicitly reset
	if (ctx->thread_count == 1)
	{
		astcenc_compress_reset(ctxo);
	}

	if (ctx->config.a_scale_radius != 0)
	{
		// Initialize shared preprocessing buffers once, in the first thread
		auto init_avg = [ctx, &image, swizzle, texel_count]() {
			// Perform memory allocations for the destination buffers
			ctx->input_alpha_averages = new float[texel_count];

			return init_compute_averages(
				image, ctx->config.a_scale_radius, *swizzle,
				ctx->avg_preprocess_args);
		};

		// Only the first thread runs initialization
		ctxo->manage_avg.init(init_avg);

		// Distribute preprocessing tasks across all threads
		compute_averages(*ctxo, ctx->avg_preprocess_args);
	}

	// Wait for compute_averages to complete before compressing
	ctxo->manage_avg.wait();

	if (enable_lz_rdo)
	{
		// LZ-RDO setup needs to go before main compress_image
		// because LZ-RDO init is what allocates "lz_rdo_restricted_blocks"
		// which compress_image needs.

		// All threads will enter this function and dynamically grab work
		lz_rdo_setup(*ctxo, image, *swizzle);
	}

	compress_image(*ctxo, thread_index, image, *swizzle, compression_pct, data_out);

	// Wait for compress to complete before freeing memory
	ctxo->manage_compress.wait();

	auto term_compress = [ctx]() {
		delete[] ctx->input_alpha_averages;
		ctx->input_alpha_averages = nullptr;
	};

	// Only the first thread performs cleanup
	ctxo->manage_compress.term(term_compress);

	if (enable_lz_rdo)
	{
		// This is already implied by having waited for manage_compress
		// earlier, but be explict: LZ-RDO optimization passes depend
		// on setup pass having completed (but baseline compression
		// does not).
		ctxo->manage_lz_rdo_setup.wait();

		// Skip optimization after setup failure; all workers must observe the same error
		status = ctxo->manage_lz_rdo_setup.get_status();
		if (status == ASTCENC_SUCCESS)
		{
			// All threads dynamically grab work and wait for optimization to finish
			lz_rdo_optimize(*ctxo, thread_index, image, *swizzle, compression_pct, data_out);
		}

		// Release shared buffers once after all setup and optimization tasks have finished
		auto term_optimize = [ctx]()
		{
			delete[] ctx->lz_rdo_restricted_blocks;
			ctx->lz_rdo_restricted_blocks = nullptr;

			delete[] ctx->lz_rdo_per_texel_weights;
			ctx->lz_rdo_per_texel_weights = nullptr;
		};

		ctxo->manage_lz_rdo_optimize.term(term_optimize);
	}

	return status;
#endif
}

/* See header for documentation. */
astcenc_error astcenc_compress_reset(
	astcenc_context* ctxo
) {
#if defined(ASTCENC_DECOMPRESS_ONLY)
	(void)ctxo;
	return ASTCENC_ERR_BAD_CONTEXT;
#else
	astcenc_contexti* ctx = &ctxo->context;
	if (ctx->config.is_decompress_only())
	{
		return ASTCENC_ERR_BAD_CONTEXT;
	}

	ctxo->manage_avg.reset();
	ctxo->manage_compress.reset();
	ctxo->manage_lz_rdo_setup.reset();
	ctxo->manage_lz_rdo_optimize.reset();
	return ASTCENC_SUCCESS;
#endif
}

/* See header for documentation. */
astcenc_error astcenc_compress_cancel(
	astcenc_context* ctxo
) {
#if defined(ASTCENC_DECOMPRESS_ONLY)
	(void)ctxo;
	return ASTCENC_ERR_BAD_CONTEXT;
#else
	astcenc_contexti* ctx = &ctxo->context;
	if (ctx->config.is_decompress_only())
	{
		return ASTCENC_ERR_BAD_CONTEXT;
	}

	// Cancel dependent stages first so workers cannot consume incomplete input from an earlier stage
	ctxo->manage_lz_rdo_optimize.cancel();
	ctxo->manage_compress.cancel();
	ctxo->manage_lz_rdo_setup.cancel();
	ctxo->manage_avg.cancel();
	return ASTCENC_SUCCESS;
#endif
}

/* See header for documentation. */
astcenc_error astcenc_decompress_image(
	astcenc_context* ctxo,
	const uint8_t* data,
	size_t data_len,
	astcenc_image* image_outp,
	const astcenc_swizzle* swizzle,
	size_t thread_index
) {
	astcenc_error status;

	// Normalize a local descriptor so codec threads do not write to shared caller data
	astcenc_image image_out = *image_outp;
	astcenc_contexti* ctx = &ctxo->context;

	// Today this doesn't matter (working set on stack) but might in future ...
	if (thread_index >= ctx->thread_count)
	{
		return ASTCENC_ERR_BAD_PARAM;
	}

	status = validate_decompression_swizzle(*swizzle);
	if (status != ASTCENC_SUCCESS)
	{
		return status;
	}

	size_t dim_x = image_out.dim_x;
	size_t dim_y = image_out.dim_y;
	size_t dim_z = image_out.dim_z;

	size_t texel_count = validate_image(image_out, ctx->config.block_z);

	// Image storage must fit in a size_t and pass other validation
	if (texel_count == 0)
	{
		return ASTCENC_ERR_BAD_PARAM;
	}

	size_t block_x = ctx->config.block_x;
	size_t block_y = ctx->config.block_y;
	size_t block_z = ctx->config.block_z;

	size_t blocks_x = astc::get_block_count_safe(dim_x, block_x);
	size_t blocks_y = astc::get_block_count_safe(dim_y, block_y);
	size_t blocks_z = astc::get_block_count_safe(dim_z, block_z);

	size_t block_count = get_blocks_count(blocks_x, blocks_y, blocks_z);
	// Cumulative block sizes would overflow a size_t
	if (block_count == 0)
	{
		return ASTCENC_ERR_BAD_PARAM;
	}

	// Check input capacity; get_blocks_count() already ruled out byte-count overflow
	size_t size_needed = block_count * 16;
	if (data_len < size_needed)
	{
		return ASTCENC_ERR_OUT_OF_MEM;
	}

	size_t row_blocks = blocks_x;
	size_t plane_blocks = blocks_x * blocks_y;

	image_block blk {};
	blk.texel_count = static_cast<uint8_t>(block_x * block_y * block_z);

	// Decode mode inferred from the output data type
	blk.decode_unorm8 = image_out.data_type == ASTCENC_TYPE_U8;

	// If context thread count is one then implicitly reset
	if (ctx->thread_count == 1)
	{
		astcenc_decompress_reset(ctxo);
	}

	// Only the first thread runs initialization
	ctxo->manage_decompress.init(block_count, nullptr);
	status = ASTCENC_SUCCESS;

	// Each thread claims tasks until none remain
	while (true)
	{
		size_t count;
		size_t base = ctxo->manage_decompress.get_task_assignment(128, count);
		if (!count)
		{
			break;
		}

		for (size_t i = base; i < base + count; i++)
		{
			// Decode i into x, y, z block indices
			size_t z = i / plane_blocks;
			size_t rem = i - (z * plane_blocks);
			size_t y = rem / row_blocks;
			size_t x = rem - (y * row_blocks);

			size_t offset = (((z * blocks_y + y) * blocks_x) + x) * 16;
			const uint8_t* bp = data + offset;

			symbolic_compressed_block scb;

			physical_to_symbolic(*ctx->bsd, bp, scb);

			bool is_valid = decompress_symbolic_block(ctx->config.profile, *ctx->bsd,
			                                          scb, blk);
			if (!is_valid)
			{
				status = ASTCENC_ERR_BAD_BLOCK;
			}

			store_image_block(image_out, blk, *ctx->bsd,
			                  x * block_x, y * block_y, z * block_z,
			                  *swizzle);
		}

		ctxo->manage_decompress.complete_task_assignment(count);
	}

	return status;
}

/* See header for documentation. */
astcenc_error astcenc_decompress_reset(
	astcenc_context* ctxo
) {
	ctxo->manage_decompress.reset();
	return ASTCENC_SUCCESS;
}

#if !defined(ASTCENC_DECOMPRESS_ONLY)
/**
 * @brief Populate encoding metadata for a block in the configured profile.
 *
 * @param      config   The codec configuration.
 * @param      bsd      The block size descriptor.
 * @param      scb      The decoded block.
 * @param[out] info     The zero-initialized block metadata to populate.
 *
 * @return @c true if the encoding can be described using the current config, @c false otherwise.
 */
static bool get_block_encoding_info(
	const astcenc_config& config,
	const block_size_descriptor& bsd,
	const symbolic_compressed_block& scb,
	astcenc_block_info& info
) {
	if (scb.block_type == SYM_BTYPE_ERROR)
	{
		return false;
	}

	if ((scb.block_type == SYM_BTYPE_CONST_F16) ||
	    (scb.block_type == SYM_BTYPE_CONST_U16))
	{
		if ((scb.block_type == SYM_BTYPE_CONST_F16) && config.is_ldr())
		{
			return false;
		}

		info.is_constant_block = true;
		return true;
	}

	unsigned int partition_count = scb.partition_count;
	const auto& pi = bsd.get_partition_info(partition_count, scb.partition_index);

	const block_mode& bm = bsd.get_block_mode(scb.block_mode);
	const decimation_info& di = bsd.get_decimation_info(bm.decimation_mode);

	info.weight_x = di.weight_x;
	info.weight_y = di.weight_y;
	info.weight_z = di.weight_z;

	info.is_dual_plane_block = bm.is_dual_plane != 0;

	info.partition_count = scb.partition_count;
	info.partition_index = scb.partition_index;
	info.dual_plane_component = scb.plane2_component;

	info.color_level_count = get_quant_level(scb.get_color_quant_mode());
	info.weight_level_count = get_quant_level(bm.get_weight_quant_mode());

	// Unpack color endpoints for each active partition
	for (size_t i = 0; i < scb.partition_count; i++)
	{
		bool rgb_hdr;
		bool a_hdr;
		vint4 endpnt[2];

		bool is_partition_valid = unpack_color_endpoints(config.profile,
		                                                 scb.color_formats[i],
		                                                 scb.color_values[i],
		                                                 &rgb_hdr, &a_hdr,
		                                                 endpnt[0], endpnt[1]);

		info.color_endpoint_modes[i] = scb.color_formats[i];

		// Endpoint decoding fails only for HDR endpoints in an LDR profile, so replace
		// only this partition's endpoints with the LDR error color
		if (!is_partition_valid)
		{
			info.is_error_block = true;
			vfloat4 color(1.0f, 0.0f, 1.0f, 1.0f);
			store(color, info.color_endpoints[i][0]);
			store(color, info.color_endpoints[i][1]);
			continue;
		}

		// Store the decoded endpoint type
		info.is_hdr_block = info.is_hdr_block || rgb_hdr || a_hdr;

		// Store the unpacked and decoded color endpoint
		vmask4 hdr_mask(rgb_hdr, rgb_hdr, rgb_hdr, a_hdr);
		for (size_t j = 0; j < 2; j++)
		{
			vint4 color_lns = lns_to_sf16(endpnt[j]);
			vint4 color_unorm = unorm16_to_sf16(endpnt[j]);
			vint4 datai = select(color_unorm, color_lns, hdr_mask);
			store(float16_to_float(datai), info.color_endpoints[i][j]);
		}
	}

	// Unpack weights for each texel
	int weight_plane1[BLOCK_MAX_TEXELS];
	int weight_plane2[BLOCK_MAX_TEXELS];

	unpack_weights(bsd, scb, di, bm.is_dual_plane, weight_plane1, weight_plane2);
	for (size_t i = 0; i < bsd.texel_count; i++)
	{
		info.weight_values_plane1[i] = static_cast<float>(weight_plane1[i]) * (1.0f / WEIGHTS_TEXEL_SUM);
		if (info.is_dual_plane_block)
		{
			info.weight_values_plane2[i] = static_cast<float>(weight_plane2[i]) * (1.0f / WEIGHTS_TEXEL_SUM);
		}
	}

	// Unpack partition assignments for each texel
	for (size_t i = 0; i < bsd.texel_count; i++)
	{
		info.partition_assignment[i] = pi.partition_of_texel[i];
	}

	return true;
}
#endif

/* See header for documentation. */
astcenc_error astcenc_get_block_info(
	astcenc_context* ctxo,
	const uint8_t data[16],
	astcenc_block_info* info
) {
#if defined(ASTCENC_DECOMPRESS_ONLY)
	(void)ctxo;
	(void)data;
	(void)info;
	return ASTCENC_ERR_BAD_CONTEXT;
#else
	const astcenc_contexti& ctx = ctxo->context;
	const block_size_descriptor& bsd = *ctx.bsd;
	const astcenc_config& config = ctx.config;

	symbolic_compressed_block scb;
	physical_to_symbolic(bsd, data, scb);

	std::memset(info, 0, sizeof(*info));

	bool is_encodable = get_block_encoding_info(config, bsd, scb, *info);
	if (!is_encodable)
	{
		// Represent invalid encodings as a constant error color
		info->is_error_block = true;
		info->is_constant_block = true;
		info->is_hdr_block = config.is_hdr();

		vfloat4 color(1.0f, 0.0f, 1.0f, 1.0f);
		if (info->is_hdr_block)
		{
			color = vfloat4(error_color_nan());
		}

		store(color, info->color_endpoints[0][0]);
		store(color, info->color_endpoints[0][1]);
	}

	info->profile = config.profile;
	info->block_x = config.block_x;
	info->block_y = config.block_y;
	info->block_z = config.block_z;
	info->texel_count = bsd.texel_count;

	if (info->is_error_block)
	{
		return ASTCENC_ERR_BAD_BLOCK;
	}

	return ASTCENC_SUCCESS;
#endif
}

/* See header for documentation. */
const char* astcenc_get_error_string(
	astcenc_error status
) {
	// Values from an external user, so not guaranteed to be bounded to the enum values
	switch (static_cast<int>(status))
	{
	case ASTCENC_SUCCESS:
		return "ASTCENC_SUCCESS";
	case ASTCENC_ERR_OUT_OF_MEM:
		return "ASTCENC_ERR_OUT_OF_MEM";
	case ASTCENC_ERR_BAD_CPU_FLOAT:
		return "ASTCENC_ERR_BAD_CPU_FLOAT";
	case ASTCENC_ERR_BAD_PARAM:
		return "ASTCENC_ERR_BAD_PARAM";
	case ASTCENC_ERR_BAD_BLOCK_SIZE:
		return "ASTCENC_ERR_BAD_BLOCK_SIZE";
	case ASTCENC_ERR_BAD_PROFILE:
		return "ASTCENC_ERR_BAD_PROFILE";
	case ASTCENC_ERR_BAD_QUALITY:
		return "ASTCENC_ERR_BAD_QUALITY";
	case ASTCENC_ERR_BAD_FLAGS:
		return "ASTCENC_ERR_BAD_FLAGS";
	case ASTCENC_ERR_BAD_SWIZZLE:
		return "ASTCENC_ERR_BAD_SWIZZLE";
	case ASTCENC_ERR_BAD_CONTEXT:
		return "ASTCENC_ERR_BAD_CONTEXT";
	case ASTCENC_ERR_NOT_IMPLEMENTED:
		return "ASTCENC_ERR_NOT_IMPLEMENTED";
	case ASTCENC_ERR_BAD_DECODE_MODE:
		return "ASTCENC_ERR_BAD_DECODE_MODE";
	case ASTCENC_ERR_BAD_BLOCK:
		return "ASTCENC_ERR_BAD_BLOCK";
	default:
		return nullptr;
	}
}

