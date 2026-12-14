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
 * @brief Functions to generate block size descriptor and decimation tables.
 */

#include "astcenc_internal.h"
#include "astcenc_vecmathlib.h"

/* See header for documentation. */
void* block_size_descriptor::operator new(size_t size) noexcept
{
	return aligned_malloc<block_size_descriptor>(size, ASTCENC_VECALIGN);
}

/* See header for documentation. */
void block_size_descriptor::operator delete(void* ptr) noexcept
{
	aligned_free(static_cast<block_size_descriptor*>(ptr), ASTCENC_VECALIGN);
}

/**
 * @brief Decode the properties of an encoded 2D block mode.
 *
 * @param      block_mode      The encoded block mode.
 * @param[out] weights_x       The number of weights in the X dimension.
 * @param[out] weights_y       The number of weights in the Y dimension.
 * @param[out] is_dual_plane   @c true if this block mode has two weight planes.
 * @param[out] quant_mode      The quantization level for the weights.
 * @param[out] weight_bits     The storage bit count for the weights.
 *
 * @return @c true if the mode is valid, @c false otherwise.
 */
static bool decode_block_mode_2d(
	unsigned int block_mode,
	unsigned int& weights_x,
	unsigned int& weights_y,
	bool& is_dual_plane,
	unsigned int& quant_mode,
	unsigned int& weight_bits
) {
	unsigned int base_quant_mode = (block_mode >> 4) & 1;
	unsigned int H = (block_mode >> 9) & 1;
	unsigned int D = (block_mode >> 10) & 1;
	unsigned int A = (block_mode >> 5) & 0x3;

	weights_x = 0;
	weights_y = 0;

	if ((block_mode & 3) != 0)
	{
		base_quant_mode |= (block_mode & 3) << 1;
		unsigned int B = (block_mode >> 7) & 3;
		switch ((block_mode >> 2) & 3)
		{
		case 0:
			weights_x = B + 4;
			weights_y = A + 2;
			break;
		case 1:
			weights_x = B + 8;
			weights_y = A + 2;
			break;
		case 2:
			weights_x = A + 2;
			weights_y = B + 8;
			break;
		case 3:
			B &= 1;
			if (block_mode & 0x100)
			{
				weights_x = B + 2;
				weights_y = A + 2;
			}
			else
			{
				weights_x = A + 2;
				weights_y = B + 6;
			}
			break;
		}
	}
	else
	{
		base_quant_mode |= ((block_mode >> 2) & 3) << 1;
		if (((block_mode >> 2) & 3) == 0)
		{
			return false;
		}

		unsigned int B = (block_mode >> 9) & 3;
		switch ((block_mode >> 7) & 3)
		{
		case 0:
			weights_x = 12;
			weights_y = A + 2;
			break;
		case 1:
			weights_x = A + 2;
			weights_y = 12;
			break;
		case 2:
			weights_x = A + 6;
			weights_y = B + 6;
			D = 0;
			H = 0;
			break;
		case 3:
			switch ((block_mode >> 5) & 3)
			{
			case 0:
				weights_x = 6;
				weights_y = 10;
				break;
			case 1:
				weights_x = 10;
				weights_y = 6;
				break;
			case 2:
			case 3:
				return false;
			}
			break;
		}
	}

	unsigned int weight_count = weights_x * weights_y * (D + 1);
	quant_mode = (base_quant_mode - 2) + 6 * H;
	is_dual_plane = D != 0;

	weight_bits = get_ise_sequence_bitcount(weight_count, static_cast<quant_method>(quant_mode));
	return (weight_count <= BLOCK_MAX_WEIGHTS &&
	        weight_bits >= BLOCK_MIN_WEIGHT_BITS &&
	        weight_bits <= BLOCK_MAX_WEIGHT_BITS);
}

/**
 * @brief Decode the properties of an encoded 3D block mode.
 *
 * @param      block_mode      The encoded block mode.
 * @param[out] weights_x       The number of weights in the X dimension.
 * @param[out] weights_y       The number of weights in the Y dimension.
 * @param[out] weights_z       The number of weights in the Z dimension.
 * @param[out] is_dual_plane   @c true if this block mode has two weight planes.
 * @param[out] quant_mode      The quantization level for the weights.
 * @param[out] weight_bits     The storage bit count for the weights.
 *
 * @return @c true if the mode is valid, @c false otherwise.
 */
static bool decode_block_mode_3d(
	unsigned int block_mode,
	unsigned int& weights_x,
	unsigned int& weights_y,
	unsigned int& weights_z,
	bool& is_dual_plane,
	unsigned int& quant_mode,
	unsigned int& weight_bits
) {
	unsigned int base_quant_mode = (block_mode >> 4) & 1;
	unsigned int H = (block_mode >> 9) & 1;
	unsigned int D = (block_mode >> 10) & 1;
	unsigned int A = (block_mode >> 5) & 0x3;

	weights_x = 0;
	weights_y = 0;
	weights_z = 0;

	if ((block_mode & 3) != 0)
	{
		base_quant_mode |= (block_mode & 3) << 1;
		unsigned int B = (block_mode >> 7) & 3;
		unsigned int C = (block_mode >> 2) & 0x3;
		weights_x = A + 2;
		weights_y = B + 2;
		weights_z = C + 2;
	}
	else
	{
		base_quant_mode |= ((block_mode >> 2) & 3) << 1;
		if (((block_mode >> 2) & 3) == 0)
		{
			return false;
		}

		int B = (block_mode >> 9) & 3;
		if (((block_mode >> 7) & 3) != 3)
		{
			D = 0;
			H = 0;
		}
		switch ((block_mode >> 7) & 3)
		{
		case 0:
			weights_x = 6;
			weights_y = B + 2;
			weights_z = A + 2;
			break;
		case 1:
			weights_x = A + 2;
			weights_y = 6;
			weights_z = B + 2;
			break;
		case 2:
			weights_x = A + 2;
			weights_y = B + 2;
			weights_z = 6;
			break;
		case 3:
			weights_x = 2;
			weights_y = 2;
			weights_z = 2;
			switch ((block_mode >> 5) & 3)
			{
			case 0:
				weights_x = 6;
				break;
			case 1:
				weights_y = 6;
				break;
			case 2:
				weights_z = 6;
				break;
			case 3:
				return false;
			}
			break;
		}
	}

	unsigned int weight_count = weights_x * weights_y * weights_z * (D + 1);
	quant_mode = (base_quant_mode - 2) + 6 * H;
	is_dual_plane = D != 0;

	weight_bits = get_ise_sequence_bitcount(weight_count, static_cast<quant_method>(quant_mode));
	return (weight_count <= BLOCK_MAX_WEIGHTS &&
	        weight_bits >= BLOCK_MIN_WEIGHT_BITS &&
	        weight_bits <= BLOCK_MAX_WEIGHT_BITS);
}

/**
 * @brief Workspace used while setting up decimation infos.
 */
struct decimation_workspace
{
	/**
	 * @brief The list of texels that use a specific weight index.
	 * Stored transposed to improve vectorization.
	 */
	uint8_t weight_texels_tr[BLOCK_MAX_TEXELS][BLOCK_MAX_WEIGHTS];

	/**
	 * @brief The bilinear contribution to the N texels that use each weight.
	 * Integer values are between 0 and 16, stored transposed to improve vectorization.
	 */
	uint8_t weights_texel_contribs_tr[BLOCK_MAX_TEXELS][BLOCK_MAX_WEIGHTS];
};

/**
 * @brief Create a 2D decimation entry for a block-size and weight-decimation pair.
 *
 * @param      texels_x    The number of texels in the X dimension.
 * @param      texels_y    The number of texels in the Y dimension.
 * @param      weights_x   The number of weights in the X dimension.
 * @param      weights_y   The number of weights in the Y dimension.
 * @param[out] di          The decimation info structure to populate.
 * @param[out] ws          The decimation workspace to use.
 */
static void init_decimation_info_2d(
	unsigned int texels_x,
	unsigned int texels_y,
	unsigned int weights_x,
	unsigned int weights_y,
	decimation_info& di,
	[[maybe_unused]] decimation_workspace& ws
) {
	unsigned int texels_per_block = texels_x * texels_y;
	unsigned int weights_per_block = weights_x * weights_y;

#if !defined(ASTCENC_DECOMPRESS_ONLY)
	uint8_t max_texel_count_of_weight = 0;
#endif

	promise(weights_per_block > 0);
	promise(texels_per_block > 0);
	promise(texels_x > 0);
	promise(texels_y > 0);

#if !defined(ASTCENC_DECOMPRESS_ONLY)
	ASTCENC_ALIGNAS uint8_t weight_texel_count[BLOCK_MAX_WEIGHTS] {};

	// Zero all lanes, including padding used by SIMD loads
	for (unsigned int i = 0; i < BLOCK_MAX_WEIGHTS; i++)
	{
		di.weight_contrib_sums[i] = 0.0f;
		di.weight_contrib_squared_sums[i] = 0.0f;
	}

	for (unsigned int i = 0; i < weights_per_block; i++)
	{
		weight_texel_count[i] = 0;
	}
#endif

	uint8_t max_texel_weight_count = 0;

	for (unsigned int y = 0; y < texels_y; y++)
	{
		for (unsigned int x = 0; x < texels_x; x++)
		{
			unsigned int texel = y * texels_x + x;

			unsigned int x_weight = (((1024 + texels_x / 2) / (texels_x - 1)) * x * (weights_x - 1) + 32) >> 6;
			unsigned int y_weight = (((1024 + texels_y / 2) / (texels_y - 1)) * y * (weights_y - 1) + 32) >> 6;

			unsigned int x_weight_frac = x_weight & 0xF;
			unsigned int y_weight_frac = y_weight & 0xF;
			unsigned int x_weight_int = x_weight >> 4;
			unsigned int y_weight_int = y_weight >> 4;

			unsigned int qweight[4];
			qweight[0] = x_weight_int + y_weight_int * weights_x;
			qweight[1] = qweight[0] + 1;
			qweight[2] = qweight[0] + weights_x;
			qweight[3] = qweight[2] + 1;

			// Truncated-precision bilinear interpolation
			unsigned int prod = x_weight_frac * y_weight_frac;

			unsigned int weight[4];
			weight[3] = (prod + 8) >> 4;
			weight[1] = x_weight_frac - weight[3];
			weight[2] = y_weight_frac - weight[3];
			weight[0] = 16 - x_weight_frac - y_weight_frac + weight[3];

			uint8_t texel_weight_count = 0;
			for (unsigned int i = 0; i < 4; i++)
			{
				if (weight[i] != 0)
				{
					uint8_t weight_index = static_cast<uint8_t>(qweight[i]);
					uint8_t contribution = static_cast<uint8_t>(weight[i]);
					unsigned int tap_index = texel_weight_count++;
					di.texel_weights[texel * 4 + tap_index] = weight_index;
					di.texel_weight_contribs_int[texel * 4 + tap_index] = contribution;
#if !defined(ASTCENC_DECOMPRESS_ONLY)
					unsigned int weight_texel_index = weight_texel_count[weight_index]++;
					ws.weight_texels_tr[weight_texel_index][weight_index] = static_cast<uint8_t>(texel);
					ws.weights_texel_contribs_tr[weight_texel_index][weight_index] = contribution;
					di.weight_contrib_sums[weight_index] += static_cast<float>(contribution);
					di.weight_contrib_squared_sums[weight_index] += static_cast<float>(contribution * contribution);
					max_texel_count_of_weight = astc::max(max_texel_count_of_weight, weight_texel_count[weight_index]);
#endif
				}
			}
			max_texel_weight_count = astc::max(max_texel_weight_count, texel_weight_count);

			// Zero-initialize entries needed by SIMD loads
			for (unsigned int j = texel_weight_count; j < 4; j++)
			{
				di.texel_weight_contribs_int[texel * 4 + j] = 0;
				di.texel_weights[texel * 4 + j] = 0;
			}
		}
	}

	di.max_texel_weight_count = max_texel_weight_count;

#if !defined(ASTCENC_DECOMPRESS_ONLY)
	unsigned int total_contributions = max_texel_count_of_weight * weights_per_block;
	assert(total_contributions + ASTCENC_SIMD_WIDTH - 1 <= BLOCK_MAX_TEXEL_CONTRIBUTIONS);

	for (unsigned int i = 0; i < weights_per_block; i++)
	{
		unsigned int texel_count_wt = weight_texel_count[i];

		// Pad for full texel count, repeating the last active texel
		uint8_t last_texel = ws.weight_texels_tr[texel_count_wt - 1][i];
		for (unsigned int j = 0; j < max_texel_count_of_weight; j++)
		{
			unsigned int k = j * weights_per_block + i;

			if (j < texel_count_wt)
			{
				di.weight_texels_tr[k] = ws.weight_texels_tr[j][i];
				di.weights_texel_contribs_tr[k] = ws.weights_texel_contribs_tr[j][i];
			}
			else
			{
				di.weight_texels_tr[k] = last_texel;
				di.weights_texel_contribs_tr[k] = 0;
			}
		}
	}

	// Add extra padding after final contribution, repeating the final texel for coherent
	// gathers
	for (unsigned int j = total_contributions; j < total_contributions + ASTCENC_SIMD_WIDTH - 1; j++)
	{
		di.weight_texels_tr[j] = di.weight_texels_tr[total_contributions - 1];
		di.weights_texel_contribs_tr[j] = 0;
	}

	for (unsigned int i = 0; i < weights_per_block; i += ASTCENC_SIMD_WIDTH)
	{
		vint vweight_texel_count(weight_texel_count + i);
		unsigned int max_texel_count = hmax_s(vweight_texel_count);
		di.max_weight_texel_count_simd[i / ASTCENC_SIMD_WIDTH] = static_cast<uint8_t>(max_texel_count);
	}
#endif

	// Pad for full SIMD loads; Clang does not infer the maximum padding from the rounded end index
	// The explicit bound avoids vectorizing this short loop with costly runtime alias checks
	size_t texels_per_block_simd = round_up_to_simd_multiple_vla(texels_per_block);
	promise((texels_per_block_simd - texels_per_block) < ASTCENC_SIMD_WIDTH);
	for (size_t i = texels_per_block; i < texels_per_block_simd; i++)
	{
		for (size_t j = 0; j < 4; j++)
		{
			di.texel_weights[i * 4 + j] = 0;
			di.texel_weight_contribs_int[i * 4 + j] = 0;
		}
	}

	di.texel_count = static_cast<uint8_t>(texels_per_block);
	di.weight_count = static_cast<uint8_t>(weights_per_block);
	di.weight_x = static_cast<uint8_t>(weights_x);
	di.weight_y = static_cast<uint8_t>(weights_y);
	di.weight_z = 1;
}

/**
 * @brief Create a 3D decimation entry for a block-size and weight-decimation pair.
 *
 * @param      texels_x    The number of texels in the X dimension.
 * @param      texels_y    The number of texels in the Y dimension.
 * @param      texels_z    The number of texels in the Z dimension.
 * @param      weights_x   The number of weights in the X dimension.
 * @param      weights_y   The number of weights in the Y dimension.
 * @param      weights_z   The number of weights in the Z dimension.
 * @param[out] di          The decimation info structure to populate.
 * @param[out] ws          The decimation workspace to use.
 */
static void init_decimation_info_3d(
	unsigned int texels_x,
	unsigned int texels_y,
	unsigned int texels_z,
	unsigned int weights_x,
	unsigned int weights_y,
	unsigned int weights_z,
	decimation_info& di,
	[[maybe_unused]] decimation_workspace& ws
) {
	unsigned int texels_per_block = texels_x * texels_y * texels_z;
	unsigned int weights_per_block = weights_x * weights_y * weights_z;

#if !defined(ASTCENC_DECOMPRESS_ONLY)
	uint8_t max_texel_count_of_weight = 0;
#endif

	promise(weights_per_block > 0);
	promise(texels_per_block > 0);

#if !defined(ASTCENC_DECOMPRESS_ONLY)
	ASTCENC_ALIGNAS uint8_t weight_texel_count[BLOCK_MAX_WEIGHTS] {};

	// Zero all lanes, including padding used by SIMD loads
	for (unsigned int i = 0; i < BLOCK_MAX_WEIGHTS; i++)
	{
		di.weight_contrib_sums[i] = 0.0f;
		di.weight_contrib_squared_sums[i] = 0.0f;
	}

	for (unsigned int i = 0; i < weights_per_block; i++)
	{
		weight_texel_count[i] = 0;
	}
#endif

	uint8_t max_texel_weight_count = 0;

	for (unsigned int z = 0; z < texels_z; z++)
	{
		for (unsigned int y = 0; y < texels_y; y++)
		{
			for (unsigned int x = 0; x < texels_x; x++)
			{
				int texel = (z * texels_y + y) * texels_x + x;

				int x_weight = (((1024 + texels_x / 2) / (texels_x - 1)) * x * (weights_x - 1) + 32) >> 6;
				int y_weight = (((1024 + texels_y / 2) / (texels_y - 1)) * y * (weights_y - 1) + 32) >> 6;
				int z_weight = (((1024 + texels_z / 2) / (texels_z - 1)) * z * (weights_z - 1) + 32) >> 6;

				int x_weight_frac = x_weight & 0xF;
				int y_weight_frac = y_weight & 0xF;
				int z_weight_frac = z_weight & 0xF;
				int x_weight_int = x_weight >> 4;
				int y_weight_int = y_weight >> 4;
				int z_weight_int = z_weight >> 4;
				int qweight[4];
				int weight[4];
				qweight[0] = (z_weight_int * weights_y + y_weight_int) * weights_x + x_weight_int;
				qweight[3] = ((z_weight_int + 1) * weights_y + (y_weight_int + 1)) * weights_x + (x_weight_int + 1);

				// Simplex interpolation
				int fs = x_weight_frac;
				int ft = y_weight_frac;
				int fp = z_weight_frac;

				int cas = ((fs > ft) << 2) + ((ft > fp) << 1) + ((fs > fp));
				int N = weights_x;
				int NM = weights_x * weights_y;

				int s1, s2, w0, w1, w2, w3;
				switch (cas)
				{
				case 7:
					s1 = 1;
					s2 = N;
					w0 = 16 - fs;
					w1 = fs - ft;
					w2 = ft - fp;
					w3 = fp;
					break;
				case 3:
					s1 = N;
					s2 = 1;
					w0 = 16 - ft;
					w1 = ft - fs;
					w2 = fs - fp;
					w3 = fp;
					break;
				case 5:
					s1 = 1;
					s2 = NM;
					w0 = 16 - fs;
					w1 = fs - fp;
					w2 = fp - ft;
					w3 = ft;
					break;
				case 4:
					s1 = NM;
					s2 = 1;
					w0 = 16 - fp;
					w1 = fp - fs;
					w2 = fs - ft;
					w3 = ft;
					break;
				case 2:
					s1 = N;
					s2 = NM;
					w0 = 16 - ft;
					w1 = ft - fp;
					w2 = fp - fs;
					w3 = fs;
					break;
				case 0:
					s1 = NM;
					s2 = N;
					w0 = 16 - fp;
					w1 = fp - ft;
					w2 = ft - fs;
					w3 = fs;
					break;
				default:
					s1 = NM;
					s2 = N;
					w0 = 16 - fp;
					w1 = fp - ft;
					w2 = ft - fs;
					w3 = fs;
					break;
				}

				qweight[1] = qweight[0] + s1;
				qweight[2] = qweight[1] + s2;
				weight[0] = w0;
				weight[1] = w1;
				weight[2] = w2;
				weight[3] = w3;

				uint8_t texel_weight_count = 0;
				for (unsigned int i = 0; i < 4; i++)
				{
					if (weight[i] != 0)
					{
						uint8_t weight_index = static_cast<uint8_t>(qweight[i]);
						uint8_t contribution = static_cast<uint8_t>(weight[i]);
						unsigned int tap_index = texel_weight_count++;
						di.texel_weights[texel * 4 + tap_index] = weight_index;
						di.texel_weight_contribs_int[texel * 4 + tap_index] = contribution;
#if !defined(ASTCENC_DECOMPRESS_ONLY)
						unsigned int weight_texel_index = weight_texel_count[weight_index]++;
						ws.weight_texels_tr[weight_texel_index][weight_index] = static_cast<uint8_t>(texel);
						ws.weights_texel_contribs_tr[weight_texel_index][weight_index] = contribution;
						di.weight_contrib_sums[weight_index] += static_cast<float>(contribution);
						di.weight_contrib_squared_sums[weight_index] += static_cast<float>(contribution * contribution);
						max_texel_count_of_weight = astc::max(max_texel_count_of_weight, weight_texel_count[weight_index]);
#endif
					}
				}
				max_texel_weight_count = astc::max(max_texel_weight_count, texel_weight_count);

				// Zero-initialize entries needed by SIMD loads
				for (unsigned int j = texel_weight_count; j < 4; j++)
				{
					di.texel_weight_contribs_int[texel * 4 + j] = 0;
					di.texel_weights[texel * 4 + j] = 0;
				}
			}
		}
	}

	di.max_texel_weight_count = max_texel_weight_count;

#if !defined(ASTCENC_DECOMPRESS_ONLY)
	unsigned int total_contributions = max_texel_count_of_weight * weights_per_block;
	assert(total_contributions + ASTCENC_SIMD_WIDTH - 1 <= BLOCK_MAX_TEXEL_CONTRIBUTIONS);

	for (unsigned int i = 0; i < weights_per_block; i++)
	{
		unsigned int texel_count_wt = weight_texel_count[i];

		// Pad for full texel count, repeating the last active texel
		uint8_t last_texel = ws.weight_texels_tr[texel_count_wt - 1][i];
		for (unsigned int j = 0; j < max_texel_count_of_weight; j++)
		{
			unsigned int k = j * weights_per_block + i;

			if (j < texel_count_wt)
			{
				di.weight_texels_tr[k] = ws.weight_texels_tr[j][i];
				di.weights_texel_contribs_tr[k] = ws.weights_texel_contribs_tr[j][i];
			}
			else
			{
				di.weight_texels_tr[k] = last_texel;
				di.weights_texel_contribs_tr[k] = 0;
			}
		}
	}

	// Add extra padding after final contribution, repeating the final texel for coherent
	// gathers
	for (unsigned int j = total_contributions; j < total_contributions + ASTCENC_SIMD_WIDTH - 1; j++)
	{
		di.weight_texels_tr[j] = di.weight_texels_tr[total_contributions - 1];
		di.weights_texel_contribs_tr[j] = 0;
	}

	for (unsigned int i = 0; i < weights_per_block; i += ASTCENC_SIMD_WIDTH)
	{
		vint vweight_texel_count(weight_texel_count + i);
		unsigned int max_texel_count = hmax_s(vweight_texel_count);
		di.max_weight_texel_count_simd[i / ASTCENC_SIMD_WIDTH] = static_cast<uint8_t>(max_texel_count);
	}
#endif

	// Pad for full SIMD loads; Clang does not infer the maximum padding from the rounded end index
	// The explicit bound avoids vectorizing this short loop with costly runtime alias checks
	size_t texels_per_block_simd = round_up_to_simd_multiple_vla(texels_per_block);
	promise((texels_per_block_simd - texels_per_block) < ASTCENC_SIMD_WIDTH);
	for (size_t i = texels_per_block; i < texels_per_block_simd; i++)
	{
		for (size_t j = 0; j < 4; j++)
		{
			di.texel_weights[i * 4 + j] = 0;
			di.texel_weight_contribs_int[i * 4 + j] = 0;
		}
	}

	di.texel_count = static_cast<uint8_t>(texels_per_block);
	di.weight_count = static_cast<uint8_t>(weights_per_block);
	di.weight_x = static_cast<uint8_t>(weights_x);
	di.weight_y = static_cast<uint8_t>(weights_y);
	di.weight_z = static_cast<uint8_t>(weights_z);
}

#if !defined(ASTCENC_DECOMPRESS_ONLY)
/**
 * @brief Assign the texels to use for kmeans clustering.
 *
 * The max limit is @c BLOCK_MAX_KMEANS_TEXELS; above this a random selection is used.
 * The @c bsd.texel_count is an input and must be populated beforehand.
 *
 * @param[in,out] bsd   The block size descriptor to populate.
 */
static void assign_kmeans_texels(
	block_size_descriptor& bsd
) {
	// Use all texels for kmeans on a small block
	if (bsd.texel_count <= BLOCK_MAX_KMEANS_TEXELS)
	{
		for (uint8_t i = 0; i < bsd.texel_count; i++)
		{
			bsd.kmeans_texels[i] = i;
		}

		return;
	}

	// Select a random subset of BLOCK_MAX_KMEANS_TEXELS for kmeans on a large block
	uint64_t rng_state[2];
	astc::rand_init(rng_state);

	// Initialize array used for tracking used indices
	bool is_seen[BLOCK_MAX_TEXELS];
	for (uint8_t i = 0; i < bsd.texel_count; i++)
	{
		is_seen[i] = false;
	}

	// Assign 64 random indices, retrying if we see repeats
	unsigned int arr_elements_set = 0;
	while (arr_elements_set < BLOCK_MAX_KMEANS_TEXELS)
	{
		uint8_t texel = static_cast<uint8_t>(astc::rand(rng_state));
		texel = texel % bsd.texel_count;
		if (!is_seen[texel])
		{
			bsd.kmeans_texels[arr_elements_set++] = texel;
			is_seen[texel] = true;
		}
	}
}
#endif

/**
 * @brief Initialize the precision limits for a single 2D decimation mode.
 *
 * @param      weights_x   The number of weights in the X dimension.
 * @param      weights_y   The number of weights in the Y dimension.
 * @param[out] dm          The decimation mode to populate.
 */
static void init_decimation_mode_2d(
	unsigned int weights_x,
	unsigned int weights_y,
	decimation_mode& dm
) {
	unsigned int weight_count = weights_x * weights_y;
	assert(weight_count <= BLOCK_MAX_WEIGHTS);

	bool is_dual_plane_allowed = (2 * weight_count) <= BLOCK_MAX_WEIGHTS;

	int maxprec_1plane = -1;
	int maxprec_2planes = -1;
	for (int i = 0; i < 12; i++)
	{
		unsigned int bits_1plane = get_ise_sequence_bitcount(weight_count, static_cast<quant_method>(i));
		if (bits_1plane >= BLOCK_MIN_WEIGHT_BITS && bits_1plane <= BLOCK_MAX_WEIGHT_BITS)
		{
			maxprec_1plane = i;
		}

		if (is_dual_plane_allowed)
		{
			unsigned int bits_2planes = get_ise_sequence_bitcount(2 * weight_count, static_cast<quant_method>(i));
			if (bits_2planes >= BLOCK_MIN_WEIGHT_BITS && bits_2planes <= BLOCK_MAX_WEIGHT_BITS)
			{
				maxprec_2planes = i;
			}
		}
	}

	// At least one of the two should be valid ...
	assert(maxprec_1plane >= 0 || maxprec_2planes >= 0);
	dm.maxprec_1plane = static_cast<int8_t>(maxprec_1plane);
	dm.maxprec_2planes = static_cast<int8_t>(maxprec_2planes);
	dm.refprec_1plane = 0;
	dm.refprec_2planes = 0;
}

/**
 * @brief Allocate block modes and decimation tables for a single 2D block size.
 *
 * @param      texels_x         The number of texels in the X dimension.
 * @param      texels_y         The number of texels in the Y dimension.
 * @param      can_omit_modes   Can we discard modes that astcenc won't use, even if legal?
 * @param      mode_cutoff      Percentile cutoff in range [0,1]. Low values more likely to be used.
 * @param[out] bsd              The block size descriptor to populate.
 *
 * @return @c true on success, or @c false on allocation failure.
 */
static bool construct_block_size_descriptor_2d(
	unsigned int texels_x,
	unsigned int texels_y,
	bool can_omit_modes,
	float mode_cutoff,
	block_size_descriptor& bsd
) {
	// Store a remap table for storing packed decimation modes. Indexing uses [Y * 16 + X] and max
	// size for each axis is 12.
	static const unsigned int MAX_DMI = 12 * 16 + 12;
	int decimation_mode_index[MAX_DMI];

	bsd.dim_x = static_cast<uint8_t>(texels_x);
	bsd.dim_y = static_cast<uint8_t>(texels_y);
	bsd.dim_z = 1;
	bsd.texel_count = static_cast<uint8_t>(texels_x * texels_y);

	for (unsigned int i = 0; i < MAX_DMI; i++)
	{
		decimation_mode_index[i] = -1;
	}

	// Gather all the decimation grids that can be used with the current block
#if !defined(ASTCENC_DECOMPRESS_ONLY)
	const float *percentiles = get_2d_percentile_table(texels_x, texels_y);
	float always_cutoff = 0.0f;
#else
	// Unused in decompress-only builds
	(void)can_omit_modes;
	(void)mode_cutoff;
#endif

	// Construct the list of block formats referencing the decimation tables
	unsigned int packed_bm_idx = 0;
	unsigned int packed_dm_idx = 0;

	// Trackers
	unsigned int bm_counts[4] { 0 };
	unsigned int dm_counts[4] { 0 };

	// Clear the list to a known-bad value
	for (unsigned int i = 0; i < WEIGHTS_MAX_BLOCK_MODES; i++)
	{
		bsd.block_mode_packed_index[i] = BLOCK_BAD_BLOCK_MODE;
	}

	// Iterate four times to build a usefully ordered list:
	//   - Pass 0 - keep selected single plane "always" block modes
	//   - Pass 1 - keep selected single plane "non-always" block modes
	//   - Pass 2 - keep select dual plane block modes
	//   - Pass 3 - keep everything else that's legal
	unsigned int limit = can_omit_modes ? 3 : 4;
	for (unsigned int j = 0; j < limit; j ++)
	{
		for (unsigned int i = 0; i < WEIGHTS_MAX_BLOCK_MODES; i++)
		{
			// Skip modes included in an earlier pass
			if (bsd.block_mode_packed_index[i] != BLOCK_BAD_BLOCK_MODE)
			{
				continue;
			}

			// Decode parameters
			unsigned int weights_x;
			unsigned int weights_y;
			bool is_dual_plane;
			unsigned int quant_mode;
			unsigned int weight_bits;
			bool is_valid = decode_block_mode_2d(i, weights_x, weights_y, is_dual_plane, quant_mode, weight_bits);

			// Always skip invalid encodings for the current block size
			if (!is_valid || (weights_x > texels_x) || (weights_y > texels_y))
			{
				continue;
			}

			// Selectively skip dual plane encodings
			if (((j <= 1) && is_dual_plane) || (j == 2 && !is_dual_plane))
			{
				continue;
			}

			// Skip modes with no bits left for endpoints
			if (is_dual_plane)
			{
				// Dual-plane modes support only one partition
				if ((109 - weight_bits) <= 0)
				{
					continue;
				}
			}
			else
			{
				// Conservative bound; multiple partitions leave fewer endpoint bits
				if ((111 - weight_bits) <= 0)
				{
					continue;
				}
			}

			// Selectively skip encodings based on percentile
			bool is_percentile_hit = false;

	#if !defined(ASTCENC_DECOMPRESS_ONLY)
			if (j == 0)
			{
				is_percentile_hit = percentiles[i] <= always_cutoff;
			}
			else
			{
				is_percentile_hit = percentiles[i] <= mode_cutoff;
			}
	#endif

			if (j != 3 && !is_percentile_hit)
			{
				continue;
			}

			// Register each decimation mode on first use; allocate its table after counting modes
			int decimation_mode = decimation_mode_index[weights_y * 16 + weights_x];
			if (decimation_mode < 0)
			{
				init_decimation_mode_2d(weights_x, weights_y, bsd.decimation_modes[packed_dm_idx]);
				decimation_mode_index[weights_y * 16 + weights_x] = packed_dm_idx;
				decimation_mode = packed_dm_idx;

				dm_counts[j]++;
				packed_dm_idx++;
			}

			auto& bm = bsd.block_modes[packed_bm_idx];

			bm.decimation_mode = static_cast<uint8_t>(decimation_mode);
			bm.quant_mode = static_cast<uint8_t>(quant_mode);
			bm.is_dual_plane = static_cast<uint8_t>(is_dual_plane);
			bm.weight_bits = static_cast<uint8_t>(weight_bits);
			bm.mode_index = static_cast<uint16_t>(i);

			auto& dm = bsd.decimation_modes[decimation_mode];

			if (is_dual_plane)
			{
				dm.set_ref_2plane(bm.get_weight_quant_mode());
			}
			else
			{
				dm.set_ref_1plane(bm.get_weight_quant_mode());
			}

			bsd.block_mode_packed_index[i] = static_cast<uint16_t>(packed_bm_idx);

			packed_bm_idx++;
			bm_counts[j]++;
		}
	}

	bsd.block_mode_count_1plane_always = bm_counts[0];
	bsd.block_mode_count_1plane_selected = bm_counts[0] + bm_counts[1];
	bsd.block_mode_count_1plane_2plane_selected = bm_counts[0] + bm_counts[1] + bm_counts[2];
	bsd.block_mode_count_all = bm_counts[0] + bm_counts[1] + bm_counts[2] + bm_counts[3];

	bsd.decimation_mode_count_always = dm_counts[0];
	bsd.decimation_mode_count_selected = dm_counts[0] + dm_counts[1] + dm_counts[2];
	bsd.decimation_mode_count_all = dm_counts[0] + dm_counts[1] + dm_counts[2] + dm_counts[3];

#if !defined(ASTCENC_DECOMPRESS_ONLY)
	assert(bsd.block_mode_count_1plane_always > 0);
	assert(bsd.decimation_mode_count_always > 0);

	delete[] percentiles;
#endif

	// Allocate only the registered grids, preserving their packed indices
	bsd.decimation_tables.reset(aligned_malloc<decimation_info>(
		sizeof(decimation_info) * bsd.decimation_mode_count_all, ASTCENC_VECALIGN));
	if (!bsd.decimation_tables)
	{
		return false;
	}

#if !defined(ASTCENC_DECOMPRESS_ONLY)
	// Workspace doesn't actually need to be aligned, but all our other allocations
	// are aligned and it's easier to keep it uniform.
	aligned_unique_ptr<decimation_workspace> workspace(aligned_malloc<decimation_workspace>(sizeof(decimation_workspace), ASTCENC_VECALIGN));
	if (!workspace)
	{
		return false;
	}

	decimation_workspace& ws = workspace[0];
#else
	decimation_workspace ws;
#endif

	for (unsigned int i = 0; i < MAX_DMI; i++)
	{
		int index = decimation_mode_index[i];
		if (index >= 0)
		{
			// Recover grid dimensions from the lookup key weights_y * 16 + weights_x
			init_decimation_info_2d(texels_x, texels_y, i % 16, i / 16, bsd.decimation_tables[index], ws);
		}
	}

	// Ensure the end of the array contains valid data (should never get read)
	for (unsigned int i = bsd.decimation_mode_count_all; i < WEIGHTS_MAX_DECIMATION_MODES; i++)
	{
		bsd.decimation_modes[i].maxprec_1plane = -1;
		bsd.decimation_modes[i].maxprec_2planes = -1;
		bsd.decimation_modes[i].refprec_1plane = 0;
		bsd.decimation_modes[i].refprec_2planes = 0;
	}

#if !defined(ASTCENC_DECOMPRESS_ONLY)
	// Determine the texels to use for kmeans clustering
	assign_kmeans_texels(bsd);
#endif

	return true;
}

/**
 * @brief Allocate block modes and decimation tables for a single 3D block size.
 *
 * TODO: This function doesn't include all of the heuristics that we use for 2D block sizes such as
 * the percentile mode cutoffs. If 3D becomes more widely used we should look at this.
 *
 * @param      texels_x   The number of texels in the X dimension.
 * @param      texels_y   The number of texels in the Y dimension.
 * @param      texels_z   The number of texels in the Z dimension.
 * @param[out] bsd        The block size descriptor to populate.
 *
 * @return @c true on success, or @c false on allocation failure.
 */
static bool construct_block_size_descriptor_3d(
	unsigned int texels_x,
	unsigned int texels_y,
	unsigned int texels_z,
	block_size_descriptor& bsd
) {
	// Store a remap table for storing packed decimation modes. Indexing uses [Z * 64 + Y *  8 + X]
	// and max size for each axis is 6.
	static constexpr unsigned int MAX_DMI = 6 * 64 + 6 * 8 + 6;
	int decimation_mode_index[MAX_DMI];
	unsigned int decimation_mode_count = 0;

	bsd.dim_x = static_cast<uint8_t>(texels_x);
	bsd.dim_y = static_cast<uint8_t>(texels_y);
	bsd.dim_z = static_cast<uint8_t>(texels_z);
	bsd.texel_count = static_cast<uint8_t>(texels_x * texels_y * texels_z);

	for (unsigned int i = 0; i < MAX_DMI; i++)
	{
		decimation_mode_index[i] = -1;
	}

	// Gather all the infill-modes that can be used with the current block size
	for (unsigned int weights_x = 2; weights_x <= texels_x; weights_x++)
	{
		for (unsigned int weights_y = 2; weights_y <= texels_y; weights_y++)
		{
			for (unsigned int weights_z = 2; weights_z <= texels_z; weights_z++)
			{
				unsigned int weight_count = weights_x * weights_y * weights_z;
				if (weight_count > BLOCK_MAX_WEIGHTS)
				{
					continue;
				}

				decimation_mode_index[weights_z * 64 + weights_y * 8 + weights_x] = decimation_mode_count;

				int maxprec_1plane = -1;
				int maxprec_2planes = -1;
				for (unsigned int i = 0; i < 12; i++)
				{
					unsigned int bits_1plane = get_ise_sequence_bitcount(weight_count, static_cast<quant_method>(i));
					if (bits_1plane >= BLOCK_MIN_WEIGHT_BITS && bits_1plane <= BLOCK_MAX_WEIGHT_BITS)
					{
						maxprec_1plane = i;
					}

					unsigned int bits_2planes = get_ise_sequence_bitcount(2 * weight_count, static_cast<quant_method>(i));
					if (bits_2planes >= BLOCK_MIN_WEIGHT_BITS && bits_2planes <= BLOCK_MAX_WEIGHT_BITS)
					{
						maxprec_2planes = i;
					}
				}

				if ((2 * weight_count) > BLOCK_MAX_WEIGHTS)
				{
					maxprec_2planes = -1;
				}

				bsd.decimation_modes[decimation_mode_count].maxprec_1plane = static_cast<int8_t>(maxprec_1plane);
				bsd.decimation_modes[decimation_mode_count].maxprec_2planes = static_cast<int8_t>(maxprec_2planes);
				bsd.decimation_modes[decimation_mode_count].refprec_1plane = maxprec_1plane == -1 ? 0 : 0xFFFF;
				bsd.decimation_modes[decimation_mode_count].refprec_2planes = maxprec_2planes == -1 ? 0 : 0xFFFF;
				decimation_mode_count++;
			}
		}
	}

	// Ensure the end of the array contains valid data (should never get read)
	for (unsigned int i = decimation_mode_count; i < WEIGHTS_MAX_DECIMATION_MODES; i++)
	{
		bsd.decimation_modes[i].maxprec_1plane = -1;
		bsd.decimation_modes[i].maxprec_2planes = -1;
		bsd.decimation_modes[i].refprec_1plane = 0;
		bsd.decimation_modes[i].refprec_2planes = 0;
	}

	bsd.decimation_mode_count_always = 0;  // Skipped for 3D modes
	bsd.decimation_mode_count_selected = decimation_mode_count;
	bsd.decimation_mode_count_all = decimation_mode_count;

	// Allocate only the registered grids, preserving their packed indices
	bsd.decimation_tables.reset(aligned_malloc<decimation_info>(
	    sizeof(decimation_info) * decimation_mode_count,
	    ASTCENC_VECALIGN));

	if (!bsd.decimation_tables)
	{
		return false;
	}

#if !defined(ASTCENC_DECOMPRESS_ONLY)
	// Workspace doesn't actually need to be aligned, but all our other allocations
	// are aligned and it's easier to keep it uniform.
	aligned_unique_ptr<decimation_workspace> workspace(aligned_malloc<decimation_workspace>(sizeof(decimation_workspace), ASTCENC_VECALIGN));
	if (!workspace)
	{
		return false;
	}

	decimation_workspace& ws = workspace[0];
#else
	decimation_workspace ws;
#endif

	for (unsigned int i = 0; i < MAX_DMI; i++)
	{
		int index = decimation_mode_index[i];
		if (index >= 0)
		{
			// Recover grid dimensions from lookup key weights_z * 64 + weights_y * 8 + weights_x
			init_decimation_info_3d(texels_x, texels_y, texels_z,
			                        i % 8, (i / 8) % 8, i / 64,
			                        bsd.decimation_tables[index], ws);
		}
	}

	// Construct the list of block formats referencing the decimation tables

	// Clear the list to a known-bad value
	for (unsigned int i = 0; i < WEIGHTS_MAX_BLOCK_MODES; i++)
	{
		bsd.block_mode_packed_index[i] = BLOCK_BAD_BLOCK_MODE;
	}

	unsigned int packed_idx = 0;
	unsigned int bm_counts[2] { 0 };

	// Iterate two times to build a usefully ordered list:
	//   - Pass 0 - keep valid single plane block modes
	//   - Pass 1 - keep valid dual plane block modes
	for (unsigned int j = 0; j < 2; j++)
	{
		for (unsigned int i = 0; i < WEIGHTS_MAX_BLOCK_MODES; i++)
		{
			// Skip modes included in an earlier pass
			if (bsd.block_mode_packed_index[i] != BLOCK_BAD_BLOCK_MODE)
			{
				continue;
			}

			unsigned int weights_x;
			unsigned int weights_y;
			unsigned int weights_z;
			bool is_dual_plane;
			unsigned int quant_mode;
			unsigned int weight_bits;

			bool is_valid = decode_block_mode_3d(i, weights_x, weights_y, weights_z, is_dual_plane, quant_mode, weight_bits);
			// Skip invalid encodings
			if (!is_valid || weights_x > texels_x || weights_y > texels_y || weights_z > texels_z)
			{
				continue;
			}

			// Skip encodings in the wrong iteration
			if ((j == 0 && is_dual_plane) || (j == 1 && !is_dual_plane))
			{
				continue;
			}

			// Skip modes with no bits left for endpoints
			if (is_dual_plane)
			{
				// Dual-plane modes support only one partition
				if ((109 - weight_bits) <= 0)
				{
					continue;
				}
			}
			else
			{
				// Conservative bound; multiple partitions leave fewer endpoint bits
				if ((111 - weight_bits) <= 0)
				{
					continue;
				}
			}

			int decimation_mode = decimation_mode_index[weights_z * 64 + weights_y * 8 + weights_x];
			bsd.block_modes[packed_idx].decimation_mode = static_cast<uint8_t>(decimation_mode);
			bsd.block_modes[packed_idx].quant_mode = static_cast<uint8_t>(quant_mode);
			bsd.block_modes[packed_idx].weight_bits = static_cast<uint8_t>(weight_bits);
			bsd.block_modes[packed_idx].is_dual_plane = static_cast<uint8_t>(is_dual_plane);
			bsd.block_modes[packed_idx].mode_index = static_cast<uint16_t>(i);

			bsd.block_mode_packed_index[i] = static_cast<uint16_t>(packed_idx);
			bm_counts[j]++;
			packed_idx++;
		}
	}

	bsd.block_mode_count_1plane_always = 0;  // Skipped for 3D modes
	bsd.block_mode_count_1plane_selected = bm_counts[0];
	bsd.block_mode_count_1plane_2plane_selected = bm_counts[0] + bm_counts[1];
	bsd.block_mode_count_all = bm_counts[0] + bm_counts[1];

#if !defined(ASTCENC_DECOMPRESS_ONLY)
	// Determine the texels to use for kmeans clustering
	assign_kmeans_texels(bsd);
#endif

	return true;
}

/* See header for documentation. */
bool init_block_size_descriptor(
	unsigned int texels_x,
	unsigned int texels_y,
	unsigned int texels_z,
	bool can_omit_modes,
	unsigned int partition_count_cutoff,
	float mode_cutoff,
	block_size_descriptor& bsd
) {
	bool is_initialized;
	if (texels_z > 1)
	{
		is_initialized = construct_block_size_descriptor_3d(texels_x, texels_y, texels_z, bsd);
	}
	else
	{
		is_initialized = construct_block_size_descriptor_2d(texels_x, texels_y, can_omit_modes,
		                                                    mode_cutoff, bsd);
	}

	if (!is_initialized)
	{
		return false;
	}

	is_initialized = init_partition_tables(bsd, can_omit_modes, partition_count_cutoff);
	if (!is_initialized)
	{
		return false;
	}

#if !defined(ASTCENC_DECOMPRESS_ONLY)
	// Initialize weight bits table for RDO encoding
	for (unsigned int i = 0; i < WEIGHTS_MAX_BLOCK_MODES; i++)
	{
		unsigned int packed_index = bsd.block_mode_packed_index[i];
		if (packed_index != BLOCK_BAD_BLOCK_MODE)
		{
			bsd.weight_bits_for_mode[i] = bsd.block_modes[packed_index].weight_bits;
		}
		else
		{
			bsd.weight_bits_for_mode[i] = 0;
		}
	}
#endif

	return true;
}
