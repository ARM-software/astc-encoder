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


/** @brief Image test result storage and reporting. */

#ifndef ASTCENC_IMAGE_TEST_RESULTS_INCLUDED
#define ASTCENC_IMAGE_TEST_RESULTS_INCLUDED

#include <cstdint>
#include <filesystem>
#include <optional>
#include <string>
#include <vector>

/** @brief Result and comparison status in increasing severity. */
enum class result_status {
	not_run,
	pass,
	fail
};

/** @brief A measured image and block size result. */
struct image_result
{
	/** @brief Block size label. */
	std::string block;

	/** @brief Image filename. */
	std::string name;

	/** @brief PSNR or mPSNR in dB. */
	double psnr {};

	/** @brief SSIM or mSSIM. */
	double ssim {};

	/** @brief Mean angular error in degrees for normal maps. */
	std::optional<double> mean_angular_error {};

	/** @brief Total elapsed seconds per test. */
	double total_time {};

	/** @brief Compression seconds. */
	double coding_time {};

	/** @brief Compression throughput in million texels per second. */
	double coding_rate {};

	/** @brief Number of samples collected. */
	uint64_t runs {};

	/** @brief Reference comparison status. */
	result_status status { result_status::not_run };

	/** @brief Difference in PSNR from the reference. */
	double psnr_diff {};

	/** @brief Difference in SSIM from the reference. */
	double ssim_diff {};

	/** @brief Difference in mean angular error when the reference reports one. */
	std::optional<double> mean_angular_error_diff {};

	/** @brief Ratio of reference to measured coding time. */
	double coding_speed {};
};

/** @brief Counts of reference comparison outcomes. */
struct result_counts
{
	/** @brief Number of passing cases. */
	size_t passes {};

	/** @brief Number of failing cases. */
	size_t fails {};
};

/**
 * @brief Read an unquoted result CSV.
 *
 * @param path   The CSV file.
 * @param name   The expected image set name.
 *
 * @return The records in file order.
 */
std::vector<image_result> read_results(
	const std::filesystem::path& path,
	const std::string& name);

/**
 * @brief Save an unquoted result CSV or update the existing quality columns.
 *
 * @param path                The CSV file.
 * @param name                The image set name.
 * @param records             The measured records.
 * @param is_quality_update   Whether to retain stored timings and untested rows.
 */
void save_results(
	const std::filesystem::path& path,
	const std::string& name,
	const std::vector<image_result>& records,
	bool is_quality_update);

/**
 * @brief Compare measured metrics with the matching reference.
 *
 * @param[in,out] result       The result to classify.
 * @param         references   The reference records.
 */
void compare_result(
	image_result& result,
	const std::vector<image_result>& references);

/**
 * @brief Print a result row in Python report format.
 *
 * @param record   The measured result.
 * @param index    The one-based position in the test plan.
 */
void print_result(
	const image_result& record,
	size_t index);

/**
 * @brief Print the comparison summary.
 *
 * @param records   The measured results.
 *
 * @return The comparison counts for the set.
 */
result_counts print_summary(
	const std::vector<image_result>& records);

/**
 * @brief Print a status line with the comparison counts.
 *
 * @param label    The status line label.
 * @param counts   The comparison counts to report.
 */
void print_status(
	const char* label,
	const result_counts& counts);

/**
 * @brief Round a metric to the precision originally printed by the codec CLI.
 *
 * @param value   The metric.
 *
 * @return The rounded metric.
 */
double round_metric(
	double value);

#endif
