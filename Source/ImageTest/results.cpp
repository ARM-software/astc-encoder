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


/** @brief Python-compatible image test result storage and reporting. */

#include "results.h"

#include <algorithm>
#include <cmath>
#include <format>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <optional>
#include <ranges>
#include <sstream>
#include <stdexcept>

/**
 * @brief Format a number as fixed point for the report or CSV.
 *
 * @param value       The value.
 * @param precision   The number of decimal places.
 * @param sign        Sign style, either a plus sign, space, or no prefix.
 *
 * @return The formatted number.
 */
static std::string fixed(
	double value,
	int precision = 4,
	char sign = '\0'
) {
	if (sign == '+')
	{
		return std::format("{:+.{}f}", value, precision);
	}

	if (sign == ' ')
	{
		return std::format("{: .{}f}", value, precision);
	}

	return std::format("{:.{}f}", value, precision);
}

double round_metric(
	double value
) {
	return std::stod(fixed(value));
}

/**
 * @brief Read one unquoted result CSV record.
 *
 * @param[in,out] input    The CSV stream.
 * @param[out]    fields   The fields in the record.
 *
 * @return True if a record was read.
 */
static bool read_row(
	std::istream& input,
	std::vector<std::string>& fields
) {
	fields.clear();
	std::string field;
	for (int ch = input.get(); ch != EOF; ch = input.get())
	{
		if (ch == ',')
		{
			fields.push_back(std::move(field));
			field.clear();
		}
		else if ((ch == '\r') || (ch == '\n'))
		{
			if ((ch == '\r') && (input.peek() == '\n'))
			{
				input.get();
			}

			fields.push_back(std::move(field));
			return true;
		}
		else
		{
			field += static_cast<char>(ch);
		}
	}

	if (fields.empty() && field.empty())
	{
		return false;
	}

	fields.push_back(std::move(field));
	return true;
}

/**
 * @brief Print one summary line with mean and population standard deviation.
 *
 * @param label    The metric label.
 * @param values   The measured values.
 * @param units    The displayed units.
 */
static void print_stats(
	const char* label,
	const std::vector<double>& values,
	const char* units
) {
	double mean = std::numeric_limits<double>::quiet_NaN();
	double deviation = mean;
	if (!values.empty())
	{
		mean = std::accumulate(values.begin(), values.end(), 0.0) / values.size();
		double sum = 0.0;
		for (double value : values)
		{
			double delta = value - mean;
			sum += delta * delta;
		}

		deviation = std::sqrt(sum / values.size());
	}

	std::cout << std::left << std::setw(15) << label << std::right
	          << "Mean: " << std::setw(7) << fixed(mean, 3, '+') << ' '
	          << std::left << std::setw(3) << units << std::right
	          << " Std: " << std::setw(6) << fixed(deviation, 3, '+') << ' '
	          << std::left << std::setw(3) << units << std::right << '\n';
}

std::vector<image_result> read_results(
	const std::filesystem::path& path,
	const std::string& name
) {
	std::ifstream input(path, std::ios::binary);
	std::vector<std::string> row;
	if (!input || !read_row(input, row))
	{
		throw std::runtime_error("Cannot read result CSV " + path.string());
	}

	size_t angle_column = std::ranges::find(row, "Mean Angular Error") - row.begin();
	bool has_angle_column = angle_column < row.size();
	std::vector<image_result> records;
	while (read_row(input, row))
	{
		if ((row.size() < 8) || (row[0] != name))
		{
			throw std::runtime_error("Invalid result record in " + path.string());
		}

		std::optional<double> mean_angular_error;
		if (has_angle_column && (angle_column < row.size()) && !row[angle_column].empty())
		{
			mean_angular_error = std::stod(row[angle_column]);
		}

		records.push_back({
			.block = row[1],
			.name = row[2],
			.psnr = std::stod(row[3]),
			.ssim = std::stod(row[4]),
			.mean_angular_error = mean_angular_error,
			.total_time = std::stod(row[5]),
			.coding_time = std::stod(row[6]),
			.coding_rate = std::stod(row[7])
		});
	}

	return records;
}

void save_results(
	const std::filesystem::path& path,
	const std::string& name,
	const std::vector<image_result>& records,
	bool is_quality_update
) {
	std::vector<image_result> updated;
	const auto* output = &records;
	if (is_quality_update && std::filesystem::exists(path))
	{
		updated = read_results(path, name);
		auto latest_first = std::views::reverse(updated);
		bool is_changed = false;
		for (const auto& record : records)
		{
			auto previous = std::ranges::find_if(latest_first, [&](const auto& item) {
				return (item.block == record.block) && (item.name == record.name);
			});

			if (previous == latest_first.end())
			{
				updated.push_back(record);
				is_changed = true;
				continue;
			}

			bool is_angle_changed = false;
			if (record.mean_angular_error)
			{
				is_angle_changed = !previous->mean_angular_error ||
				                   (fixed(*previous->mean_angular_error) !=
				                    fixed(*record.mean_angular_error));
			}

			if ((fixed(previous->psnr) != fixed(record.psnr)) ||
			    (fixed(previous->ssim) != fixed(record.ssim)) || is_angle_changed)
			{
				previous->psnr = record.psnr;
				previous->ssim = record.ssim;
				if (is_angle_changed)
				{
					previous->mean_angular_error = record.mean_angular_error;
				}

				is_changed = true;
			}
		}

		if (!is_changed)
		{
			return;
		}

		output = &updated;
	}

	constexpr char reserved[] = ",\"\r\n";
	for (const auto& record : *output)
	{
		if ((name.find_first_of(reserved) != std::string::npos) ||
		    (record.block.find_first_of(reserved) != std::string::npos) ||
		    (record.name.find_first_of(reserved) != std::string::npos))
		{
			throw std::runtime_error("Result CSV field requires quoting in " + path.string());
		}
	}

	std::filesystem::create_directories(path.parent_path());
	std::ofstream file(path, std::ios::binary);
	file.exceptions(std::ios::failbit | std::ios::badbit);

	// Write header
	file << "Image Set,Block Size,Name,PSNR,SSIM,Total Time,Coding Time,Coding Rate,"
	        "Mean Angular Error\r\n";

	// Write records
	for (const auto& record : *output)
	{
		file << name << ',' << record.block << ',' << record.name
		     << ',' << fixed(record.psnr) << ',' << fixed(record.ssim)
		     << ',' << fixed(record.total_time) << ',' << fixed(record.coding_time)
		     << ',' << fixed(record.coding_rate) << ',';
		if (record.mean_angular_error)
		{
			file << fixed(*record.mean_angular_error);
		}

		file << "\r\n";
	}

	file.close();
}

void compare_result(
	image_result& result,
	const std::vector<image_result>& references
) {
	auto reference = std::ranges::find_if(references, [&](const auto& record) {
		return (record.block == result.block) && (record.name == result.name);
	});

	if (reference == references.end())
	{
		throw std::runtime_error("Missing reference for " + result.block + " " + result.name);
	}

	result.psnr_diff = result.psnr - reference->psnr;
	result.ssim_diff = result.ssim - reference->ssim;
	result.mean_angular_error_diff.reset();
	if (result.mean_angular_error && reference->mean_angular_error)
	{
		result.mean_angular_error_diff = *result.mean_angular_error -
		                                 *reference->mean_angular_error;
	}

	result.status = result_status::pass;

	if (result.psnr_diff < 0.0)
	{
		result.status = result_status::fail;
	}

	// CSV timings are rounded to 0.1 ms
	constexpr double min_reported_time = 0.0001;
	result.coding_speed = std::max(reference->coding_time, min_reported_time) /
	                      std::max(result.coding_time, min_reported_time);
}

/**
 * @brief Get the report label for a comparison status.
 *
 * @param status   The comparison status.
 *
 * @return The report label.
 */
static const char* status_name(
	result_status status
) {
	switch (status)
	{
	case result_status::pass:
		return "PASS";
	case result_status::fail:
		return "FAIL";
	default:
		return "NOT_RUN";
	}
}

void print_result(
	const image_result& record,
	size_t index
) {
	std::ostringstream label;
	label << std::setw(5) << record.block << ' ' << record.name;
	std::string psnr = fixed(record.psnr, 3) + " dB";
	std::string quality;
	if (record.mean_angular_error)
	{
		quality = fixed(*record.mean_angular_error, 3) + 'd';
	}
	else
	{
		quality = fixed(record.ssim, 3) + ' ';
	}

	std::string coding = fixed(record.coding_time, 3) + " s";
	bool is_compared = record.status != result_status::not_run;

	if (is_compared)
	{
		psnr += " (" + fixed(record.psnr_diff, 3, ' ') + " dB)";
		if (record.mean_angular_error_diff)
		{
			quality += " (" + fixed(*record.mean_angular_error_diff, 3, '+') + ')';
		}
		else if (!record.mean_angular_error)
		{
			quality += " (" + fixed(record.ssim_diff, 3, '+') + ')';
		}

		coding += " (" + fixed(record.coding_speed, 2) + "x)";
	}

	std::cout << '[' << std::setw(3) << index << "] "
	          << std::left << std::setw(33) << label.str() << std::right;

	if (is_compared)
	{
		std::cout << " | " << std::setw(22) << psnr
		          << " | " << std::left << std::setw(15) << quality << std::right
		          << " | " << std::setw(15) << coding;
	}
	else
	{
		std::cout << " | " << std::setw(11) << psnr << " | " << std::left << std::setw(6) << quality
		          << std::right << " | " << std::setw(9) << coding;
	}

	std::cout << " | " << std::setw(12) << (fixed(record.coding_rate, 3) + " MT/s");

	if (is_compared)
	{
		std::cout << " | " << status_name(record.status);
	}

	std::cout << " | " << record.runs << " runs\n";
}

void print_status(
	const char* label,
	const result_counts& counts
) {
	result_status status = result_status::not_run;
	if (counts.fails != 0)
	{
		status = result_status::fail;
	}
	else if (counts.passes != 0)
	{
		status = result_status::pass;
	}

	std::cout << '\n' << label << ": " << status_name(status)
	          << " (Pass: " << counts.passes << " | Fail: " << counts.fails << ")\n";
}

result_counts print_summary(
	const std::vector<image_result>& records
) {
	result_counts counts;
	std::vector<double> coding_speeds;
	std::vector<double> differences;
	std::vector<double> coding_times;
	std::vector<double> psnrs;

	for (const auto& record : records)
	{
		counts.passes += record.status == result_status::pass;
		counts.fails += record.status == result_status::fail;
		coding_speeds.push_back(record.coding_speed);
		differences.push_back(record.psnr_diff);
		coding_times.push_back(record.coding_time);

		if (record.psnr < 999.0)
		{
			psnrs.push_back(record.psnr);
		}
	}

	print_status("Set Status", counts);

	if (!records.empty())
	{
		std::cout << '\n';
		print_stats("Coding speed:", coding_speeds, "x");
		print_stats("Quality diff:", differences, "dB");
		print_stats("Coding time:", coding_times, "s");
		print_stats("Quality:", psnrs, "dB");
	}

	return counts;
}
