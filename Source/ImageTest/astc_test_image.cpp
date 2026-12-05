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


/** @brief Run the image regression suite against the statically linked codec. */

#include "astcenccli_internal.h"
#include "results.h"
#include "worker_pool.h"

#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <filesystem>
#include <format>
#include <iostream>
#include <map>
#include <numeric>
#include <optional>
#include <random>
#include <set>
#include <stdexcept>
#include <string_view>
#include <tuple>

namespace fs = std::filesystem;

constexpr std::array blocks {
	"4x4", "5x5", "6x6", "8x8", "12x12", "3x3x3", "6x6x6"
};

constexpr std::array qualities {
	"fastest", "fast", "medium", "thorough", "verythorough", "exhaustive"

};

const std::array efforts {
	ASTCENC_PRE_FASTEST, ASTCENC_PRE_FAST, ASTCENC_PRE_MEDIUM,
	ASTCENC_PRE_THOROUGH, ASTCENC_PRE_VERYTHOROUGH, ASTCENC_PRE_EXHAUSTIVE
};

constexpr std::array profiles {
	"ldr", "ldrs", "hdr"
};

constexpr std::array formats {
	"l", "xy", "rgb", "rgba"
};

constexpr std::array extensions {
	".jpg", ".png", ".tga", ".dds", ".hdr", ".ktx"
};

/** @brief Image test selections and sampling settings. */
struct options
{
	/** @brief Requested encoder or reference build label. */
	std::string encoder { ASTCENC_IMAGE_TEST_ISA };

	/** @brief Reference CSV label, or rebuild for an independent run. */
	std::string reference { "ref-main-avx2" };

	/** @brief Image set filter or all. */
	std::string set { "Small" };

	/** @brief Image basename filter, if any. */
	std::string image;

	/** @brief Enabled color profiles. */
	std::set<std::string> enabled_profiles;

	/** @brief Enabled color formats. */
	std::set<std::string> enabled_formats;

	/** @brief Block sizes in report order. */
	std::vector<std::string> block_sizes;

	/** @brief Quality presets in report order. */
	std::vector<std::string> presets;

	/** @brief Minimum number of timed compression runs per image case, or zero for quality only. */
	int repeats { 1 };

	/** @brief Codec worker count, or zero for automatic selection. */
	int threads { 0 };

	/** @brief Whether to use pairwise coverage. */
	bool is_pairwise { false };

	/** @brief Whether to retain earlier timing fields. */
	bool is_quality_update { false };

	/** @brief Whether to store decompressed images. */
	bool is_keep_output { false };

	/** @brief Whether to shuffle cases in each sampling pass. */
	bool is_randomize { false };

	/** @brief Whether to hide passing rows and progress. */
	bool is_hide_passing { false };

	/** @brief Whether to print help. */
	bool is_help { false };

	/** @brief Whether to print build version information. */
	bool is_version { false };
};

/** @brief Source image identity and metadata encoded in the image tree. */
struct test_image
{
	/** @brief Canonical source filename used for image caching. */
	fs::path path;

	/** @brief Source basename used in filters and CSVs. */
	std::string name;

	/** @brief Directory beneath the image set used for retained output. */
	std::string format_dir;

	/** @brief Source color profile tag. */
	std::string profile;

	/** @brief Source color format tag. */
	std::string format;

	/** @brief Whether this source contains a 3D image. */
	bool is_3d {};

	/** @brief Whether to weight errors by alpha. */
	bool is_alpha_scaled {};
};

/** @brief A compression job in deterministic report order. */
struct test_case
{
	/** @brief The source image metadata. */
	const test_image* image;

	/** @brief The ASTC block size. */
	std::string block;

	/** @brief The quality preset. */
	std::string preset;
};

/** @brief The cached source image and its measured metadata. */
struct loaded_image
{
	/** @brief The original source pixels. */
	astcenc_image_ptr image;

	/** @brief Whether the source loader produced HDR data. */
	bool is_hdr {};

	/** @brief The number of source image components. */
	unsigned int components {};

	/** @brief The midpoint exposure for HDR metrics. */
	int exposure {};
};

/** @brief Fields that identify a reusable codec context, with threads fixed for the run. */
using config_key = std::tuple<astcenc_profile, std::string, std::string, unsigned int>;

/** @brief RAII ownership of a codec context. */
using context_ptr = std::unique_ptr<astcenc_context, decltype(&astcenc_context_free)>;

/** @brief A reusable context and its configuration. */
struct cached_context
{
	/** @brief The allocated codec context. */
	context_ptr context;

	/** @brief The block dimensions and codec flags used by the runner. */
	astcenc_config config;
};

/** @brief Source files and codec contexts shared by all cases in the run. */
struct test_cache
{
	/** @brief Loaded source images indexed by canonical path. */
	std::map<fs::path, loaded_image> images;

	/** @brief Allocated codec contexts indexed by their configuration. */
	std::map<config_key, cached_context> contexts;

	/** @brief Remaining uses of each source image in the test plan. */
	std::map<fs::path, size_t> image_uses;

	/** @brief Remaining uses of each context in the test plan. */
	std::map<config_key, size_t> context_uses;
};

/**
 * @brief Print the native runner's command line options.
 */
static void print_help()
{
	astcenc_print_header();
	std::cout <<
	    "\nusage: astc_test_image [options]\n\n"
	    "Run the image quality and performance suite using the static codec library.\n\n"
	    "  --encoder VARIANT          linked variant or ref-<version>-<variant> (main or x.y)\n"
	    "  --reference VARIANT        reference encoder or rebuild (default: ref-main-avx2)\n"
	    "  --color-profile PROFILE    ldr, ldrs, hdr, or all\n"
	    "  --color-format FORMAT      l, xy, rgb, rgba, or all\n"
	    "  --block-size SIZE          block size or all (repeatable)\n"
	    "  --test-set SET             image test set or all (default: Small)\n"
	    "  --test-image NAME          select a single image filename\n"
	    "  --test-quality QUALITY     quality preset, all, or all+ (repeatable)\n"
	    "  --pairwise                 cover all option pairs and images\n"
	    "  --quality-update           only update image quality fields in existing records\n"
	    "  --repeats N                minimum compression runs per image case (default: 1)\n"
	    "                             use 0 for one quality-only run\n"
	    "  --randomize                shuffle cases in each sampling pass\n"
	    "  --keep-output              retain decoded images\n"
	    "  --hide-passing             hide progress and passing comparison rows\n"
	    "  -j N                       encoder thread count\n"
	    "  -v, --version              show the codec version and build information\n"
	    "  -h, --help                 show this help\n";
}

/**
 * @brief Convert and validate an integer command line value.
 *
 * @param value   The value to parse.
 * @param name    The command line option name.
 *
 * @return The parsed value.
 */
static int parse_int(
	const std::string& value,
	const std::string& name
) {
	size_t end = 0;
	int result;
	try
	{
		result = std::stoi(value, &end);
	}
	catch (const std::exception&)
	{
		throw std::invalid_argument("Invalid value for " + name + ": " + value);
	}

	if (end != value.size())
	{
		throw std::invalid_argument("Invalid value for " + name + ": " + value);
	}

	return result;
}

/**
 * @brief Check whether a range contains a value.
 *
 * @param range   The range to search.
 * @param value   The value to find.
 *
 * @return @c true if the value is present.
 */
template<typename Range, typename Value>
static bool contains(
	const Range& range,
	const Value& value
) {
	return std::ranges::find(range, value) != range.end();
}

/**
 * @brief Check a command line choice against its supported values.
 *
 * @param value     The requested value.
 * @param choices   The supported values.
 * @param option    The command line option name.
 */
template<typename T>
static void check_choice(
	const std::string& value,
	const T& choices,
	const char* option
) {
	if (!contains(choices, value))
	{
		throw std::invalid_argument(std::string(option) + ": invalid choice: " + value);
	}
}

/**
 * @brief Expand a color filter into its enabled values.
 *
 * @param value     The requested value or @c all.
 * @param choices   The supported filter values.
 * @param option    The command line option name.
 *
 * @return The enabled values.
 */
template<typename T>
static std::set<std::string> expand_filter(
	const std::string& value,
	const T& choices,
	const char* option
) {
	if (value == "all")
	{
		return { choices.begin(), choices.end() };
	}

	check_choice(value, choices, option);
	return { value };
}

/**
 * @brief Parse CLI options and expand coverage aliases.
 *
 * @param argc   The argument count.
 * @param argv   The process arguments.
 *
 * @return The image test settings.
 */
static options parse_options(
	int argc,
	char** argv
) {
	options args;
	std::string profile { "all" };
	std::string format { "all" };
	const std::map<std::string, std::string*> strings {
		{ "--encoder", &args.encoder },
		{ "--reference", &args.reference },
		{ "--test-set", &args.set },
		{ "--test-image", &args.image },
		{ "--color-profile", &profile },
		{ "--color-format", &format }
	};

	const std::map<std::string, bool*> switches {
		{ "--pairwise", &args.is_pairwise },
		{ "--quality-update", &args.is_quality_update },
		{ "--keep-output", &args.is_keep_output },
		{ "--hide-passing", &args.is_hide_passing },
		{ "--randomize", &args.is_randomize },
		{ "-v", &args.is_version },
		{ "--version", &args.is_version }
	};

	for (int i = 1; i < argc; i++)
	{
		std::string_view argument = argv[i];
		if ((argument == "-h") || (argument == "--help"))
		{
			args.is_help = true;
			return args;
		}

		size_t split = argument.find('=');
		if ((split == std::string_view::npos) && argument.starts_with("-j") && (argument.size() > 2))
		{
			split = 2;
		}

		std::string key(argument.substr(0, split));
		bool is_inline = split != std::string_view::npos;
		auto read_value = [&]() -> std::string {
			if (is_inline)
			{
				size_t start = split + static_cast<size_t>(argument[split] == '=');
				return std::string(argument.substr(start));
			}

			if ((++i == argc) || std::string_view(argv[i]).starts_with("--"))
			{
				throw std::invalid_argument("Expected a value for " + key);
			}

			return argv[i];
		};

		auto toggle = switches.find(key);
		auto field = strings.find(key);
		if ((toggle != switches.end()) && !is_inline)
		{
			*toggle->second = true;
		}
		else if (field != strings.end())
		{
			*field->second = read_value();
		}
		else if (key == "--block-size")
		{
			std::string value = read_value();
			if (value != "all")
			{
				check_choice(value, blocks, "--block-size");
			}

			args.block_sizes.push_back(value);
		}
		else if (key == "--test-quality")
		{
			std::string value = read_value();
			if ((value != "all") && (value != "all+"))
			{
				check_choice(value, qualities, "--test-quality");
			}

			args.presets.push_back(value);
		}
		else if (key == "--repeats")
		{
			args.repeats = parse_int(read_value(), key);
		}
		else if (key == "-j")
		{
			args.threads = parse_int(read_value(), key);
		}
		else
		{
			throw std::invalid_argument("Unrecognized argument " + key);
		}
	}

	if (args.repeats < 0)
	{
		throw std::invalid_argument("--repeats must be non-negative");
	}

	args.enabled_profiles = expand_filter(profile, profiles, "--color-profile");
	args.enabled_formats = expand_filter(format, formats, "--color-format");

	if (args.block_sizes.empty() || contains(args.block_sizes, "all"))
	{
		args.block_sizes.assign(blocks.begin(), blocks.end());
	}

	if (contains(args.presets, "all+"))
	{
		args.presets.assign(qualities.begin(), qualities.end());
	}
	else if (args.presets.empty() || contains(args.presets, "all"))
	{
		args.presets.assign(qualities.begin(), qualities.end() - 2);
	}

	if (args.threads <= 0)
	{
		args.threads = get_cpu_count();
	}

	return args;
}

/**
 * @brief Split a filename stem into its hyphen-separated metadata.
 *
 * @param stem   The filename stem.
 *
 * @return The metadata fields.
 */
static std::vector<std::string> split_image_name(
	const std::string& stem
) {
	std::vector<std::string> fields;
	size_t start = 0;
	for (size_t end = stem.find('-'); end != std::string::npos; end = stem.find('-', start))
	{
		fields.push_back(stem.substr(start, end - start));
		start = end + 1;
	}

	fields.push_back(stem.substr(start));
	return fields;
}

/**
 * @brief Read image metadata under a set and apply the requested filters.
 *
 * @param directory   The test set directory.
 * @param args        The image selection options.
 *
 * @return The selected images sorted by canonical path.
 */
static std::vector<test_image> discover_images(
	const fs::path& directory,
	const options& args
) {
	std::vector<test_image> images;
	for (const auto& entry : fs::recursive_directory_iterator(directory))
	{
		if (!entry.is_regular_file())
		{
			continue;
		}

		const fs::path& path = entry.path();
		std::string extension = path.extension().string();
		if (!contains(extensions, extension))
		{
			continue;
		}

		auto fields = split_image_name(path.stem().string());
		if (fields.size() < 3)
		{
			throw std::runtime_error("Malformed image filename " + path.string());
		}

		check_choice(fields[0], profiles, "Image profile");
		constexpr std::array image_formats { "l", "la", "xy", "rgb", "rgba" };
		check_choice(fields[1], image_formats, "Image format");
		std::string flags;
		if (fields.size() >= 4)
		{
			flags = fields[3];
		}

		if ((flags.find_first_not_of("3a") != std::string::npos) ||
		    (std::count(flags.begin(), flags.end(), '3') > 1) ||
		    (std::count(flags.begin(), flags.end(), 'a') > 1))
		{
			throw std::runtime_error("Invalid image flags in " + path.string());
		}

		std::string name = path.filename().string();
		bool is_selected = args.enabled_profiles.contains(fields[0]) &&
		                   args.enabled_formats.contains(fields[1]) &&
		                   (args.image.empty() || (name == args.image));
		if (is_selected)
		{
			images.push_back({
				.path = fs::canonical(path),
				.name = std::move(name),
				.format_dir = path.parent_path().filename().string(),
				.profile = fields[0], .format = fields[1],
			 	.is_3d = flags.find('3') != std::string::npos,
			 	.is_alpha_scaled = flags.find('a') != std::string::npos
			});
		}
	}

	std::stable_sort(images.begin(), images.end(), [](const auto& a, const auto& b) {
		return a.path < b.path;
	});

	return images;
}

/**
 * @brief Construct the test plan with optional deterministic pairwise coverage.
 *
 * @param images   The selected images in report order.
 * @param args     The block size, preset, and coverage options.
 *
 * @return The selected cases in report order.
 */
static std::vector<test_case> select_cases(
	const std::vector<test_image>& images,
	const options& args
) {
	std::vector<test_case> cases;
	for (const auto& block : args.block_sizes)
	{
		bool is_3d = std::count(block.begin(), block.end(), 'x') == 2;
		for (const auto& image : images)
		{
			if (is_3d == image.is_3d)
			{
				for (const auto& preset : args.presets)
				{
					cases.push_back({ &image, block, preset });
				}
			}
		}
	}

	if (!args.is_pairwise)
	{
		return cases;
	}

	using pair_key = std::tuple<int, std::string, std::string>;
	std::set<pair_key> uncovered;
	std::vector<std::array<pair_key, 4>> coverage;
	for (const auto& item : cases)
	{
		std::string group = item.image->profile + '-' + item.image->format;
		coverage.push_back({
			pair_key { 0, item.image->path.string(), "" },
			pair_key { 1, group, item.block },
			pair_key { 2, group, item.preset },
			pair_key { 3, item.block, item.preset }
		});
		uncovered.insert(coverage.back().begin(), coverage.back().end());
	}

	std::vector<bool> selected(cases.size());
	while (!uncovered.empty())
	{
		size_t best = 0;
		int best_count = 0;
		for (size_t i = 0; i < coverage.size(); i++)
		{
			int count = 0;
			for (const auto& pair : coverage[i])
			{
				count += uncovered.contains(pair);
			}

			if (count > best_count)
			{
				best = i;
				best_count = count;
			}
		}

		selected[best] = true;
		for (const auto& pair : coverage[best])
		{
			uncovered.erase(pair);
		}
	}

	std::vector<test_case> result;
	for (size_t i = 0; i < cases.size(); i++)
	{
		if (selected[i])
		{
			result.push_back(std::move(cases[i]));
		}
	}

	return result;
}

/**
 * @brief Map an image case to the same profile and flags used by the CLI.
 *
 * @param item   The selected image case.
 *
 * @return The cache key for the codec context.
 */
static config_key get_config_key(
	const test_case& item
) {
	astcenc_profile profile = ASTCENC_PRF_LDR;
	if (item.image->profile == "ldrs")
	{
		profile = ASTCENC_PRF_LDR_SRGB;
	}
	else if (item.image->profile == "hdr")
	{
		profile = ASTCENC_PRF_HDR_RGB_LDR_A;
	}

	// The runner only decodes blocks it just encoded
	unsigned int flags = ASTCENC_FLG_SELF_DECOMPRESS_ONLY;
	if (item.image->format == "xy")
	{
		flags |= ASTCENC_FLG_MAP_NORMAL;
	}

	if (item.image->is_alpha_scaled)
	{
		flags |= ASTCENC_FLG_USE_ALPHA_WEIGHT;
	}

	return { profile, item.block, item.preset, flags };
}

/**
 * @brief Load a source image and calculate its exposure only on its first use.
 *
 * @param[in,out] cache   The image and context cache.
 * @param         path    The canonical source filename.
 *
 * @return The loaded image and its codec metadata.
 */
static loaded_image& get_image(
	test_cache& cache,
	const fs::path& path
) {
	auto [entry, is_new] = cache.images.try_emplace(path);
	auto& source = entry->second;
	if (is_new)
	{
		source.image = load_ncimage(path.string().c_str(), false, source.is_hdr, source.components);
		if (!source.image)
		{
			throw std::runtime_error("Cannot load source image " + path.string());
		}

		if (source.is_hdr)
		{
			source.exposure = compute_hdr_exposure(source.image.get());
		}
	}

	return source;
}

/**
 * @brief Check the result of a library API call.
 *
 * @param status      The library status code.
 * @param operation   The failed operation, if any.
 */
static void check_codec(
	astcenc_error status,
	const char* operation
) {
	if (status != ASTCENC_SUCCESS)
	{
		throw std::runtime_error(std::string(operation) + ": " + astcenc_get_error_string(status));
	}
}

/**
 * @brief Warm every worker for one second before timing begins.
 *
 * @param[in,out] workers   The shared codec workers.
 */
static void warm_up_workers(
	image_test_workers& workers
) {
	workers.run([](size_t index) {
		using clock = std::chrono::steady_clock;
		auto deadline = clock::now() + std::chrono::seconds(1);
		uint32_t state = static_cast<uint32_t>(index) + 1;
		volatile uint32_t sink;
		do
		{
			for (unsigned int i = 0; i < 4096; i++)
			{
				state ^= state << 13;
				state ^= state >> 17;
				state ^= state << 5;
			}

			// Keep every batch observable to the compiler
			sink = state;
		} while (clock::now() < deadline);

		(void)sink;
		return ASTCENC_SUCCESS;
	});
}

/**
 * @brief Allocate a context on its first use.
 *
 * @param[in,out] cache     The image and context cache.
 * @param         key       The requested codec configuration.
 * @param         threads   The worker count.
 *
 * @return The context for the requested config.
 */
static const cached_context& get_context(
	test_cache& cache,
	const config_key& key,
	int threads
) {
	auto entry = cache.contexts.find(key);
	if (entry != cache.contexts.end())
	{
		return entry->second;
	}

	const auto& [profile, block, preset, flags] = key;
	unsigned int x = 0;
	unsigned int y = 0;
	unsigned int z = 1;
	if (std::sscanf(block.c_str(), "%ux%ux%u", &x, &y, &z) < 2)
	{
		throw std::runtime_error("Invalid block size " + block);
	}

	size_t quality_index = std::ranges::find(qualities, preset) - qualities.begin();
	astcenc_config config;
	check_codec(astcenc_config_init(profile, x, y, z, efforts[quality_index], flags, &config),
	            "Configure codec");
	if (profile != ASTCENC_PRF_HDR_RGB_LDR_A)
	{
		config.flags |= ASTCENC_FLG_USE_DECODE_UNORM8;
	}

	if (flags & ASTCENC_FLG_USE_ALPHA_WEIGHT)
	{
		config.a_scale_radius = 1;
	}

	astcenc_context* context = nullptr;
	check_codec(astcenc_context_alloc(&config, threads, &context, nullptr), "Allocate codec context");
	auto result = cache.contexts.emplace(
	    key, cached_context { context_ptr(context, astcenc_context_free), config });
	return result.first->second;
}

/**
 * @brief Record quality and total time on the first run and time compression on every run.
 *
 * @param[in,out] result         The quality and timing results for this case.
 * @param         item           The selected case.
 * @param         source         The loaded source image.
 * @param         codec          The codec context and configuration for this case.
 * @param[in,out] workers        The shared codec workers.
 * @param         args           The sampling options.
 * @param         set            The image set name.
 * @param         encoder_name   The encoder label for kept images.
 *
 * @return The unrounded compression duration.
 */
static std::chrono::steady_clock::duration measure(
	image_result& result,
	const test_case& item,
	const loaded_image& source,
	const cached_context& codec,
	image_test_workers& workers,
	const options& args,
	const std::string& set,
	const std::string& encoder_name
) {
	double start = get_time();
	astcenc_image& image = *source.image;
	astcenc_context* context = codec.context.get();
	const astcenc_config& config = codec.config;
	bool is_normal = config.is_normal_map();
	astcenc_swizzle encode { ASTCENC_SWZ_R, ASTCENC_SWZ_G, ASTCENC_SWZ_B, ASTCENC_SWZ_A };
	astcenc_swizzle decode = encode;
	if (is_normal)
	{
		encode = { ASTCENC_SWZ_R, ASTCENC_SWZ_R, ASTCENC_SWZ_R, ASTCENC_SWZ_G };
		decode = { ASTCENC_SWZ_R, ASTCENC_SWZ_A, ASTCENC_SWZ_Z, ASTCENC_SWZ_1 };
	}

	bool is_overflow = false;
	size_t count_x = astc::get_block_count_safe(image.dim_x, config.block_x);
	size_t count_y = astc::get_block_count_safe(image.dim_y, config.block_y);
	size_t count_z = astc::get_block_count_safe(image.dim_z, config.block_z);
	size_t size = astc::mul_safe(count_x, count_y, is_overflow);
	size = astc::mul_safe(size, count_z, is_overflow);
	size = astc::mul_safe(size, 16, is_overflow);
	if (is_overflow)
	{
		throw std::runtime_error("Compressed image size overflow");
	}

	std::vector<uint8_t> compressed(size);
	auto coding_start = std::chrono::steady_clock::now();
	astcenc_error compress_status = workers.run([&](size_t id) {
		return astcenc_compress_image(context, &image, &encode,
		                              compressed.data(), compressed.size(), id);
	});

	check_codec(compress_status, "Compression");
	check_codec(astcenc_compress_reset(context), "Reset compression context");
	auto coding_duration = std::chrono::steady_clock::now() - coding_start;
	double coding_time = std::chrono::duration<double>(coding_duration).count();
	double pixels = static_cast<double>(image.dim_x) * image.dim_y * image.dim_z;
	constexpr double min_coding_time = 1.0e-6;
	double coding_rate = pixels / (std::max(coding_time, min_coding_time) * 1000000.0);

	if (result.runs != 0)
	{
		result.coding_time = std::min(result.coding_time, round_metric(coding_time));
		result.coding_rate = std::max(result.coding_rate, round_metric(coding_rate));
		result.runs++;
		return coding_duration;
	}

	int bitness = 8;
	if (config.is_hdr())
	{
		bitness = 16;
	}

	auto decoded = alloc_image(bitness, image.dim_x, image.dim_y, image.dim_z);
	if (!decoded)
	{
		throw std::runtime_error("Cannot allocate decoded image " + item.image->name);
	}

	astcenc_error decompress_status = workers.run([&](size_t id) {
		return astcenc_decompress_image(context, compressed.data(), compressed.size(),
		                                decoded.get(), &decode, id);
	});

	check_codec(decompress_status, "Decompression");
	check_codec(astcenc_decompress_reset(context), "Reset decompression context");

	image_error_metrics metrics = compute_error_metrics(
	    source.is_hdr, is_normal, static_cast<int>(source.components),
	    &image, decoded.get(), source.exposure - 2, source.exposure + 2);
	double psnr = metrics.psnr_rgb;
	double ssim = metrics.ssim_rgb;
	if (source.is_hdr)
	{
		psnr = metrics.mpsnr;
	}
	else if (item.image->format == "rgba")
	{
		psnr = metrics.psnr_rgba;
		ssim = metrics.ssim_rgba;
	}

	std::optional<double> mean_angular_error;
	if (is_normal)
	{
		mean_angular_error = round_metric(metrics.mean_angular_error);
	}

	if (args.is_keep_output)
	{
		fs::path directory = fs::path("Test/TestOutput") / set / item.image->format_dir /
		                     encoder_name / item.preset / item.block;
		fs::create_directories(directory);
		fs::path filename = directory / fs::path(item.image->name).stem();
		if (config.is_hdr())
		{
			filename += ".exr";
		}
		else
		{
			filename += ".png";
		}

		if (store_ncimage(decoded.get(), filename.string().c_str(), false))
		{
			throw std::runtime_error("Cannot save decoded image " + filename.string());
		}
	}

	double total_time = get_time() - start;
	result = {
		.block = item.block,
		.name = item.image->name,
		.psnr = std::max(0.0, round_metric(psnr)),
		.ssim = std::max(-1.0, round_metric(ssim)),
		.mean_angular_error = mean_angular_error,
		.total_time = round_metric(total_time),
		.coding_time = round_metric(coding_time),
		.coding_rate = round_metric(coding_rate),
		.runs = 1
	};

	return coding_duration;
}

/**
 * @brief Render an updating progress bar for a test set on stderr.
 *
 * @param runs_done     The completed sampling runs.
 * @param cases_done    The cases that reached both sampling targets.
 * @param cases_total   The total cases for the set.
 *
 * @return The width of the printed line.
 */
static size_t print_progress(
	uint64_t runs_done,
	size_t cases_done,
	size_t cases_total
) {
	constexpr size_t width = 30;
	size_t bars = width;
	if (cases_total != 0)
	{
		bars = width * cases_done / cases_total;
	}

	std::string line = std::format("[{}{}] {} runs, {}/{} cases", std::string(bars, '='),
	                               std::string(width - bars, ' '), runs_done, cases_done,
	                               cases_total);
	std::cerr << '\r' << line << std::flush;
	return line.size();
}

/**
 * @brief Measure and report a set for one quality preset.
 *
 * @param         cases          The full test plan for this set in report order.
 * @param         quality        The quality covered by this pass.
 * @param         set            The image set name.
 * @param         encoder_name   The label for reports and retained images.
 * @param         args           Image runner options.
 * @param         reference      The reference records, if comparison is enabled.
 * @param[in,out] cache          The source and context cache.
 * @param[in,out] workers        The shared codec workers.
 * @param[in,out] random         The shuffling engine.
 *
 * @return The measured records in report order.
 */
static std::vector<image_result> run_set(
	const std::vector<test_case>& cases,
	const std::string& quality,
	const std::string& set,
	const std::string& encoder_name,
	const options& args,
	const std::optional<std::vector<image_result>>& reference,
	test_cache& cache,
	image_test_workers& workers,
	std::mt19937& random
) {
	std::vector<const test_case*> selected;
	for (const auto& item : cases)
	{
		if (item.preset == quality)
		{
			selected.push_back(&item);
		}
	}

	std::vector<image_result> results(selected.size());
	std::vector<std::chrono::steady_clock::duration> coding_durations(selected.size());
	auto min_runs = static_cast<uint64_t>(std::max(1, args.repeats));
	uint64_t max_runs = 1;
	if (args.repeats != 0)
	{
		max_runs = 5 * min_runs;
	}

	constexpr auto target_coding_duration = std::chrono::milliseconds(300);
	auto is_case_complete = [&](size_t index) {
		uint64_t runs = results[index].runs;
		return (runs >= max_runs) ||
		       ((runs >= min_runs) && (coding_durations[index] >= target_coding_duration));
	};

	auto run_case = [&](size_t index) {
		const test_case& item = *selected[index];
		const auto& path = item.image->path;
		auto key = get_config_key(item);
		const auto& source = get_image(cache, path);
		const auto& context = get_context(cache, key, workers.count());
		bool is_complete;
		do
		{
			coding_durations[index] += measure(results[index], item, source, context, workers,
			                                   args, set, encoder_name);
			is_complete = is_case_complete(index);
		} while (!args.is_randomize && !is_complete);

		if (is_complete)
		{
			if (--cache.image_uses.at(path) == 0)
			{
				cache.images.erase(path);
			}

			if (--cache.context_uses.at(key) == 0)
			{
				cache.contexts.erase(key);
			}
		}

		return is_complete;
	};

	auto report_case = [&](size_t index) {
		auto& record = results[index];
		if (reference)
		{
			compare_result(record, *reference);
		}

		if (!args.is_hide_passing || (record.status != result_status::pass))
		{
			print_result(record, index + 1);
			std::cout << std::flush;
		}
	};

	if (!args.is_randomize)
	{
		for (size_t index = 0; index < selected.size(); index++)
		{
			if (!args.is_hide_passing)
			{
				const test_case& item = *selected[index];
				std::cout << "Running " << index + 1 << '/' << selected.size()
				          << ' ' << item.block << ' ' << item.image->name << " ... " << std::flush;
			}

			run_case(index);
			if (!args.is_hide_passing)
			{
				std::cout << '\r';
			}

			report_case(index);
		}

		return results;
	}

	std::vector<size_t> order(selected.size());
	std::iota(order.begin(), order.end(), size_t { 0 });
	uint64_t runs_done = 0;
	size_t cases_done = 0;
	size_t progress_width = 0;
	auto last_progress = std::chrono::steady_clock::now();
	if (!args.is_hide_passing)
	{
		progress_width = print_progress(runs_done, cases_done, selected.size());
	}

	while (!order.empty())
	{
		std::shuffle(order.begin(), order.end(), random);
		for (size_t index : order)
		{
			cases_done += run_case(index);
			runs_done++;

			if (!args.is_hide_passing)
			{
				auto now = std::chrono::steady_clock::now();
				if ((cases_done == selected.size()) ||
				    ((now - last_progress) >= std::chrono::milliseconds(100)))
				{
					progress_width = print_progress(runs_done, cases_done, selected.size());
					last_progress = now;
				}
			}
		}

		std::erase_if(order, is_case_complete);
	}

	if (progress_width != 0)
	{
		std::cerr << '\r' << std::string(progress_width, ' ') << '\r' << std::flush;
	}

	for (size_t index = 0; index < results.size(); index++)
	{
		report_case(index);
	}

	return results;
}

/**
 * @brief Get the version from a reference output label for the linked ISA.
 *
 * @param label   The requested encoder label.
 * @param isa     The instruction set linked into this binary.
 *
 * @return The reference version, or an empty view if the label is invalid.
 */
static std::string_view get_reference_version(
	std::string_view label,
	std::string_view isa
) {
	if (!label.starts_with("ref-"))
	{
		return {};
	}

	label.remove_prefix(4);
	size_t separator = label.find('-');
	if ((separator == std::string_view::npos) || (label.substr(separator + 1) != isa))
	{
		return {};
	}

	auto version = label.substr(0, separator);
	if (version == "main")
	{
		return version;
	}

	constexpr std::string_view digits = "0123456789";
	size_t dot = version.find_first_not_of(digits);
	if ((dot == std::string_view::npos) || (dot == 0) || (version[dot] != '.') ||
	    ((dot + 1) == version.size()) ||
	    (version.find_first_not_of(digits, dot + 1) != std::string_view::npos))
	{
		return {};
	}

	return version;
}

/**
 * @brief Discover available test sets and reference CSV labels.
 *
 * @param args   The validated command line options.
 *
 * @return The process exit status.
 */
static int run(
	const options& args
) {
	const fs::path root = fs::path("Test") / "Images";
	if (!fs::is_directory(root))
	{
		throw std::runtime_error("Run from the repository root containing Test/Images");
	}

	std::string isa = ASTCENC_IMAGE_TEST_ISA;
	auto reference_version = get_reference_version(args.encoder, isa);
	bool is_reference_output = !reference_version.empty();
	if ((args.encoder != isa) && !is_reference_output)
	{
		throw std::invalid_argument("This executable links " + isa + ". Use its variant or "
		                            "ref-<version>-" + isa + " as --encoder");
	}

	bool is_compare = args.reference != "rebuild";
	std::string reference_prefix;
	if (is_compare)
	{
		if (!args.reference.starts_with("ref-"))
		{
			throw std::invalid_argument("--reference: invalid choice: " + args.reference);
		}

		reference_prefix = "reference-" + args.reference.substr(4);
		bool is_available = false;
		for (const auto& entry : fs::recursive_directory_iterator(root))
		{
			if (!entry.is_regular_file())
			{
				continue;
			}

			for (const char* preset : qualities)
			{
				if (entry.path().filename() ==
				    ("astc_" + reference_prefix + '_' + preset + "_results.csv"))
				{
					is_available = true;
					break;
				}
			}

			if (is_available)
			{
				break;
			}
		}

		if (!is_available)
		{
			throw std::invalid_argument("--reference: invalid choice: " + args.reference);
		}
	}

	std::map<std::string, std::vector<test_image>> images;
	for (const auto& entry : fs::directory_iterator(root))
	{
		if (entry.is_directory() && ((args.set == "all") || (entry.path().filename() == args.set)))
		{
			images.emplace(entry.path().filename().string(), discover_images(entry.path(), args));
		}
	}

	if (images.empty() && (args.set != "all"))
	{
		throw std::invalid_argument("--test-set: invalid choice: " + args.set);
	}

	test_cache cache;
	std::map<std::string, std::vector<test_case>> plans;
	for (const auto& [set, source_images] : images)
	{
		auto plan = select_cases(source_images, args);
		for (const auto& item : plan)
		{
			size_t visits = std::count(args.presets.begin(), args.presets.end(), item.preset);
			cache.image_uses[item.image->path] += visits;
			cache.context_uses[get_config_key(item)] += visits;
		}

		plans.emplace(set, std::move(plan));
	}

	image_test_workers workers(args.threads);
	if (workers.count() < args.threads)
	{
		std::cerr << "WARNING: Using " << workers.count() << " of " << args.threads
		          << " requested codec workers\n";
	}

	if ((args.repeats != 0) && !cache.image_uses.empty())
	{
		warm_up_workers(workers);
	}

	std::mt19937 random;
	if (args.is_randomize)
	{
		random.seed(std::random_device {}());
	}

	std::string encoder_name = "astcenc-" + isa + "-main";
	std::string output_prefix = "develop-" + isa;
	if (is_reference_output)
	{
		encoder_name = "astcenc-" + isa + '-' + std::string(reference_version);
		output_prefix = "reference-" + args.encoder.substr(4);
	}

	size_t set_count = 0;
	result_counts overall;
	for (const auto& preset : args.presets)
	{
		for (const auto& [set, plan] : plans)
		{
			std::optional<std::vector<image_result>> reference;
			if (is_compare)
			{
				reference = read_results(root / set /
				                         ("astc_" + reference_prefix + '_' + preset + "_results.csv"),
				                         set);
			}

			if (set_count != 0)
			{
				std::cout << '\n';
			}

			std::string title = "Test Set: " + set + " / Encoder: " + encoder_name + " -" + preset;
			std::cout << title << '\n' << std::string(title.size(), '=') << std::endl;
			auto records = run_set(plan, preset, set, encoder_name, args, reference, cache,
			                       workers, random);

			fs::path directory = fs::path("TestOutput") / set;
			if (is_reference_output)
			{
				directory = root / set;
			}

			save_results(directory / ("astc_" + output_prefix + '_' + preset + "_results.csv"),
			             set, records, args.is_quality_update);
			if (is_compare)
			{
				auto counts = print_summary(records);
				overall.passes += counts.passes;
				overall.fails += counts.fails;
			}

			set_count++;
		}
	}

	if ((set_count > 1) && ((overall.passes != 0) || (overall.fails != 0)))
	{
		print_status("OVERALL STATUS", overall);
	}

	return static_cast<int>(overall.fails != 0);
}

/**
 * @brief Run the statically linked image test runner.
 *
 * @param argc   The argument count.
 * @param argv   The process arguments.
 *
 * @return The process exit status.
 */
int main(
	int argc,
	char** argv
) {
	try
	{
		options args = parse_options(argc, argv);
		if (args.is_help)
		{
			print_help();
			return 0;
		}

		if (args.is_version)
		{
			astcenc_print_header();
			return 0;
		}

		return run(args);
	}
	catch (const std::invalid_argument& error)
	{
		std::cerr << "astc_test_image: error: " << error.what() << '\n';
		return 2;
	}
	catch (const std::exception& error)
	{
		std::cerr << "astc_test_image: error: " << error.what() << '\n';
		return 1;
	}
}
