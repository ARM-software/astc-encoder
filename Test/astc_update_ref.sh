#!/bin/bash

if [[ $1 == main ]]; then
    binary_path=./build/Source
elif [[ $1 =~ ^[0-9]+\.[0-9]+$ ]]; then
    binary_path=./Binaries/$1
else
    echo "ERROR: Specify 'main' or a release version such as '5.7'" >&2
    exit 1
fi

echo "Generating new ref-$1 results"

if [[ ! -d $binary_path ]]; then
    echo "ERROR: Binary directory not found: $binary_path" >&2
    exit 1
fi

echo "Using binaries from $binary_path"
echo

# ==================================================================================================
# Modes used for profiling

# Arm modes

#$binary_path/astc_test_image-sve2_256 --test-set all --block-size all --test-quality all --repeats 8 --reference rebuild --encoder ref-$1-sve2_256 -j 8
#$binary_path/astc_test_image-sve2_128 --test-set all --block-size all --test-quality all --repeats 8 --reference rebuild --encoder ref-$1-sve2_128 -j 8
#$binary_path/astc_test_image-sve_256 --test-set all --block-size all --test-quality all --repeats 8 --reference rebuild --encoder ref-$1-sve_256 -j 8
#$binary_path/astc_test_image-sve_128 --test-set all --block-size all --test-quality all --repeats 8 --reference rebuild --encoder ref-$1-sve_128 -j 8
#$binary_path/astc_test_image-neon --test-set all --block-size all --test-quality all --repeats 8 --reference rebuild --encoder ref-$1-neon -j 8

# x86-64 modes

#$binary_path/astc_test_image-avx512 --test-set all --block-size all --test-quality all --repeats 8 --reference rebuild --encoder ref-$1-avx512 -j 8
#$binary_path/astc_test_image-avx2 --test-set all --block-size all --test-quality all --repeats 8 --reference rebuild --encoder ref-$1-avx2 -j 8
#$binary_path/astc_test_image-sse4.1 --test-set all --block-size all --test-quality all --repeats 8 --reference rebuild --encoder ref-$1-sse4.1 -j 8

# ==================================================================================================
# Modes used for updating reference scores in GitHub

# This only updates changed quality scores to reduce diff size for GitHub PRs, because GitHub
# doesn't validate performance.

$binary_path/astc_test_image-avx2 --test-set Small --block-size all --test-quality all --repeats 0 --reference rebuild --encoder ref-$1-avx2 -j 8 --quality-update
