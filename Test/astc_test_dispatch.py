#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# -----------------------------------------------------------------------------
# Copyright 2026 Arm Limited
#
# Licensed under the Apache License, Version 2.0 (the "License"); you may not
# use this file except in compliance with the License. You may obtain a copy
# of the License at:
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS, WITHOUT
# WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied. See the
# License for the specific language governing permissions and limitations
# under the License.
# -----------------------------------------------------------------------------
'''
This script checks that a runtime dispatch build gives the same results as the single-backend
builds it selects between.

Dispatch binaries pick a SIMD backend from the host CPU, so the backend that runs is not known
until the binary starts. Builds are invariant, which means every backend must produce the same
compressed data for the same input, and this script is what holds dispatch to that promise. A
backend that is wired up incorrectly, or a context that is handed to the wrong variant, shows up
here as a file that differs.

Compression and decompression are both tested, because they dispatch through separate entry
points. Reference binaries that the host cannot run are skipped, as a test machine is not required
to support every backend that was built.
'''

import argparse
import filecmp
from pathlib import Path
import re
import subprocess as sp
import sys
import tempfile

# Images, block sizes, and quality levels to compress. These are chosen to cover the LDR, sRGB,
# normal map, and HDR paths, as each uses a different part of the codec.
TEST_CASES = [
    ('-cl', 'LDR-RGB/ldr-rgb-00.png', '4x4', ['-fast']),
    ('-cl', 'LDR-RGB/ldr-rgb-01.png', '6x6', ['-medium']),
    ('-cl', 'LDR-RGBA/ldr-rgba-00.png', '8x8', ['-thorough']),
    ('-cl', 'LDR-XY/ldr-xy-00.png', '6x6', ['-medium', '-normal']),
    ('-cs', 'LDRS-RGBA/ldrs-rgba-00.png', '5x5', ['-medium']),
    ('-ch', 'HDR-RGB/hdr-rgb-00.hdr', '6x6', ['-medium']),
    ('-cH', 'HDR-RGBA/hdr-rgba-rgba16.ktx', '6x6', ['-fast']),
]

VERSION_PATTERN = re.compile(r'^astcenc v\S+\s*,\s*\d+-bit (\S+)')


def run_binary(binary: Path, arguments: list[str]) -> sp.CompletedProcess:
    '''
    Run a binary, capturing its output.

    Args:
        binary: The path of the binary to run.
        arguments: The command line arguments to pass.

    Return:
        The completed process.
    '''
    return sp.run([str(binary)] + arguments, check=False, universal_newlines=True,
                  stdout=sp.PIPE, stderr=sp.STDOUT)


def is_runnable(binary: Path) -> bool:
    '''
    Test whether a binary can run on this host.

    Builds can contain backends that the test machine does not implement, such as an AVX-512 build
    running on a host without AVX-512. Those binaries fault on startup rather than reporting an
    error, so the result of this check decides whether a binary is tested or skipped.

    Args:
        binary: The path of the binary to test.

    Return:
        True if the binary ran, False if it did not.
    '''
    try:
        return run_binary(binary, ['-help']).returncode == 0
    except OSError:
        return False


def get_backend(binary: Path) -> str:
    '''
    Find the SIMD backend that a binary reports in its header.

    Args:
        binary: The path of the binary to query.

    Return:
        The backend name, or an empty string if the header could not be parsed.
    '''
    for line in run_binary(binary, ['-help']).stdout.splitlines():
        match = VERSION_PATTERN.match(line.strip())
        if match:
            return match.group(1)

    return ''


def compress(binary: Path, case: tuple, images: Path, output: Path) -> bool:
    '''
    Compress one test case.

    Args:
        binary: The path of the binary to run.
        case: The operation, image, block size, and quality arguments to use.
        images: The directory holding the test images.
        output: The file to write.

    Return:
        True on success, False on failure.
    '''
    operation, image, block_size, quality = case
    arguments = [operation, str(images / image), str(output), block_size] + quality + ['-silent']

    result = run_binary(binary, arguments)
    if result.returncode != 0:
        print(f'ERROR: {binary} failed to compress {image}:')
        print(result.stdout)
        return False

    return True


def decompress(binary: Path, operation: str, source: Path, output: Path) -> bool:
    '''
    Decompress one compressed image.

    Args:
        binary: The path of the binary to run.
        operation: The compression operation the source was created with.
        source: The compressed file to read.
        output: The file to write.

    Return:
        True on success, False on failure.
    '''
    # Decompression uses the color profile the image was compressed with, so map the compression
    # operation onto its matching decompression operation.
    operation = operation.replace('-c', '-d', 1)
    result = run_binary(binary, [operation, str(source), str(output), '-silent'])
    if result.returncode != 0:
        print(f'ERROR: {binary} failed to decompress {source}:')
        print(result.stdout)
        return False

    return True


def case_name(case: tuple) -> str:
    '''
    Build a readable name for one test case.

    Args:
        case: The operation, image, block size, and quality arguments to use.

    Return:
        The name of the case.
    '''
    _, image, block_size, quality = case
    return f'{Path(image).stem}-{block_size}{"".join(quality)}'


def compare_case(reference: Path, dispatch: Path, case: tuple,
                 images: Path, directory: Path, index: int) -> bool:
    '''
    Compare one test case between a reference binary and the dispatch binary.

    Args:
        reference: The path of the reference binary.
        dispatch: The path of the dispatch binary.
        case: The operation, image, block size, and quality arguments to use.
        images: The directory holding the test images.
        directory: The directory to write intermediate files into.
        index: The index of this case, used to name intermediate files.

    Return:
        True if the two binaries agree, False if they do not.
    '''
    operation = case[0]
    name = case_name(case)

    compressed = [directory / f'{tag}-{index}.astc' for tag in ('ref', 'disp')]
    for binary, output in zip((reference, dispatch), compressed):
        if not compress(binary, case, images, output):
            return False

    if not filecmp.cmp(compressed[0], compressed[1], shallow=False):
        print(f'ERROR: compressed data differs for {name}')
        return False

    # Decompress what the reference compressed with both binaries, so that a difference can only
    # come from the decompressor and not from the data it was given.
    suffix = 'exr' if operation in ('-ch', '-cH') else 'png'
    decompressed = [directory / f'{tag}-{index}.{suffix}' for tag in ('ref', 'disp')]
    for binary, output in zip((reference, dispatch), decompressed):
        if not decompress(binary, operation, compressed[0], output):
            return False

    if not filecmp.cmp(decompressed[0], decompressed[1], shallow=False):
        print(f'ERROR: decompressed image differs for {name}')
        return False

    print(f'    PASS: {name}')
    return True


def parse_command_line() -> argparse.Namespace:
    '''
    Parse the command line.

    Return:
        The parsed command line.
    '''
    parser = argparse.ArgumentParser()

    parser.add_argument(
        '--dispatch', required=True, type=Path,
        help='the runtime dispatch binary to test')

    parser.add_argument(
        '--reference', required=True, type=Path, nargs='+', metavar='BINARY',
        help='the single-backend binaries to compare against')

    parser.add_argument(
        '--images', type=Path, default=Path('./Test/Images/Small'),
        help='the directory holding the test images')

    return parser.parse_args()


def main() -> int:
    '''
    The main function.

    Return:
        The process return code.
    '''
    args = parse_command_line()

    if not is_runnable(args.dispatch):
        print(f'ERROR: {args.dispatch} did not run on this host')
        return 1

    backend = get_backend(args.dispatch)
    if not backend:
        print(f'ERROR: {args.dispatch} did not report a backend')
        return 1

    print(f'Dispatch binary selected the {backend} backend')

    failures = 0
    tested = 0

    with tempfile.TemporaryDirectory() as directory:
        for reference in args.reference:
            if not is_runnable(reference):
                print(f'\nSkipping {reference}: host does not support this backend')
                continue

            print(f'\nComparing against {reference} ({get_backend(reference)}):')
            tested += 1

            for index, case in enumerate(TEST_CASES):
                if not compare_case(reference, args.dispatch, case,
                                    args.images, Path(directory), index):
                    failures += 1

    if not tested:
        print('\nERROR: No reference binary could run on this host')
        return 1

    if failures:
        print(f'\nFAIL: {failures} comparisons differ; dispatch is not invariant')
        return 1

    print('\nPASS: Dispatch matches every reference backend')
    return 0


if __name__ == '__main__':
    sys.exit(main())
