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
This script checks that codec libraries built for different SIMD ISAs define disjoint sets of
symbols, so several of them can be linked into one binary for runtime ISA selection.

Each ISA build compiles the whole codec, and internal types such as image_block are padded and
aligned to the vector width of that build, so two variants declare the same functions with
incompatible layouts. If both define a symbol the linker silently keeps one definition and
discards the other, giving a binary that reads structures at the wrong alignment with no
diagnostic at all. Builds avoid this by placing each variant in its own namespace, and this
script guards that property.

Symbols with weak linkage are ignored. They come from the standard library, are identical in
every variant, and are meant to be merged by the linker.
'''

import argparse
import itertools
import re
import subprocess as sp
import sys


def get_strong_symbols(lib: str) -> set[str]:
    '''
    Find the strongly defined global symbols in a library.

    Args:
        lib: The path of the library to inspect.

    Return:
        The set of strongly defined global symbol names.
    '''
    # The Mach-O nm reports weak symbols with the same type letter as strong ones, so ask for the
    # verbose format which names the linkage. GNU nm has no -m, so fall back to the type letters,
    # where W and V indicate weak linkage.
    try:
        result = sp.run(['nm', '-m', '-g', '--defined-only', lib],
                        check=True, universal_newlines=True,
                        stdout=sp.PIPE, stderr=sp.DEVNULL)

        symbols = set()
        for line in result.stdout.splitlines():
            if not line.strip() or line.endswith(':'):
                continue
            if 'weak' in line or 'undefined' in line:
                continue
            symbols.add(line.split()[-1])

        return symbols

    except sp.CalledProcessError:
        pass

    result = sp.run(['nm', '-g', '--defined-only', lib],
                    check=True, universal_newlines=True,
                    stdout=sp.PIPE, stderr=sp.DEVNULL)

    symbols = set()
    for line in result.stdout.splitlines():
        match = re.match(r'^\s*[0-9a-fA-F]*\s+([A-Za-z])\s+(\S+)$', line)
        if match and match.group(1) not in 'WVwv':
            symbols.add(match.group(2))

    return symbols


def parse_command_line() -> argparse.Namespace:
    '''
    Parse the command line.

    Return:
        The parsed command line.
    '''
    parser = argparse.ArgumentParser()

    parser.add_argument(
        'libs', nargs='+', metavar='lib',
        help='the ISA variant libraries to compare')

    return parser.parse_args()


def main() -> int:
    '''
    The main function.

    Return:
        The process return code.
    '''
    args = parse_command_line()

    if len(args.libs) < 2:
        print('ERROR: Provide at least two libraries to compare')
        return 1

    symbols = {lib: get_strong_symbols(lib) for lib in args.libs}
    for lib, found in symbols.items():
        print(f'{lib}: {len(found)} strong symbols')

    failed = False
    for one, two in itertools.combinations(args.libs, 2):
        shared = sorted(symbols[one] & symbols[two])
        if not shared:
            continue

        failed = True
        print(f'\nERROR: {one} and {two} share {len(shared)} symbols:')
        for symbol in shared[:20]:
            print(f'    {symbol}')

        if len(shared) > 20:
            print(f'    ... and {len(shared) - 20} more')

    if failed:
        print('\nVariants are not isolated; check new globals are inside ASTCENC_NS_BEGIN.')
        return 1

    print('\nPASS: All variants define disjoint symbols')
    return 0


if __name__ == '__main__':
    sys.exit(main())
