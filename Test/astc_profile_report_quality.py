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
Plot KodakMnt RGB compression throughput or time against PSNR or RMSE across quality settings.

Defaults to the AVX2 build, 12 threads, and every square block size up to 8x8:
4x4, 5x5, 6x6, and 8x8. Quality settings advance from 0 to 95 in steps of 5,
followed by every integer from 96 to 100. Use --block-sizes all for all 14
supported 2D block sizes, square for every square footprint up to 12x12, or
provide a list of footprints. Use --qualities to override the numeric quality
settings.

Plots measured coding throughput in MTex/s on a logarithmic horizontal axis
by default. Use --x-metric time for mean compression time in seconds and
--x-scale linear for a linear horizontal axis. Use --y-metric rmse for RGB RMSE
on the 0 to 255 scale instead of PSNR in dB. RMSE is derived from the reported
RGB PSNR. All measurements use LDR linear test mode (-tl) with UNORM8 output,
regardless of the plot metrics.

Curves connect every measured quality setting. Marker shapes identify the
named presets at qualities 0, 20, 60, 95, 98, and 100 when those samples are
present. Separate legends show block size colors and preset marker shapes.

Invocations run serially, with one warmup and up to ten measured runs per case.
Sampling stops when the mean coding time's nominal 95% confidence interval is
within +/-1% of the mean, after at least four runs with the default run limit.
Give the script exclusive use of the machine during measurement.

Saves a PNG and a JSON file with the same stem, including input hashes and raw
samples. Use --input to replot a saved JSON file without running the codec;
--x-metric, --y-metric, and --x-scale control the new plot, and --block-sizes and
--qualities filter the saved points. Omitted filters reuse all saved
selections. Sampling and codec options do not apply when replotting. The JSON
retains the full measurements. Plot styling and default block colors match
the other reporting scripts.

Examples:
    python3 Test/astc_profile_report_quality.py --block-sizes 4x4 6x6
    python3 Test/astc_profile_report_quality.py --block-sizes square
    python3 Test/astc_profile_report_quality.py --block-sizes all --y-metric rmse
    python3 Test/astc_profile_report_quality.py --input x_profiles/quality-rgb.json --y-metric rmse
    python3 Test/astc_profile_report_quality.py --input x_profiles/quality-rgb.json \\
        --x-metric time --y-metric psnr --output x_profiles/quality-rgb-time.png
'''

import argparse
from dataclasses import asdict
import json
import math
import os
from pathlib import Path
import statistics
import sys
from typing import Any

from matplotlib.lines import Line2D
from PIL import Image

from astc_profile_report import ANNOTATION_COLOR, BLOCK_COLORS, CONFIDENCE, PRECISION
from astc_profile_report import PLOT_WIDTH, new_figure
from testlib.profile import binary_metadata, collect_precision_samples, fingerprint
from testlib.profile import PROFILE_ERRORS, report_error


ROOT = Path(__file__).resolve().parent.parent
BLOCK_SIZES = ('4x4', '5x4', '5x5', '6x5', '6x6', '8x5', '8x6', '8x8',
               '10x5', '10x6', '10x8', '10x10', '12x10', '12x12')
DEFAULT_BLOCK_SIZES = ('4x4', '5x5', '6x6', '8x8')
DEFAULT_QUALITIES = (*range(0, 96, 5), *range(96, 101))
PRESETS = {
    0: ('fastest', 'o'),
    20: ('fast', 'v'),
    60: ('medium', '^'),
    95: ('thorough', 's'),
    98: ('verythorough', 'D'),
    100: ('exhaustive', 'P'),
}
PRESET_MARKER_SIZE = 8
PRESET_MARKER_EDGE_WIDTH = 1.0
COLORS = {
    '4x4': BLOCK_COLORS['4x4'][1],
    '5x4': '#b8a3ca',
    '5x5': '#8767a5',  # Match the RDO report's purple
    '6x5': BLOCK_COLORS['6x6'][0],
    '6x6': BLOCK_COLORS['6x6'][1],
    '8x5': BLOCK_COLORS['8x8'][0],
    '8x6': '#69b4a2',
    '8x8': BLOCK_COLORS['8x8'][1],
    '10x5': '#c7ce94',
    '10x6': '#a7b46b',
    '10x8': '#879943',
    '10x10': '#687f2e',
    '12x10': '#d890a2',
    '12x12': '#ac4f6c',
}


def parse_command_line(arguments: list[str] | None = None) -> argparse.Namespace:
    '''
    Parse and validate block sizes, numeric quality settings, and plot options.

    Args:
        arguments: The arguments to parse, or None to use the process command line.

    Return:
        The validated arguments with expanded selections, or None for omitted replot filters.
    '''
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--binary', default=str(ROOT / 'bin/astcenc-avx2'))
    parser.add_argument('--image', type=Path,
                        default=ROOT / 'Test/Images/KodakMnt/LDR-RGB/ldr-rgb-montage.png')
    parser.add_argument('--block-sizes', nargs='+', choices=('all', 'square', *BLOCK_SIZES),
                        metavar='BLOCK',
                        help='Footprints to plot, all for every 2D footprint, '
                             'or square for 4x4 5x5 6x6 8x8 10x10 12x12 '
                             '(default: 4x4 5x5 6x6 8x8; with --input: all saved)')
    parser.add_argument('--qualities', nargs='+', type=int,
                        metavar='QUALITY',
                        help='Numeric quality settings in [0, 100] '
                             '(default: 0 to 95 in steps of 5, then 96 to 100; '
                             'with --input: all saved)')
    parser.add_argument('--runs', type=int, default=10,
                        help='Maximum measured runs per case (default: %(default)s)')
    parser.add_argument('--warmups', type=int, default=1,
                        help='Warmup runs per case (default: %(default)s)')
    parser.add_argument('--threads', type=int, default=12,
                        help='Codec threads (default: %(default)s)')
    parser.add_argument('--x-metric', choices=('throughput', 'time'), default='throughput',
                        help='Compression throughput in MTex/s (default) or time in seconds')
    parser.add_argument('--y-metric', choices=('psnr', 'rmse'), default='psnr',
                        help='RGB PSNR in dB (default) or RMSE on the 0 to 255 scale')
    parser.add_argument('--x-scale', choices=('log', 'linear'), default='log',
                        help='Horizontal axis scale (default: %(default)s)')
    parser.add_argument('--output', type=Path, default=ROOT / 'x_profiles/quality-rgb.png')
    parser.add_argument('--input', type=Path,
                        help='Replot saved JSON measurements without encoding')
    args = parser.parse_args(arguments)
    if args.input is None:
        if args.block_sizes is None:
            args.block_sizes = list(DEFAULT_BLOCK_SIZES)

        if args.qualities is None:
            args.qualities = list(DEFAULT_QUALITIES)

    if args.runs < 1:
        parser.error('--runs must be positive')

    if (args.threads < 1) or (args.warmups < 0):
        parser.error('--threads must be positive; --warmups cannot be negative')

    if args.qualities is not None:
        if any((quality < 0) or (quality > 100) for quality in args.qualities):
            parser.error('--qualities must be integers from 0 to 100')

        args.qualities = sorted(set(args.qualities))

    if args.output.suffix.lower() != '.png':
        parser.error('--output must be a PNG path')

    if args.block_sizes is not None:
        block_sizes: list[str] = []
        for selection in args.block_sizes:
            if selection == 'all':
                block_sizes.extend(BLOCK_SIZES)
            elif selection == 'square':
                block_sizes.extend(block for block in BLOCK_SIZES
                                   if block.split('x')[0] == block.split('x')[1])
            else:
                block_sizes.append(selection)

        args.block_sizes = list(dict.fromkeys(block_sizes))

    return args


def measure_sweep(args: argparse.Namespace) -> dict[str, Any]:
    '''
    Measure every selected footprint and numeric quality setting serially.

    Args:
        args: The binary, image, footprints, quality settings, and sampling configuration.

    Return:
        Input metadata, sampling settings, and per-case throughput, PSNR, and raw samples.

    Raises:
        ValueError: A measurement lacks RGB PSNR, or an input changes during the sweep.
    '''
    binary = binary_metadata(args.binary)
    image_path = args.image.expanduser().resolve()
    with Image.open(image_path) as image:
        width, height = image.size

    data: dict[str, Any] = {
        'report_type': 'astc-performance-quality',
        'binary': binary,
        'image': {'path': str(image_path), 'sha256': fingerprint(image_path),
                  'width': width, 'height': height},
        'block_sizes': args.block_sizes,
        'qualities': args.qualities,
        'threads': args.threads,
        'runs': args.runs,
        'warmups': args.warmups,
        'confidence': CONFIDENCE,
        'precision': PRECISION,
        'cases': [],
    }
    for block in args.block_sizes:
        for quality in args.qualities:
            print(f'{block}, quality {quality}: encoding', flush=True)
            arguments = ['-tl', str(image_path), os.devnull, block, str(quality),
                         '-j', str(args.threads)]
            samples = collect_precision_samples(
                {'codec': binary['path']}, arguments, args.runs, args.warmups,
                CONFIDENCE, PRECISION)
            results = [sample.results['codec'] for sample in samples.rounds]
            if any('PSNR (LDR-RGB)' not in result.quality for result in results):
                raise ValueError('Codec did not report RGB PSNR')

            seconds = statistics.mean(result.time for result in results)
            psnr = statistics.mean(result.quality['PSNR (LDR-RGB)'] for result in results)
            rate = width * height / seconds / 1_000_000
            data['cases'].append({'block': block, 'quality': quality,
                                  'coding_seconds': seconds, 'throughput_mtex_s': rate,
                                  'psnr_db': psnr, 'samples': asdict(samples)})
            print(f'  {rate:.4f} MTex/s, {psnr:.4f} dB', flush=True)

    for metadata in (binary, data['image']):
        if fingerprint(Path(metadata['path'])) != metadata['sha256']:
            raise ValueError(f'Input changed during measurement: {metadata["path"]}')

    return data


def plot_report(data: dict[str, Any], args: argparse.Namespace) -> None:
    '''
    Plot measured compression performance and RGB quality using the shared report styling.

    Args:
        data: The saved input metadata and measured cases.
        args: The block and quality filters, axis metrics, horizontal scale, and output path.

    Raises:
        ValueError: No measurements match the selected block sizes and quality settings.
    '''
    block_sizes = data['block_sizes']
    if args.block_sizes is not None:
        block_sizes = args.block_sizes

    qualities = data['qualities']
    if args.qualities is not None:
        qualities = args.qualities

    cases = [case for case in data['cases']
             if (case['block'] in block_sizes) and (case['quality'] in qualities)]
    if not cases:
        raise ValueError('No measurements match the selected block sizes and quality settings')

    figure, axes = new_figure((12, 7.5), 1)
    ax = axes[0]
    for block in block_sizes:
        points = sorted((case for case in cases if case['block'] == block),
                        key=lambda case: case['quality'])
        if not points:
            continue

        if args.x_metric == 'time':
            performance = [case['coding_seconds'] for case in points]
        else:
            performance = [case['throughput_mtex_s'] for case in points]

        scores = [case['psnr_db'] for case in points]
        if args.y_metric == 'rmse':
            scores = [255.0 * math.pow(10.0, -score / 20.0) for score in scores]

        color = COLORS[block]
        ax.plot(performance, scores, '-', color=color, linewidth=2, label=block)
        for index, case in enumerate(points):
            if case['quality'] in PRESETS:
                ax.scatter(performance[index], scores[index], facecolor='white', edgecolor=color,
                           linewidths=PRESET_MARKER_EDGE_WIDTH, s=PRESET_MARKER_SIZE ** 2,
                           marker=PRESETS[case['quality']][1], zorder=3)

    image_name = Path(data['image']['path']).stem
    figure.suptitle(f'{image_name} · Performance / quality sweep',
                    fontsize=22, fontweight='bold', y=0.97)
    ax.set_title(f'{Path(data["binary"]["path"]).name} · LDR RGB · '
                 f'{data["threads"]} threads', fontsize=12, color=ANNOTATION_COLOR, pad=16)
    ax.set_xscale(args.x_scale)
    if args.x_metric == 'time':
        ax.set_xlabel('Compression time (s, lower is faster)', fontsize=12)
    else:
        ax.set_xlabel('Compression throughput (MTex/s, higher is faster)', fontsize=12)

    if args.y_metric == 'rmse':
        ax.set_ylabel('RGB RMSE (0–255 scale, lower is better)', fontsize=12)
    else:
        ax.set_ylabel('RGB PSNR (dB, higher is better)', fontsize=12)

    ax.grid(alpha=0.25)
    ax.set_axisbelow(True)
    ax.spines[['top', 'right']].set_visible(False)
    ax.margins(x=0.06, y=0.08)
    ax.legend(title='ASTC block size', frameon=False)
    qualities = sorted({case['quality'] for case in cases})
    preset_handles = [
        Line2D([], [], color=ANNOTATION_COLOR, marker=marker, linestyle='None',
               markerfacecolor='white', markeredgewidth=PRESET_MARKER_EDGE_WIDTH,
               markersize=PRESET_MARKER_SIZE,
               label=f'{name} ({quality})')
        for quality, (name, marker) in PRESETS.items() if quality in qualities
    ]
    if preset_handles:
        figure.legend(handles=preset_handles, frameon=False,
                      loc='lower center', bbox_to_anchor=(0.5, 0.065), ncol=len(preset_handles),
                      fontsize=9)

    figure.text(0.5, 0.035,
                f'{len(qualities)} quality settings · '
                'Performance uses mean coding time; warmups excluded',
                ha='center', fontsize=10, color=ANNOTATION_COLOR)
    figure.subplots_adjust(left=0.10, right=0.97, bottom=0.18, top=0.84)
    figure.savefig(args.output, dpi=PLOT_WIDTH / figure.get_figwidth())
    print(f'Saved graph to {args.output}')


def main() -> int:
    '''
    Measure a quality sweep or reuse saved measurements, then save the report.

    Return:
        Zero on success, one on failure, or 130 on interruption.
    '''
    args = parse_command_line()
    try:
        if args.input is not None:
            data = json.loads(args.input.read_text(encoding='utf-8'))
            if ((not isinstance(data, dict)) or
                    (data.get('report_type') != 'astc-performance-quality')):
                raise ValueError('Input is not a performance / quality report JSON file')
        else:
            data = measure_sweep(args)

        args.output.parent.mkdir(parents=True, exist_ok=True)
        raw_path = args.output.with_suffix('.json')
        if (args.input is None) or (raw_path.resolve() != args.input.resolve()):
            raw_path.write_text(json.dumps(data, indent=2, allow_nan=False) + '\n',
                                encoding='utf-8')
            print(f'Saved measurements to {raw_path}')

        plot_report(data, args)
    except KeyboardInterrupt:
        print('\nBenchmark interrupted', file=sys.stderr)
        return 130
    except PROFILE_ERRORS as error:
        return report_error(error)

    return 0


if __name__ == '__main__':
    sys.exit(main())
