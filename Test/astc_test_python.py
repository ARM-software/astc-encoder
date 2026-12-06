#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# -----------------------------------------------------------------------------
# Copyright 2020-2026 Arm Limited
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
The python test runner is designed to run some basic tests against the Python test code base.
'''

import io
from pathlib import Path
import re
import sys
import unittest
from unittest.mock import patch

import mypy
import mypy.api
import pycodestyle
import pylint
import pylint.lint
from pylint.reporters.text import TextReporter

from testlib.image import Color, Image


class ImageColorTests(unittest.TestCase):
    '''
    Check format-specific channel and alpha handling of ImageMagick output.
    '''

    def assert_image_color(self, name: str, raw: str, expected: Color) -> None:
        '''
        Check one decoded pixel without requiring an installed ImageMagick binary.

        Args:
            name: The source filename selecting the format correction.
            raw: The pixel text returned by ImageMagick.
            expected: The straight-alpha RGBA result.
        '''
        with patch('testlib.image.sp.run') as run:
            run.return_value.stdout = raw
            color = Image(Path(name)).get_colors((0, 0))

        self.assertEqual(color, expected)

    def test_dds_channels(self):
        '''
        Restore DDS channel order while retaining alpha for either extension case.
        '''
        for name in ('image.dds', 'image.DDS'):
            self.assert_image_color(name, 'srgba(51,102,153,0.5)', (0.6, 0.4, 0.2, 0.5))

    def test_exr_alpha(self):
        '''
        Unpremultiply EXR RGB, including HDR values, and handle transparent pixels safely.
        '''
        cases = (
            ('rgba(25%,12.5%,0%,0.5)', (0.5, 0.25, 0.0, 0.5)),
            ('rgba(200%,25%,0%,0.5)', (4.0, 0.5, 0.0, 0.5)),
            ('rgba(25%,12.5%,0%,1)', (0.25, 0.125, 0.0, 1.0)),
            ('rgba(0,0,0,0)', (0.0, 0.0, 0.0, 0.0)),
        )

        for name in ('image.exr', 'image.EXR'):
            for raw, expected in cases:
                self.assert_image_color(name, raw, expected)

    def test_other_formats(self):
        '''
        Preserve channel order and straight alpha for other image formats.
        '''
        for name in ('image.png', 'image.hdr'):
            self.assert_image_color(name, 'srgba(51,102,153,0.5)', (0.2, 0.4, 0.6, 0.5))


class PythonTests(unittest.TestCase):
    '''
    Some basic Python static analysis and style checks.
    '''

    def test_pylint(self):
        '''
        Run pylint over the codebase.
        '''
        # Run Pylint
        stream = io.StringIO()
        reporter = TextReporter(stream)
        pylint.lint.Run(['./Test'], reporter, False)
        output = stream.getvalue()

        # Write the Pylint log
        with open('pylint.log', 'w', encoding='utf-8') as handle:
            handle.write(output)

        # Analyze the results
        pattern = re.compile(r'Your code has been rated at (.*?)/10')
        match = pattern.search(output)
        self.assertIsNotNone(match, f'Pylint did not report a score:\n{output}')
        score = float(match.group(1))

        # This target is currently low but we will increase over time
        self.assertGreaterEqual(score, 9.95, f'Found Pylint score regression:\n{output}')

    def test_pycodestyle(self):
        '''
        Run pycodestyle over the codebase.
        '''
        style = pycodestyle.StyleGuide(config_file='setup.cfg')

        # Write the Pycodestyle log
        with open('pycodestyle.log', 'w', encoding='utf-8') as handle:
            # Redirect stdout to file so we can capture output
            old_stdout = sys.stdout
            sys.stdout = handle

            result = style.check_files(['./Test'])

            # Restore stdout
            sys.stdout = old_stdout

        self.assertEqual(result.total_errors, 0, 'Found pycodestyle warnings or errors.')

    def test_mypy(self):
        '''
        Run mypy over the codebase.
        '''
        # pylint: disable=c-extension-no-member
        result = mypy.api.run(['./Test'])

        # Write the mypy log
        if result[0]:
            with open('mypy.log', 'w', encoding='utf-8') as handle:
                handle.write(result[0])

            # Extract actual result lines from the log
            lines = result[0].splitlines()
            error_lines = []

            for line in lines:
                # Skip lines that are just status
                if line.startswith('Success'):
                    continue

                if line.startswith('Found'):
                    continue

                error_lines.append(line)

            self.assertEqual(len(error_lines), 0, 'Found mypy warnings or errors.')

        self.assertFalse(bool(result[1]), 'mypy failed to run.')


def main():
    '''
    The main function.

    Return:
        int: The process return code.
    '''
    results = unittest.main(exit=False)

    return 0 if results.result.wasSuccessful() else 1


if __name__ == '__main__':
    sys.exit(main())
