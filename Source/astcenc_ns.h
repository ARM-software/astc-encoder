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

/**
 * @brief Namespace control for multi-variant builds.
 *
 * Defining ASTCENC_NS places the codec in a named namespace, so that builds
 * for several SIMD ISAs can be linked into one binary without colliding.
 */

#if !defined(ASTCENC_NS_H_INCLUDED)
#define ASTCENC_NS_H_INCLUDED

#if defined(ASTCENC_NS)
#define ASTCENC_NS_BEGIN \
	namespace ASTCENC_NS \
	{
#define ASTCENC_NS_END }
#else
#define ASTCENC_NS_BEGIN
#define ASTCENC_NS_END
#endif

#endif
