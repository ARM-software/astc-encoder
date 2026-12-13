#  SPDX-License-Identifier: Apache-2.0
#  ----------------------------------------------------------------------------
#  Copyright 2020-2025 Arm Limited
#
#  Licensed under the Apache License, Version 2.0 (the "License"); you may not
#  use this file except in compliance with the License. You may obtain a copy
#  of the License at:
#
#      http://www.apache.org/licenses/LICENSE-2.0
#
#  Unless required by applicable law or agreed to in writing, software
#  distributed under the License is distributed on an "AS IS" BASIS, WITHOUT
#  WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied. See the
#  License for the specific language governing permissions and limitations
#  under the License.
#  ----------------------------------------------------------------------------

# Overwrite the LTO flags to force fat LTO; worth 3-4% performance
# See https://gitlab.kitware.com/cmake/cmake/-/issues/16808
if(CMAKE_CXX_COMPILER_ID MATCHES "Clang" AND ${ASTCENC_CLI})
    set(CMAKE_CXX_COMPILE_OPTIONS_IPO "-flto")
endif()

if(CMAKE_CXX_COMPILER_ID MATCHES "GNU" AND ${ASTCENC_CLI})
    set(CMAKE_CXX_COMPILE_OPTIONS_IPO "-flto=auto")
endif()

if(${ASTCENC_DECOMPRESSOR})
    set(ASTCENC_CODEC dec)
else()
    set(ASTCENC_CODEC enc)
endif()

set(ASTCENC_ARTIFACTS native none sve2_256 sve2_128 sve_256 sve_128 neon avx512 avx2 sse4.1)
set(ASTCENC_CONFIGS ${ASTCENC_ISA_NATIVE} ${ASTCENC_ISA_NONE}
                    ${ASTCENC_ISA_SVE2_256} ${ASTCENC_ISA_SVE2_128}
                    ${ASTCENC_ISA_SVE_256} ${ASTCENC_ISA_SVE_128} ${ASTCENC_ISA_NEON}
                    ${ASTCENC_ISA_AVX512} ${ASTCENC_ISA_AVX2} ${ASTCENC_ISA_SSE41})

# Map a SIMD backend onto the ISA value that dispatch compares against, and
# the architecture it runs on. Backends that dispatch cannot select are
# rejected here rather than failing later at link time.
function(astcenc_dispatch_isa ASTCENC_ISA_SIMD ASTCENC_OUT_ISA ASTCENC_OUT_ARCH)
    if(${ASTCENC_ISA_SIMD} STREQUAL "none")
        set(ASTCENC_ISA ASTCENC_DISPATCH_ISA_NONE)
        set(ASTCENC_ARCH "any")
    elseif(${ASTCENC_ISA_SIMD} STREQUAL "neon")
        set(ASTCENC_ISA ASTCENC_DISPATCH_ISA_NEON)
        set(ASTCENC_ARCH "arm")
    elseif(${ASTCENC_ISA_SIMD} STREQUAL "sse4.1")
        set(ASTCENC_ISA ASTCENC_DISPATCH_ISA_SSE41)
        set(ASTCENC_ARCH "x86")
    elseif(${ASTCENC_ISA_SIMD} STREQUAL "avx2")
        set(ASTCENC_ISA ASTCENC_DISPATCH_ISA_AVX2)
        set(ASTCENC_ARCH "x86")
    elseif(${ASTCENC_ISA_SIMD} STREQUAL "avx512")
        set(ASTCENC_ISA ASTCENC_DISPATCH_ISA_AVX512)
        set(ASTCENC_ARCH "x86")
    else()
        message(FATAL_ERROR
            "ASTCENC_ISA_DISPATCH cannot select the '${ASTCENC_ISA_SIMD}' "
            "backend. Dispatch supports none, neon, sse4.1, avx2, and avx512. "
            "The native backend is built for the host CPU, and the SVE "
            "backends need a vector length check that dispatch does not do.")
    endif()

    set(${ASTCENC_OUT_ISA} ${ASTCENC_ISA} PARENT_SCOPE)
    set(${ASTCENC_OUT_ARCH} ${ASTCENC_ARCH} PARENT_SCOPE)
endfunction()

list(LENGTH ASTCENC_ARTIFACTS ASTCENC_ARTIFACTS_LEN)
math(EXPR ASTCENC_ARTIFACTS_LEN "${ASTCENC_ARTIFACTS_LEN} - 1")

# A dispatch build puts every backend in one binary, so the whole set has to be
# known, and agree on one architecture, before any target is created
if(${ASTCENC_ISA_DISPATCH})
    foreach(INDEX RANGE ${ASTCENC_ARTIFACTS_LEN})
        list(GET ASTCENC_ARTIFACTS ${INDEX} ASTCENC_ARTIFACT)
        list(GET ASTCENC_CONFIGS ${INDEX} ASTCENC_CONFIG)
        if(${ASTCENC_CONFIG})
            astcenc_dispatch_isa(${ASTCENC_ARTIFACT}
                ASTCENC_DISPATCH_ISA ASTCENC_DISPATCH_ARCH)

            string(REPLACE "." "_" ASTCENC_NS_NAME "astcenc_${ASTCENC_ARTIFACT}")
            list(APPEND ASTCENC_DISPATCH_ENTRIES
                "\tASTCENC_DISPATCH_VARIANT(${ASTCENC_NS_NAME}, \"${ASTCENC_ARTIFACT}\", ${ASTCENC_DISPATCH_ISA})")
            list(APPEND ASTCENC_DISPATCH_LIBS "astc${ASTCENC_CODEC}-${ASTCENC_ARTIFACT}-dispatch")

            if(NOT ${ASTCENC_DISPATCH_ARCH} STREQUAL "any")
                list(APPEND ASTCENC_DISPATCH_ARCHS ${ASTCENC_DISPATCH_ARCH})
            endif()
        endif()
    endforeach()

    list(REMOVE_DUPLICATES ASTCENC_DISPATCH_ARCHS)
    list(LENGTH ASTCENC_DISPATCH_ARCHS ASTCENC_DISPATCH_ARCH_COUNT)

    if(${ASTCENC_DISPATCH_ARCH_COUNT} GREATER 1)
        message(FATAL_ERROR
            "ASTCENC_ISA_DISPATCH cannot mix backends from different "
            "architectures in one binary: ${ASTCENC_DISPATCH_ARCHS}.")
    endif()

    if("${ASTCENC_DISPATCH_ARCHS}" STREQUAL "arm")
        set(CMAKE_OSX_ARCHITECTURES arm64)
    elseif("${ASTCENC_DISPATCH_ARCHS}" STREQUAL "x86")
        set(CMAKE_OSX_ARCHITECTURES x86_64)
    endif()
endif()

foreach(INDEX RANGE ${ASTCENC_ARTIFACTS_LEN})
    list(GET ASTCENC_ARTIFACTS ${INDEX} ASTCENC_ARTIFACT)
    list(GET ASTCENC_CONFIGS ${INDEX} ASTCENC_CONFIG)
    if(${ASTCENC_CONFIG})
        set(ASTCENC_ISA_SIMD ${ASTCENC_ARTIFACT})

        if(${ASTCENC_ISA_DISPATCH})
            # The architecture is already set, for the whole variant set
            astcenc_dispatch_isa(${ASTCENC_ISA_SIMD}
                ASTCENC_DISPATCH_ISA ASTCENC_DISPATCH_ARCH)
        elseif(${ASTCENC_ISA_SIMD} MATCHES "neon")
           set(CMAKE_OSX_ARCHITECTURES arm64)
        elseif(${ASTCENC_ISA_SIMD} MATCHES "^sve2?_(128|256)$")
           # Not suported on macOS
        elseif(${ASTCENC_ISA_SIMD} MATCHES "sse4.1")
           set(CMAKE_OSX_ARCHITECTURES x86_64)
        elseif(${ASTCENC_ISA_SIMD} MATCHES "avx2")
           set(CMAKE_OSX_ARCHITECTURES x86_64h)
        elseif(${ASTCENC_ISA_SIMD} MATCHES "avx512")
           set(CMAKE_OSX_ARCHITECTURES x86_64h)
        elseif(${ASTCENC_ISA_SIMD} MATCHES "none")
           # Using "none" uses implicit architecture
        elseif(${ASTCENC_ISA_SIMD} MATCHES "native")
           # Using "native" uses implicit architecture
        else()
            message(FATAL_ERROR "'${ASTCENC_ISA_SIMD}' is unknown ISA")
        endif()

        include(cmake_core.cmake)
    endif()
endforeach()

# - - - - - - - - - - - - - - - - - -
# Runtime dispatch
if(${ASTCENC_ISA_DISPATCH})
    list(JOIN ASTCENC_DISPATCH_ENTRIES " \\\n" ASTCENC_DISPATCH_VARIANT_LIST)

    configure_file(
        astcenc_dispatch_variants.h.in
        astcenc_dispatch_variants.h
        @ONLY)

    set(ASTCENC_DISPATCH_TARGET astc${ASTCENC_CODEC}-dispatch)

    add_library(${ASTCENC_DISPATCH_TARGET}
        STATIC
            astcenc_dispatch.cpp)

    target_include_directories(${ASTCENC_DISPATCH_TARGET}
        PUBLIC
            $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
            $<INSTALL_INTERFACE:.>
        PRIVATE
            ${CMAKE_CURRENT_BINARY_DIR})

    target_link_libraries(${ASTCENC_DISPATCH_TARGET}
        PUBLIC
            ${ASTCENC_DISPATCH_LIBS})

    set(ASTCENC_ISA_SIMD none)
    astcenc_set_properties(${ASTCENC_DISPATCH_TARGET} 1)

    if(${ASTCENC_ISA_NEON} AND ${ASTCENC_NEON_DOTPROD})
        target_compile_definitions(${ASTCENC_DISPATCH_TARGET}
            PRIVATE
                $<$<OR:${is_gnu_fe},${is_clangcl}>:ASTCENC_REQUIRE_NEON_DOTPROD>)
    endif()

    target_compile_options(${ASTCENC_DISPATCH_TARGET}
        PRIVATE
            $<${is_msvc_fe}:/W4>)

    install(TARGETS ${ASTCENC_DISPATCH_TARGET})

    if(${ASTCENC_CLI})
        set(ASTCENC_DISPATCH_CLI astc${ASTCENC_CODEC})

        add_executable(${ASTCENC_DISPATCH_CLI}
            astcenccli_compression_metrics.cpp
            astcenccli_error_metrics.cpp
            astcenccli_image.cpp
            astcenccli_image_external.cpp
            astcenccli_image_load_store.cpp
            astcenccli_platform_dependents.cpp
            astcenccli_toplevel.cpp
            astcenccli_toplevel_help.cpp
            astcenccli_entry_dispatch.cpp
            astcenc_mathlib_softfloat.cpp)

        set_property(TARGET ${ASTCENC_DISPATCH_CLI}
            PROPERTY
                OUTPUT_NAME "astc${ASTCENC_CODEC}${ASTCENC_CLI_POSTFIX}")

        target_include_directories(${ASTCENC_DISPATCH_CLI}
            PRIVATE
                ${CMAKE_CURRENT_BINARY_DIR})

        target_link_libraries(${ASTCENC_DISPATCH_CLI}
            PRIVATE
                ${ASTCENC_DISPATCH_TARGET})

        target_compile_definitions(${ASTCENC_DISPATCH_CLI}
            PRIVATE
                ASTCENC_ISA_DISPATCH)

        astcenc_set_properties(${ASTCENC_DISPATCH_CLI} 1)

        target_compile_options(${ASTCENC_DISPATCH_CLI}
            PRIVATE
                $<${is_msvc_fe}:/W3>)

        if(ASTCENC_DIAGNOSTICS AND NOT ASTCENC_DECOMPRESSOR)
            target_compile_definitions(${ASTCENC_DISPATCH_CLI}
                PRIVATE
                    ASTCENC_DIAGNOSTICS)
        endif()

        if(ASTCENC_RDO_SIZE)
            target_compile_definitions(${ASTCENC_DISPATCH_CLI}
                PRIVATE
                    ASTCENC_RDO_SIZE)

            target_link_libraries(${ASTCENC_DISPATCH_CLI}
                PRIVATE
                    ZLIB::ZLIB)
        endif()

        install(TARGETS ${ASTCENC_DISPATCH_CLI})
    endif()
endif()

if(${ASTCENC_CLI} AND ${ASTCENC_UNIVERSAL_BUILD})
    add_custom_target(
        astc${ASTCENC_CODEC}
            ALL
            COMMAND
                lipo -create -output "$<TARGET_FILE_DIR:astc${ASTCENC_CODEC}-sse4.1>/astc${ASTCENC_CODEC}${ASTCENC_CLI_POSTFIX}" -arch x86_64 $<TARGET_FILE:astc${ASTCENC_CODEC}-sse4.1> -arch x86_64h $<TARGET_FILE:astc${ASTCENC_CODEC}-avx2> -arch arm64 $<TARGET_FILE:astc${ASTCENC_CODEC}-neon>
            VERBATIM)

    add_dependencies(
        astc${ASTCENC_CODEC}
            astc${ASTCENC_CODEC}-sse4.1
            astc${ASTCENC_CODEC}-avx2
            astc${ASTCENC_CODEC}-neon)

    install(PROGRAMS "$<TARGET_FILE_DIR:astc${ASTCENC_CODEC}-sse4.1>/astc${ASTCENC_CODEC}${ASTCENC_CLI_POSTFIX}"
            DESTINATION bin)
endif()

if(${ASTCENC_SHAREDLIB} AND ${ASTCENC_UNIVERSAL_BUILD})
    add_custom_target(
        astc${ASTCENC_CODEC}-shared
            ALL
            COMMAND
                lipo -create -output $<TARGET_FILE_DIR:astc${ASTCENC_CODEC}-sse4.1-shared>/libastc${ASTCENC_CODEC}-shared.dylib -arch x86_64 $<TARGET_FILE:astc${ASTCENC_CODEC}-sse4.1-shared> -arch x86_64h $<TARGET_FILE:astc${ASTCENC_CODEC}-avx2-shared> -arch arm64 $<TARGET_FILE:astc${ASTCENC_CODEC}-neon-shared>
            VERBATIM)

    add_dependencies(
        astc${ASTCENC_CODEC}-shared
            astc${ASTCENC_CODEC}-sse4.1-shared
            astc${ASTCENC_CODEC}-avx2-shared
            astc${ASTCENC_CODEC}-neon-shared)

    install(PROGRAMS $<TARGET_FILE_DIR:astc${ASTCENC_CODEC}-sse4.1-shared>/libastc${ASTCENC_CODEC}-shared.dylib
            DESTINATION lib)
endif()

# - - - - - - - - - - - - - - - - - -
# Unit testing
if(${ASTCENC_UNITTEST})
    set(INSTALL_GTEST OFF CACHE BOOL "" FORCE)
    set(CMAKE_OSX_ARCHITECTURES x86_64;arm64)
    add_subdirectory(GoogleTest)

    # Workaround GoogleTest CRT selection issue issue
    # See https://github.com/google/googletest/issues/4067
    set_property(
        TARGET gtest
            PROPERTY
                MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>")

    set_property(
        TARGET gtest_main
            PROPERTY
                MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>")

    enable_testing()
    add_subdirectory(UnitTest)
endif()
