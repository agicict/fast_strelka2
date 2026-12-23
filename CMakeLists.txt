cmake_minimum_required(VERSION 3.16)
project(fast_strelka2 VERSION 2.9.10 LANGUAGES CXX C)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

option(FAST_STRELKA_BUILD_TESTS "Build C++ unit tests" ON)
option(FAST_STRELKA_USE_JEMALLOC "Link jemalloc allocator" ON)
option(FAST_STRELKA_USE_LTO "Enable link-time optimization" ON)

# Portable x86-64 base flags (NO -march=native so binaries run across older/newer x86-64 servers).
# Hot SIMD kernels use runtime CPU dispatch via __attribute__((target(...))).
set(FAST_STRELKA_PORTABLE_FLAGS "")
if(CMAKE_SYSTEM_PROCESSOR MATCHES "x86_64|AMD64")
    set(FAST_STRELKA_PORTABLE_FLAGS "-march=x86-64" "-msse4.2" "-mpopcnt")
endif()

find_package(Threads REQUIRED)
find_package(PkgConfig REQUIRED)
set(FS_BOOST_COMPONENTS date_time filesystem iostreams program_options regex serialization system)
if(FAST_STRELKA_BUILD_TESTS)
    list(APPEND FS_BOOST_COMPONENTS unit_test_framework)
endif()
find_package(Boost 1.70 REQUIRED COMPONENTS ${FS_BOOST_COMPONENTS})

pkg_check_modules(HTSLIB REQUIRED htslib)
find_library(DEFLATE_LIB deflate REQUIRED)
find_library(ZLIB_LIB z REQUIRED)
find_library(BZ2_LIB bz2 REQUIRED)
find_library(LZMA_LIB lzma REQUIRED)
if(FAST_STRELKA_USE_JEMALLOC)
    find_library(JEMALLOC_LIB jemalloc)
endif()

# Generate config headers expected by Strelka2 v2.9.10 sources
set(HAVE_INTTYPES_H 1)
set(HAVE_MALLOC_H 1)
set(HAVE_MEMORY_H 1)
set(HAVE_SIGNAL_H 1)
set(HAVE_STDINT_H 1)
set(HAVE_STDLIB_H 1)
set(HAVE_STRING_H 1)
set(HAVE_STRINGS_H 1)
set(HAVE_TIME_H 1)
set(HAVE_UNISTD_H 1)
set(HAVE_FLOORF 1)
set(HAVE_ROUND 1)
set(HAVE_ROUNDF 1)
set(HAVE_POWF 1)
set(HAVE_ZLIB 1)
set(HAVE_BZIP2 1)
set(HAVE_BZLIB 1)
set(HAVE_LIBBOOST_DATE_TIME 1)
set(HAVE_LIBBOOST_FILESYSTEM 1)
set(HAVE_LIBBOOST_IOSTREAMS 1)
set(HAVE_LIBBOOST_PROGRAM_OPTIONS 1)
set(HAVE_LIBBOOST_REGEX 1)
set(HAVE_LIBBOOST_SERIALIZATION 1)
set(HAVE_LIBBOOST_SYSTEM 1)
set(PACKAGE "fast-strelka2")
set(NAMESPACE "illumina")
set(PACKAGE_NAME "fast-strelka2")
set(PACKAGE_VERSION "2.9.10")
set(PACKAGE_STRING "fast-strelka2 2.9.10")
set(VERSION "2.9.10")
set(CXX_COMPILER_NAME "${CMAKE_CXX_COMPILER_ID}")
set(COMPILER_VERSION "${CMAKE_CXX_COMPILER_VERSION}")
string(TIMESTAMP BUILD_TIME "%Y-%m-%dT%H:%M:%SZ" UTC)
set(WORKFLOW_VERSION "2.9.10")

set(GEN_DIR "${CMAKE_CURRENT_BINARY_DIR}/generated")
configure_file(
    "${CMAKE_CURRENT_SOURCE_DIR}/src/c++/lib/common/configBuildTimeInfo.h.in"
    "${GEN_DIR}/common/configBuildTimeInfo.h" @ONLY)
configure_file(
    "${CMAKE_CURRENT_SOURCE_DIR}/src/c++/lib/common/config.h.in"
    "${GEN_DIR}/common/config.h" @ONLY)

# Common interface target with include paths and compiler flags
add_library(fs_compile_opts INTERFACE)
target_include_directories(fs_compile_opts INTERFACE
    "${GEN_DIR}"
    "${CMAKE_CURRENT_SOURCE_DIR}/src/c++/lib"
    "${CMAKE_CURRENT_SOURCE_DIR}/src/fast_engine"
    "${CMAKE_CURRENT_SOURCE_DIR}/third_party/codemin/include"
    ${HTSLIB_INCLUDE_DIRS}
    ${Boost_INCLUDE_DIRS}
)
target_compile_definitions(fs_compile_opts INTERFACE
    BOOST_BIND_GLOBAL_PLACEHOLDERS
    BOOST_TIMER_ENABLE_DEPRECATED
    BOOST_ALLOW_DEPRECATED_HEADERS
    _FILE_OFFSET_BITS=64
)
target_compile_options(fs_compile_opts INTERFACE
    ${FAST_STRELKA_PORTABLE_FLAGS}
    -Wall -Wno-unused-local-typedefs -Wno-deprecated-declarations -Wno-sign-compare -Wno-parentheses
    $<$<CONFIG:Release>:-O3 -fno-omit-frame-pointer -DNDEBUG>
    $<$<CONFIG:RelWithDebInfo>:-O3 -g -fno-omit-frame-pointer -DNDEBUG>
    $<$<CONFIG:Debug>:-O0 -g>
)
if(FAST_STRELKA_USE_LTO)
    find_program(GCC_AR gcc-ar-12 gcc-ar)
    find_program(GCC_RANLIB gcc-ranlib-12 gcc-ranlib)
    if(GCC_AR AND GCC_RANLIB)
        set(CMAKE_AR "${GCC_AR}" CACHE FILEPATH "Archiver" FORCE)
        set(CMAKE_RANLIB "${GCC_RANLIB}" CACHE FILEPATH "Ranlib" FORCE)
    endif()
    target_compile_options(fs_compile_opts INTERFACE $<$<CONFIG:Release>:-flto=auto>)
    target_link_options(fs_compile_opts INTERFACE $<$<CONFIG:Release>:-flto=auto>)
endif()

# Helper macro to build a static library from all *.cpp in a directory (excluding test/)
function(fs_add_lib target_name dir_path)
    file(GLOB lib_srcs "${dir_path}/*.cpp" "${dir_path}/*.cc")
    add_library(${target_name} STATIC ${lib_srcs})
    target_link_libraries(${target_name} PUBLIC fs_compile_opts)
endfunction()

set(LIB_ROOT "${CMAKE_CURRENT_SOURCE_DIR}/src/c++/lib")
# Dedicated runtime-dispatched SIMD library compiled with -fno-lto so LTO never leaks
# AVX2/AVX-512 instructions into baseline x86-64+SSE4.2 functions.
add_library(fs_simd_kernels STATIC "${CMAKE_CURRENT_SOURCE_DIR}/src/fast_engine/simd_kernels.cpp")
target_include_directories(fs_simd_kernels PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/src/fast_engine" "${LIB_ROOT}")
target_link_libraries(fs_simd_kernels PUBLIC fs_compile_opts)
target_compile_options(fs_simd_kernels PRIVATE -fno-lto)

fs_add_lib(fs_blt_util       "${LIB_ROOT}/blt_util")
fs_add_lib(fs_common         "${LIB_ROOT}/common")
fs_add_lib(fs_htsapi         "${LIB_ROOT}/htsapi")
fs_add_lib(fs_appstats       "${LIB_ROOT}/appstats")
fs_add_lib(fs_options        "${LIB_ROOT}/options")
fs_add_lib(fs_errorAnalysis  "${LIB_ROOT}/errorAnalysis")
fs_add_lib(fs_calibration    "${LIB_ROOT}/calibration")
fs_add_lib(fs_blt_common     "${LIB_ROOT}/blt_common")
fs_add_lib(fs_assembly       "${LIB_ROOT}/assembly")
fs_add_lib(fs_alignment      "${LIB_ROOT}/alignment")
fs_add_lib(fs_starling_common "${LIB_ROOT}/starling_common")
fs_add_lib(fs_strelka_common "${LIB_ROOT}/strelka_common")

# Applications libraries
fs_add_lib(fs_app_starling   "${LIB_ROOT}/applications/starling")
fs_add_lib(fs_app_strelka    "${LIB_ROOT}/applications/strelka")
fs_add_lib(fs_app_gcd        "${LIB_ROOT}/applications/GetChromDepth")
fs_add_lib(fs_app_grd        "${LIB_ROOT}/applications/GetRegionDepth")
fs_add_lib(fs_app_gsac       "${LIB_ROOT}/applications/GetSequenceAlleleCounts")
fs_add_lib(fs_app_msac       "${LIB_ROOT}/applications/MergeSequenceAlleleCounts")
fs_add_lib(fs_app_epac       "${LIB_ROOT}/applications/EstimateParametersFromAlleleCounts")
fs_add_lib(fs_app_ever       "${LIB_ROOT}/applications/EstimateVariantErrorRates")
fs_add_lib(fs_app_mrs        "${LIB_ROOT}/applications/MergeRunStats")

set(FS_CORE_LIBS
    fs_app_starling fs_app_strelka
    fs_app_gcd fs_app_grd fs_app_gsac fs_app_msac fs_app_epac fs_app_ever fs_app_mrs
    fs_strelka_common fs_starling_common fs_alignment fs_assembly
    fs_blt_common fs_calibration fs_errorAnalysis fs_options fs_appstats
    fs_htsapi fs_common fs_blt_util fs_simd_kernels
)

set(FS_EXT_LIBS
    ${HTSLIB_LDFLAGS}
    ${DEFLATE_LIB}
    ${ZLIB_LIB}
    ${BZ2_LIB}
    ${LZMA_LIB}
    ${Boost_DATE_TIME_LIBRARY}
    ${Boost_FILESYSTEM_LIBRARY}
    ${Boost_IOSTREAMS_LIBRARY}
    ${Boost_PROGRAM_OPTIONS_LIBRARY}
    ${Boost_REGEX_LIBRARY}
    ${Boost_SERIALIZATION_LIBRARY}
    ${Boost_SYSTEM_LIBRARY}
    Threads::Threads
)
if(FAST_STRELKA_USE_JEMALLOC AND JEMALLOC_LIB)
    list(APPEND FS_EXT_LIBS ${JEMALLOC_LIB})
endif()

# Original reference single-threaded binaries (useful for direct parity testing)
add_executable(starling2 "${CMAKE_CURRENT_SOURCE_DIR}/src/c++/bin/starling2.cpp")
target_link_libraries(starling2 PRIVATE ${FS_CORE_LIBS} ${FS_EXT_LIBS})

add_executable(strelka2 "${CMAKE_CURRENT_SOURCE_DIR}/src/c++/bin/strelka2.cpp")
target_link_libraries(strelka2 PRIVATE ${FS_CORE_LIBS} ${FS_EXT_LIBS})

add_executable(GetChromDepth "${CMAKE_CURRENT_SOURCE_DIR}/src/c++/bin/GetChromDepth.cpp")
target_link_libraries(GetChromDepth PRIVATE ${FS_CORE_LIBS} ${FS_EXT_LIBS})

add_executable(MergeRunStats "${CMAKE_CURRENT_SOURCE_DIR}/src/c++/bin/MergeRunStats.cpp")
target_link_libraries(MergeRunStats PRIVATE ${FS_CORE_LIBS} ${FS_EXT_LIBS})

add_executable(GetSequenceAlleleCounts "${CMAKE_CURRENT_SOURCE_DIR}/src/c++/bin/GetSequenceAlleleCounts.cpp")
target_link_libraries(GetSequenceAlleleCounts PRIVATE ${FS_CORE_LIBS} ${FS_EXT_LIBS})

add_executable(MergeSequenceAlleleCounts "${CMAKE_CURRENT_SOURCE_DIR}/src/c++/bin/MergeSequenceAlleleCounts.cpp")
target_link_libraries(MergeSequenceAlleleCounts PRIVATE ${FS_CORE_LIBS} ${FS_EXT_LIBS})

add_executable(EstimateParametersFromAlleleCounts "${CMAKE_CURRENT_SOURCE_DIR}/src/c++/bin/EstimateParametersFromAlleleCounts.cpp")
target_link_libraries(EstimateParametersFromAlleleCounts PRIVATE ${FS_CORE_LIBS} ${FS_EXT_LIBS})

add_executable(EstimateVariantErrorRates "${CMAKE_CURRENT_SOURCE_DIR}/src/c++/bin/EstimateVariantErrorRates.cpp")
target_link_libraries(EstimateVariantErrorRates PRIVATE ${FS_CORE_LIBS} ${FS_EXT_LIBS})

# Optional unified fast engine (added in Phase 3)
if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/src/fast_engine/main.cpp")
    add_executable(fast-strelka2-engine "${CMAKE_CURRENT_SOURCE_DIR}/src/fast_engine/main.cpp")
    target_include_directories(fast-strelka2-engine PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/src/fast_engine")
    target_link_libraries(fast-strelka2-engine PRIVATE ${FS_CORE_LIBS} ${FS_EXT_LIBS})
    install(TARGETS fast-strelka2-engine RUNTIME DESTINATION libexec)
endif()

install(TARGETS starling2 strelka2 GetChromDepth MergeRunStats
    GetSequenceAlleleCounts MergeSequenceAlleleCounts
    EstimateParametersFromAlleleCounts EstimateVariantErrorRates
    RUNTIME DESTINATION libexec)

# C++ unit tests
if(FAST_STRELKA_BUILD_TESTS)
    enable_testing()
    fs_add_lib(fs_test_support "${LIB_ROOT}/test")
    set(TEST_DIRS
        blt_util blt_common alignment assembly htsapi starling_common strelka_common
        applications/starling applications/strelka
    )
    foreach(tdir ${TEST_DIRS})
        if(EXISTS "${LIB_ROOT}/${tdir}/test")
            file(GLOB tsrcs "${LIB_ROOT}/${tdir}/test/*.cpp")
            if(tsrcs)
                string(REPLACE "/" "_" tname "test_${tdir}")
                if(EXISTS "${LIB_ROOT}/${tdir}/test/testConfig.h.in")
                    set(TEST_DATA_PATH "${LIB_ROOT}/${tdir}/test/testData")
                    set(THIS_TEST_DATA_DIR "${LIB_ROOT}/${tdir}/test/testData")
                    file(MAKE_DIRECTORY "${GEN_DIR}/${tdir}_testConfig")
                    file(WRITE "${GEN_DIR}/${tdir}_testConfig/testConfig.h" "#pragma once\n#define TEST_DATA_PATH \"${LIB_ROOT}/${tdir}/test/testData\"\n")
                    set(tcfg_inc "${GEN_DIR}/${tdir}_testConfig")
                else()
                    set(tcfg_inc "")
                endif()
                add_executable(${tname} ${tsrcs})
                target_include_directories(${tname} PRIVATE "${LIB_ROOT}/${tdir}" "${LIB_ROOT}/${tdir}/test" ${tcfg_inc})
                target_compile_definitions(${tname} PRIVATE BOOST_TEST_NO_LIB)
                target_link_libraries(${tname} PRIVATE fs_test_support ${FS_CORE_LIBS} ${Boost_UNIT_TEST_FRAMEWORK_LIBRARY} ${FS_EXT_LIBS})
                add_test(NAME ${tname} COMMAND ${tname})
            endif()
        endif()
    endforeach()
    if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_simd_kernels.cpp")
        add_executable(test_simd_kernels "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_simd_kernels.cpp")
        target_link_libraries(test_simd_kernels PRIVATE ${FS_CORE_LIBS} ${FS_EXT_LIBS})
        add_test(NAME test_simd_kernels COMMAND test_simd_kernels)
    endif()
    add_executable(test_fast_paths "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_fast_paths.cpp")
    target_link_libraries(test_fast_paths PRIVATE ${FS_CORE_LIBS} ${FS_EXT_LIBS})
    add_test(NAME test_fast_paths COMMAND test_fast_paths)
endif()
