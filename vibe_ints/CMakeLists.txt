# Copyright 2026 NWChemEx-Project
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
# http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

# Stand-alone build of the vibe_ints proof of concept. It is kept apart from
# the rest of Integrals. Configure with, e.g.,
#
#   cmake -S vibe_ints -B build_vibe -DCMAKE_BUILD_TYPE=Release \
#         -DCMAKE_PREFIX_PATH="<libint2 install>;/opt/homebrew/opt/libomp"
#
# On macOS with Apple Clang, OpenMP comes from Homebrew's libomp.

cmake_minimum_required(VERSION 3.20)
project(vibe_ints LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release)
endif()

find_package(OpenMP REQUIRED)
find_package(Libint2 REQUIRED)

include(FetchContent)
FetchContent_Declare(
    Catch2
    GIT_REPOSITORY https://github.com/catchorg/Catch2.git
    GIT_TAG v3.11.0
)
FetchContent_MakeAvailable(Catch2)

set(VIBE_ROOT "${CMAKE_CURRENT_SOURCE_DIR}/..")
set(VIBE_TESTS "${VIBE_ROOT}/tests/cxx")

add_library(vibe_ints INTERFACE)
target_include_directories(vibe_ints INTERFACE "${VIBE_ROOT}/cxx/include")
target_link_libraries(vibe_ints INTERFACE OpenMP::OpenMP_CXX)

# libint's headers are slow to compile, so the baseline is its own library.
add_library(vibe_libint_baseline STATIC
    "${VIBE_TESTS}/performance/integrals/vibe_ints/libint_baseline.cpp"
)
target_link_libraries(
    vibe_libint_baseline PUBLIC vibe_ints Libint2::cxx
)

add_executable(bench_overlap
    "${VIBE_TESTS}/performance/integrals/vibe_ints/bench_overlap.cpp"
)
target_link_libraries(bench_overlap PRIVATE vibe_libint_baseline)

# Optional: also time libcint (PySCF's integral library). Point
# VIBE_LIBCINT_ROOT at a libcint installation (include/ and lib/).
set(VIBE_LIBCINT_ROOT "" CACHE PATH "libcint install prefix (optional)")
if(VIBE_LIBCINT_ROOT)
    find_library(
        VIBE_LIBCINT_LIBRARY NAMES cint
        PATHS "${VIBE_LIBCINT_ROOT}/lib" "${VIBE_LIBCINT_ROOT}/lib64"
        NO_DEFAULT_PATH REQUIRED
    )
    add_library(vibe_libcint_baseline STATIC
        "${VIBE_TESTS}/performance/integrals/vibe_ints/libcint_baseline.cpp"
    )
    target_include_directories(
        vibe_libcint_baseline PUBLIC "${VIBE_LIBCINT_ROOT}/include"
    )
    target_link_libraries(
        vibe_libcint_baseline PUBLIC vibe_ints "${VIBE_LIBCINT_LIBRARY}"
    )
    target_link_libraries(bench_overlap PRIVATE vibe_libcint_baseline)
    target_compile_definitions(bench_overlap PRIVATE VIBE_HAVE_LIBCINT)
endif()

# The ERI roofline (tests/cxx/performance/integrals/vibe_ints/roofline/).
set(VIBE_ROOF "${VIBE_TESTS}/performance/integrals/vibe_ints/roofline")
add_executable(roofline_ceilings "${VIBE_ROOF}/ceilings.cpp")
target_link_libraries(roofline_ceilings PRIVATE OpenMP::OpenMP_CXX)
add_executable(eri_roof "${VIBE_ROOF}/eri_roof.cpp")
target_include_directories(eri_roof PRIVATE "${VIBE_TESTS}/testing")
target_link_libraries(eri_roof PRIVATE vibe_ints Libint2::cxx)
if(VIBE_LIBCINT_ROOT)
    target_include_directories(eri_roof PRIVATE "${VIBE_LIBCINT_ROOT}/include")
    target_link_libraries(eri_roof PRIVATE "${VIBE_LIBCINT_LIBRARY}")
    target_compile_definitions(eri_roof PRIVATE VIBE_HAVE_LIBCINT)
endif()

add_executable(test_vibe_ints
    "${VIBE_TESTS}/unit/integrals/vibe_ints/detail/test_fast_exp.cpp"
    "${VIBE_TESTS}/unit/integrals/vibe_ints/test_boys.cpp"
    "${VIBE_TESTS}/unit/integrals/vibe_ints/test_eri.cpp"
    "${VIBE_TESTS}/unit/integrals/vibe_ints/test_kinetic.cpp"
    "${VIBE_TESTS}/unit/integrals/vibe_ints/test_nuclear.cpp"
    "${VIBE_TESTS}/unit/integrals/vibe_ints/test_overlap.cpp"
    "${VIBE_TESTS}/unit/integrals/vibe_ints/test_shell.cpp"
)
target_link_libraries(
    test_vibe_ints PRIVATE vibe_libint_baseline Catch2::Catch2WithMain
)
target_compile_definitions(
    test_vibe_ints PRIVATE
    VIBE_BASIS_DIR="${Libint2_DIR}/../../../share/libint/${Libint2_VERSION}/basis"
)

add_executable(export_overlap
    "${VIBE_TESTS}/verification/integrals/vibe_ints/export_overlap.cpp"
)
target_link_libraries(export_overlap PRIVATE vibe_ints)

add_executable(export_overlap_cases
    "${VIBE_TESTS}/verification/integrals/vibe_ints/export_overlap_cases.cpp"
)
target_link_libraries(export_overlap_cases PRIVATE vibe_ints)

add_executable(export_kinetic_cases
    "${VIBE_TESTS}/verification/integrals/vibe_ints/export_kinetic_cases.cpp"
)
target_link_libraries(export_kinetic_cases PRIVATE vibe_ints)

add_executable(export_nuclear_cases
    "${VIBE_TESTS}/verification/integrals/vibe_ints/export_nuclear_cases.cpp"
)
target_link_libraries(export_nuclear_cases PRIVATE vibe_ints)

add_executable(export_eri_cases
    "${VIBE_TESTS}/verification/integrals/vibe_ints/export_eri_cases.cpp"
)
target_link_libraries(export_eri_cases PRIVATE vibe_ints)

# Optional: also time NWChem's overlap kernels (hnd_stvint, hf1), compiled
# from an NWChem source tree with NWChem's gfortran flags. Point
# VIBE_NWCHEM_SRC at the tree's src/ directory.
set(VIBE_NWCHEM_SRC "" CACHE PATH "NWChem src/ directory (optional)")
if(VIBE_NWCHEM_SRC)
    enable_language(Fortran)
    set(NWI "${VIBE_NWCHEM_SRC}/NWints")
    add_library(vibe_nwchem_kernels STATIC
        "${NWI}/hondo/hnd_stvint.F" "${NWI}/hondo/hnd_sxyz.F"
        "${NWI}/hondo/hnd_whermt.F" "${NWI}/hondo/hnd_1emem.F"
        "${NWI}/hondo/hnd_txyz.F" "${NWI}/hondo/hnd_droot.F"
        "${NWI}/hondo/hnd_rt123.F" "${NWI}/hondo/hnd_root4.F"
        "${NWI}/hondo/hnd_root5.F"
        "${NWI}/int/hf1.F" "${NWI}/int/hfset.F" "${NWI}/int/hfmke.F"
        "${NWI}/int/hf2oi.f" "${NWI}/int/hfkei.f" "${NWI}/int/hf1mkr.f"
        "${NWI}/int/hf1mkr_fast.F" "${NWI}/int/hfnai.f" "${NWI}/int/igamma.F"
        "${NWI}/int/hfmkr.F" "${NWI}/int/hfabc.f" "${NWI}/int/hf_print.f"
        "${NWI}/int/defNxyz.F" "${NWI}/int/getNxyz.F"
        "${NWI}/texas/rt123.F" "${VIBE_NWCHEM_SRC}/util/dfill.F"
    )
    # hf1.F includes Global Arrays' mafdecls.fh but uses none of it.
    set(NWSTUB "${CMAKE_CURRENT_BINARY_DIR}/nwchem_stub")
    file(WRITE "${NWSTUB}/mafdecls.fh" "c Empty: nothing from MA is used.\n")
    target_include_directories(vibe_nwchem_kernels PRIVATE
        "${NWI}/hondo" "${NWI}/int" "${NWI}/api" "${VIBE_NWCHEM_SRC}/util"
        "${VIBE_NWCHEM_SRC}/include" "${NWSTUB}"
    )
    # NWChem's gfortran flags (src/config/makefile.h), except that
    # -frecursive replaces -fopenmp, so that one OpenMP runtime is used.
    target_compile_options(vibe_nwchem_kernels PRIVATE
        -cpp -std=legacy -w -O3 -ffast-math -funroll-all-loops -frecursive
    )
    add_library(vibe_nwchem_baseline STATIC
        "${VIBE_TESTS}/performance/integrals/vibe_ints/nwchem_baseline.cpp"
    )
    target_link_libraries(vibe_nwchem_baseline PUBLIC
        vibe_ints vibe_nwchem_kernels "-framework Accelerate"
    )
    target_link_libraries(bench_overlap PRIVATE vibe_nwchem_baseline)
    target_compile_definitions(bench_overlap PRIVATE VIBE_HAVE_NWCHEM)
endif()

# Optional: also time SIMINT's overlap routine. SIMINT generates only its
# two-electron code; the one-electron routines are fixed C files in the
# generator's skel/ directory. Point VIBE_SIMINT_SRC at a directory holding
# that simint/ tree (simint-generator's skel/); only the overlap files, which
# need no generated code, are compiled, with SIMINT's flags.
set(VIBE_SIMINT_SRC "" CACHE PATH "simint-generator skel/ directory (optional)")
if(VIBE_SIMINT_SRC)
    enable_language(C)
    set(SMI "${VIBE_SIMINT_SRC}/simint")
    add_library(vibe_simint_kernels STATIC
        "${SMI}/osoei/osoei_overlap.c" "${SMI}/osoei/osoei_terms.c"
        "${SMI}/recur_lookup.c"
    )
    # shell.h includes the generated ostei_config.h, for ERI settings only.
    set(SMSTUB "${CMAKE_CURRENT_BINARY_DIR}/simint_stub")
    file(WRITE "${SMSTUB}/simint/ostei/ostei_config.h"
        "#pragma once\n#define SIMINT_OSTEI_MAXAM 3\n"
        "#define SIMINT_OSTEI_MAXDER 0\n"
    )
    target_include_directories(vibe_simint_kernels PUBLIC
        "${VIBE_SIMINT_SRC}" "${SMSTUB}"
    )
    target_compile_options(vibe_simint_kernels PRIVATE -std=gnu11)
    add_library(vibe_simint_baseline STATIC
        "${VIBE_TESTS}/performance/integrals/vibe_ints/simint_baseline.cpp"
    )
    target_link_libraries(vibe_simint_baseline PUBLIC
        vibe_ints vibe_simint_kernels
    )
    target_link_libraries(bench_overlap PRIVATE vibe_simint_baseline)
    target_compile_definitions(bench_overlap PRIVATE VIBE_HAVE_SIMINT)
endif()

enable_testing()
add_test(NAME test_vibe_ints COMMAND test_vibe_ints)

# Optional: certify results with LeanEST's proven checker. Build it with
# `lake build` in LeanEST, and point VIBE_LEANEST at .lake/build/bin/leanest.
# Run these tests in parallel, e.g., with `ctest -j 8`.
set(VIBE_LEANEST "" CACHE FILEPATH "LeanEST's checker, leanest (optional)")
if(VIBE_LEANEST)
    set(LEANEST_DIR "${CMAKE_CURRENT_BINARY_DIR}/leanest")
    file(MAKE_DIRECTORY "${LEANEST_DIR}")

    # Runs <exporter> <args> <json> <extra args>, and checks the result.
    function(add_leanest_check name exporter args)
        set(json "${LEANEST_DIR}/${name}.json")
        add_test(NAME ${name}_export
            COMMAND ${exporter} ${args} ${json} ${ARGN}
        )
        add_test(NAME ${name} COMMAND "${VIBE_LEANEST}" check ${json})
        set_tests_properties(${name}_export PROPERTIES FIXTURES_SETUP ${name})
        set_tests_properties(${name} PROPERTIES FIXTURES_REQUIRED ${name})
    endfunction()

    # overlap_cases(<cases>), computed by <path> at tolerance <tau>. Further
    # arguments go to the exporter.
    function(add_leanest_test cases path tau)
        string(JOIN "_" name leanest ${cases} ${path} ${tau} ${ARGN})
        add_leanest_check(
            ${name} export_overlap_cases "${cases};${path};${tau}" ${ARGN}
        )
    endfunction()

    # The same for kinetic_cases(<cases>).
    function(add_leanest_kinetic_test cases path tau)
        string(JOIN "_" name leanest_kinetic ${cases} ${path} ${tau} ${ARGN})
        add_leanest_check(
            ${name} export_kinetic_cases "${cases};${path};${tau}" ${ARGN}
        )
    endfunction()

    # The same for nuclear_cases(<cases>), which has a single path.
    function(add_leanest_nuclear_test cases tau)
        string(JOIN "_" name leanest_nuclear ${cases} ${tau} ${ARGN})
        string(REGEX REPLACE "[:/]" "_" name ${name})
        add_leanest_check(
            ${name} export_nuclear_cases "${cases};${tau}" ${ARGN}
        )
    endfunction()

    foreach(path direct planned)
        # Built around the cutoffs, so they depend on the tolerance.
        foreach(tau 1e-4 1e-7 1e-10)
            foreach(cases cutoffs contracted_cutoffs contractions)
                add_leanest_test(${cases} ${path} ${tau})
            endforeach()
        endforeach()
        # At 1e-16, only rounding matters.
        foreach(tau 1e-7 1e-16)
            foreach(cases l_pairs exponent_range random)
                add_leanest_test(${cases} ${path} ${tau})
            endforeach()
        endforeach()
        # cancel_1e-4 is left to the unit tests: the checker knows pi to 20
        # digits, which is too few to decide it.
        foreach(cases cancel_1e-1 cancel_1e-2 cancel_3e-3)
            add_leanest_test(${cases} ${path} 1e-7)
        endforeach()
    endforeach()
    # Only general contractions use single precision.
    foreach(tau 1e-4 1e-7 1e-10)
        add_leanest_test(contractions mixed ${tau})
    endforeach()

    foreach(path direct planned)
        foreach(tau 1e-4 1e-7)
            foreach(cases cutoffs contracted_cutoffs)
                add_leanest_kinetic_test(${cases} ${path} ${tau})
            endforeach()
        endforeach()
        # At 1e-16, only rounding matters.
        foreach(cases l_pairs exponent_range random cancel_1e-1 cancel_1e-2)
            add_leanest_kinetic_test(${cases} ${path} 1e-16)
        endforeach()
    endforeach()
    # The direct path does not treat general contractions specially.
    foreach(third 0 1 2)
        add_leanest_kinetic_test(contractions_${third} planned 1e-7)
    endforeach()

    foreach(tau 1e-4 1e-7)
        foreach(cases cutoffs contracted_cutoffs)
            add_leanest_nuclear_test(${cases} ${tau})
        endforeach()
    endforeach()
    # At 1e-16, only rounding matters.
    foreach(cases l_pairs cancel_1e-1 cancel_1e-2)
        add_leanest_nuclear_test(${cases} 1e-16)
    endforeach()
    foreach(part RANGE 7)
        add_leanest_nuclear_test(exponent_range:${part}/8 1e-16)
        add_leanest_nuclear_test(random:${part}/8 1e-16)
    endforeach()
    # Half of the systems, with every contraction and pair of angular momenta.
    foreach(part 0 1 4 5 8 9)
        add_leanest_nuclear_test(contractions:${part}/12 1e-7)
    endforeach()

    # The same for eri_cases(<cases>), computed by <algorithm> (md, hgp, rys
    # or automatic), with at most <max> quartets of each system.
    function(add_leanest_eri_test cases algorithm tau max)
        string(JOIN "_" name leanest_eri ${cases} ${algorithm} ${tau} ${ARGN})
        string(REGEX REPLACE "[:/]" "_" name ${name})
        add_leanest_check(
            ${name} export_eri_cases "${cases};${tau};${max};${algorithm}"
            ${ARGN}
        )
    endfunction()

    # Contracted shells make the checker slow: an element of the last two
    # costs it about 5 ms. The automatic algorithm only picks among the
    # others, so it gets the cheapest cases.
    foreach(algorithm md hgp rys)
        foreach(cases water l_mix exponent_range domain tight far)
            add_leanest_eri_test(${cases} ${algorithm} 1e-10 40)
        endforeach()
        add_leanest_eri_test(gencon ${algorithm} 1e-10 16)
        add_leanest_eri_test(cancel_1e-2 ${algorithm} 1e-10 12)
        # boys_range is left to the unit tests: an element of four f shells
        # costs the checker about 30 ms.
        foreach(tau 1e-4 1e-7 1e-10)
            foreach(cases cutoffs contracted_cutoffs)
                add_leanest_eri_test(${cases} ${algorithm} ${tau} 0)
            endforeach()
        endforeach()
    endforeach()
    foreach(cases water l_mix)
        add_leanest_eri_test(${cases} automatic 1e-10 40)
    endforeach()

    # The checker must reject a wrong element.
    add_leanest_test(l_pairs planned 1e-7 corrupt)
    add_leanest_kinetic_test(l_pairs planned 1e-7 corrupt)
    add_leanest_nuclear_test(l_pairs:0/8 1e-7 corrupt)
    add_leanest_eri_test(far md 1e-10 40 corrupt)
    set_tests_properties(leanest_l_pairs_planned_1e-7_corrupt
        leanest_kinetic_l_pairs_planned_1e-7_corrupt
        leanest_nuclear_l_pairs_0_8_1e-7_corrupt
        leanest_eri_far_md_1e-10_corrupt PROPERTIES
        PASS_REGULAR_EXPRESSION "failures: 1\n"
    )
endif()
