#!/usr/bin/env bash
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

# Counts the FLOPs of eri_roof.cpp in a Linux AArch64 container (README.md).
#
# Usage: count_flops.sh <dynamorio dir> <libint-2.9.0.tgz> <libcint src dir>
#                       <basis dir> <results dir> [setup]
#
# With "setup", first builds the image, libint and libcint (once, about 15
# minutes; they are kept in the docker volume eri-roof-build). Then builds
# flopcount and eri_roof from this checkout and writes
# <results dir>/c_<workload>.txt for the three workloads, in parallel.
set -euo pipefail
DR=$(cd "$1" && pwd)
LIBINT_TGZ=$(cd "$(dirname "$2")" && pwd)/$(basename "$2")
LIBCINT=$(cd "$3" && pwd)
BASIS=$(cd "$4" && pwd)
RESULTS=$(mkdir -p "$5" && cd "$5" && pwd)
HERE=$(cd "$(dirname "$0")" && pwd)
ROOT=$(cd "${HERE}/../../../../../.." && pwd) # the Integrals checkout
IMAGE=eri-roof:24.04
RUN=(docker run --rm -v eri-roof-build:/build -v "${DR}":/dr:ro
     -v "${ROOT}":/src:ro -v "${BASIS}":/basis:ro -v "${RESULTS}":/results)

if [[ "${6:-}" == "setup" ]]; then
    docker build -t "${IMAGE}" -f "${HERE}/Dockerfile" "${HERE}"
    "${RUN[@]}" -v "$(dirname "${LIBINT_TGZ}")":/tgz:ro -v "${LIBCINT}":/libcint:ro \
        "${IMAGE}" bash -c "
        set -e; cd /build && tar xzf /tgz/$(basename "${LIBINT_TGZ}") 2>/dev/null
        cd libint-2.9.0 && cmake -B build -G Ninja -DCMAKE_BUILD_TYPE=Release \
            -DCMAKE_C_COMPILER=clang -DCMAKE_CXX_COMPILER=clang++ \
            -DCMAKE_INSTALL_PREFIX=/build/install -DBUILD_TESTING=OFF
        cmake --build build -j 10 && cmake --install build
        cp -r /libcint /build/libcint-src && cd /build/libcint-src
        cmake -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_C_COMPILER=clang \
            -DBUILD_SHARED_LIBS=OFF -DCMAKE_INSTALL_PREFIX=/build/install/libcint
        cmake --build build -j 8 && cmake --install build"
fi

T=/src/tests/cxx
"${RUN[@]}" "${IMAGE}" bash -c "
    set -e; DRD=\$(ls -d /dr/DynamoRIO-* 2>/dev/null | head -1); DRD=\${DRD:-/dr}
    mkdir -p /build/fc && cd /build/fc
    cmake -DDynamoRIO_DIR=\${DRD}/cmake ${T}/performance/integrals/vibe_ints/roofline/flopcount >/dev/null
    make >/dev/null
    clang++ -O2 -rdynamic ${T}/performance/integrals/vibe_ints/roofline/flopcount/fptest.cpp -o fptest
    \${DRD}/bin64/drrun -c ./libflopcount.so -- ./fptest 2>&1 | grep 'FLOPCOUNT [1-7]' > /results/fptest.txt
    clang++ -std=c++20 -O3 -DNDEBUG -w -fopenmp -rdynamic -DVIBE_HAVE_LIBCINT \
        -I/src/cxx/include -I${T}/testing -I/build/install/include \
        -I/build/install/include/libint2 -I/build/install/libcint/include \
        -I/usr/include/eigen3 ${T}/performance/integrals/vibe_ints/roofline/eri_roof.cpp \
        -o /build/eri_roof /build/install/lib/libint2.a /build/install/libcint/lib/libcint.a -lm"
# fptest's expected counts: region: dp sp vector scalar ... (see fptest.cpp).
cat "${RESULTS}/fptest.txt"

pids=()
for w in "sto-3g 2 sto3g_8" "cc-pvdz 2 dz_8" "cc-pvtz 1 tz_1"; do
    set -- ${w}
    "${RUN[@]}" -e OMP_NUM_THREADS=1 "${IMAGE}" bash -c "
        DRD=\$(ls -d /dr/DynamoRIO-* 2>/dev/null | head -1); DRD=\${DRD:-/dr}
        \${DRD}/bin64/drrun -c /build/fc/libflopcount.so -- /build/eri_roof \
            /basis $1 $2 1e-10 1 1 md hgp hgpb rys auto libint libcint \
            > /results/c_$3.txt 2>&1" &
    pids+=($!)
done
for p in "${pids[@]}"; do wait "$p"; done
echo "counts written to ${RESULTS}"
