<!--
  ~ Copyright 2026 NWChemEx-Project
  ~
  ~ Licensed under the Apache License, Version 2.0 (the "License");
  ~ you may not use this file except in compliance with the License.
  ~ You may obtain a copy of the License at
  ~
  ~ http://www.apache.org/licenses/LICENSE-2.0
  ~
  ~ Unless required by applicable law or agreed to in writing, software
  ~ distributed under the License is distributed on an "AS IS" BASIS,
  ~ WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
  ~ See the License for the specific language governing permissions and
  ~ limitations under the License.
-->

ERI roofline
============

These files measure how close the electron repulsion integrals (ERIs) of
vibe_ints, libint and libcint come to the peak of one CPU core. They time
each library on the same list of shell quartets and count the floating-point
operations (FLOPs) each one executes.

| File | What it does |
| - | - |
| `ceilings.cpp` | Measures the machine's ceilings: vector and scalar FMA throughput, L1 and DRAM bandwidth. |
| `eri_roof.cpp` | Times every library on one Schwarz-screened list of unique shell quartets, per class of angular momenta. |
| `flopcount/` | A DynamoRIO client that counts FLOPs, instructions, loads and stores, by region. `fptest.cpp` checks it. |
| `Dockerfile`, `count_flops.sh` | Run `eri_roof` under `flopcount` in a Linux AArch64 container. |
| `roofline.py` | Combines timings and counts into a roofline plot and a table. |
| `scaling.py` | Plots the strong scaling of computing every unique block (`vibeu`, `libintu`, `libcintu`), with a table. |

Building
--------

`eri_roof` and `roofline_ceilings` are targets of the standalone vibe_ints
build, `vibe_ints/CMakeLists.txt` in this repository. libint must be on
`CMAKE_PREFIX_PATH`; libcint is optional:

```
cmake -S vibe_ints -B build_vibe -DCMAKE_BUILD_TYPE=Release \
      -DCMAKE_PREFIX_PATH=<libint install> -DVIBE_LIBCINT_ROOT=<libcint install>
cmake --build build_vibe --target eri_roof roofline_ceilings
```

Timing
------

```
eri_roof <basis dir> <basis> <edge> <tau> <reps> <threads> <libraries...>
```

* The system is `edge`³ water molecules (`water_cluster` of the tests) in
  the given basis; `<basis dir>` is libint's `share/libint/<version>/basis`.
* The libraries are `md`, `hgp` and `rys` (vibe_ints' algorithms, one quartet
  per call), `auto` (vibe_ints' per-class choice), `hgpb` and `autob` (the
  same through `EriEngine::compute_batch`, 64 quartets per call), `libint`
  and `libcint`.
* With one thread, each class is timed by its thread CPU time, after a
  warm-up pass, and printed as `<library> <class> <quartets> <integrals>
  <seconds>`. With more, the whole list is timed by wall time, best of
  `reps`, as class `all`. libint and libcint are threaded as their own
  drivers do, with one engine or cache per thread. A library which was not
  threaded would be timed serially and charged that time at every thread
  count.
* libint is given precision `1e-4 tau`, so that its screening does not
  drop more than vibe_ints' contract allows.
* The libraries above share one list of quartets, screened by libint's
  Schwarz bounds and grouped by class, which is made before timing. `vibeu`,
  `libintu` and `libcintu` time instead everything from the shells to every
  unique block, by wall time with any number of threads, printed as class
  `all`: for vibe_ints the engine and `EriEngine::for_each_unique`, for
  libint and libcint their Schwarz bounds and the loop over the unique
  quartets, as hartree-fock++ and PySCF do. Their quartet counts are of the
  blocks each computes.
* `vibe1`, `vibe1n`, `vibe1d`, `libint1` and `libcint1` time one quartet
  from nothing: from the four shells' raw data to the block, with all of the
  library's setup (normalization, pair data, screening, scratch space). They
  run on one thread, whatever the thread count. Up to 16 quartets of each
  class are timed, each as the best of three runs of `reps` repetitions
  after a warm-up, and the mean time per quartet is printed as `<library>
  <class> <quartets timed> <integrals per quartet> <seconds>`. `vibe1` is
  Head-Gordon-Pople with Schwarz screening, `vibe1n` the same without it,
  `vibe1d` `EriOptions`' defaults; libcint gets no optimizer.
* `ERI_ROOF_BATCH=<n>` sets the quartets per call of `compute_batch()`, and
  per chunk of the threads' schedule (default 64).
* `ERI_ROOF_CLASSES=<names>` times only the classes whose names (such as
  `dddd`) appear in the string, e.g. `ERI_ROOF_CLASSES=pppp,ddpp`.
* Before 2026-12-22, `autob` timed Rys quadrature rather than vibe_ints'
  per-class choice; numbers for `autob` from before then are Rys.

Counting FLOPs
--------------

The Apple M3 has no performance counter for FLOPs, so `flopcount` counts
them by instrumenting every executed instruction under DynamoRIO, on Linux
AArch64. An FMA counts 2, each other add, subtract, multiply, divide, square
root and reciprocal 1, per vector lane; compares, min/max and conversions
count 0. `eri_roof` marks its regions by calling `roi_mark`, which the
client intercepts.

```
count_flops.sh <dynamorio dir> <libint-2.9.0.tgz> <libcint src> <basis dir> <results dir> [setup]
```

`setup` builds the image and libint and libcint in the docker volume
`eri-roof-build` (once; about 15 minutes). The script then builds `flopcount`
and `eri_roof` from this checkout, checks `fptest`, and writes
`<results dir>/c_<workload>.txt` for STO-3G and cc-pVDZ (8 waters) and
cc-pVTZ (1 water).

Plotting
--------

Put the single-thread timings next to the counts as `t_<workload>.txt`, then

```
python roofline.py <results dir> <out prefix> sto3g_8 dz_8 tz_1
```

writes `<out prefix>.png` and `<out prefix>.md`. The ceilings in
`roofline.py` are those `ceilings.cpp` measured on an M3 Max; change them for
another machine.

For strong scaling, time every unique block at several thread counts, each
line prefixed by its thread count, e.g. for cc-pVDZ (8 waters):

```
for t in 1 2 4 6 8 10 12 16; do
  ./eri_roof <basis dir> cc-pvdz 2 1e-10 2 $t vibeu libintu libcintu |
    grep -v '^#' | sed "s/^/$t /"
done > <results dir>/s_cc-pvdz_8.txt
python scaling.py <results dir> <out prefix> cc-pvdz_8 cc-pvtz_8
```

writes `<out prefix>.png` (wall time against threads, with each library's
ideal from its own serial time, and parallel efficiency) and
`<out prefix>.md`. `P_CORES` in `scaling.py` marks where the M3 Max's 12
performance cores end; change it for another machine.
