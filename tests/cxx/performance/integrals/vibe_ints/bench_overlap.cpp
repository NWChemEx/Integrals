/*
 * Copyright 2026 NWChemEx-Project
 *
 * Licensed under the Apache License, Version 2.0 (the "License");
 * you may not use this file except in compliance with the License.
 * You may obtain a copy of the License at
 *
 * http://www.apache.org/licenses/LICENSE-2.0
 *
 * Unless required by applicable law or agreed to in writing, software
 * distributed under the License is distributed on an "AS IS" BASIS,
 * WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
 * See the License for the specific language governing permissions and
 * limitations under the License.
 */

/** @file bench_overlap.cpp
 *
 *  Compares vibe_ints' overlap matrix with libint's, on water clusters.
 *
 *  Usage: bench_overlap <basis.g94> <cluster edge n> [tau] [repeats]
 *
 *  Both codes fill a pre-zeroed, row-major nbf x nbf matrix with the same
 *  number of OpenMP threads (set with OMP_NUM_THREADS). The libint timing
 *  includes engine construction and the integral loop of libint's
 *  hartree-fock++ test; libint's shell construction and its screened
 *  shell-pair list are built before timing. The vibe_ints timing includes
 *  everything: normalization, grouping, screening, and the integrals. The
 *  best of several repeats is reported for each.
 *
 *  When built with libcint (VIBE_HAVE_LIBCINT), libcint is timed too, set up
 *  as PySCF sets it up and run as PySCF's driver runs it; see
 *  libcint_baseline.hpp. Its setup and shell-pair list are not timed.
 *  Likewise NWChem's kernels when built with them (VIBE_HAVE_NWCHEM); see
 *  nwchem_baseline.hpp, and SIMINT's (VIBE_HAVE_SIMINT); see
 *  simint_baseline.hpp.
 */

#include "../../../testing/integrals/vibe_ints/molecules.hpp"
#include "libint_baseline.hpp"
#ifdef VIBE_HAVE_LIBCINT
#include "libcint_baseline.hpp"
#endif
#ifdef VIBE_HAVE_SIMINT
#include "simint_baseline.hpp"
#endif
#ifdef VIBE_HAVE_NWCHEM
#include "nwchem_baseline.hpp"
#endif
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <integrals/vibe_ints/overlap.hpp>
#include <omp.h>
#include <string>
#include <vector>

using namespace integrals::vibe_ints;
using namespace integrals::vibe_ints::testing;

template<typename F>
double best_of(int reps, std::vector<double>& S, F&& f) {
    double best = 1e300;
    for(int r = 0; r < reps; ++r) {
        std::fill(S.begin(), S.end(), 0.0);
        const auto t0 = std::chrono::steady_clock::now();
        f();
        const auto t1 = std::chrono::steady_clock::now();
        best = std::min(best, std::chrono::duration<double>(t1 - t0).count());
    }
    return best;
}

int main(int argc, char** argv) {
    if(argc < 3) {
        std::fprintf(stderr, "usage: %s basis.g94 n [tau=1e-7] [repeats=5]\n",
                     argv[0]);
        return 1;
    }
    const auto lib    = read_g94(argv[1]);
    const int n       = std::atoi(argv[2]);
    const double tau  = argc > 3 ? std::atof(argv[3]) : 1e-7;
    const int reps    = argc > 4 ? std::atoi(argv[4]) : 5;
    const auto atoms  = water_cluster(n);
    const auto shells = make_shells(atoms, lib);
    const auto N      = nbf(shells);

    std::printf("waters=%d atoms=%zu shells=%zu nbf=%zu threads=%d tau=%g\n",
                n * n * n, atoms.size(), shells.size(), N,
                omp_get_max_threads(), tau);

    LibintBaseline li(shells, tau);
    std::vector<double> Sl(N * N), Sv(N * N);
    const double tl = best_of(reps, Sl, [&] { li.run(Sl.data(), N); });
    std::vector<double> Sw(N * N);
    const double tw =
      best_of(reps, Sw, [&] { li.run_write_only(Sw.data(), N); });
    std::vector<double> Sd(N * N);
    const double td = best_of(reps, Sd, [&] {
        overlap_matrix(shells, Sd.data(), N, OverlapOptions{tau, false});
    });
    const double tv = best_of(reps, Sv, [&] {
        overlap_matrix(shells, Sv.data(), N, OverlapOptions{tau, true});
    });

    // Accuracy is judged against libint without screening, i.e., against
    // libint's full-precision values for every shell pair.
    std::vector<double> Sref(N * N, 0.0);
    LibintBaseline(shells, 0.0).run(Sref.data(), N);
    double maxdiff = 0.0, maxdiff_d = 0.0, maxdiff_lscreen = 0.0;
    for(std::size_t i = 0; i < N * N; ++i) {
        maxdiff         = std::max(maxdiff, std::abs(Sref[i] - Sv[i]));
        maxdiff_d       = std::max(maxdiff_d, std::abs(Sref[i] - Sd[i]));
        maxdiff_lscreen = std::max(maxdiff_lscreen, std::abs(Sref[i] - Sl[i]));
    }

#ifdef VIBE_HAVE_LIBCINT
    LibcintBaseline lc(shells, tau);
    std::vector<double> Sc(N * N);
    const double tc = best_of(reps, Sc, [&] { lc.run(Sc.data(), N); });
    lc.normalize_like(Sc.data(), Sref.data(), N, N);
    double maxdiff_c = 0.0;
    for(std::size_t i = 0; i < N * N; ++i)
        maxdiff_c = std::max(maxdiff_c, std::abs(Sref[i] - Sc[i]));
    std::printf("libcint  : %10.6f s (%zu shell pairs; vibe dbl is %.2fx "
                "faster)\n",
                tc, lc.n_shell_pairs(), tc / td);
    std::printf("max |S_ref - S_libcint|  = %.3e (libint's normalization)\n",
                maxdiff_c);
#endif
#ifdef VIBE_HAVE_SIMINT
    SimintBaseline sm(shells, tau);
    std::vector<double> Ssm(N * N);
    const double tsm  = best_of(reps, Ssm, [&] { sm.run(Ssm.data(), N); });
    double maxdiff_sm = 0.0;
    for(std::size_t i = 0; i < N * N; ++i)
        maxdiff_sm = std::max(maxdiff_sm, std::abs(Sref[i] - Ssm[i]));
    std::printf("simint   : %10.6f s (%zu shell pairs; vibe dbl is %.2fx "
                "faster)\n",
                tsm, sm.n_shell_pairs(), tsm / td);
    std::printf("max |S_ref - S_simint|   = %.3e\n", maxdiff_sm);
#endif
#ifdef VIBE_HAVE_NWCHEM
    for(auto k : {NWChemBaseline::Kernel::hondo, NWChemBaseline::Kernel::md}) {
        const bool hondo = k == NWChemBaseline::Kernel::hondo;
        NWChemBaseline nw(shells, tau, k);
        std::vector<double> Sn(N * N);
        const double tn = best_of(reps, Sn, [&] { nw.run(Sn.data(), N); });
        nw.normalize_like(Sn.data(), Sref.data(), N, N);
        double maxdiff_n = 0.0;
        for(std::size_t i = 0; i < N * N; ++i)
            maxdiff_n = std::max(maxdiff_n, std::abs(Sref[i] - Sn[i]));
        std::printf("%s: %10.6f s (%s; vibe dbl is %.2fx faster)\n",
                    hondo ? "nw hondo" : "nw md   ", tn,
                    hondo ? "1 thread only" : "threaded", tn / td);
        std::printf("max |S_ref - S_%s| = %.3e\n", hondo ? "nwhondo" : "nwmd",
                    maxdiff_n);
    }
#endif
    std::printf("libint shell pairs (screened) = %zu of %zu\n",
                li.n_shell_pairs(), shells.size() * (shells.size() + 1) / 2);
    std::printf("libint   : %10.6f s\n", tl);
    std::printf("writes   : %10.6f s (libint's blocks, writes only)\n", tw);
    std::printf("vibe dbl : %10.6f s (double precision only)\n", td);
    std::printf("vibe_ints: %10.6f s (mixed precision)\n", tv);
    std::printf("speedup  : %10.2fx (double only: %.2fx)\n", tl / tv, tl / td);
    std::printf("max |S_ref - S_vibe|     = %.3e (tau = %.1e)\n", maxdiff, tau);
    std::printf("max |S_ref - S_vibe dbl| = %.3e\n", maxdiff_d);
    std::printf("max |S_ref - S_libint|   = %.3e (libint's screening)\n",
                maxdiff_lscreen);
    return (maxdiff <= tau && maxdiff_d <= tau) ? 0 : 2;
}
