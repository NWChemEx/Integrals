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

/** @file export_overlap.cpp
 *
 *  Writes a vibe_ints overlap result for LeanEST's checker.
 *
 *  Usage: export_overlap <basis.g94> <cluster edge n> <tau> <out.json>
 *                        [max blocks] [seed] [mixed precision (0 or 1)]
 *
 *  The whole matrix is computed with vibe_ints at tolerance tau. Then every
 *  shell-pair block is written if there are at most `max blocks` of them;
 *  otherwise a random sample of `max blocks` blocks is written, half of them
 *  drawn from blocks that were screened out (i.e., are zero) and half from
 *  the rest. The format is LeanestResult's.
 */

#include "../../../testing/integrals/vibe_ints/leanest_result.hpp"
#include "../../../testing/integrals/vibe_ints/molecules.hpp"
#include <cstdio>
#include <cstdlib>
#include <integrals/vibe_ints/overlap.hpp>
#include <random>
#include <string>
#include <utility>
#include <vector>

using namespace integrals::vibe_ints;
using namespace integrals::vibe_ints::testing;

int main(int argc, char** argv) {
    if(argc < 5) {
        std::fprintf(stderr,
                     "usage: %s basis.g94 n tau out.json [max_blocks] [seed] "
                     "[mixed]\n",
                     argv[0]);
        return 1;
    }
    const auto lib         = read_g94(argv[1]);
    const int n            = std::atoi(argv[2]);
    const double tau       = std::atof(argv[3]);
    const std::size_t maxb = argc > 5 ? std::atol(argv[5]) : 2000;
    const unsigned seed    = argc > 6 ? std::atoi(argv[6]) : 1;
    const bool mixed       = argc > 7 && std::atoi(argv[7]) != 0;
    const auto shells      = make_shells(water_cluster(n), lib);
    const auto N           = nbf(shells);
    std::vector<double> S(N * N, 0.0);
    overlap_matrix(shells, S.data(), N, OverlapOptions{tau, mixed});

    std::vector<std::size_t> first;
    std::size_t bf = 0;
    for(const auto& s : shells) {
        first.push_back(bf);
        bf += n_cartesian(s.l);
    }
    auto is_zero = [&](std::size_t a, std::size_t b) {
        for(std::size_t i = 0; i < n_cartesian(shells[a].l); ++i)
            for(std::size_t j = 0; j < n_cartesian(shells[b].l); ++j)
                if(S[(first[a] + i) * N + first[b] + j] != 0.0) return false;
        return true;
    };

    std::vector<std::pair<std::size_t, std::size_t>> pairs, zero, nonzero;
    for(std::size_t a = 0; a < shells.size(); ++a)
        for(std::size_t b = 0; b <= a; ++b)
            (is_zero(a, b) ? zero : nonzero).emplace_back(a, b);
    if(zero.size() + nonzero.size() <= maxb) {
        pairs = nonzero;
        pairs.insert(pairs.end(), zero.begin(), zero.end());
    } else {
        std::mt19937 rng(seed);
        auto take = [&](auto& from, std::size_t k) {
            std::shuffle(from.begin(), from.end(), rng);
            k = std::min(k, from.size());
            pairs.insert(pairs.end(), from.begin(), from.begin() + k);
        };
        take(zero, maxb / 2);
        take(nonzero, maxb - std::min(maxb / 2, zero.size()));
    }

    LeanestResult result;
    result.add(shells, S.data(), N, pairs);
    result.write(argv[4], tau);
    std::printf("wrote %zu blocks (%zu zero, %zu nonzero available) to %s\n",
                pairs.size(), zero.size(), nonzero.size(), argv[4]);
    return 0;
}
