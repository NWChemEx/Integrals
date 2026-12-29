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

/** @file export_eri_cases.cpp
 *
 *  Writes vibe_ints' electron repulsion integrals for the systems of
 *  eri_cases.hpp, for LeanEST's checker. Only the quartets of
 *  eri_check_quartets() are written, because the checker is slow; for the
 *  systems around the cutoffs, <max quartets> is ignored.
 *
 *  Usage: export_eri_cases <cases> <tau> <max quartets> <algorithm>
 *                          <out.json> [corrupt]
 *
 *  <algorithm> is md, hgp, rys or automatic (see EriAlgorithm).
 *
 *  The file's tolerance is eri_error_bound(). With a fifth argument, one
 *  element is changed by three times that bound, to test that the checker
 *  rejects the file.
 */

#include "../../../testing/integrals/vibe_ints/eri_cases.hpp"
#include "../../../testing/integrals/vibe_ints/leanest_result.hpp"
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

using namespace integrals::vibe_ints;
using namespace integrals::vibe_ints::testing;

int main(int argc, char** argv) {
    const double tau          = argc < 6 ? 0.0 : std::atof(argv[2]);
    const long max_qs         = argc < 6 ? 0 : std::atol(argv[3]);
    const std::string names[] = {"md", "hgp", "rys", "automatic"};
    const EriAlgorithm algs[] = {EriAlgorithm::mcmurchie_davidson,
                                 EriAlgorithm::head_gordon_pople,
                                 EriAlgorithm::rys, EriAlgorithm::automatic};
    int alg                   = -1;
    for(int i = 0; i < 4 && argc >= 6; ++i)
        if(names[i] == argv[4]) alg = i;
    if(!(tau > 0.0) || max_qs < 0 || alg < 0) {
        std::fprintf(stderr,
                     "usage: %s cases tau max_quartets "
                     "md|hgp|rys|automatic out.json [corrupt]\n",
                     argv[0]);
        return 1;
    }
    const auto systems = eri_cases(argv[1], tau);
    const double bound = eri_error_bound(systems, tau);

    LeanestResult result;
    bool corrupt         = argc > 6;
    std::size_t elements = 0;
    for(const auto& shells : systems) {
        const EriEngine engine(shells, {tau, algs[alg]});
        const auto first = result.add_shells(shells);
        for(const auto& q : eri_check_quartets(argv[1], shells, max_qs)) {
            std::vector<double> block(block_size(shells, q));
            engine.compute(q[0], q[1], q[2], q[3], block.data());
            if(corrupt) block.back() += 3.0 * bound;
            corrupt = false;
            elements += block.size();
            result.add_quartet(first, q, std::move(block));
        }
    }
    result.write(argv[5], bound, "eri");
    std::printf("wrote %zu elements of %zu systems to %s\n", elements,
                systems.size(), argv[5]);
    return 0;
}
