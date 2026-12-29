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

#include "simint_baseline.hpp"
#include <algorithm>
#include <cmath>
#include <simint/osoei/osoei.h>

namespace integrals::vibe_ints::testing {

struct SimintBaseline::Impl {
    std::vector<std::vector<double>> alpha, coef;
    std::vector<simint_shell> sh;
    std::vector<std::size_t> first, nf;
    std::vector<std::pair<int, int>> pairs;
    std::size_t max_nf = 0;
};

SimintBaseline::SimintBaseline(const std::vector<Shell>& shells, double tau) :
  m_pimpl_(std::make_unique<Impl>()) {
    auto& I        = *m_pimpl_;
    const auto ns  = shells.size();
    std::size_t nb = 0;
    I.alpha.resize(ns);
    I.coef.resize(ns);
    I.sh.resize(ns);
    for(std::size_t s = 0; s < ns; ++s) {
        const auto& r = shells[s];
        I.alpha[s]    = r.exponents;
        I.coef[s]     = libint_normalized_coefficients(r);
        auto& x       = I.sh[s];
        x             = simint_shell{};
        x.am          = static_cast<int>(r.l);
        x.nprim       = static_cast<int>(r.exponents.size());
        x.x           = r.center[0];
        x.y           = r.center[1];
        x.z           = r.center[2];
        x.alpha       = I.alpha[s].data();
        x.coef        = I.coef[s].data();
        I.first.push_back(nb);
        I.nf.push_back(n_cartesian(r.l));
        nb += I.nf.back();
        I.max_nf = std::max(I.max_nf, I.nf.back());
    }
    // Shell pairs with a non-negligible block, as LibintBaseline.
    std::vector<double> buf(I.max_nf * I.max_nf);
    for(std::size_t i = 0; i < ns; ++i)
        for(std::size_t j = 0; j <= i; ++j) {
            simint_compute_osoei_overlap(&I.sh[i], &I.sh[j], buf.data());
            double n2 = 0.0;
            for(std::size_t k = 0; k < I.nf[i] * I.nf[j]; ++k)
                n2 += buf[k] * buf[k];
            if(std::sqrt(n2) >= tau)
                I.pairs.emplace_back(static_cast<int>(i), static_cast<int>(j));
        }
}

SimintBaseline::~SimintBaseline() = default;

void SimintBaseline::run(double* S, std::size_t ld) const {
    const auto& I     = *m_pimpl_;
    const auto npairs = static_cast<long>(I.pairs.size());
#pragma omp parallel
    {
        std::vector<double> buf(I.max_nf * I.max_nf);
#pragma omp for schedule(dynamic, 4)
        for(long p = 0; p < npairs; ++p) {
            const auto [i, j] = I.pairs[p];
            simint_compute_osoei_overlap(&I.sh[i], &I.sh[j], buf.data());
            const std::size_t fi = I.first[i], fj = I.first[j];
            const std::size_t di = I.nf[i], dj = I.nf[j];
            for(std::size_t a = 0; a < di; ++a)
                for(std::size_t b = 0; b < dj; ++b) {
                    const double v            = buf[a * dj + b];
                    S[(fi + a) * ld + fj + b] = v;
                    if(i != j) S[(fj + b) * ld + fi + a] = v;
                }
        }
    }
}

std::size_t SimintBaseline::n_shell_pairs() const {
    return m_pimpl_->pairs.size();
}

} // namespace integrals::vibe_ints::testing
