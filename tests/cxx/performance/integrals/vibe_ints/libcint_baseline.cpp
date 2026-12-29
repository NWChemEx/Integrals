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

#include "libcint_baseline.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <omp.h>
#include <stdexcept>
extern "C" {
#include <cint.h>
#include <cint_funcs.h>
}

namespace integrals::vibe_ints::testing {
namespace {

/// int_0^inf r^n exp(-a r^2) dr, as PySCF's gaussian_int.
double gaussian_int(int n, double a) {
    const double n1 = 0.5 * (n + 1);
    return std::tgamma(n1) / (2.0 * std::pow(a, n1));
}

} // namespace

struct LibcintBaseline::Impl {
    std::vector<int> atm, bas;
    std::vector<double> env;
    // Global basis-function index of each function of each libcint shell,
    // in libcint's order (contraction-major, then Cartesian component).
    std::vector<std::vector<std::size_t>> fmap;
    std::vector<std::pair<int, int>> pairs;
    CINTOpt* opt       = nullptr;
    std::size_t max_nf = 0, cache_size = 0;
    int natm = 0, nbas = 0;

    std::size_t nf(int b) const { return fmap[b].size(); }

    /// Computes block (i, j) into buf (column-major, nf(i) x nf(j)).
    void block(int i, int j, double* buf, double* cache) const {
        int shls[2] = {i, j};
        int1e_ovlp_cart(buf, nullptr, shls, const_cast<int*>(atm.data()), natm,
                        const_cast<int*>(bas.data()), nbas,
                        const_cast<double*>(env.data()), opt, cache);
    }
};

LibcintBaseline::LibcintBaseline(const std::vector<Shell>& shells, double tau) :
  m_pimpl_(std::make_unique<Impl>()) {
    auto& I = *m_pimpl_;
    I.env.assign(PTR_ENV_START, 0.0);
    std::vector<std::size_t> first(shells.size());
    std::size_t nbf = 0;
    for(std::size_t s = 0; s < shells.size(); ++s) {
        first[s] = nbf;
        nbf += n_cartesian(shells[s].l);
    }
    // Atoms, in order of first appearance.
    std::vector<std::array<double, 3>> centers;
    std::vector<int> atom_of(shells.size());
    for(std::size_t s = 0; s < shells.size(); ++s) {
        const auto& c = shells[s].center;
        auto it       = std::find(centers.begin(), centers.end(), c);
        if(it == centers.end()) {
            centers.push_back(c);
            it = centers.end() - 1;
        }
        atom_of[s] = static_cast<int>(it - centers.begin());
    }
    for(const auto& c : centers) {
        const int ptr = static_cast<int>(I.env.size());
        I.env.insert(I.env.end(), c.begin(), c.end());
        int a[ATM_SLOTS] = {};
        a[CHARGE_OF]     = 1;
        a[PTR_COORD]     = ptr;
        I.atm.insert(I.atm.end(), a, a + ATM_SLOTS);
    }
    I.natm = static_cast<int>(centers.size());
    // Shells: members share a center, an angular momentum, and exponents.
    std::vector<bool> used(shells.size(), false);
    for(std::size_t s = 0; s < shells.size(); ++s) {
        if(used[s]) continue;
        std::vector<std::size_t> mem;
        for(std::size_t t = s; t < shells.size(); ++t)
            if(!used[t] && atom_of[t] == atom_of[s] &&
               shells[t].l == shells[s].l &&
               shells[t].exponents == shells[s].exponents) {
                used[t] = true;
                mem.push_back(t);
            }
        const auto& r   = shells[s];
        const int l     = static_cast<int>(r.l);
        const int np    = static_cast<int>(r.exponents.size());
        const int nctr  = static_cast<int>(mem.size());
        const int p_exp = static_cast<int>(I.env.size());
        I.env.insert(I.env.end(), r.exponents.begin(), r.exponents.end());
        const int p_coef = static_cast<int>(I.env.size());
        for(auto t : mem) {
            // Primitive norms, then the contraction normalized to one, as
            // PySCF's gto.mole._nomalize_contracted_ao does.
            std::vector<double> c(np);
            for(int k = 0; k < np; ++k)
                c[k] = shells[t].coefficients[k] *
                       CINTgto_norm(l, shells[t].exponents[k]);
            double ss = 0.0;
            for(int k = 0; k < np; ++k)
                for(int m = 0; m < np; ++m)
                    ss +=
                      c[k] * c[m] *
                      gaussian_int(2 * l + 2, r.exponents[k] + r.exponents[m]);
            for(auto& x : c) x /= std::sqrt(ss);
            I.env.insert(I.env.end(), c.begin(), c.end());
        }
        int b[BAS_SLOTS] = {};
        b[ATOM_OF]       = atom_of[s];
        b[ANG_OF]        = l;
        b[NPRIM_OF]      = np;
        b[NCTR_OF]       = nctr;
        b[PTR_EXP]       = p_exp;
        b[PTR_COEFF]     = p_coef;
        I.bas.insert(I.bas.end(), b, b + BAS_SLOTS);
        std::vector<std::size_t> f;
        for(auto t : mem)
            for(unsigned k = 0; k < n_cartesian(r.l); ++k)
                f.push_back(first[t] + k);
        I.max_nf = std::max(I.max_nf, f.size());
        I.fmap.push_back(std::move(f));
    }
    I.nbas = static_cast<int>(I.fmap.size());
    int1e_ovlp_optimizer(&I.opt, I.atm.data(), I.natm, I.bas.data(), I.nbas,
                         I.env.data());
    // Cache size: the largest any shell pair asks for.
    for(int i = 0; i < I.nbas; ++i) {
        int shls[2] = {i, i};
        const auto n =
          int1e_ovlp_cart(nullptr, nullptr, shls, I.atm.data(), I.natm,
                          I.bas.data(), I.nbas, I.env.data(), I.opt, nullptr);
        I.cache_size = std::max<std::size_t>(I.cache_size, n);
    }
    // Shell pairs with a non-negligible block, as LibintBaseline.
    std::vector<double> buf(I.max_nf * I.max_nf), cache(I.cache_size);
    for(int i = 0; i < I.nbas; ++i)
        for(int j = 0; j <= i; ++j) {
            I.block(i, j, buf.data(), cache.data());
            double n2 = 0.0;
            for(std::size_t k = 0; k < I.nf(i) * I.nf(j); ++k)
                n2 += buf[k] * buf[k];
            if(std::sqrt(n2) >= tau) I.pairs.emplace_back(i, j);
        }
}

LibcintBaseline::~LibcintBaseline() { CINTdel_optimizer(&m_pimpl_->opt); }

void LibcintBaseline::run(double* S, std::size_t ld) const {
    const auto& I     = *m_pimpl_;
    const auto npairs = static_cast<long>(I.pairs.size());
#pragma omp parallel
    {
        std::vector<double> buf(I.max_nf * I.max_nf), cache(I.cache_size);
#pragma omp for schedule(dynamic, 4)
        for(long p = 0; p < npairs; ++p) {
            const auto [i, j] = I.pairs[p];
            I.block(i, j, buf.data(), cache.data());
            const auto& fi       = I.fmap[i];
            const auto& fj       = I.fmap[j];
            const std::size_t di = fi.size();
            for(std::size_t b = 0; b < fj.size(); ++b)
                for(std::size_t a = 0; a < di; ++a) {
                    const double v        = buf[a + di * b];
                    S[fi[a] * ld + fj[b]] = v;
                    if(i != j) S[fj[b] * ld + fi[a]] = v;
                }
        }
    }
}

void LibcintBaseline::normalize_like(double* S, const double* ref,
                                     std::size_t n, std::size_t ld) const {
    std::vector<double> d(n);
    for(std::size_t i = 0; i < n; ++i)
        d[i] = std::sqrt(ref[i * ld + i] / S[i * ld + i]);
    for(std::size_t i = 0; i < n; ++i)
        for(std::size_t j = 0; j < n; ++j) S[i * ld + j] *= d[i] * d[j];
}

std::size_t LibcintBaseline::n_shell_pairs() const {
    return m_pimpl_->pairs.size();
}

} // namespace integrals::vibe_ints::testing
