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

#include "libint_baseline.hpp"
#include <Eigen/Dense>
#include <libint2.hpp>
#include <mutex>
#include <omp.h>

namespace integrals::vibe_ints::testing {

using RowMatrix =
  Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;

namespace {

// libint2::parallel_do from libint's hartree-fock++ test.
template<typename Lambda>
void parallel_do(Lambda& lambda) {
#pragma omp parallel
    {
        auto thread_id = omp_get_thread_num();
        lambda(thread_id);
    }
}

} // namespace

struct LibintBaseline::Impl {
    std::vector<libint2::Shell> obs;
    std::vector<std::size_t> shell2bf;
    std::vector<std::vector<std::size_t>> splist;
    std::size_t max_nprim = 0;
    int max_l             = 0;
    libint2::Operator op  = libint2::Operator::overlap;
    std::vector<std::pair<double, std::array<double, 3>>> charges;
};

LibintBaseline::LibintBaseline(const std::vector<Shell>& shells, double tau,
                               LibintOperator op,
                               const std::vector<PointCharge>& charges) :
  m_pimpl_(std::make_unique<Impl>()) {
    static std::once_flag once;
    std::call_once(once, [] { libint2::initialize(); });
    auto& d = *m_pimpl_;
    if(op == LibintOperator::kinetic) d.op = libint2::Operator::kinetic;
    if(op == LibintOperator::nuclear) d.op = libint2::Operator::nuclear;
    for(const auto& c : charges) d.charges.emplace_back(c.charge, c.center);
    std::size_t n = 0;
    for(const auto& s : shells) {
        libint2::svector<double> e(s.exponents.begin(), s.exponents.end());
        libint2::svector<double> c(s.coefficients.begin(),
                                   s.coefficients.end());
        d.obs.emplace_back(
          e,
          libint2::svector<libint2::Shell::Contraction>{
            {static_cast<int>(s.l), false, c}},
          std::array<double, 3>{s.center[0], s.center[1], s.center[2]});
        d.shell2bf.push_back(n);
        n += d.obs.back().size();
        d.max_nprim = std::max(d.max_nprim, d.obs.back().nprim());
        d.max_l     = std::max(d.max_l, static_cast<int>(s.l));
    }

    // compute_shellpairs from hartree-fock++, with threshold tau.
    const auto nsh = d.obs.size();
    d.splist.assign(nsh, {});
    const int nthreads = omp_get_max_threads();
    std::vector<libint2::Engine> engines(nthreads);
    engines[0] =
      libint2::Engine(libint2::Operator::overlap, d.max_nprim, d.max_l, 0);
    engines[0].set_precision(0.);
    for(int i = 1; i < nthreads; ++i) engines[i] = engines[0];
    std::mutex mx;
    auto compute = [&](int thread_id) {
        const auto& buf = engines[thread_id].results();
        for(std::size_t s1 = 0, s12 = 0; s1 != nsh; ++s1) {
            const auto n1 = d.obs[s1].size();
            for(std::size_t s2 = 0; s2 <= s1; ++s2, ++s12) {
                if(s12 % nthreads != static_cast<std::size_t>(thread_id))
                    continue;
                bool significant = (d.obs[s1].O == d.obs[s2].O);
                if(!significant) {
                    const auto n2 = d.obs[s2].size();
                    engines[thread_id].compute(d.obs[s1], d.obs[s2]);
                    Eigen::Map<const RowMatrix> m(buf[0], n1, n2);
                    significant = (m.norm() >= tau);
                }
                if(significant) {
                    std::lock_guard<std::mutex> g(mx);
                    d.splist[s1].push_back(s2);
                }
            }
        }
    };
    parallel_do(compute);
    for(auto& l : d.splist) std::sort(l.begin(), l.end());
}

LibintBaseline::~LibintBaseline() = default;

std::size_t LibintBaseline::n_shell_pairs() const {
    std::size_t n = 0;
    for(const auto& l : m_pimpl_->splist) n += l.size();
    return n;
}

void LibintBaseline::run(double* S, std::size_t ld) const {
    const auto& d      = *m_pimpl_;
    const auto& obs    = d.obs;
    const auto nshells = obs.size();
    const int nthreads = omp_get_max_threads();
    Eigen::Map<RowMatrix, 0, Eigen::OuterStride<>> result(
      S, ld, ld, Eigen::OuterStride<>(ld));

    // compute_1body_ints from hartree-fock++.
    std::vector<libint2::Engine> engines(nthreads);
    engines[0] = libint2::Engine(d.op, d.max_nprim, d.max_l, 0);
    if(d.op == libint2::Operator::nuclear) engines[0].set_params(d.charges);
    for(int i = 1; i != nthreads; ++i) engines[i] = engines[0];

    auto compute = [&](int thread_id) {
        const auto& buf = engines[thread_id].results();
        for(std::size_t s1 = 0; s1 != nshells; ++s1) {
            auto bf1       = d.shell2bf[s1];
            auto n1        = obs[s1].size();
            auto s1_offset = s1 * (s1 + 1) / 2;
            for(auto s2 : d.splist[s1]) {
                auto s12 = s1_offset + s2;
                if(s12 % nthreads != static_cast<std::size_t>(thread_id))
                    continue;
                auto bf2 = d.shell2bf[s2];
                auto n2  = obs[s2].size();
                engines[thread_id].compute(obs[s1], obs[s2]);
                Eigen::Map<const RowMatrix> buf_mat(buf[0], n1, n2);
                result.block(bf1, bf2, n1, n2) = buf_mat;
                if(s1 != s2)
                    result.block(bf2, bf1, n2, n1) = buf_mat.transpose();
            }
        }
    };
    parallel_do(compute);
}

void LibintBaseline::run_write_only(double* S, std::size_t ld) const {
    const auto& d      = *m_pimpl_;
    const auto nshells = d.obs.size();
    const int nthreads = omp_get_max_threads();
    Eigen::Map<RowMatrix, 0, Eigen::OuterStride<>> result(
      S, ld, ld, Eigen::OuterStride<>(ld));
    auto compute = [&](int thread_id) {
        for(std::size_t s1 = 0; s1 != nshells; ++s1) {
            auto bf1       = d.shell2bf[s1];
            auto n1        = d.obs[s1].size();
            auto s1_offset = s1 * (s1 + 1) / 2;
            for(auto s2 : d.splist[s1]) {
                auto s12 = s1_offset + s2;
                if(s12 % nthreads != static_cast<std::size_t>(thread_id))
                    continue;
                auto bf2 = d.shell2bf[s2];
                auto n2  = d.obs[s2].size();
                result.block(bf1, bf2, n1, n2).setConstant(1.0);
                if(s1 != s2) result.block(bf2, bf1, n2, n1).setConstant(1.0);
            }
        }
    };
    parallel_do(compute);
}

struct LibintEri::Impl {
    std::vector<libint2::Shell> obs;
    mutable libint2::Engine engine;
};

LibintEri::LibintEri(const std::vector<Shell>& shells) :
  m_pimpl_(std::make_unique<Impl>()) {
    static std::once_flag once;
    std::call_once(once, [] { libint2::initialize(); });
    auto& d               = *m_pimpl_;
    std::size_t max_nprim = 0;
    int max_l             = 0;
    for(const auto& s : shells) {
        libint2::svector<double> e(s.exponents.begin(), s.exponents.end());
        libint2::svector<double> c(s.coefficients.begin(),
                                   s.coefficients.end());
        d.obs.emplace_back(
          e,
          libint2::svector<libint2::Shell::Contraction>{
            {static_cast<int>(s.l), false, c}},
          std::array<double, 3>{s.center[0], s.center[1], s.center[2]});
        max_nprim = std::max(max_nprim, d.obs.back().nprim());
        max_l     = std::max(max_l, static_cast<int>(s.l));
    }
    d.engine = libint2::Engine(libint2::Operator::coulomb, max_nprim, max_l, 0);
    d.engine.set_precision(0.0);
}

LibintEri::~LibintEri() = default;

void LibintEri::compute(std::size_t a, std::size_t b, std::size_t c,
                        std::size_t d, double* out) const {
    const auto& obs = m_pimpl_->obs;
    auto& engine    = m_pimpl_->engine;
    engine.compute(obs[a], obs[b], obs[c], obs[d]);
    const std::size_t n =
      obs[a].size() * obs[b].size() * obs[c].size() * obs[d].size();
    const double* r = engine.results()[0];
    for(std::size_t i = 0; i < n; ++i) out[i] = r ? r[i] : 0.0;
}

} // namespace integrals::vibe_ints::testing
