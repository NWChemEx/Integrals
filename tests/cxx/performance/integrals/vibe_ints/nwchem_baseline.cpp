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

#include "nwchem_baseline.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <omp.h>

// NWChem's Fortran routines and COMMON blocks (default integer and logical
// kinds, i.e., 4 bytes).
extern "C" {
void hnd_whermt_();
void hnd_1emem_(int* maxang);
void defnxyz_(int* lmax);
void hnd_stvint_(const double* xyzi, const double* expi, const double* coefi,
                 int* npi, int* ngi, int* li, const double* xyzj,
                 const double* expj, const double* coefj, int* npj, int* ngj,
                 int* lj, const double* xyz, const double* zan, int* nat,
                 double* s, double* t, double* v, int* lstv, int* dos, int* dot,
                 int* dov, double* scr, int* lscr);
void hf1_(const double* axyz, const double* aprims, const double* acoefs,
          int* npa, int* nca, int* la, const double* bxyz, const double* bprims,
          const double* bcoefs, int* npb, int* ncb, int* lb, const double* cxyz,
          const double* zan, const double* exinv, int* ncenters, double* bo2i,
          double* bkei, double* bnai, int* nints, int* o2i, int* kei, int* nai,
          int* canab, int* dryrun, double* w0, int* maxw0);
extern struct {
    int normf, normp, itol;
} hnd_baspar_;
extern struct {
    int hermit_done;
} hnd_herini_;
extern struct {
    double val_int_acc, val_int_acc_std, val_int_acc_high;
} comacc_;

// The two NWChem utilities the kernels call.
void errquit_(const char* msg, int* code, int* type, std::size_t len) {
    std::fprintf(stderr, "NWChem errquit: %.*s (%d, %d)\n",
                 static_cast<int>(len), msg, *code, *type);
    std::abort();
}
void util_flush_(int*) {}
}

namespace integrals::vibe_ints::testing {

struct NWChemBaseline::Impl {
    struct NShell {
        std::array<double, 3> xyz;
        int l, np, nc;
        std::vector<double> exps, coefs; // coefs: [contraction][prim]
        std::vector<std::size_t> fmap;   // basis-function index per function
    };
    Kernel kernel;
    std::vector<NShell> sh;
    std::vector<std::pair<int, int>> pairs;
    std::size_t max_nf = 0;
    int lscr           = 0;

    /// Computes block (i, j) into buf, row-major nf(i) x nf(j).
    void block(int i, int j, double* buf, double* scr) const {
        const auto& A = sh[i];
        const auto& B = sh[j];
        int la = A.l, lb = B.l, npa = A.np, npb = B.np, nca = A.nc, ncb = B.nc;
        int one = 1, t = 1, f = 0, lscr_ = lscr;
        const double zero3[3] = {0.0, 0.0, 0.0}, zan = 0.0, exinv = 0.0;
        double dummy[1];
        if(kernel == Kernel::hondo) {
            int lstv = static_cast<int>(max_nf * max_nf);
            hnd_stvint_(A.xyz.data(), A.exps.data(), A.coefs.data(), &npa, &nca,
                        &la, B.xyz.data(), B.exps.data(), B.coefs.data(), &npb,
                        &ncb, &lb, zero3, &zan, &one, buf, dummy, dummy, &lstv,
                        &t, &f, &f, scr, &lscr_);
        } else {
            int nints = static_cast<int>(A.fmap.size() * B.fmap.size());
            hf1_(A.xyz.data(), A.exps.data(), A.coefs.data(), &npa, &nca, &la,
                 B.xyz.data(), B.exps.data(), B.coefs.data(), &npb, &ncb, &lb,
                 zero3, &zan, &exinv, &one, buf, dummy, dummy, &nints, &t, &f,
                 &f, &f, &f, scr, &lscr_);
        }
    }
};

NWChemBaseline::NWChemBaseline(const std::vector<Shell>& shells, double tau,
                               Kernel kernel) :
  m_pimpl_(std::make_unique<Impl>()) {
    auto& I  = *m_pimpl_;
    I.kernel = kernel;
    // What int_init / hnd_init do.
    hnd_baspar_.itol        = 15;
    hnd_herini_.hermit_done = 0;
    comacc_.val_int_acc     = 1e-15;
    comacc_.val_int_acc_std = 1e-15;
    int maxang              = 0;
    for(const auto& s : shells) maxang = std::max(maxang, int(s.l));
    hnd_whermt_();
    hnd_1emem_(&maxang);
    defnxyz_(&maxang); // tables through 4 * maxang

    std::vector<std::size_t> first(shells.size());
    std::size_t nbf = 0;
    for(std::size_t s = 0; s < shells.size(); ++s) {
        first[s] = nbf;
        nbf += n_cartesian(shells[s].l);
    }
    // Shells; for hf1, those sharing a center, l, and exponents grouped.
    std::vector<bool> used(shells.size(), false);
    for(std::size_t s = 0; s < shells.size(); ++s) {
        if(used[s]) continue;
        std::vector<std::size_t> mem{s};
        used[s] = true;
        if(kernel == Kernel::md)
            for(std::size_t t = s + 1; t < shells.size(); ++t)
                if(!used[t] && shells[t].center == shells[s].center &&
                   shells[t].l == shells[s].l &&
                   shells[t].exponents == shells[s].exponents) {
                    used[t] = true;
                    mem.push_back(t);
                }
        Impl::NShell n;
        n.xyz  = shells[s].center;
        n.l    = static_cast<int>(shells[s].l);
        n.np   = static_cast<int>(shells[s].exponents.size());
        n.nc   = static_cast<int>(mem.size());
        n.exps = shells[s].exponents;
        for(auto t : mem) {
            const auto c = libint_normalized_coefficients(shells[t]);
            n.coefs.insert(n.coefs.end(), c.begin(), c.end());
        }
        // NWChem's order within a generally contracted shell: contraction
        // by contraction, Cartesian components within each.
        for(auto t : mem)
            for(unsigned k = 0; k < n_cartesian(shells[t].l); ++k)
                n.fmap.push_back(first[t] + k);
        I.max_nf = std::max(I.max_nf, n.fmap.size());
        I.sh.push_back(std::move(n));
    }
    // Scratch: HONDO's size from hnd_1emem's pointers; hf1's from a dry run.
    I.lscr = 3 * (maxang + 1) * (maxang + 3) + 3 * (maxang + 1) * (maxang + 1) +
             3 * (maxang + 1) * (maxang + 1) * (maxang + 1) + 64;
    if(kernel == Kernel::md) {
        int big = 0;
        for(std::size_t i = 0; i < I.sh.size(); ++i)
            for(std::size_t j = 0; j <= i; ++j) {
                auto& A = I.sh[i];
                auto& B = I.sh[j];
                int la = A.l, lb = B.l, npa = A.np, npb = B.np, nca = A.nc,
                    ncb = B.nc, one = 1, t = 1, f = 0, w = 0;
                int nints = static_cast<int>(A.fmap.size() * B.fmap.size());
                const double z3[3] = {0, 0, 0}, z = 0;
                double d[1];
                hf1_(A.xyz.data(), A.exps.data(), A.coefs.data(), &npa, &nca,
                     &la, B.xyz.data(), B.exps.data(), B.coefs.data(), &npb,
                     &ncb, &lb, z3, &z, &z, &one, d, d, d, &nints, &t, &f, &f,
                     &f, &t, d, &w);
                big = std::max(big, w);
            }
        I.lscr = big + 64;
    }
    // Shell pairs with a non-negligible block, as the other baselines.
    std::vector<double> buf(I.max_nf * I.max_nf), scr(I.lscr);
    for(std::size_t i = 0; i < I.sh.size(); ++i)
        for(std::size_t j = 0; j <= i; ++j) {
            I.block(int(i), int(j), buf.data(), scr.data());
            double n2 = 0.0;
            for(std::size_t k = 0;
                k < I.sh[i].fmap.size() * I.sh[j].fmap.size(); ++k)
                n2 += buf[k] * buf[k];
            if(std::sqrt(n2) >= tau) I.pairs.emplace_back(int(i), int(j));
        }
}

NWChemBaseline::~NWChemBaseline() = default;

void NWChemBaseline::run(double* S, std::size_t ld) const {
    const auto& I      = *m_pimpl_;
    const auto npairs  = static_cast<long>(I.pairs.size());
    const int nthreads = I.kernel == Kernel::hondo ? 1 : omp_get_max_threads();
#pragma omp parallel num_threads(nthreads)
    {
        std::vector<double> buf(I.max_nf * I.max_nf), scr(I.lscr);
#pragma omp for schedule(dynamic, 4)
        for(long p = 0; p < npairs; ++p) {
            const auto [i, j] = I.pairs[p];
            I.block(i, j, buf.data(), scr.data());
            const auto& fi       = I.sh[i].fmap;
            const auto& fj       = I.sh[j].fmap;
            const std::size_t dj = fj.size();
            for(std::size_t a = 0; a < fi.size(); ++a)
                for(std::size_t b = 0; b < dj; ++b) {
                    const double v        = buf[a * dj + b];
                    S[fi[a] * ld + fj[b]] = v;
                    if(i != j) S[fj[b] * ld + fi[a]] = v;
                }
        }
    }
}

void NWChemBaseline::normalize_like(double* S, const double* ref, std::size_t n,
                                    std::size_t ld) const {
    std::vector<double> d(n);
    for(std::size_t i = 0; i < n; ++i)
        d[i] = std::sqrt(ref[i * ld + i] / S[i * ld + i]);
    for(std::size_t i = 0; i < n; ++i)
        for(std::size_t j = 0; j < n; ++j) S[i * ld + j] *= d[i] * d[j];
}

std::size_t NWChemBaseline::n_shell_pairs() const {
    return m_pimpl_->pairs.size();
}

} // namespace integrals::vibe_ints::testing
