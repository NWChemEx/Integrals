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

/** @file eri_roof.cpp
 *
 *  Times electron repulsion integrals of vibe_ints, libint and libcint on
 *  water clusters, for the roofline in README.md.
 *
 *  Usage: eri_roof <basis dir> <basis> <cluster edge> <tau> <reps> <threads>
 *                  <libs...>
 *
 *  libs: md hgp rys auto (vibe_ints' algorithms, one compute() per quartet),
 *  hgpb autob (hgp and auto through compute_batch(), 64 quartets of one
 *  class per call), libint, libcint. Every
 *  library computes the same list: the unique quartets of shells (i >= j,
 *  k >= l, ij >= kl) whose Schwarz bound is at least tau, from unscreened
 *  libint and untimed. libint is asked for precision 1e-4 tau, which is what
 *  it needs to keep every element within tau (measured).
 *
 *  - threads = 1: thread CPU time of each class of quartet, after an untimed
 *    warm-up pass, averaged over reps passes. Each class is bracketed by
 *    roi_mark(1 + library * 256 + class) for the FLOP counter in flopcount/.
 *  - threads > 1: wall time of the whole list, sorted by class, best of reps
 *    passes, with an OpenMP dynamic schedule over chunks of 64 quartets.
 * vibe_ints shares one engine; libint and libcint get one engine or cache per
 * thread, as their own drivers do.
 *
 *  The libraries vibeu, libintu and libcintu time instead everything from
 *  the shells to every unique block, by wall time with any number of
 *  threads, best of reps passes: vibe_ints' engine and
 *  EriEngine::for_each_unique(), and libint's or libcint's Schwarz bounds
 *  and loop over the unique quartets.
 *
 *  The libraries vibe1, vibe1n, vibe1d, libint1 and libcint1 time one
 *  quartet from nothing (the shells' raw data to the block, setup
 *  included), on one thread: up to 16 quartets of each class, each the best
 *  of three runs of reps repetitions. vibe1 is Head-Gordon-Pople with
 *  Schwarz screening, vibe1n without, vibe1d EriOptions' defaults.
 *
 *  If the environment variable ERI_ROOF_CLASSES is set, only the classes it
 *  lists are timed, as in ERI_ROOF_CLASSES=ppds,dddd.
 *
 *  Engine construction is not timed. vibe_ints' automatic algorithm times
 *  its candidates when it is built, so its choices vary from run to run.
 */
#include "integrals/vibe_ints/molecules.hpp"
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <integrals/vibe_ints/eri.hpp>
#include <libint2.hpp>
#include <map>
#include <memory>
#include <omp.h>
#include <string>
#ifdef VIBE_HAVE_LIBCINT
extern "C" {
#include <cint.h>
#include <cint_funcs.h>
}
#endif

using namespace integrals::vibe_ints;

extern "C" __attribute__((noinline, visibility("default"))) void roi_mark(
  int id) {
    asm volatile("" ::"r"(id));
}

namespace {

double cpu_time() {
    timespec t;
    clock_gettime(CLOCK_THREAD_CPUTIME_ID, &t);
    return t.tv_sec + 1e-9 * t.tv_nsec;
}

double wall_time() {
    return std::chrono::duration<double>(
             std::chrono::steady_clock::now().time_since_epoch())
      .count();
}

#ifdef VIBE_HAVE_LIBCINT
// One libcint atom and one libcint shell per shell.
struct Libcint {
    std::vector<int> atm, bas;
    std::vector<double> env;
    CINTOpt* opt           = nullptr;
    std::size_t cache_size = 0;
    explicit Libcint(const std::vector<Shell>& shells, bool optimize = true) {
        env.assign(PTR_ENV_START, 0.0);
        for(const auto& s : shells) {
            const int pc = env.size();
            env.insert(env.end(), s.center.begin(), s.center.end());
            int a[ATM_SLOTS] = {};
            a[CHARGE_OF]     = 1;
            a[PTR_COORD]     = pc;
            atm.insert(atm.end(), a, a + ATM_SLOTS);
            const int l = s.l, np = s.exponents.size();
            const int pe = env.size();
            env.insert(env.end(), s.exponents.begin(), s.exponents.end());
            const int pk = env.size();
            for(int k = 0; k < np; ++k)
                env.push_back(s.coefficients[k] *
                              CINTgto_norm(l, s.exponents[k]));
            int b[BAS_SLOTS] = {};
            b[ATOM_OF]       = atm.size() / ATM_SLOTS - 1;
            b[ANG_OF]        = l;
            b[NPRIM_OF]      = np;
            b[NCTR_OF]       = 1;
            b[PTR_EXP]       = pe;
            b[PTR_COEFF]     = pk;
            bas.insert(bas.end(), b, b + BAS_SLOTS);
        }
        if(!optimize) return;
        int2e_optimizer(&opt, atm.data(), natm(), bas.data(), nbas(),
                        env.data());
        for(int i = 0; i < nbas(); ++i) {
            int sh[4]  = {i, i, i, i};
            cache_size = std::max<std::size_t>(
              cache_size,
              int2e_cart(nullptr, nullptr, sh, atm.data(), natm(), bas.data(),
                         nbas(), env.data(), opt, nullptr));
        }
        cache_size += 16;
    }
    ~Libcint() {
        if(opt) CINTdel_optimizer(&opt);
    }
    Libcint(const Libcint&)            = delete;
    Libcint& operator=(const Libcint&) = delete;
    int natm() const { return atm.size() / ATM_SLOTS; }
    int nbas() const { return bas.size() / BAS_SLOTS; }
    void compute(int a, int b, int c, int d, double* out, double* cache) {
        int sh[4] = {a, b, c, d};
        int2e_cart(out, nullptr, sh, atm.data(), natm(), bas.data(), nbas(),
                   env.data(), opt, cache);
    }
};
#endif

using Quartet                 = std::array<int, 4>;
const char* const lib_names[] = {"md",     "hgp",     "rys",  "auto",
                                 "libint", "libcint", "hgpb", "autob"};
constexpr int n_libs          = 8;
// Quartets per call of compute_batch(), and per chunk of the threads'
// schedule: ERI_ROOF_BATCH, or 64.
std::size_t batch = 64;

/* Every unique block with vibe_ints: the engine, then for_each_unique().
 * Adds each block's first element to sinks[64 * thread] and counts the
 * blocks.
 */
void unique_vibe(const std::vector<Shell>& shells, double tau,
                 std::vector<double>& sinks, std::size_t& count) {
    const EriEngine E(shells, EriOptions{tau, EriAlgorithm::head_gordon_pople});
    E.for_each_unique([&](const std::array<std::size_t, 4>&, const double* b) {
        double* s = &sinks[64 * omp_get_thread_num()];
        s[0] += b[0];
        s[1] += 1.0; // the count
    });
    count = 0;
    for(std::size_t t = 0; t < sinks.size(); t += 64) {
        count += std::size_t(sinks[t + 1]);
        sinks[t + 1] = 0.0;
    }
}

/* Every unique block with libint, as its own drivers do (hartree-fock++):
 * Schwarz bounds from the diagonal quartets, then the unique quartets with
 * one engine per thread, skipping those whose Schwarz bound is below tau.
 */
void unique_libint(const std::vector<libint2::Shell>& ls, std::size_t maxn,
                   int maxl, double tau, std::vector<double>& sinks,
                   std::size_t& count) {
    const long ns = static_cast<long>(ls.size());
    std::vector<double> q(ns * ns);
    double qmax = 0.0;
#pragma omp parallel reduction(max : qmax)
    {
        libint2::Engine e(libint2::Operator::coulomb, maxn, maxl, 0);
        e.set_precision(0.0);
#pragma omp for schedule(dynamic)
        for(long a = 0; a < ns; ++a)
            for(long b = 0; b <= a; ++b) {
                e.compute(ls[a], ls[b], ls[a], ls[b]);
                double m            = 0;
                const std::size_t k = ls[a].size() * ls[b].size();
                if(e.results()[0])
                    for(std::size_t i = 0; i < k * k; ++i)
                        m = std::max(m, std::abs(e.results()[0][i]));
                q[a * ns + b] = q[b * ns + a] = std::sqrt(m);
                qmax                          = std::max(qmax, q[a * ns + b]);
            }
    }
    std::size_t n = 0;
#pragma omp parallel reduction(+ : n)
    {
        libint2::Engine e(libint2::Operator::coulomb, maxn, maxl, 0);
        e.set_precision(1e-4 * tau);
        double& sink = sinks[64 * omp_get_thread_num()];
#pragma omp for schedule(dynamic)
        for(long i = 0; i < ns; ++i)
            for(long j = 0; j <= i; ++j) {
                const double qij = q[i * ns + j];
                if(qij * qmax < tau) continue;
                for(long k = 0; k <= i; ++k)
                    for(long l = 0; l <= (k == i ? j : k); ++l) {
                        if(qij * q[k * ns + l] < tau) continue;
                        e.compute(ls[i], ls[j], ls[k], ls[l]);
                        if(e.results()[0]) sink += e.results()[0][0];
                        ++n;
                    }
            }
    }
    count = n;
}

#ifdef VIBE_HAVE_LIBCINT
/* Every unique block with libcint, as PySCF's driver does: the optimizer,
 * Schwarz bounds from the diagonal quartets, then the unique quartets with
 * one cache per thread, skipping those whose Schwarz bound is below tau.
 */
void unique_libcint(const std::vector<Shell>& shells, double tau,
                    std::vector<double>& sinks, std::size_t& count) {
    Libcint C(shells);
    const long ns    = static_cast<long>(shells.size());
    std::size_t nmax = 0;
    for(const auto& s : shells)
        nmax = std::max<std::size_t>(nmax, n_cartesian(s.l));
    std::vector<double> q(ns * ns);
    double qmax = 0.0;
#pragma omp parallel reduction(max : qmax)
    {
        std::vector<double> cache(C.cache_size), out(nmax * nmax * nmax * nmax);
#pragma omp for schedule(dynamic)
        for(long a = 0; a < ns; ++a)
            for(long b = 0; b <= a; ++b) {
                C.compute(a, b, a, b, out.data(), cache.data());
                const std::size_t k =
                  n_cartesian(shells[a].l) * n_cartesian(shells[b].l);
                double m = 0;
                for(std::size_t i = 0; i < k * k; ++i)
                    m = std::max(m, std::abs(out[i]));
                q[a * ns + b] = q[b * ns + a] = std::sqrt(m);
                qmax                          = std::max(qmax, q[a * ns + b]);
            }
    }
    std::size_t n = 0;
#pragma omp parallel reduction(+ : n)
    {
        std::vector<double> cache(C.cache_size), out(nmax * nmax * nmax * nmax);
        double& sink = sinks[64 * omp_get_thread_num()];
#pragma omp for schedule(dynamic)
        for(long i = 0; i < ns; ++i)
            for(long j = 0; j <= i; ++j) {
                const double qij = q[i * ns + j];
                if(qij * qmax < tau) continue;
                for(long k = 0; k <= i; ++k)
                    for(long l = 0; l <= (k == i ? j : k); ++l) {
                        if(qij * q[k * ns + l] < tau) continue;
                        C.compute(i, j, k, l, out.data(), cache.data());
                        sink += out[0];
                        ++n;
                    }
            }
    }
    count = n;
}
#endif

/* One quartet of shells from nothing, as a user who wants only that block
 * would compute it: from the shells' raw data to the block, with all of the
 * library's setup (normalization, pair data, screening, scratch space).
 * Returns the block's first element.
 */
double single_vibe(const std::array<Shell, 4>& raw, double tau,
                   EriAlgorithm alg, bool schwarz) {
    const std::vector<Shell> four(raw.begin(), raw.end());
    const EriEngine E(four, EriOptions{tau, alg, schwarz});
    std::vector<double> out(n_cartesian(raw[0].l) * n_cartesian(raw[1].l) *
                            n_cartesian(raw[2].l) * n_cartesian(raw[3].l));
    E.compute(0, 1, 2, 3, out.data());
    return out[0];
}

double single_libint(const std::array<Shell, 4>& raw, double tau) {
    std::array<libint2::Shell, 4> s;
    std::size_t maxn = 0;
    int maxl         = 0;
    for(int x = 0; x < 4; ++x) {
        const auto& r = raw[x];
        s[x]          = libint2::Shell{
          libint2::svector<double>(r.exponents.begin(), r.exponents.end()),
                   {{(int)r.l, false,
                     libint2::svector<double>(r.coefficients.begin(),
                                              r.coefficients.end())}},
                   {{r.center[0], r.center[1], r.center[2]}}};
        maxn = std::max(maxn, r.exponents.size());
        maxl = std::max(maxl, (int)r.l);
    }
    libint2::Engine e(libint2::Operator::coulomb, maxn, maxl, 0);
    e.set_precision(1e-4 * tau);
    e.compute(s[0], s[1], s[2], s[3]);
    return e.results()[0] ? e.results()[0][0] : 0.0;
}

#ifdef VIBE_HAVE_LIBCINT
double single_libcint(const std::array<Shell, 4>& raw) {
    Libcint C(std::vector<Shell>(raw.begin(), raw.end()), false);
    std::vector<double> out(n_cartesian(raw[0].l) * n_cartesian(raw[1].l) *
                            n_cartesian(raw[2].l) * n_cartesian(raw[3].l));
    C.compute(0, 1, 2, 3, out.data(), nullptr);
    return out[0];
}
#endif

} // namespace

int main(int argc, char** argv) {
    if(argc < 8) {
        std::fprintf(stderr, "usage: eri_roof <basis dir> <basis> <edge> <tau> "
                             "<reps> <threads> <libs...>\n");
        return 1;
    }
    libint2::initialize();
    const std::string dir = argv[1], basis = argv[2];
    const int edge     = std::atoi(argv[3]);
    const double tau   = std::atof(argv[4]);
    const int reps     = std::atoi(argv[5]);
    const int nthreads = std::atoi(argv[6]);
    omp_set_num_threads(nthreads);
    if(const char* b = std::getenv("ERI_ROOF_BATCH")) batch = std::atoi(b);
    const auto shells =
      testing::make_shells(testing::water_cluster(edge),
                           testing::read_g94(dir + "/" + basis + ".g94"));
    const std::size_t ns = shells.size();
    std::vector<libint2::Shell> ls;
    std::size_t maxn = 0;
    int maxl         = 0;
    for(const auto& s : shells) {
        ls.push_back(libint2::Shell{
          libint2::svector<double>(s.exponents.begin(), s.exponents.end()),
          {{(int)s.l, false,
            libint2::svector<double>(s.coefficients.begin(),
                                     s.coefficients.end())}},
          {{s.center[0], s.center[1], s.center[2]}}});
        maxn = std::max(maxn, s.exponents.size());
        maxl = std::max(maxl, (int)s.l);
    }
    // Schwarz bounds and the shared list of quartets, grouped by class.
    std::vector<double> q(ns * ns);
    {
        libint2::Engine e(libint2::Operator::coulomb, maxn, maxl, 0);
        e.set_precision(0.0);
        for(std::size_t a = 0; a < ns; ++a)
            for(std::size_t b = 0; b <= a; ++b) {
                e.compute(ls[a], ls[b], ls[a], ls[b]);
                double m            = 0;
                const std::size_t k = ls[a].size() * ls[b].size();
                if(e.results()[0])
                    for(std::size_t i = 0; i < k * k; ++i)
                        m = std::max(m, std::abs(e.results()[0][i]));
                q[a * ns + b] = q[b * ns + a] = std::sqrt(m);
            }
    }
    std::map<int, std::vector<Quartet>> byc;
    std::map<int, double> nint;
    std::vector<Quartet> all;
    const char* only = std::getenv("ERI_ROOF_CLASSES");
    for(std::size_t i = 0; i < ns; ++i)
        for(std::size_t j = 0; j <= i; ++j)
            for(std::size_t k = 0; k <= i; ++k)
                for(std::size_t l = 0; l <= (k == i ? j : k); ++l) {
                    if(q[i * ns + j] * q[k * ns + l] < tau) continue;
                    const int c =
                      ((shells[i].l * 4 + shells[j].l) * 4 + shells[k].l) * 4 +
                      shells[l].l;
                    const char name[5] = {"spdf"[c / 64], "spdf"[c / 16 % 4],
                                          "spdf"[c / 4 % 4], "spdf"[c % 4], 0};
                    if(only && !std::strstr(only, name)) continue;
                    const Quartet x{(int)i, (int)j, (int)k, (int)l};
                    byc[c].push_back(x);
                    nint[c] += double(
                      n_cartesian(shells[i].l) * n_cartesian(shells[j].l) *
                      n_cartesian(shells[k].l) * n_cartesian(shells[l].l));
                }
    for(auto& [c, v] : byc) all.insert(all.end(), v.begin(), v.end());
    double total_int = 0;
    for(auto& [c, n] : nint) total_int += n;
    std::printf("# basis %s edge %d (%zu shells) tau %g reps %d threads %d\n",
                basis.c_str(), edge, ns, tau, reps, nthreads);
    std::printf(nthreads == 1 ? "# lib class quartets integrals seconds\n" :
                                "# lib all quartets integrals seconds\n");
    for(int ai = 7; ai < argc; ++ai) {
        const std::string lib = argv[ai];
        if(lib == "vibeu" || lib == "libintu" || lib == "libcintu") {
#ifndef VIBE_HAVE_LIBCINT
            if(lib == "libcintu") {
                std::fprintf(stderr, "libcint is not available\n");
                return 1;
            }
#endif
            // From the shells to every unique block, by wall time, best of
            // reps passes after a warm-up.
            std::vector<double> sinks(64 * omp_get_max_threads(), 0.0);
            std::size_t nq = 0;
            double best    = 1e300;
            for(int r = 0; r <= reps; ++r) {
                std::size_t count = 0;
                const double t0   = wall_time();
                if(lib == "vibeu")
                    unique_vibe(shells, tau, sinks, count);
                else if(lib == "libintu")
                    unique_libint(ls, maxn, maxl, tau, sinks, count);
#ifdef VIBE_HAVE_LIBCINT
                else
                    unique_libcint(shells, tau, sinks, count);
#endif
                if(r > 0) best = std::min(best, wall_time() - t0);
                nq = count;
            }
            double sink = 0.0;
            for(double x : sinks) sink += x;
            std::printf("%s all %zu %.0f %.6e\n", lib.c_str(), nq, total_int,
                        best);
            std::fprintf(stderr, "(%s sink %.17g)\n", lib.c_str(), sink);
            continue;
        }
        if(lib == "vibe1" || lib == "vibe1n" || lib == "vibe1d" ||
           lib == "libint1" || lib == "libcint1") {
#ifndef VIBE_HAVE_LIBCINT
            if(lib == "libcint1") {
                std::fprintf(stderr, "libcint is not available\n");
                return 1;
            }
#endif
            // One quartet at a time, each from nothing (see single_vibe()):
            // for each class, up to `samples` of its quartets, evenly spaced;
            // each timed as the best of three runs of `reps` repetitions.
            // Prints the mean time per quartet.
            const std::size_t samples = 16;
            double sink               = 0;
            auto once                 = [&](const std::array<Shell, 4>& raw) {
                if(lib == "vibe1")
                    return single_vibe(raw, tau,
                                                       EriAlgorithm::head_gordon_pople, true);
                if(lib == "vibe1n")
                    return single_vibe(raw, tau,
                                                       EriAlgorithm::head_gordon_pople, false);
                if(lib == "vibe1d") {
                    const EriOptions d{};
                    return single_vibe(raw, tau, d.algorithm, d.schwarz);
                }
                if(lib == "libint1") return single_libint(raw, tau);
#ifdef VIBE_HAVE_LIBCINT
                return single_libcint(raw);
#else
                return 0.0;
#endif
            };
            for(auto& [c, qs] : byc) {
                const std::size_t m = std::min(samples, qs.size());
                double total        = 0;
                for(std::size_t x = 0; x < m; ++x) {
                    const auto [i, j, k, l] = qs[x * qs.size() / m];
                    const std::array<Shell, 4> raw{shells[i], shells[j],
                                                   shells[k], shells[l]};
                    sink += once(raw); // warm-up
                    double best = 1e300;
                    for(int t = 0; t < 3; ++t) {
                        const double t0 = wall_time();
                        for(int r = 0; r < reps; ++r) sink += once(raw);
                        best = std::min(best, (wall_time() - t0) / reps);
                    }
                    total += best;
                }
                std::printf("%s %c%c%c%c %zu %.0f %.6e\n", lib.c_str(),
                            "spdf"[c / 64], "spdf"[c / 16 % 4],
                            "spdf"[c / 4 % 4], "spdf"[c % 4], m,
                            nint[c] / qs.size(), total / m);
            }
            std::fprintf(stderr, "(%s sink %.17g)\n", lib.c_str(), sink);
            continue;
        }
        int id = 0;
        while(id < n_libs && lib != lib_names[id]) ++id;
#ifndef VIBE_HAVE_LIBCINT
        if(id == 5) id = n_libs;
#endif
        if(id == n_libs) {
            std::fprintf(stderr, "unknown or unavailable library %s\n",
                         lib.c_str());
            return 1;
        }
        std::unique_ptr<EriEngine> vibe;
        const bool batched = id >= 6;
        if(id < 4 || batched) {
            const EriAlgorithm alg = id == 6 ? EriAlgorithm::head_gordon_pople :
                                     id == 7 ? EriAlgorithm::automatic :
                                               EriAlgorithm(id);
            vibe = std::make_unique<EriEngine>(shells, EriOptions{tau, alg});
        }
#ifdef VIBE_HAVE_LIBCINT
        std::unique_ptr<Libcint> cint;
        if(id == 5) cint = std::make_unique<Libcint>(shells);
#endif
        // Runs quartets [b, e) of qs on the calling thread.
        auto run = [&](const std::vector<Quartet>& qs, std::size_t b,
                       std::size_t e, libint2::Engine* lint, double* cache,
                       double* out) {
            double sink = 0;
            if(batched) {
                std::vector<std::array<std::size_t, 4>> qq(batch);
                for(std::size_t x = b; x < e; x += batch) {
                    const std::size_t m = std::min(batch, e - x);
                    for(std::size_t y = 0; y < m; ++y)
                        for(int z = 0; z < 4; ++z) qq[y][z] = qs[x + y][z];
                    vibe->compute_batch(qq.data(), m, out);
                    sink += out[0];
                }
                return sink;
            }
            for(std::size_t x = b; x < e; ++x) {
                const auto [i, j, k, l] = qs[x];
                if(vibe) {
                    vibe->compute(i, j, k, l, out);
                    sink += out[0];
                } else if(lint) {
                    lint->compute(ls[i], ls[j], ls[k], ls[l]);
                    if(lint->results()[0]) sink += lint->results()[0][0];
                } else {
#ifdef VIBE_HAVE_LIBCINT
                    cint->compute(i, j, k, l, out, cache);
                    sink += out[0];
#endif
                }
            }
            return sink;
        };
        auto make_libint = [&] {
            auto e = std::make_unique<libint2::Engine>(
              libint2::Operator::coulomb, maxn, maxl, 0);
            e->set_precision(1e-4 * tau);
            return e;
        };
        double sink = 0;
        if(nthreads == 1) {
            auto lint = id == 4 ? make_libint() : nullptr;
            std::vector<double> out(batch * 10000);
#ifdef VIBE_HAVE_LIBCINT
            std::vector<double> cache(cint ? cint->cache_size : 1);
#else
            std::vector<double> cache(1);
#endif
            for(auto& [c, qs] : byc)
                sink +=
                  run(qs, 0, qs.size(), lint.get(), cache.data(), out.data());
            for(auto& [c, qs] : byc) {
                roi_mark(1 + id * 256 + c);
                const double t0 = cpu_time();
                for(int r = 0; r < reps; ++r)
                    sink += run(qs, 0, qs.size(), lint.get(), cache.data(),
                                out.data());
                const double t = (cpu_time() - t0) / reps;
                roi_mark(0);
                std::printf("%s %c%c%c%c %zu %.0f %.6e\n", lib.c_str(),
                            "spdf"[c / 64], "spdf"[c / 16 % 4],
                            "spdf"[c / 4 % 4], "spdf"[c % 4], qs.size(),
                            nint[c], t);
            }
        } else {
            // Per-thread engines, caches and buffers, made before timing.
            std::vector<std::unique_ptr<libint2::Engine>> lints(nthreads);
            std::vector<std::vector<double>> outs(nthreads), caches(nthreads);
            for(int t = 0; t < nthreads; ++t) {
                if(id == 4) lints[t] = make_libint();
                outs[t].resize(batch * 10000);
#ifdef VIBE_HAVE_LIBCINT
                caches[t].resize(cint ? cint->cache_size : 1);
#else
                caches[t].resize(1);
#endif
            }
            const long n = static_cast<long>(all.size());
            double best  = 1e300;
            for(int r = 0; r <= reps; ++r) { // pass 0 warms up
                const double t0 = wall_time();
#pragma omp parallel reduction(+ : sink)
                {
                    const int t = omp_get_thread_num();
#pragma omp for schedule(dynamic)
                    for(long x = 0; x < n; x += long(batch))
                        sink +=
                          run(all, x, std::min(n, x + long(batch)),
                              lints[t].get(), caches[t].data(), outs[t].data());
                }
                if(r > 0) best = std::min(best, wall_time() - t0);
            }
            std::printf("%s all %zu %.0f %.6e\n", lib.c_str(), all.size(),
                        total_int, best);
        }
        std::fprintf(stderr, "(%s sink %.17g)\n", lib.c_str(), sink);
    }
    libint2::finalize();
}
