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

#pragma once
#include <cmath>
#include <vector>

/** @file boys.hpp
 *
 *  The Boys function, F_m(T) = int_0^1 t^(2m) exp(-T t^2) dt.
 *
 *  Orders are related by (2m + 1) F_m = 2T F_{m+1} + exp(-T).
 *
 *  - For T below boys_max, the highest order is a Taylor polynomial about the
 *    nearest point of a grid, and the lower orders follow from the relation,
 *    with exp(-T) from its value at the grid point and K terms of the Taylor
 *    series of exp(T_0 - T). Every order has the relative error of the Taylor
 *    polynomials, below (h/2)^K / K! exp(h) for grid spacing h and K terms,
 *    or 3e-17.
 *  - Above, F_0 = sqrt(pi / T) / 2, and higher orders follow from the
 *    relation without its exponential. This replaces the integral's upper
 *    limit by infinity, a relative error below 2e-17 for the orders used
 *    here. The error grows quickly with the order, so boys_max is set by the
 *    highest order: at 44 it would be 6e-9 for order 12.
 *
 *  Both errors are proven, without rounding, in LeanEST's
 *  `LeanEST/Approx/BoysApprox.lean`.
 */

namespace integrals::vibe_ints::detail {

inline constexpr int boys_max_order = 12; // four f shells
inline constexpr int boys_terms     = 8;  // Taylor terms, K
inline constexpr double boys_max    = 70.0;
inline constexpr double boys_inv_h  = 16.0; // points per unit of T
inline constexpr int boys_rows = static_cast<int>(boys_max * boys_inv_h) + 2;

/** At every grid point T_0 and for every order L up to boys_max_order, the
 *  Taylor coefficients F_{L+k}(T_0) / k!, k < boys_terms, at
 *  [(L * boys_rows + row) * boys_terms + k]; then exp(-T_0) at
 *  [boys_exp + row].
 */
inline constexpr std::size_t boys_exp =
  std::size_t(boys_max_order + 1) * boys_rows * boys_terms;

class BoysTable {
public:
    BoysTable() {
        constexpr int top = boys_max_order + boys_terms - 1;
        m_f_.resize(boys_exp + boys_rows);
        double f[top + 1];
        for(int i = 0; i < boys_rows; ++i) {
            const double T = i / boys_inv_h;
            const double e = std::exp(-T);
            // F_m = exp(-T) sum_k (2T)^k / ((2m+1)(2m+3)...(2m+2k+1)). The
            // terms are positive, so the sum is accurate.
            double term = 1.0 / (2 * top + 1), sum = 0.0;
            for(int k = 1; term > 1e-18 * sum; ++k) {
                sum += term;
                term *= 2.0 * T / (2 * (top + k) + 1);
            }
            f[top] = e * sum;
            for(int m = top; m > 0; --m)
                f[m - 1] = (2.0 * T * f[m] + e) / (2 * m - 1);
            for(int L = 0; L <= boys_max_order; ++L) {
                double fact = 1.0;
                for(int k = 0; k < boys_terms; ++k) {
                    if(k > 0) fact *= k;
                    m_f_[(std::size_t(L) * boys_rows + i) * boys_terms + k] =
                      f[L + k] / fact;
                }
            }
            m_f_[boys_exp + i] = e;
        }
    }
    const double* data() const { return m_f_.data(); }

private:
    std::vector<double> m_f_;
};

/// The table, built on first use.
inline const double* boys_table() {
    static const BoysTable table;
    return table.data();
}

/// boys() for one value of T.
template<int L>
inline void boys_scalar(const double* table, double T0, double (&f)[L + 1][1]) {
    constexpr int W   = 1;
    const double T[1] = {T0};
    static_assert(L <= boys_max_order);
    bool any_small = false, any_large = false;
    for(int i = 0; i < W; ++i) {
        any_small |= T[i] < boys_max;
        any_large |= !(T[i] < boys_max);
    }
    if(any_small) {
        // Per lane, the Taylor polynomial about the nearest grid point,
        // sum_k F_{L+k}(T_0) / k! (T_0 - T)^k, by Horner's rule.
        double d[W], e0[W];
        const double* tab = table + std::size_t(L) * boys_rows * boys_terms;
        for(int i = 0; i < W; ++i) {
            const double t  = T[i] < boys_max ? T[i] : 0.0;
            const int row   = static_cast<int>(t * boys_inv_h + 0.5);
            d[i]            = row / boys_inv_h - t;
            const double* r = tab + std::size_t(row) * boys_terms;
            double s        = r[boys_terms - 1];
            for(int k = boys_terms - 2; k >= 0; --k) s = s * d[i] + r[k];
            f[L][i] = s;
            e0[i]   = table[boys_exp + row];
        }
        if constexpr(L > 0) {
            // exp(-T) = exp(-T_0) exp(T_0 - T), the second factor by its
            // Taylor series: |T_0 - T| <= 1/32, so the terms dropped are
            // below 3e-17 relative.
            constexpr double c[boys_terms] = {1.0,       1.0,       1.0 / 2,
                                              1.0 / 6,   1.0 / 24,  1.0 / 120,
                                              1.0 / 720, 1.0 / 5040};
#pragma omp simd
            for(int i = 0; i < W; ++i) {
                double x = c[boys_terms - 1];
                for(int k = boys_terms - 2; k >= 0; --k) x = x * d[i] + c[k];
                const double e = e0[i] * x;
                for(int m = L; m > 0; --m)
                    f[m - 1][i] =
                      (2.0 * T[i] * f[m][i] + e) * (1.0 / (2 * m - 1));
            }
        }
    }
    if(any_large) {
        constexpr double half_sqrt_pi = 0.88622692545275801365;
#pragma omp simd
        for(int i = 0; i < W; ++i) {
            const bool large = !(T[i] < boys_max);
            const double t   = large ? T[i] : 1.0;
            const double i2t = 0.5 / t;
            double g         = half_sqrt_pi / std::sqrt(t);
            for(int m = 0; m <= L; ++m) {
                f[m][i] = large ? g : f[m][i];
                g *= (2 * m + 1) * i2t;
            }
        }
    }
}

/** boys() for W > 1, with the lanes as vectors. The Taylor polynomials are
 *  evaluated as in boys_scalar(), operation by operation, so the results are
 *  the same; the table's rows are read two lanes at a time.
 */
template<int L, int W>
inline void boys_lanes(const double* table, const double* T,
                       double (&f)[L + 1][W]) {
    static_assert(W % 2 == 0);
    using Vec  = double __attribute__((vector_size(W * sizeof(double))));
    using IVec = long long __attribute__((vector_size(W * sizeof(long long))));
    using V2   = double __attribute__((vector_size(2 * sizeof(double))));
    const Vec zero{};
    Vec t;
    __builtin_memcpy(&t, T, sizeof(Vec));
    const IVec small = t < zero + boys_max;
    bool any_small = false, any_large = false;
    for(int i = 0; i < W; ++i) {
        any_small |= small[i] != 0;
        any_large |= small[i] == 0;
    }
    Vec fv[L + 1];
    if(any_small) {
        // Per lane, the Taylor polynomial about the nearest grid point,
        // sum_k F_{L+k}(T_0) / k! (T_0 - T)^k, by Horner's rule.
        const Vec ts   = small ? t : zero;
        const IVec row = __builtin_convertvector(ts * boys_inv_h + 0.5, IVec);
        const Vec d    = __builtin_convertvector(row, Vec) / boys_inv_h - ts;
        const double* tab = table + std::size_t(L) * boys_rows * boys_terms;
        Vec e0;
        for(int i = 0; i < W; i += 2) {
            const double* r0 = tab + std::size_t(row[i]) * boys_terms;
            const double* r1 = tab + std::size_t(row[i + 1]) * boys_terms;
            V2 c[boys_terms];
            for(int k = 0; k < boys_terms; k += 2) {
                V2 x, y;
                __builtin_memcpy(&x, r0 + k, sizeof(V2));
                __builtin_memcpy(&y, r1 + k, sizeof(V2));
                c[k]     = __builtin_shufflevector(x, y, 0, 2);
                c[k + 1] = __builtin_shufflevector(x, y, 1, 3);
            }
            const V2 dv = {d[i], d[i + 1]};
            V2 s        = c[boys_terms - 1];
            for(int k = boys_terms - 2; k >= 0; --k) s = s * dv + c[k];
            fv[L][i]     = s[0];
            fv[L][i + 1] = s[1];
            e0[i]        = table[boys_exp + row[i]];
            e0[i + 1]    = table[boys_exp + row[i + 1]];
        }
        if constexpr(L > 0) {
            // exp(-T) = exp(-T_0) exp(T_0 - T), as in boys_scalar().
            constexpr double c[boys_terms] = {1.0,       1.0,       1.0 / 2,
                                              1.0 / 6,   1.0 / 24,  1.0 / 120,
                                              1.0 / 720, 1.0 / 5040};
            Vec x                          = zero + c[boys_terms - 1];
            for(int k = boys_terms - 2; k >= 0; --k) x = x * d + c[k];
            const Vec e  = e0 * x;
            const Vec t2 = 2.0 * t;
            for(int m = L; m > 0; --m)
                fv[m - 1] = (t2 * fv[m] + e) * (1.0 / (2 * m - 1));
        }
    }
    if(any_large) {
        constexpr double half_sqrt_pi = 0.88622692545275801365;
        const Vec tl                  = small ? zero + 1.0 : t;
        const Vec i2t                 = 0.5 / tl;
        Vec g;
        for(int i = 0; i < W; ++i) g[i] = half_sqrt_pi / std::sqrt(tl[i]);
        for(int m = 0; m <= L; ++m) {
            fv[m] = small ? fv[m] : g;
            g *= (2 * m + 1) * i2t;
        }
    }
    for(int m = 0; m <= L; ++m) __builtin_memcpy(f[m], &fv[m], sizeof(Vec));
}

/** F_m(T[i]) for m = 0..L and i < W, as f[m][i]. @p table is
 *  boys_table().
 */
template<int L, int W>
inline void boys(const double* table, const double* T, double (&f)[L + 1][W]) {
    static_assert(L <= boys_max_order);
    if constexpr(W == 1)
        boys_scalar<L>(table, T[0], f);
    else
        boys_lanes<L, W>(table, T, f);
}

} // namespace integrals::vibe_ints::detail
