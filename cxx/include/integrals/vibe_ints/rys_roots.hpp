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
#include <array>
#include <cmath>

/** @file rys_roots.hpp
 *
 *  Nodes and weights of Rys quadrature: the n-point Gauss rule for the
 *  weight exp(-T t^2) on t in [0, 1], in the variable u = t^2. It reproduces
 *  the Boys moments, sum_r w_r u_r^m = F_m(T), for m < 2n, which is what
 *  LeanEST's `pairEri_rys` (`LeanEST/Approx/EriRysQuadrature.lean`) needs
 *  for exactness when 2n > L.
 *
 *  The rule is computed without moments, whose Hankel matrices are too
 *  badly conditioned in double precision. Instead:
 *
 *  1. a 64-point Gauss-Legendre rule on [0, t_max] stands in for the
 *     weight. t_max is 1, or sqrt(100 / T) for T > 100, which drops a part of
 *     the weight below exp(-100) times the moments up to order 12;
 *  2. the Stieltjes procedure gives the recurrence coefficients of the
 *     orthogonal polynomials of that discrete weight; and
 *  3. the Golub-Welsch method gives the nodes and weights, as the
 *     eigenvalues of the Jacobi matrix and the squared first components of
 *     its eigenvectors, by the cyclic Jacobi method.
 *
 *  How well the result reproduces the moments is tested, not proven.
 */

namespace integrals::vibe_ints::detail {

/// The most nodes: L / 2 + 1 for four f shells.
inline constexpr int rys_max_nodes = 7;

/// The number of nodes of the discrete weight.
inline constexpr int rys_gl_points = 64;

/// The positive half of the Gauss-Legendre rule of rys_gl_points points on
/// [-1, 1], and its weights.
struct GaussLegendre {
    std::array<double, rys_gl_points> x{}, w{};
    GaussLegendre() {
        constexpr int N = rys_gl_points;
        for(int i = 0; i < N; ++i) {
            // Newton's method from the usual first guess.
            double z  = std::cos(M_PI * (i + 0.75) / (N + 0.5));
            double dp = 0.0;
            for(int it = 0; it < 100; ++it) {
                double p0 = 1.0, p1 = 0.0;
                for(int k = 1; k <= N; ++k) {
                    const double p2 = p1;
                    p1              = p0;
                    p0 = ((2.0 * k - 1.0) * z * p1 - (k - 1.0) * p2) / k;
                }
                dp             = N * (z * p0 - p1) / (z * z - 1.0);
                const double d = p0 / dp;
                z -= d;
                if(std::abs(d) < 1e-16) break;
            }
            x[i] = z;
            w[i] = 2.0 / ((1.0 - z * z) * dp * dp);
        }
    }
};

inline const GaussLegendre& gauss_legendre() {
    static const GaussLegendre gl;
    return gl;
}

/** @brief The n-point Rys rule for argument @p T: nodes @p u (in u = t^2)
 *  and weights @p w, for 1 <= n <= rys_max_nodes.
 */
inline void rys_roots(int n, double T, double* u, double* w) {
    constexpr int N = rys_gl_points;
    const auto& gl  = gauss_legendre();
    // The discrete weight: t = t_max (x + 1) / 2 for the Legendre nodes x.
    const double tmax = T > 100.0 ? std::sqrt(100.0 / T) : 1.0;
    double s[N], W[N];
    for(int j = 0; j < N; ++j) {
        const double t = 0.5 * tmax * (gl.x[j] + 1.0);
        s[j]           = t * t;
        W[j]           = 0.5 * tmax * gl.w[j] * std::exp(-T * t * t);
    }
    // Stieltjes: pi_{k+1}(s) = (s - a_k) pi_k(s) - b_k pi_{k-1}(s).
    double a[rys_max_nodes], b[rys_max_nodes];
    double pk[N], pkm[N];
    double norm_prev = 0.0;
    for(int j = 0; j < N; ++j) {
        pk[j]  = 1.0;
        pkm[j] = 0.0;
    }
    for(int k = 0; k < n; ++k) {
        double norm = 0.0, first = 0.0;
        for(int j = 0; j < N; ++j) {
            const double q = W[j] * pk[j] * pk[j];
            norm += q;
            first += q * s[j];
        }
        a[k] = first / norm;
        b[k] = k == 0 ? norm : norm / norm_prev;
        if(k + 1 < n)
            for(int j = 0; j < N; ++j) {
                const double next =
                  (s[j] - a[k]) * pk[j] - (k == 0 ? 0.0 : b[k]) * pkm[j];
                pkm[j] = pk[j];
                pk[j]  = next;
            }
        norm_prev = norm;
    }
    // Golub-Welsch: the symmetric tridiagonal Jacobi matrix, diagonalized by
    // the cyclic Jacobi method.
    double J[rys_max_nodes][rys_max_nodes] = {};
    double V[rys_max_nodes][rys_max_nodes] = {};
    for(int i = 0; i < n; ++i) {
        J[i][i] = a[i];
        V[i][i] = 1.0;
        if(i + 1 < n) J[i][i + 1] = J[i + 1][i] = std::sqrt(b[i + 1]);
    }
    for(int sweep = 0; sweep < 50; ++sweep) {
        double off = 0.0;
        for(int p = 0; p < n; ++p)
            for(int q = p + 1; q < n; ++q) off += J[p][q] * J[p][q];
        if(off < 1e-36) break;
        for(int p = 0; p < n; ++p)
            for(int q = p + 1; q < n; ++q) {
                if(J[p][q] == 0.0) continue;
                const double theta = (J[q][q] - J[p][p]) / (2.0 * J[p][q]);
                const double t =
                  (theta >= 0.0 ? 1.0 : -1.0) /
                  (std::abs(theta) + std::sqrt(theta * theta + 1.0));
                const double c = 1.0 / std::sqrt(t * t + 1.0), sn = t * c;
                for(int k = 0; k < n; ++k) { // columns p and q
                    const double jp = J[k][p], jq = J[k][q];
                    J[k][p] = c * jp - sn * jq;
                    J[k][q] = sn * jp + c * jq;
                }
                for(int k = 0; k < n; ++k) { // rows p and q
                    const double jp = J[p][k], jq = J[q][k];
                    J[p][k] = c * jp - sn * jq;
                    J[q][k] = sn * jp + c * jq;
                }
                for(int k = 0; k < n; ++k) {
                    const double vp = V[k][p], vq = V[k][q];
                    V[k][p] = c * vp - sn * vq;
                    V[k][q] = sn * vp + c * vq;
                }
            }
    }
    for(int i = 0; i < n; ++i) {
        u[i] = J[i][i];
        w[i] = b[0] * V[0][i] * V[0][i];
    }
}

} // namespace integrals::vibe_ints::detail
