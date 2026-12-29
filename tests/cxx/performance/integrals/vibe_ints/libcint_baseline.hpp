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
#include <cstddef>
#include <integrals/vibe_ints/shell.hpp>
#include <memory>
#include <vector>

namespace integrals::vibe_ints::testing {

/** @brief libcint's overlap matrix, computed the way PySCF computes it.
 *
 *  The constructor does what PySCF does once, before any integrals: it
 *  builds libcint's atm/bas/env arrays, with every set of shells that share
 *  a center, an angular momentum, and exponents stored as one generally
 *  contracted shell (as PySCF stores, e.g., the s shells of cc-pVDZ), and
 *  the coefficients multiplied by libcint's primitive norms and normalized
 *  as PySCF normalizes them. It also builds libcint's optimizer and, as
 *  LibintBaseline does, the list of shell pairs whose block has Frobenius
 *  norm at least @p tau. None of this is timed.
 *
 *  run() is PySCF's GTOint2c driver: an OpenMP parallel region with one
 *  cache per thread, shell pairs (lower triangle) dealt dynamically, four
 *  at a time, and each block copied, with its transpose, into the matrix,
 *  in the basis-function order of @p shells.
 *
 *  libcint keeps its default primitive screening (exponent cutoff 60).
 *  Its normalization of contracted functions differs from libint's by a
 *  factor per basis function; normalize_like() removes it, for comparing
 *  values.
 */
class LibcintBaseline {
public:
    LibcintBaseline(const std::vector<Shell>& shells, double tau);
    ~LibcintBaseline();

    /// Fills the row-major matrix @p S, which must be zero on entry.
    void run(double* S, std::size_t ld) const;

    /** Rescales @p S (computed by run()) so that its diagonal matches
     *  that of @p ref, i.e., to the reference's normalization.
     */
    void normalize_like(double* S, const double* ref, std::size_t n,
                        std::size_t ld) const;

    std::size_t n_shell_pairs() const;

private:
    struct Impl;
    std::unique_ptr<Impl> m_pimpl_;
};

} // namespace integrals::vibe_ints::testing
