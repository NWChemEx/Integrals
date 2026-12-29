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

/** @brief SIMINT's overlap matrix, from simint_compute_osoei_overlap.
 *
 *  SIMINT is a generator of vectorized two-electron integral code; its
 *  overlap integrals come from a fixed, hand-written C routine (in its
 *  skel/simint/osoei directory) that computes one shell pair at a time and
 *  has no screening and no shell-pair setup. SIMINT has no driver for
 *  one-electron matrices, so run() is the driver LibcintBaseline uses: an
 *  OpenMP parallel region, shell pairs (lower triangle) dealt dynamically,
 *  four at a time, and each block copied, with its transpose, into the
 *  matrix.
 *
 *  The constructor builds SIMINT's shells, with libint's normalized
 *  coefficients (SIMINT uses the same Cartesian order as libint, and the
 *  same coefficient for every component of a shell), and, as
 *  LibintBaseline does, the list of shell pairs whose block has Frobenius
 *  norm at least @p tau. None of this is timed.
 */
class SimintBaseline {
public:
    SimintBaseline(const std::vector<Shell>& shells, double tau);
    ~SimintBaseline();

    /// Fills the row-major matrix @p S, which must be zero on entry.
    void run(double* S, std::size_t ld) const;

    std::size_t n_shell_pairs() const;

private:
    struct Impl;
    std::unique_ptr<Impl> m_pimpl_;
};

} // namespace integrals::vibe_ints::testing
