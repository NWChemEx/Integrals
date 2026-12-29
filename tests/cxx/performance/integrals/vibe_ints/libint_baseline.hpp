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
#include <integrals/vibe_ints/nuclear.hpp>
#include <memory>
#include <vector>

namespace integrals::vibe_ints::testing {

/// The integrals LibintBaseline computes.
enum class LibintOperator { overlap, kinetic, nuclear };

/** @brief libint's one-body matrices, computed the way libint's own
 *         hartree-fock++ test computes one-body integrals.
 *
 *  The constructor does what hartree-fock++ does once, before the
 *  integrals: it builds libint shells (which applies libint's
 *  normalization) and the list of non-negligible shell pairs, i.e., those
 *  whose overlap block has Frobenius norm at least @p tau, whatever the
 *  integral. This work is not timed,
 *  which favors libint.
 *
 *  run() is hartree-fock++'s compute_1body_ints: one engine per OpenMP
 *  thread, shell pairs dealt round-robin to the threads, and each block
 *  copied, with its transpose, into the matrix.
 */
class LibintBaseline {
public:
    LibintBaseline(const std::vector<Shell>& shells, double tau,
                   LibintOperator op = LibintOperator::overlap,
                   const std::vector<PointCharge>& charges = {});
    ~LibintBaseline();

    /// Fills the row-major matrix @p S, which must be zero on entry.
    void run(double* S, std::size_t ld) const;

    /// Writes 1.0 into every block run() would write, in the same order:
    /// the cost of the memory traffic alone.
    void run_write_only(double* S, std::size_t ld) const;

    std::size_t n_shell_pairs() const;

private:
    struct Impl;
    std::unique_ptr<Impl> m_pimpl_;
};

/** @brief libint's electron repulsion integrals, one quartet of shells at a
 *         time, with libint's screening turned off (precision zero).
 *
 *  Not thread safe: libint's engine has scratch space.
 */
class LibintEri {
public:
    explicit LibintEri(const std::vector<Shell>& shells);
    ~LibintEri();

    /// Writes the block (ab|cd) to @p out, row-major, like
    /// EriEngine::compute().
    void compute(std::size_t a, std::size_t b, std::size_t c, std::size_t d,
                 double* out) const;

private:
    struct Impl;
    std::unique_ptr<Impl> m_pimpl_;
};

} // namespace integrals::vibe_ints::testing
