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

/** @brief NWChem's overlap kernels, called directly.
 *
 *  NWChem's int_1eov computes an overlap block with one of several kernels
 *  from its NWints package. This class calls two of them on the same shells
 *  as the other baselines, bypassing NWChem's basis-set and memory
 *  infrastructure:
 *
 *  - Kernel::hondo is hnd_stvint, the HONDO-derived routine NWChem uses by
 *    default for (non-SP) shells. It keeps its working state in COMMON
 *    blocks, so it cannot run on several threads; NWChem parallelizes over
 *    MPI processes instead. run() therefore uses one thread for it.
 *  - Kernel::md is hf1, NWChem's McMurchie-Davidson code, which handles
 *    general contractions; it keeps no state, so run() uses OpenMP threads
 *    as LibcintBaseline does.
 *
 *  NWChem's own accuracy settings are kept (HONDO's itol = 15, i.e.,
 *  primitive pairs with mu R^2 > 15 ln 10 are skipped; hf1's
 *  val_int_acc = 1e-15). As for the other baselines, the shells, their
 *  normalized coefficients (libint's convention), and the list of shell
 *  pairs whose block has Frobenius norm at least @p tau are prepared in the
 *  constructor, untimed. For Kernel::md, shells sharing a center, an
 *  angular momentum, and exponents are passed as one generally contracted
 *  shell.
 */
class NWChemBaseline {
public:
    enum class Kernel { hondo, md };

    NWChemBaseline(const std::vector<Shell>& shells, double tau, Kernel kernel);
    ~NWChemBaseline();

    /// Fills the row-major matrix @p S, which must be zero on entry.
    void run(double* S, std::size_t ld) const;

    /// Rescales @p S so that its diagonal matches that of @p ref.
    void normalize_like(double* S, const double* ref, std::size_t n,
                        std::size_t ld) const;

    std::size_t n_shell_pairs() const;

private:
    struct Impl;
    std::unique_ptr<Impl> m_pimpl_;
};

} // namespace integrals::vibe_ints::testing
