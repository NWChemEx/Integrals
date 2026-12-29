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
#include <cstddef>
#include <cstdio>
#include <integrals/vibe_ints/nuclear.hpp>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace integrals::vibe_ints::testing {

/** @brief Collects blocks of integrals and writes them for LeanEST's checker.
 *
 *  Every number is written as a C99 hexadecimal floating-point string, so
 *  the checker reads exactly the double the C++ used or produced.
 *
 *  Format:
 *  {
 *    "integral": "overlap", "kinetic", "nuclear", or "eri",
 *    "tau": "<hex>",
 *    "charges": [[4 hex: Z, x, y, z], ...], only for "nuclear",
 *    "shells": [{"l": L, "center": [3 hex], "exponents": [hex...],
 *                "coefficients": [hex...]}, ...],
 *    "blocks": [{"a": shell index, "b": shell index,
 *                "values": [row-major n_a x n_b hex...]}, ...]
 *               or, for "eri", [{"a", "b", "c", "d": shell indices,
 *                "values": [row-major n_a x n_b x n_c x n_d hex...]}, ...]
 *  }
 */
class LeanestResult {
public:
    using index_pair = std::pair<std::size_t, std::size_t>;

    /** Adds the blocks @p pairs of the matrix @p S (row-major,
     *  leading dimension @p ld) of @p shells. Later calls may add blocks of
     *  other matrices.
     */
    void add(const std::vector<Shell>& shells, const double* S, std::size_t ld,
             const std::vector<index_pair>& pairs) {
        std::vector<std::size_t> first(1, 0);
        for(const auto& s : shells)
            first.push_back(first.back() + n_cartesian(s.l));
        const auto offset = m_shells_.size();
        m_shells_.insert(m_shells_.end(), shells.begin(), shells.end());
        for(const auto& [a, b] : pairs) {
            Block blk{offset + a, offset + b, {}, false, 0, 0};
            for(auto i = first[a]; i < first[a + 1]; ++i)
                for(auto j = first[b]; j < first[b + 1]; ++j)
                    blk.values.push_back(S[i * ld + j]);
            m_blocks_.push_back(std::move(blk));
        }
    }

    /** Adds the block (ab|cd), @p q = {a, b, c, d}, with @p values, of the
     *  system whose shells start at index @p first, as add_shells() returned
     *  it.
     */
    void add_quartet(std::size_t first, const std::array<std::size_t, 4>& q,
                     std::vector<double> values) {
        m_blocks_.push_back({first + q[0], first + q[1], std::move(values),
                             true, first + q[2], first + q[3]});
    }

    /// Adds @p shells, and returns the index of the first.
    std::size_t add_shells(const std::vector<Shell>& shells) {
        const auto offset = m_shells_.size();
        m_shells_.insert(m_shells_.end(), shells.begin(), shells.end());
        return offset;
    }

    /** Writes everything added so far to @p path, to be checked to @p tau.
     *  @p integral is the name of the integral, and @p charges are the
     *  nuclei, for "nuclear".
     */
    void write(const std::string& path, double tau,
               const std::string& integral             = "overlap",
               const std::vector<PointCharge>& charges = {}) const {
        std::FILE* f = std::fopen(path.c_str(), "w");
        if(!f) throw std::runtime_error("cannot write " + path);
        std::fprintf(f, "{\"integral\":\"%s\",\"tau\":\"%a\",\n",
                     integral.c_str(), tau);
        if(integral == "nuclear") {
            std::fprintf(f, "\"charges\":[");
            for(std::size_t i = 0; i < charges.size(); ++i) {
                if(i > 0) std::fputc(',', f);
                const auto& [xyz, Z] = charges[i];
                hex_list_(f, std::array{Z, xyz[0], xyz[1], xyz[2]});
            }
            std::fprintf(f, "],\n");
        }
        std::fprintf(f, "\"shells\":[\n");
        for(std::size_t i = 0; i < m_shells_.size(); ++i) {
            const auto& s = m_shells_[i];
            std::fprintf(f, "%s{\"l\":%u,\"center\":", i ? ",\n" : "", s.l);
            hex_list_(f, s.center);
            std::fprintf(f, ",\"exponents\":");
            hex_list_(f, s.exponents);
            std::fprintf(f, ",\"coefficients\":");
            hex_list_(f, s.coefficients);
            std::fputc('}', f);
        }
        std::fprintf(f, "],\n\"blocks\":[\n");
        for(std::size_t p = 0; p < m_blocks_.size(); ++p) {
            const auto& b = m_blocks_[p];
            std::fprintf(f, "%s{\"a\":%zu,\"b\":%zu,", p ? ",\n" : "", b.a,
                         b.b);
            if(b.quartet) std::fprintf(f, "\"c\":%zu,\"d\":%zu,", b.c, b.d);
            std::fprintf(f, "\"values\":");
            hex_list_(f, b.values);
            std::fputc('}', f);
        }
        std::fprintf(f, "]}\n");
        if(std::fclose(f) != 0)
            throw std::runtime_error("cannot write " + path);
    }

private:
    struct Block {
        std::size_t a, b;
        std::vector<double> values;
        bool quartet  = false; // whether c and d are used
        std::size_t c = 0, d = 0;
    };

    template<typename Range>
    static void hex_list_(std::FILE* f, const Range& r) {
        std::fputc('[', f);
        const char* sep = "";
        for(double x : r) {
            std::fprintf(f, "%s\"%a\"", sep, x);
            sep = ",";
        }
        std::fputc(']', f);
    }

    std::vector<Shell> m_shells_;
    std::vector<Block> m_blocks_;
};

} // namespace integrals::vibe_ints::testing
