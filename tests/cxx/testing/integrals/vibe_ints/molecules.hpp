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
#include <algorithm>
#include <array>
#include <cctype>
#include <fstream>
#include <integrals/vibe_ints/shell.hpp>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

/** @file molecules.hpp
 *
 *  Test inputs for vibe_ints: a reader for Gaussian-94 basis-set files (the
 *  format of libint's basis-set library) that keeps the raw coefficients,
 *  and water clusters.
 */

namespace integrals::vibe_ints::testing {

struct Atom {
    int Z;
    std::array<double, 3> xyz; // bohr
};

/// One shell of an element's basis, relative to its atom.
struct ElementShell {
    unsigned l;
    std::vector<double> exps, coefs;
};

using BasisLibrary = std::map<int, std::vector<ElementShell>>;

inline double parse_fortran(std::string s) {
    std::replace(s.begin(), s.end(), 'D', 'E');
    std::replace(s.begin(), s.end(), 'd', 'e');
    return std::stod(s);
}

inline int symbol_to_Z(const std::string& sym) {
    static const char* const tab[] = {"",  "H", "He", "Li", "Be", "B",
                                      "C", "N", "O",  "F",  "Ne"};
    for(int z = 1; z <= 10; ++z)
        if(sym == tab[z]) return z;
    return 0; // not needed by these tests
}

/// Reads a .g94 file. SP shells are split into an S and a P shell.
inline BasisLibrary read_g94(const std::string& path) {
    std::ifstream in(path);
    if(!in) throw std::runtime_error("cannot open " + path);
    BasisLibrary lib;
    std::string line;
    int Z     = -1;
    auto lval = [](char c) -> int {
        switch(std::toupper(c)) {
            case 'S': return 0;
            case 'P': return 1;
            case 'D': return 2;
            case 'F': return 3;
            case 'G': return 4;
            default: return -1;
        }
    };
    while(std::getline(in, line)) {
        std::istringstream ls(line);
        std::string a, b, c;
        if(!(ls >> a)) continue;
        if(a[0] == '!') continue;
        if(a == "****") {
            Z = -1;
            continue;
        }
        if(Z < 0) {
            if(std::isalpha(static_cast<unsigned char>(a[0])))
                Z = symbol_to_Z(a);
            continue;
        }
        // Shell header: type nprim scale
        ls >> b;
        const int np = std::stoi(b);
        std::vector<double> e(np), c1(np), c2(np);
        for(int i = 0; i < np; ++i) {
            std::getline(in, line);
            std::istringstream ps(line);
            std::string x, y, w;
            ps >> x >> y;
            e[i]  = parse_fortran(x);
            c1[i] = parse_fortran(y);
            if(a.size() == 2 && ps >> w) c2[i] = parse_fortran(w);
        }
        if(Z == 0) continue;
        if(a.size() == 2) { // SP
            lib[Z].push_back({0, e, c1});
            lib[Z].push_back({1, e, c2});
        } else {
            const int l = lval(a[0]);
            if(l < 0 || l > static_cast<int>(max_l)) continue;
            lib[Z].push_back({static_cast<unsigned>(l), e, c1});
        }
    }
    return lib;
}

/// Builds the shells of @p atoms from @p lib, atom by atom.
inline std::vector<Shell> make_shells(const std::vector<Atom>& atoms,
                                      const BasisLibrary& lib) {
    std::vector<Shell> out;
    for(const auto& at : atoms)
        for(const auto& es : lib.at(at.Z))
            out.push_back(Shell{at.xyz, es.l, es.exps, es.coefs});
    return out;
}

/// An n x n x n grid of water molecules, 3.1 Angstrom apart, centered on the
/// origin.
inline std::vector<Atom> water_cluster(int n) {
    constexpr double ang = 1.0 / 0.52917721092; // bohr per Angstrom
    const double sp      = 3.1 * ang;
    const std::array<std::array<double, 3>, 3> w = {
      {{0.0, 0.0, -0.0656 * ang},
       {0.7572 * ang, 0.0, 0.5205 * ang},
       {-0.7572 * ang, 0.0, 0.5205 * ang}}};
    const int Zs[3] = {8, 1, 1};
    std::vector<Atom> atoms;
    const double off = 0.5 * (n - 1) * sp;
    for(int i = 0; i < n; ++i)
        for(int j = 0; j < n; ++j)
            for(int k = 0; k < n; ++k)
                for(int a = 0; a < 3; ++a)
                    atoms.push_back(
                      {Zs[a],
                       {i * sp - off + w[a][0], j * sp - off + w[a][1],
                        k * sp - off + w[a][2]}});
    return atoms;
}

} // namespace integrals::vibe_ints::testing
