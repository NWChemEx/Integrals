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

/** @file ceilings.cpp
 *
 *  Measures the roofline's ceilings on this machine, in double precision:
 *  vector and scalar FMA, vector multiply, and the read and write bandwidth
 *  of L1, L2 and DRAM, with one buffer per thread. Written for AArch64 NEON.
 *
 *  Usage: ceilings <threads>
 */
#include <arm_neon.h>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <omp.h>
#include <vector>

using clk = std::chrono::steady_clock;
static double now() {
    return std::chrono::duration<double>(clk::now().time_since_epoch()).count();
}

// 16 independent vector FMA chains: 4 pipes x 4-cycle latency.
__attribute__((noinline)) static double fma_vec(long n) {
    float64x2_t a[16];
    for(int i = 0; i < 16; ++i) a[i] = vdupq_n_f64(1.0 + i * 1e-3);
    const float64x2_t x = vdupq_n_f64(0.999999), y = vdupq_n_f64(1e-7);
    for(long k = 0; k < n; ++k)
        for(int i = 0; i < 16; ++i) a[i] = vfmaq_f64(a[i], y, x);
    float64x2_t s = a[0];
    for(int i = 1; i < 16; ++i) s = vaddq_f64(s, a[i]);
    return vgetq_lane_f64(s, 0);
}
__attribute__((noinline)) static double fma_scalar(long n) {
    float64x1_t a[16];
    for(int i = 0; i < 16; ++i) a[i] = vdup_n_f64(1.0 + i * 1e-3);
    const float64x1_t x = vdup_n_f64(0.999999), y = vdup_n_f64(1e-7);
    for(long k = 0; k < n; ++k)
        for(int i = 0; i < 16; ++i) a[i] = vfma_f64(a[i], y, x);
    float64x1_t s = a[0];
    for(int i = 1; i < 16; ++i) s = vadd_f64(s, a[i]);
    return vget_lane_f64(s, 0);
}
// Vector multiply (no FMA), 16 chains.
__attribute__((noinline)) static double mul_vec(long n) {
    float64x2_t a[16];
    for(int i = 0; i < 16; ++i) a[i] = vdupq_n_f64(1.0 + i * 1e-3);
    const float64x2_t x = vdupq_n_f64(0.9999999);
    for(long k = 0; k < n; ++k)
        for(int i = 0; i < 16; ++i) a[i] = vmulq_f64(a[i], x);
    float64x2_t s = a[0];
    for(int i = 1; i < 16; ++i) s = vaddq_f64(s, a[i]);
    return vgetq_lane_f64(s, 0);
}
__attribute__((noinline)) static double read_sum(const double* p, std::size_t n,
                                                 int reps) {
    float64x2_t s[8];
    for(auto& v : s) v = vdupq_n_f64(0.0);
    for(int r = 0; r < reps; ++r)
        for(std::size_t i = 0; i < n; i += 16)
            for(int j = 0; j < 8; ++j)
                s[j] = vaddq_f64(s[j], vld1q_f64(p + i + 2 * j));
    for(int j = 1; j < 8; ++j) s[0] = vaddq_f64(s[0], s[j]);
    return vgetq_lane_f64(s[0], 0);
}
__attribute__((noinline)) static void write_fill(double* p, std::size_t n,
                                                 int reps, double v) {
    const float64x2_t x = vdupq_n_f64(v);
    for(int r = 0; r < reps; ++r)
        for(std::size_t i = 0; i < n; i += 8) {
            vst1q_f64(p + i, x);
            vst1q_f64(p + i + 2, x);
            vst1q_f64(p + i + 4, x);
            vst1q_f64(p + i + 6, x);
        }
}

int main(int argc, char** argv) {
    const int nt = argc > 1 ? std::atoi(argv[1]) : 1;
    omp_set_num_threads(nt);
    double sink = 0;
    auto flops  = [&](auto f, double per, const char* name) {
        const long n = 200'000'000;
        double best  = 1e30;
        for(int t = 0; t < 3; ++t) {
            double t0 = now(), s = 0;
#pragma omp parallel reduction(+ : s)
            s += f(n);
            best = std::min(best, now() - t0);
            sink += s;
        }
        std::printf("%-22s %8.1f GFLOP/s\n", name, per * n * nt / best * 1e-9);
    };
    flops(fma_vec, 16 * 2 * 2, "vector FMA");
    flops(fma_scalar, 16 * 2, "scalar FMA");
    flops(mul_vec, 16 * 2, "vector mul (no FMA)");
    // Bandwidth: per-thread buffers. L1 = 32 KiB, L2 slice ~ 1 MiB, DRAM = 256
    // MiB each.
    auto bw = [&](std::size_t bytes, int reps, const char* name) {
        const std::size_t n = bytes / 8;
        std::vector<double*> buf(nt);
#pragma omp parallel
        {
            int t  = omp_get_thread_num();
            buf[t] = static_cast<double*>(std::aligned_alloc(64, bytes));
            for(std::size_t i = 0; i < n; ++i) buf[t][i] = 1.0;
        }
        double br = 1e30, bw = 1e30;
        for(int t = 0; t < 3; ++t) {
            double t0 = now(), s = 0;
#pragma omp parallel reduction(+ : s)
            s += read_sum(buf[omp_get_thread_num()], n, reps);
            br = std::min(br, now() - t0);
            sink += s;
            t0 = now();
#pragma omp parallel
            write_fill(buf[omp_get_thread_num()], n, reps, 2.0);
            bw = std::min(bw, now() - t0);
        }
        const double tot = double(bytes) * reps * nt;
        std::printf("%-22s read %8.1f  write %8.1f GB/s\n", name,
                    tot / br * 1e-9, tot / bw * 1e-9);
        for(auto p : buf) std::free(p);
    };
    bw(32 << 10, 100000, "L1 (32 KiB)");
    bw(1 << 20, 3000, "L2 (1 MiB)");
    bw(256 << 20, 4, "DRAM (256 MiB/thread)");
    std::printf("(sink %g)\n", sink);
}
