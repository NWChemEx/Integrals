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

/** @file fptest.cpp
 *
 *  Kernels with known FLOP and memory counts, to validate flopcount.c. The
 *  expected counts of each region are in the comment above it.
 */
#include <arm_neon.h>
#include <cstdio>
extern "C" __attribute__((noinline, visibility("default"))) void roi_mark(
  int id) {
    asm volatile("" ::"r"(id));
}
volatile double vd = 1.0;
volatile float vf  = 1.0f;
int main() {
    const long n = 1000;
    double s = vd, t = vd;
    float f       = vf;
    float64x2_t a = vdupq_n_f64(s), b = vdupq_n_f64(t);
    float32x4_t c = vdupq_n_f32(f);
    roi_mark(1); // n scalar fmadd: 2n
    for(long i = 0; i < n; ++i) {
        s = __builtin_fma(s, t, 1e-9);
        asm volatile("" : "+w"(s));
    }
    roi_mark(2); // n vector fmla .2d: 4n
    for(long i = 0; i < n; ++i) {
        a = vfmaq_f64(a, b, b);
        asm volatile("" : "+w"(a));
    }
    roi_mark(3); // n vector fadd .2d + n scalar fdiv: 3n
    for(long i = 0; i < n; ++i) {
        a = vaddq_f64(a, b);
        t = t / 1.0000001;
        asm volatile("" : "+w"(a), "+w"(t));
    }
    roi_mark(4); // n fmla by element .2d: 4n
    for(long i = 0; i < n; ++i) {
        a = vfmaq_laneq_f64(a, b, b, 1);
        asm volatile("" : "+w"(a));
    }
    roi_mark(5); // n float fmla .4s: 8n single
    for(long i = 0; i < n; ++i) {
        c = vfmaq_f32(c, c, c);
        asm volatile("" : "+w"(c));
    }
    roi_mark(6); // n faddp scalar (d, v.2d): n ; n vector faddp .2d: 2n -> 3n
    for(long i = 0; i < n; ++i) {
        s = vpaddd_f64(a);
        a = vpaddq_f64(a, b);
        asm volatile("" : "+w"(a), "+w"(s));
    }
    roi_mark(7); // 64 B loaded and 32 B stored per iteration via ldp q / stp q
    double buf[16] = {};
    double* p      = buf;
    for(long i = 0; i < n; ++i) {
        asm volatile(
          "ldp q0, q1, [%0]\n ldp q2, q3, [%0, #32]\n stp q0, q1, [%0, #64]" ::
            "r"(p)
          : "v0", "v1", "v2", "v3", "memory");
    }
    roi_mark(0);
    std::printf("%g %g %g %g\n", s, t, vgetq_lane_f64(a, 0),
                (double)vgetq_lane_f32(c, 0));
}
