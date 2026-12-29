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

/* DynamoRIO client: count executed floating-point operations and memory bytes.
 *
 * FLOPs per lane: 2 for fused multiply-add forms, 1 for add, sub, mul, div,
 * sqrt, reciprocal estimates/steps; 0 for compares, min/max, abs/neg, converts
 * and moves. Lanes come from the destination register size and, for vectors,
 * the element-size immediate DynamoRIO attaches to AArch64 SIMD instructions.
 *
 * Regions: the application calls `void roi_mark(int id)` (exported, -rdynamic).
 * At each call the client attributes the counts since the previous call to the
 * previous id. The application must be single threaded (counters are plain, not
 * atomic).
 */
#include "dr_api.h"
#include "drmgr.h"
#include "drreg.h"
#include "drwrap.h"
#include "drx.h"
#include <string.h>

enum {
    C_DP,
    C_SP,
    C_FPVEC,
    C_FPSCAL,
    C_INS,
    C_LDB,
    C_STB,
    C_LDI,
    C_STI,
    C_BR,
    NC
};
static const char* cname[NC] = {
  "dp_flops",   "sp_flops",    "fp_vec_ins", "fp_scalar_ins", "ins",
  "load_bytes", "store_bytes", "load_ins",   "store_ins",     "branch_ins"};
static uint64 counter[NC];
static uint64 last[NC];
#define NREG 4096
static uint64 region[NREG][NC];
static int cur_region = 0;
static bool debug     = false;

typedef struct {
    uint64 c[NC];
} bbinfo_t;

static int flops_per_lane(const char* n) {
    static const char* two[] = {"fmla",   "fmls",    "fmadd",
                                "fmsub",  "fnmadd",  "fnmsub",
                                "frecps", "frsqrts", NULL};
    static const char* one[] = {"fadd",   "fsub",    "fmul",   "fdiv",
                                "fsqrt",  "fnmul",   "fmulx",  "faddp",
                                "frecpe", "frsqrte", "frecpx", NULL};
    for(int i = 0; two[i]; ++i)
        if(strcmp(n, two[i]) == 0) return 2;
    for(int i = 0; one[i]; ++i)
        if(strcmp(n, one[i]) == 0) return 1;
    return 0;
}

static void classify(instr_t* in, bbinfo_t* b) {
    b->c[C_INS] += 1;
    const char* name = decode_opcode_name(instr_get_opcode(in));
    if(instr_is_cti(in)) b->c[C_BR] += 1;
    if(strcmp(name, "prfm") != 0 && strcmp(name, "prfum") != 0) {
        bool ld = false, st = false;
        for(int i = 0; i < instr_num_srcs(in); ++i) {
            opnd_t o = instr_get_src(in, i);
            if(opnd_is_memory_reference(o)) {
                b->c[C_LDB] += opnd_size_in_bytes(opnd_get_size(o));
                ld = true;
            }
        }
        for(int i = 0; i < instr_num_dsts(in); ++i) {
            opnd_t o = instr_get_dst(in, i);
            if(opnd_is_memory_reference(o)) {
                b->c[C_STB] += opnd_size_in_bytes(opnd_get_size(o));
                st = true;
            }
        }
        b->c[C_LDI] += ld;
        b->c[C_STI] += st;
    }
    int per = flops_per_lane(name);
    if(per == 0 || instr_num_dsts(in) == 0) return;
    opnd_t d = instr_get_dst(in, 0);
    if(!opnd_is_reg(d)) return;
    uint rsz = opnd_size_in_bytes(reg_get_size(opnd_get_reg(d)));
    uint esz = rsz;
    if(rsz == 16 || (rsz == 8 && instr_num_srcs(in) > 0)) {
        /* Vector forms carry the element size as the last immediate source. */
        for(int i = instr_num_srcs(in) - 1; i >= 0; --i) {
            opnd_t s = instr_get_src(in, i);
            if(opnd_is_immed_int(s)) {
                ptr_int_t v = opnd_get_immed_int(s);
                if(v >= 1 && v <= 3) /* 1 half, 2 single, 3 double */
                    esz = 1u << v;
                break;
            }
        }
    }
    uint lanes = rsz / esz;
    if(debug) {
        char buf[160];
        instr_disassemble_to_buffer(dr_get_current_drcontext(), in, buf,
                                    sizeof(buf));
        dr_fprintf(STDERR, "FPDBG %-60s rsz %u esz %u lanes %u flops %u\n", buf,
                   rsz, esz, lanes, per * lanes);
    }
    b->c[esz == 8 ? C_DP : C_SP] += (uint64)per * lanes;
    b->c[lanes > 1 ? C_FPVEC : C_FPSCAL] += 1;
}

static dr_emit_flags_t analyze(void* dc, void* tag, instrlist_t* bb,
                               bool for_trace, bool translating,
                               void** user_data) {
    bbinfo_t* b = dr_thread_alloc(dc, sizeof(*b));
    memset(b, 0, sizeof(*b));
    for(instr_t* in = instrlist_first_app(bb); in != NULL;
        in          = instr_get_next_app(in))
        classify(in, b);
    *user_data = b;
    return DR_EMIT_DEFAULT;
}

static dr_emit_flags_t insert(void* dc, void* tag, instrlist_t* bb, instr_t* in,
                              bool for_trace, bool translating,
                              void* user_data) {
    bbinfo_t* b = user_data;
    if(drmgr_is_first_instr(dc, in)) {
        for(int k = 0; k < NC; ++k)
            if(b->c[k] != 0)
                drx_insert_counter_update(dc, bb, in, SPILL_SLOT_MAX + 1,
                                          SPILL_SLOT_MAX + 1, &counter[k],
                                          (int)b->c[k], DRX_COUNTER_64BIT);
    }
    if(drmgr_is_last_instr(dc, in)) dr_thread_free(dc, b, sizeof(*b));
    return DR_EMIT_DEFAULT;
}

static void flush_to(int next) {
    for(int k = 0; k < NC; ++k) {
        region[cur_region][k] += counter[k] - last[k];
        last[k] = counter[k];
    }
    cur_region = next;
}

static void pre_mark(void* wrapcxt, void** user_data) {
    int id = (int)(ptr_int_t)drwrap_get_arg(wrapcxt, 0);
    if(id < 0 || id >= NREG) id = 0;
    flush_to(id);
}

static void module_load(void* dc, const module_data_t* mod, bool loaded) {
    app_pc f = (app_pc)dr_get_proc_address(mod->handle, "roi_mark");
    if(f != NULL) drwrap_wrap(f, pre_mark, NULL);
}

static void fc_exit(void) {
    flush_to(0);
    dr_fprintf(STDERR, "FLOPCOUNT region");
    for(int k = 0; k < NC; ++k) dr_fprintf(STDERR, " %s", cname[k]);
    dr_fprintf(STDERR, "\n");
    for(int r = 0; r < NREG; ++r) {
        uint64 any = 0;
        for(int k = 0; k < NC; ++k) any |= region[r][k];
        if(!any) continue;
        dr_fprintf(STDERR, "FLOPCOUNT %d", r);
        for(int k = 0; k < NC; ++k)
            dr_fprintf(STDERR, " %llu", (unsigned long long)region[r][k]);
        dr_fprintf(STDERR, "\n");
    }
    drwrap_exit();
    drx_exit();
    drreg_exit();
    drmgr_exit();
}

DR_EXPORT void dr_client_main(client_id_t id, int argc, const char* argv[]) {
    dr_set_client_name("flopcount", "");
    debug = argc > 1 && strcmp(argv[1], "debug") == 0;
    drmgr_init();
    drreg_options_t ops = {sizeof(ops), 3, false};
    drreg_init(&ops);
    drx_init();
    drwrap_init();
    drmgr_register_bb_instrumentation_event(analyze, insert, NULL);
    drmgr_register_module_load_event(module_load);
    drmgr_register_exit_event(fc_exit);
}
