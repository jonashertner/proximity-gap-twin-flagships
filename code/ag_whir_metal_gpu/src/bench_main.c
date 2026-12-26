#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#include <sys/resource.h>
#include <sys/sysctl.h>
#include <mach/mach.h>
#include "whir_binary.h"
#include "whir_gpu.h"
#include "metal_engine.h"
#include "threadpool.h"
#include "stage1a_micro.h"

/* Deterministic splitmix64 PRNG so every witness & statement matches the 1T CPU reference bit-for-bit! */
static uint64_t splitmix64(uint64_t *x) {
    uint64_t z = (*x += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

static void fill_deterministic_witness(const whir_bin_cfg_t *cfg, void *wit) {
    size_t M0 = 1ULL << cfg->logM0;
    int eb = (cfg->kind == BIN_PROTO_BINIUS32) ? 4 : 2;
    uint64_t seed = 0xCAFEBABE12340000ULL ^ ((uint64_t)cfg->kind << 8) ^ (uint64_t)cfg->logN0;
    if (eb == 2) {
        uint16_t *w = (uint16_t *)wit;
        for (size_t i = 0; i < M0; i++) w[i] = (uint16_t)splitmix64(&seed);
    } else {
        uint32_t *w = (uint32_t *)wit;
        for (size_t i = 0; i < M0; i++) w[i] = (uint32_t)splitmix64(&seed);
    }
}

/* Honest Apple Silicon Unified Memory Accounting:
 *   1. Mach TASK_VM_INFO phys_footprint (exact total CPU + Metal IOAccelerator unified physical RAM!)
 *   2. Mach TASK_VM_INFO phys_footprint_peak (lifetime peak of phys_footprint in this process!)
 *   3. [MTLDevice currentAllocatedSize] (exact Metal GPU unified buffer bytes resident!)
 *   4. POSIX getrusage(RUSAGE_SELF).ru_maxrss (CPU-faulted RSS only; shown alongside phys_footprint!)
 */
typedef struct {
    double phys_cur_mib;
    double phys_peak_mib;
    double metal_cur_mib;
    double posix_rss_mib;
} mem_snapshot_t;

static mem_snapshot_t sample_memory(void) {
    mem_snapshot_t s;
    memset(&s, 0, sizeof(s));
    struct rusage ru;
    getrusage(RUSAGE_SELF, &ru);
    s.posix_rss_mib = (double)ru.ru_maxrss / (1024.0 * 1024.0);
    s.metal_cur_mib = (double)metal_engine_allocated_bytes() / (1024.0 * 1024.0);

    task_vm_info_data_t vm;
    mach_msg_type_number_t cnt = TASK_VM_INFO_COUNT;
    if (task_info(mach_task_self(), TASK_VM_INFO, (task_info_t)&vm, &cnt) == KERN_SUCCESS) {
        s.phys_cur_mib = (double)vm.phys_footprint / (1024.0 * 1024.0);
#ifdef TASK_VM_INFO_REV2_COUNT
        if (cnt >= TASK_VM_INFO_REV2_COUNT) {
            s.phys_peak_mib = (double)vm.ledger_phys_footprint_peak / (1024.0 * 1024.0);
        }
#endif
        if (s.phys_peak_mib < s.phys_cur_mib) s.phys_peak_mib = s.phys_cur_mib;
    }
    return s;
}

static void fmt_sha256_full(const uint8_t h[32], char out[65]) {
    for (int i = 0; i < 32; i++) snprintf(out + i * 2, 3, "%02x", h[i]);
    out[64] = '\0';
}

static int cmp_dbl(const void *a, const void *b) {
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

static double median_dbl(const double *arr, int n) {
    double tmp[64];
    int m = (n > 64) ? 64 : n;
    memcpy(tmp, arr, (size_t)m * sizeof(double));
    qsort(tmp, (size_t)m, sizeof(double), cmp_dbl);
    return (m & 1) ? tmp[m / 2] : 0.5 * (tmp[m / 2 - 1] + tmp[m / 2]);
}

static int lookup_cfg(const char *id, whir_bin_cfg_t *out) {
    if (strcmp(id, "ag20_r16")  == 0) { *out = whir_cfg_ag16_20_r16(16);    return 1; }
    if (strcmp(id, "ag20_r8")   == 0) { *out = whir_cfg_ag16_20_r8(16);     return 1; }
    if (strcmp(id, "bin20_r16") == 0) { *out = whir_cfg_binius32_20_r16(16); return 1; }
    if (strcmp(id, "bin20_r8")  == 0) { *out = whir_cfg_binius32_20_r8(16);  return 1; }
    if (strcmp(id, "ag24_r8")   == 0) { *out = whir_cfg_ag16_24_r8(16);     return 1; }
    if (strcmp(id, "ag24_r8_p0")== 0) { *out = whir_cfg_ag16_24_r8(0);      return 1; }
    if (strcmp(id, "bin24_r8")  == 0) { *out = whir_cfg_binius32_24_r8(16);  return 1; }
    if (strcmp(id, "ag28_r8")   == 0) { *out = whir_cfg_ag16_28_r8(16);     return 1; }
    if (strcmp(id, "bin28_r8")  == 0) { *out = whir_cfg_binius32_28_r8(16);  return 1; }
    return 0;
}

static const char *ALL_IDS[9] = {
    "ag20_r16", "ag20_r8", "bin20_r16", "bin20_r8",
    "ag24_r8", "ag24_r8_p0", "bin24_r8", "ag28_r8", "bin28_r8"
};

static int cmd_telemetry(void) {
    char brand[128] = {0};
    size_t blen = sizeof(brand);
    sysctlbyname("machdep.cpu.brand_string", brand, &blen, NULL, 0);
    int ncpu = 0, p0 = 0, p1 = 0;
    uint64_t mem = 0, l1d = 0, l2 = 0, cline = 0;
    size_t s4 = sizeof(int), s8 = sizeof(uint64_t);
    sysctlbyname("hw.physicalcpu", &ncpu, &s4, NULL, 0);
    sysctlbyname("hw.perflevel0.physicalcpu", &p0, &s4, NULL, 0);
    sysctlbyname("hw.perflevel1.physicalcpu", &p1, &s4, NULL, 0);
    sysctlbyname("hw.memsize", &mem, &s8, NULL, 0);
    sysctlbyname("hw.l1dcachesize", &l1d, &s8, NULL, 0);
    sysctlbyname("hw.l2cachesize", &l2, &s8, NULL, 0);
    sysctlbyname("hw.cachelinesize", &cline, &s8, NULL, 0);

    metal_hw_info_t hw;
    metal_engine_probe_hw(&hw, 1);

    printf("=== STAGE 0: APPLE SILICON HARDWARE & EMPIRICAL METAL DRAM BANDWIDTH ===\n");
    printf("CPU Brand                    : %s\n", brand);
    printf("CPU Cores                    : %d total (perflevel0=%d, perflevel1=%d)\n", ncpu, p0, p1);
    printf("Unified RAM                  : %.2f GiB | Cache line: %llu B | L1D: %llu KiB | L2: %llu MiB\n",
           (double)mem / (1024.0 * 1024.0 * 1024.0),
           (unsigned long long)cline, (unsigned long long)(l1d / 1024u), (unsigned long long)(l2 / (1024u * 1024u)));
    printf("Metal GPU Device             : %s\n", hw.device_name);
    printf("hasUnifiedMemory             : %s\n", hw.has_unified_memory ? "YES (MTLResourceStorageModeShared zero-copy)" : "NO");
    printf("recommendedMaxWorkingSetSize : %.2f GiB\n", (double)hw.recommended_max_working_set / (1024.0 * 1024.0 * 1024.0));
    printf("maxBufferLength              : %.2f GiB\n", (double)hw.max_buffer_length / (1024.0 * 1024.0 * 1024.0));
    printf("maxThreadsPerThreadgroup     : %u\n", hw.max_threads_per_tg);
    printf("maxThreadgroupMemoryLength   : %u B (%.1f KiB)\n", hw.max_tg_mem_bytes, (double)hw.max_tg_mem_bytes / 1024.0);
    printf("SIMD threadExecutionWidth    : %u\n", hw.simd_width);
    printf("Empirical Metal 512 MiB Copy : %.3f ms -> %.2f GB/s (%.2f GiB/s) [512 MiB R + 512 MiB W]\n",
           hw.bw_copy_ms_512m, hw.bw_copy_gbps, hw.bw_copy_gbps / 1.073741824);
    printf("Empirical Metal 512 MiB Read : %.2f GB/s (%.2f GiB/s)\n",
           hw.bw_read_gbps, hw.bw_read_gbps / 1.073741824);
    printf("Empirical Metal 512 MiB Write: %.2f GB/s (%.2f GiB/s)\n",
           hw.bw_write_gbps, hw.bw_write_gbps / 1.073741824);
    return 0;
}

static int cmd_parity(void) {
    printf("\n=== MANDATORY BIT-EXACT CRYPTOGRAPHIC PARITY GATE VS DETERMINISTIC 1T CPU REFERENCE ===\n");
    printf("Witness & Statement Seed: Deterministic splitmix64 seed + statement seed 20261225ULL\n");
    int all_ok = 1;
    for (int i = 0; i < 9; i++) {
        whir_bin_cfg_t cfg;
        lookup_cfg(ALL_IDS[i], &cfg);
        int eb = (cfg.kind == BIN_PROTO_BINIUS32) ? 4 : 2;
        size_t M0 = 1ULL << cfg.logM0;

        metal_shared_buf_t *wit = metal_buf_alloc(M0 * (size_t)eb);
        fill_deterministic_witness(&cfg, metal_buf_ptr(wit));

        whir_bin_stmt_t stmt;
        whir_bin_make_stmt(&cfg, metal_buf_ptr(wit), 20261225ULL, 18, &stmt);

        /* 1. Deterministic 1T CPU reference prover */
        whir_proof_t ref_pf;
        whir_metrics_t ref_m;
        whir_bin_prove(&cfg, metal_buf_ptr(wit), &stmt, 1, &ref_pf, &ref_m);
        uint8_t ref_sha[32];
        compute_sha256(ref_pf.data, ref_pf.len, ref_sha);

        /* 2. Metal GPU + Zero-Copy ARM64 hybrid prover (default policy) */
        int use_gpu_pow = (cfg.logN0 >= 24 && cfg.pow_bits > 0) ? 1 : 0;
        whir_gpu_workspace_t *ws = whir_gpu_workspace_create(&cfg);
        whir_proof_t gpu_pf;
        whir_gpu_metrics_t gpu_m;
        whir_gpu_prove(&cfg, wit, &stmt, ws, 18, 1, use_gpu_pow, &gpu_pf, &gpu_m);

        int root0_eq = (gpu_pf.len >= 32 && ref_pf.len >= 32 && memcmp(gpu_pf.data, ref_pf.data, 32) == 0);
        int bytes_eq = (gpu_pf.len == ref_pf.len && memcmp(gpu_pf.data, ref_pf.data, gpu_pf.len) == 0);
        int sha_eq   = (memcmp(gpu_m.proof_sha256, ref_sha, 32) == 0);

        double v_ms = 0.0;
        int v_ok = whir_bin_verify(&cfg, &stmt, gpu_pf.data, gpu_pf.len, &v_ms);
        whir_metrics_t tm;
        memset(&tm, 0, sizeof(tm));
        whir_bin_run_tamper_suite(&cfg, &stmt, &gpu_pf, &tm);
        int tamper_ok = tm.tamper_leaf_rejected && tm.tamper_sib_rejected &&
                        tm.tamper_sc_rejected && tm.tamper_ood_rejected &&
                        tm.tamper_fin_rejected && tm.tamper_pow_rejected;

        char s_gpu[65], s_ref[65];
        fmt_sha256_full(gpu_m.proof_sha256, s_gpu);
        fmt_sha256_full(ref_sha, s_ref);

        int ok = root0_eq && bytes_eq && sha_eq && v_ok && tamper_ok;
        if (!ok) all_ok = 0;

        printf("[%s] %s\n", ALL_IDS[i], cfg.name);
        printf("  R0_ROOT_MATCH=%s | WIRE_BYTES=%zu (ref=%zu) | SHA256_MATCH=%s\n",
               root0_eq ? "BIT-EXACT" : "FAIL", gpu_pf.len, ref_pf.len,
               (sha_eq && bytes_eq) ? "BIT-EXACT" : "FAIL");
        printf("  GPU_SHA256   = %s\n", s_gpu);
        printf("  REF_SHA256   = %s\n", s_ref);
        printf("  HONEST_VERIFY=%s (%.3f ms) | TAMPER_6/6=%s\n",
               v_ok ? "PASS" : "FAIL", v_ms, tamper_ok ? "100%_REJECT" : "FAIL");

        whir_proof_free(&gpu_pf);
        whir_proof_free(&ref_pf);
        whir_gpu_workspace_destroy(ws);
        metal_buf_free(wit);
    }
    printf("PARITY_GATE_SUMMARY: %s (9/9 configs)\n", all_ok ? "ALL_9_BIT_EXACT_PASS" : "FAILED");
    return all_ok ? 0 : 1;
}

static int cmd_single(const char *id, int steady_runs, int cold_runs) {
    whir_bin_cfg_t cfg;
    if (!lookup_cfg(id, &cfg)) {
        fprintf(stderr, "Unknown config id: %s\n", id);
        return 1;
    }
    int eb = (cfg.kind == BIN_PROTO_BINIUS32) ? 4 : 2;
    size_t M0 = 1ULL << cfg.logM0;
    int use_gpu_pow = (cfg.logN0 >= 24 && cfg.pow_bits > 0) ? 1 : 0;

    metal_shared_buf_t *wit = metal_buf_alloc(M0 * (size_t)eb);
    fill_deterministic_witness(&cfg, metal_buf_ptr(wit));

    whir_bin_stmt_t stmt;
    whir_bin_make_stmt(&cfg, metal_buf_ptr(wit), 20261225ULL, 18, &stmt);

    whir_gpu_workspace_t *ws = whir_gpu_workspace_create(&cfg);
    whir_proof_t pf;
    whir_gpu_metrics_t m;

    /* 2 uniform warmup runs across all configs to initialize pipelines and caches */
    for (int w = 0; w < 2; w++) {
        whir_gpu_prove(&cfg, wit, &stmt, ws, 18, 1, use_gpu_pow, &pf, &m);
        whir_proof_free(&pf);
    }

    printf("\n=== ISOLATED BENCHMARK [%s]: %s ===\n", id, cfg.name);
    double st_tot[64], st_r0[64], st_g0[64], st_sc0[64], st_fft[64], st_mrk[64], st_sc1[64], st_pow[64], st_op[64];
    int n_st = (steady_runs > 64) ? 64 : steady_runs;
    whir_proof_t last_pf;
    memset(&last_pf, 0, sizeof(last_pf));
    whir_gpu_metrics_t last_m;
    memset(&last_m, 0, sizeof(last_m));

    for (int r = 0; r < n_st; r++) {
        whir_gpu_prove(&cfg, wit, &stmt, ws, 18, 1, use_gpu_pow, &pf, &m);
        st_tot[r] = m.total_prove_ms;
        st_r0[r]  = m.r0_gpu_submit_wait_ms;
        st_g0[r]  = m.r0_overlap_saved_ms;
        st_sc0[r] = m.r0_sc_fold_ms;
        st_fft[r] = m.later_fft_ms;
        st_mrk[r] = m.later_merkle_ms;
        st_sc1[r] = m.later_sc_fold_ms;
        st_pow[r] = m.pow_ms;
        st_op[r]  = m.open_ser_ms;
        printf("  STEADY_RUN[%d/%d]: total=%7.3f ms (R0_GPU+ov=%6.3f [g0_hid=%5.3f] | R0_SC=%5.3f | R1+_FFT=%6.3f | R1+_Mrkl=%5.3f | R1+_SC=%5.3f | PoW=%5.3f | Open=%5.3f)\n",
               r + 1, n_st, m.total_prove_ms, m.r0_gpu_submit_wait_ms, m.r0_overlap_saved_ms,
               m.r0_sc_fold_ms, m.later_fft_ms, m.later_merkle_ms, m.later_sc_fold_ms, m.pow_ms, m.open_ser_ms);
        if (r + 1 == n_st) {
            last_pf = pf;
            last_m = m;
        } else {
            whir_proof_free(&pf);
        }
    }

    /* Sample memory WHILE steady-state workspace + witness are fully live and touched! */
    mem_snapshot_t mem_live = sample_memory();

    double v_ms = 0.0;
    int v_ok = whir_bin_verify(&cfg, &stmt, last_pf.data, last_pf.len, &v_ms);
    whir_metrics_t tm;
    memset(&tm, 0, sizeof(tm));
    whir_bin_run_tamper_suite(&cfg, &stmt, &last_pf, &tm);
    int tamper_ok = tm.tamper_leaf_rejected && tm.tamper_sib_rejected &&
                    tm.tamper_sc_rejected && tm.tamper_ood_rejected &&
                    tm.tamper_fin_rejected && tm.tamper_pow_rejected;
    whir_proof_free(&last_pf);
    whir_gpu_workspace_destroy(ws);

    /* Cold-allocation timing (ws == NULL -> alloc + compute + sync + serialize + free inside timer!) */
    double cd_tot[64], cd_alloc[64];
    int n_cd = (cold_runs > 64) ? 64 : cold_runs;
    for (int r = 0; r < n_cd; r++) {
        whir_gpu_prove(&cfg, wit, &stmt, NULL, 18, 1, use_gpu_pow, &pf, &m);
        cd_tot[r]   = m.total_prove_ms;
        cd_alloc[r] = m.alloc_ms;
        printf("  COLD_RUN  [%d/%d]: total=%7.3f ms (alloc_call=%5.3f ms, includes page-fault & teardown)\n",
               r + 1, n_cd, m.total_prove_ms, m.alloc_ms);
        whir_proof_free(&pf);
    }

    mem_snapshot_t mem_end = sample_memory();
    double med_st = median_dbl(st_tot, n_st);
    double med_cd = median_dbl(cd_tot, n_cd);
    char sha_hex[65];
    fmt_sha256_full(last_m.proof_sha256, sha_hex);

    printf("  SUMMARY [%s]:\n", id);
    printf("    STEADY_MEDIAN_MS   = %.3f ms (%.2f proofs/sec) | PoW_ENGINE=%s\n",
           med_st, 1000.0 / med_st, use_gpu_pow ? "Metal-GPU-DetMin" : "18T-NEON-DetMin");
    printf("    STEADY_BREAKDOWN   = R0_GPU+ov=%.3f [g0_hid=%.3f] | R0_SC=%.3f | R1+_FFT=%.3f | R1+_Mrkl=%.3f | R1+_SC=%.3f | PoW=%.3f | Open=%.3f\n",
           median_dbl(st_r0, n_st), median_dbl(st_g0, n_st), median_dbl(st_sc0, n_st),
           median_dbl(st_fft, n_st), median_dbl(st_mrk, n_st), median_dbl(st_sc1, n_st),
           median_dbl(st_pow, n_st), median_dbl(st_op, n_st));
    printf("    COLD_MEDIAN_MS     = %.3f ms (alloc_call_med=%.3f ms)\n", med_cd, median_dbl(cd_alloc, n_cd));
    printf("    UNIFIED_MEM_PEAK   = %.2f MiB steady_peak (live=%.2f MiB | Metal_GPU=%.2f MiB | POSIX_ru_maxrss=%.2f MiB | post_cold_peak=%.2f MiB)\n",
           mem_live.phys_peak_mib, mem_live.phys_cur_mib, mem_live.metal_cur_mib,
           mem_end.posix_rss_mib, mem_end.phys_peak_mib);
    printf("    PROOF_BYTES        = %zu B actual (%zu B payload, %zu B Table-12 WC) | MERKLE_HASHES=%zu (WC=%zu)\n",
           last_m.proof_bytes_actual, last_m.proof_bytes_payload_only, last_m.proof_bytes_table12_wc,
           last_m.actual_merkle_hashes, last_m.wc_merkle_hashes);
    printf("    VERIFY_MS          = %.3f ms | HONEST_VERIFY=%s | TAMPER_6/6=%s\n",
           v_ms, v_ok ? "PASS" : "FAIL", tamper_ok ? "100%_REJECT" : "FAIL");
    printf("    PROOF_SHA256       = %s\n", sha_hex);

    metal_buf_free(wit);
    return (v_ok && tamper_ok) ? 0 : 1;
}

static int cmd_ablation_stage3(void) {
    printf("\n=== STAGE 3 ABLATION: GPU vs 18T ARM64 SUMCHECK/FOLD, CPU/GPU OVERLAP, GPU vs CPU POW ===\n");
    const char *ab_ids[4] = { "ag24_r8", "bin24_r8", "ag28_r8", "bin28_r8" };
    int ab_runs[4] = { 5, 5, 3, 3 };
    int all_ok = 1;

    for (int k = 0; k < 4; k++) {
        whir_bin_cfg_t cfg;
        lookup_cfg(ab_ids[k], &cfg);
        int eb = (cfg.kind == BIN_PROTO_BINIUS32) ? 4 : 2;
        size_t M0 = 1ULL << cfg.logM0;

        metal_shared_buf_t *wit = metal_buf_alloc(M0 * (size_t)eb);
        fill_deterministic_witness(&cfg, metal_buf_ptr(wit));
        whir_bin_stmt_t stmt;
        whir_bin_make_stmt(&cfg, metal_buf_ptr(wit), 20261225ULL, 18, &stmt);
        whir_gpu_workspace_t *ws = whir_gpu_workspace_create(&cfg);

        printf("\n[%s] %s (%d warm runs median per mode)\n", ab_ids[k], cfg.name, ab_runs[k]);
        struct { const char *label; int ov; int gpu_pow; int sc_mode; } modes[4] = {
            { "Hybrid GPU R0_SC + Overlap ON  + Metal-GPU PoW (Default)", 1, 1, 1 },
            { "18T CPU R0_SC    + Overlap ON  + Metal-GPU PoW          ", 1, 1, 0 },
            { "Hybrid GPU R0_SC + Overlap OFF + Metal-GPU PoW          ", 0, 1, 1 },
            { "Hybrid GPU R0_SC + Overlap ON  + CPU-NEON PoW           ", 1, 0, 1 },
        };
        uint8_t base_sha[32] = {0};
        for (int mi = 0; mi < 4; mi++) {
            whir_proof_t pf;
            whir_gpu_metrics_t m;
            /* 2 warmups per mode */
            for (int w = 0; w < 2; w++) {
                whir_gpu_prove_ex(&cfg, wit, &stmt, ws, 18, modes[mi].ov, modes[mi].gpu_pow, modes[mi].sc_mode, &pf, &m);
                whir_proof_free(&pf);
            }

            double tot[8], r0[8], sc0[8], pw[8];
            for (int r = 0; r < ab_runs[k]; r++) {
                whir_gpu_prove_ex(&cfg, wit, &stmt, ws, 18, modes[mi].ov, modes[mi].gpu_pow, modes[mi].sc_mode, &pf, &m);
                tot[r] = m.total_prove_ms;
                r0[r]  = m.r0_gpu_submit_wait_ms;
                sc0[r] = m.r0_sc_fold_ms;
                pw[r]  = m.pow_ms;
                if (mi == 0 && r == 0) memcpy(base_sha, m.proof_sha256, 32);
                else if (memcmp(base_sha, m.proof_sha256, 32) != 0) all_ok = 0;
                whir_proof_free(&pf);
            }
            printf("  %s | med=%7.3f ms (R0_GPU=%6.3f | R0_SC=%6.3f | PoW=%5.3f) | SHA256=%s\n",
                   modes[mi].label, median_dbl(tot, ab_runs[k]),
                   median_dbl(r0, ab_runs[k]), median_dbl(sc0, ab_runs[k]), median_dbl(pw, ab_runs[k]),
                   all_ok ? "BIT-EXACT" : "MISMATCH");
        }
        whir_gpu_workspace_destroy(ws);
        metal_buf_free(wit);
    }
    return all_ok ? 0 : 1;
}

int main(int argc, char **argv) {
    tp_init(18);
    if (!metal_engine_init("shaders/ag_whir_kernels.metal")) {
        fprintf(stderr, "Failed to initialize Metal engine.\n");
        return 1;
    }

    int rc = 0;
    if (argc >= 2 && strcmp(argv[1], "--telemetry") == 0) {
        rc = cmd_telemetry();
    } else if (argc >= 2 && strcmp(argv[1], "--primitives") == 0) {
        run_stage1a_metal_microbenchmarks();
    } else if (argc >= 2 && strcmp(argv[1], "--parity") == 0) {
        rc = cmd_parity();
    } else if (argc >= 5 && strcmp(argv[1], "--single") == 0) {
        rc = cmd_single(argv[2], atoi(argv[3]), atoi(argv[4]));
    } else if (argc >= 2 && strcmp(argv[1], "--ablation-stage3") == 0) {
        rc = cmd_ablation_stage3();
    } else {
        fprintf(stderr, "Usage:\n"
                        "  %s --telemetry\n"
                        "  %s --primitives\n"
                        "  %s --parity\n"
                        "  %s --single <id> <steady_runs> <cold_runs>\n"
                        "  %s --ablation-stage3\n",
                argv[0], argv[0], argv[0], argv[0], argv[0]);
        rc = 2;
    }

    metal_engine_destroy();
    tp_destroy();
    return rc;
}
