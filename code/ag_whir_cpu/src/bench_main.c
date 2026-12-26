#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/resource.h>
#include <sys/sysctl.h>
#include <time.h>

#include "blake3.h"
#include "merkle.h"
#include "fields.h"
#include "fft.h"
#include "ag_constants.h"
#include "whir_binary.h"
#include "whir_koalabear.h"

static uint64_t splitmix64(uint64_t *x) {
    uint64_t z = (*x += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

static double get_peak_rss_mib(void) {
    struct rusage ru;
    getrusage(RUSAGE_SELF, &ru);
#ifdef __APPLE__
    return (double)ru.ru_maxrss / (1024.0 * 1024.0);
#else
    return (double)ru.ru_maxrss / 1024.0;
#endif
}

static void print_hw_telemetry(void) {
    char brand[256] = "unknown";
    size_t sz = sizeof(brand);
    sysctlbyname("machdep.cpu.brand_string", brand, &sz, NULL, 0);
    int ncpu = 0, phys = 0, p0 = 0, p1 = 0;
    uint64_t mem = 0;
    sz = sizeof(ncpu); sysctlbyname("hw.ncpu", &ncpu, &sz, NULL, 0);
    sz = sizeof(phys); sysctlbyname("hw.physicalcpu", &phys, &sz, NULL, 0);
    sz = sizeof(p0);   sysctlbyname("hw.perflevel0.physicalcpu", &p0, &sz, NULL, 0);
    sz = sizeof(p1);   sysctlbyname("hw.perflevel1.physicalcpu", &p1, &sz, NULL, 0);
    sz = sizeof(mem);  sysctlbyname("hw.memsize", &mem, &sz, NULL, 0);
    printf("====================================================================================================\n");
    printf("APPLE SILICON LIVE LAPTOP PROVER BENCHMARK SUITE (SUB-HERMITIAN F_{2^16} AG-WHIR)\n");
    printf("====================================================================================================\n");
    printf("CPU:        %s\n", brand);
    printf("Cores:      %d physical / %d logical (perflevel0=%d, perflevel1=%d)\n", phys, ncpu, p0, p1);
    printf("RAM:        %.2f GiB (%llu bytes)\n", (double)mem / (1024.0 * 1024.0 * 1024.0), (unsigned long long)mem);
    printf("Compiler:   %s\n", __VERSION__);
#if defined(__ARM_FEATURE_CRYPTO) || defined(__ARM_FEATURE_AES)
    printf("SIMD/ISA:   ARM64 NEON + Hardware PMULL (vmull_p64) + 4-way NEON BLAKE3 + 16-wide NEON GF(2^16)\n");
#else
    printf("SIMD/ISA:   Portable C11\n");
#endif
    printf("====================================================================================================\n");
}

static void print_metrics_row(const char *label, int threads, const whir_metrics_t *m, double rss_mib) {
    int tamper_all = (m->tamper_leaf_rejected && m->tamper_sib_rejected &&
                      m->tamper_sc_rejected && m->tamper_ood_rejected &&
                      m->tamper_fin_rejected && m->tamper_pow_rejected);
    printf("\n[%s | %dT]\n", label, threads);
    printf("  PROVE TOTAL:    %9.2f ms  (R0_FFT=%7.2f | R0_Mrkl=%7.2f | R0_SC=%7.2f | R1+_FFT=%6.2f | R1+_Mrkl=%6.2f | R1+_SC=%6.2f | PoW=%5.2f | Open=%5.2f)\n",
           m->total_prove_ms, m->r0_fft_ms, m->r0_merkle_ms, m->r0_sc_fold_ms,
           m->later_fft_ms, m->later_merkle_ms, m->later_sc_fold_ms, m->pow_ms, m->open_ser_ms);
    printf("  VERIFY TIME:    %9.3f ms  | HONEST_VERIFY=%s | TAMPER_6/6=%s (leaf=%d sib=%d sc=%d ood=%d fin=%d pow=%d)\n",
           m->verify_ms, m->verify_ok ? "PASS" : "FAIL", tamper_all ? "100%_REJECT" : "FAIL",
           m->tamper_leaf_rejected, m->tamper_sib_rejected, m->tamper_sc_rejected,
           m->tamper_ood_rejected, m->tamper_fin_rejected, m->tamper_pow_rejected);
    printf("  PROOF SIZE:     actual_wire=%6zu B (%6.2f KiB) | payload_no_pow=%6zu B (%6.2f KiB) | Table12_WC=%6zu B (%6.2f KiB)\n",
           m->proof_bytes_actual, (double)m->proof_bytes_actual / 1024.0,
           m->proof_bytes_payload_only, (double)m->proof_bytes_payload_only / 1024.0,
           m->proof_bytes_table12_wc, (double)m->proof_bytes_table12_wc / 1024.0);
    printf("  BREAKDOWN:      leaf=%zu B (%.2f KiB) | mrkl_act=%zu B (%zu h) vs wc=%zu B (%zu h) | sc+ood+root=%zu B | fin=%zu B | pow=%zu B\n",
           m->leaf_bytes_total, (double)m->leaf_bytes_total / 1024.0,
           m->merkle_bytes_actual, m->actual_merkle_hashes,
           m->merkle_bytes_wc, m->wc_merkle_hashes,
           m->sc_ood_root_bytes, m->fin_poly_bytes, m->pow_nonce_bytes);
    if (rss_mib > 0.0) {
        printf("  PEAK_RSS:       %9.2f MiB\n", rss_mib);
    }
    fflush(stdout);
}

static int cmp_metrics_time(const void *a, const void *b) {
    double x = ((const whir_metrics_t *)a)->total_prove_ms;
    double y = ((const whir_metrics_t *)b)->total_prove_ms;
    return (x > y) - (x < y);
}

static int run_binary_case(const whir_bin_cfg_t *cfg, int threads, int runs, int print_rss) {
    size_t M0 = 1ULL << cfg->logM0;
    int eb = (cfg->kind == BIN_PROTO_BINIUS32) ? 4 : 2;
    void *wit = aligned_alloc(64, M0 * (size_t)eb);
    uint64_t seed = 0xCAFEBABE12340000ULL ^ ((uint64_t)cfg->kind << 8) ^ (uint64_t)cfg->logN0;
    if (eb == 2) {
        uint16_t *w = (uint16_t *)wit;
        for (size_t i = 0; i < M0; i++) w[i] = (uint16_t)splitmix64(&seed);
    } else {
        uint32_t *w = (uint32_t *)wit;
        for (size_t i = 0; i < M0; i++) w[i] = (uint32_t)splitmix64(&seed);
    }

    whir_bin_stmt_t stmt;
    whir_bin_make_stmt(cfg, wit, 20261225ULL, threads, &stmt);

    if (runs < 1) runs = 1;
    if (runs > 15) runs = 15;
    whir_metrics_t hist[15];
    int all_ok = 1;

    for (int r = 0; r < runs; r++) {
        whir_proof_t proof;
        whir_metrics_t m;
        whir_bin_prove(cfg, wit, &stmt, threads, &proof, &m);
        double vms = 0.0;
        m.verify_ok = whir_bin_verify(cfg, &stmt, proof.data, proof.len, &vms);
        m.verify_ms = vms;
        if (r == 0) whir_bin_run_tamper_suite(cfg, &stmt, &proof, &m);
        else {
            m.tamper_leaf_rejected = hist[0].tamper_leaf_rejected;
            m.tamper_sib_rejected  = hist[0].tamper_sib_rejected;
            m.tamper_sc_rejected   = hist[0].tamper_sc_rejected;
            m.tamper_ood_rejected  = hist[0].tamper_ood_rejected;
            m.tamper_fin_rejected  = hist[0].tamper_fin_rejected;
            m.tamper_pow_rejected  = hist[0].tamper_pow_rejected;
        }
        int tamper_ok = (m.tamper_leaf_rejected && m.tamper_sib_rejected &&
                         m.tamper_sc_rejected && m.tamper_ood_rejected &&
                         m.tamper_fin_rejected && m.tamper_pow_rejected);
        if (!m.verify_ok || !tamper_ok) all_ok = 0;
        hist[r] = m;
        whir_proof_free(&proof);
    }

    qsort(hist, (size_t)runs, sizeof(whir_metrics_t), cmp_metrics_time);
    whir_metrics_t med = hist[runs / 2];
    print_metrics_row(cfg->name, threads, &med, print_rss ? get_peak_rss_mib() : 0.0);
    free(wit);
    return all_ok;
}

static int run_kb_case(const whir_kb_cfg_t *cfg, int threads, int runs, int print_rss) {
    size_t M0 = 1ULL << cfg->logM0;
    uint32_t *wit = (uint32_t *)aligned_alloc(64, M0 * sizeof(uint32_t));
    uint64_t seed = 0xDEADBEEF00000000ULL ^ (uint64_t)cfg->logN0;
    for (size_t i = 0; i < M0; i++) wit[i] = (uint32_t)(splitmix64(&seed) % KB_P);

    whir_kb_stmt_t stmt;
    whir_kb_make_stmt(cfg, wit, 20261225ULL, threads, &stmt);

    if (runs < 1) runs = 1;
    if (runs > 15) runs = 15;
    whir_metrics_t hist[15];
    int all_ok = 1;

    for (int r = 0; r < runs; r++) {
        whir_proof_t proof;
        whir_metrics_t m;
        whir_kb_prove(cfg, wit, &stmt, threads, &proof, &m);
        double vms = 0.0;
        m.verify_ok = whir_kb_verify(cfg, &stmt, proof.data, proof.len, &vms);
        m.verify_ms = vms;
        if (r == 0) whir_kb_run_tamper_suite(cfg, &stmt, &proof, &m);
        else {
            m.tamper_leaf_rejected = hist[0].tamper_leaf_rejected;
            m.tamper_sib_rejected  = hist[0].tamper_sib_rejected;
            m.tamper_sc_rejected   = hist[0].tamper_sc_rejected;
            m.tamper_ood_rejected  = hist[0].tamper_ood_rejected;
            m.tamper_fin_rejected  = hist[0].tamper_fin_rejected;
            m.tamper_pow_rejected  = hist[0].tamper_pow_rejected;
        }
        int tamper_ok = (m.tamper_leaf_rejected && m.tamper_sib_rejected &&
                         m.tamper_sc_rejected && m.tamper_ood_rejected &&
                         m.tamper_fin_rejected && m.tamper_pow_rejected);
        if (!m.verify_ok || !tamper_ok) all_ok = 0;
        hist[r] = m;
        whir_proof_free(&proof);
    }

    qsort(hist, (size_t)runs, sizeof(whir_metrics_t), cmp_metrics_time);
    whir_metrics_t med = hist[runs / 2];
    print_metrics_row(cfg->name, threads, &med, print_rss ? get_peak_rss_mib() : 0.0);
    free(wit);
    return all_ok;
}

/* Dump deterministic exact vectors for independent Python bit-exact verification */
static void dump_crosscheck(void) {
    fft_init();
    uint64_t rng = 0x33E0000012345678ULL;
    /* 1. GF(2^16) pairs */
    for (int i = 0; i < 8; i++) {
        uint16_t a = (uint16_t)(splitmix64(&rng) | 1u);
        uint16_t b = (uint16_t)(splitmix64(&rng) | 1u);
        printf("GF16 %04x %04x %04x %04x\n", a, b, gf16_mul(a, b), gf16_inv(a));
    }
    /* 2. GF(2^32) pairs */
    for (int i = 0; i < 8; i++) {
        uint32_t a = (uint32_t)(splitmix64(&rng) | 1u);
        uint32_t b = (uint32_t)(splitmix64(&rng) | 1u);
        printf("GF32 %08x %08x %08x %08x\n", a, b, gf32_mul(a, b), gf32_inv(a));
    }
    /* 3. GF(2^192) pairs + embeddings */
    for (int i = 0; i < 6; i++) {
        gf192_t a = {{splitmix64(&rng), splitmix64(&rng), splitmix64(&rng)}};
        gf192_t b = {{splitmix64(&rng), splitmix64(&rng), splitmix64(&rng)}};
        gf192_t p = gf192_mul(a, b);
        gf192_t iv = gf192_inv(a);
        printf("GF192 %016llx%016llx%016llx %016llx%016llx%016llx %016llx%016llx%016llx %016llx%016llx%016llx\n",
               (unsigned long long)a.w[2], (unsigned long long)a.w[1], (unsigned long long)a.w[0],
               (unsigned long long)b.w[2], (unsigned long long)b.w[1], (unsigned long long)b.w[0],
               (unsigned long long)p.w[2], (unsigned long long)p.w[1], (unsigned long long)p.w[0],
               (unsigned long long)iv.w[2], (unsigned long long)iv.w[1], (unsigned long long)iv.w[0]);
    }
    /* 4. KoalaBear F_p and F_{p^6} */
    for (int i = 0; i < 4; i++) {
        kb6_t a, b;
        for (int l = 0; l < 6; l++) {
            a.c[l] = (uint32_t)(splitmix64(&rng) % KB_P);
            b.c[l] = (uint32_t)(splitmix64(&rng) % KB_P);
        }
        kb6_t p = kb6_mul(a, b);
        kb6_t iv = kb6_inv(a);
        printf("KB6");
        for (int l = 0; l < 6; l++) printf(" %u", a.c[l]);
        for (int l = 0; l < 6; l++) printf(" %u", b.c[l]);
        for (int l = 0; l < 6; l++) printf(" %u", p.c[l]);
        for (int l = 0; l < 6; l++) printf(" %u", iv.c[l]);
        printf("\n");
    }
    /* 5. Small C_20 2D LCH AG-FFT (dx_k = 4 -> 16 x-coeffs, 16 y-coeffs = 256 coeffs total) + fiber fold! */
    uint16_t c_small[16 * 16];
    for (int i = 0; i < 256; i++) c_small[i] = (uint16_t)splitmix64(&rng);
    uint16_t *e_small = (uint16_t *)malloc((1ULL << 20) * sizeof(uint16_t));
    ag16_fft_2d(c_small, e_small, 4, 4, 1);
    printf("AGFFT_COEFFS");
    for (int i = 0; i < 256; i++) printf(" %04x", c_small[i]);
    printf("\n");
    /* Dump 8 sample (x, y_idx, y_val, eval) points */
    uint16_t xs[8] = {0, 1, 7, 42, 257, 1337, 4096, 65535};
    for (int t = 0; t < 8; t++) {
        uint16_t x = xs[t];
        uint16_t y0 = C20_Y0[x];
        printf("AGFFT_FIBER %04x %04x", x, y0);
        for (int iy = 0; iy < 16; iy++) printf(" %04x", e_small[(size_t)x * 16 + (size_t)iy]);
        printf("\n");
    }
    /* Dump normalized flag constants for FLAG16_X (first 4) and FLAG16_Y4 */
    printf("FLAG_X");
    printf(" %04x", FLAG16_X.inv_e0);
    for (int r = 0; r < 3; r++) printf(" %04x", FLAG16_X.lambda[r]);
    printf("\nFLAG_Y4 %04x", FLAG16_Y4.inv_e0);
    for (int r = 0; r < 3; r++) printf(" %04x", FLAG16_Y4.lambda[r]);
    printf("\n");
    free(e_small);

    /* 6. BLAKE3 digests */
    uint8_t d0[32], d1[32], d2[32];
    b3_hash("", 0, d0);
    b3_hash("abc", 3, d1);
    uint8_t msg1025[1025];
    for (int i = 0; i < 1025; i++) msg1025[i] = (uint8_t)(i % 251);
    b3_hash(msg1025, 1025, d2);
    printf("B3_EMPTY "); for (int i = 0; i < 32; i++) printf("%02x", d0[i]); printf("\n");
    printf("B3_ABC ");   for (int i = 0; i < 32; i++) printf("%02x", d1[i]); printf("\n");
    printf("B3_1025 ");  for (int i = 0; i < 32; i++) printf("%02x", d2[i]); printf("\n");
}

static int run_single_by_id(const char *id, int threads, int runs) {
    whir_bin_cfg_t bc;
    whir_kb_cfg_t kc;
    if (strcmp(id, "ag20_r16") == 0)     { bc = whir_cfg_ag16_20_r16(16);     return run_binary_case(&bc, threads, runs, 1); }
    if (strcmp(id, "ag20_r16_p20") == 0) { bc = whir_cfg_ag16_20_r16(20);     return run_binary_case(&bc, threads, runs, 1); }
    if (strcmp(id, "int20_r16") == 0)    { bc = whir_cfg_interl16_20_r16(16); return run_binary_case(&bc, threads, runs, 1); }
    if (strcmp(id, "bin20_r16") == 0)    { bc = whir_cfg_binius32_20_r16(16); return run_binary_case(&bc, threads, runs, 1); }
    if (strcmp(id, "kb20_r16") == 0)     { kc = whir_cfg_kb_20_r16(16);       return run_kb_case(&kc, threads, runs, 1); }

    if (strcmp(id, "ag20_r8") == 0)      { bc = whir_cfg_ag16_20_r8(16);      return run_binary_case(&bc, threads, runs, 1); }
    if (strcmp(id, "int20_r8") == 0)     { bc = whir_cfg_interl16_20_r8(16);  return run_binary_case(&bc, threads, runs, 1); }
    if (strcmp(id, "bin20_r8") == 0)     { bc = whir_cfg_binius32_20_r8(16);  return run_binary_case(&bc, threads, runs, 1); }
    if (strcmp(id, "kb20_r8") == 0)      { kc = whir_cfg_kb_20_r8(16);        return run_kb_case(&kc, threads, runs, 1); }

    if (strcmp(id, "ag24_r8") == 0)      { bc = whir_cfg_ag16_24_r8(16);      return run_binary_case(&bc, threads, runs, 1); }
    if (strcmp(id, "ag24_r8_p0") == 0)   { bc = whir_cfg_ag16_24_r8(0);       return run_binary_case(&bc, threads, runs, 1); }
    if (strcmp(id, "int24_r8") == 0)     { bc = whir_cfg_interl16_24_r8(16);  return run_binary_case(&bc, threads, runs, 1); }
    if (strcmp(id, "bin24_r8") == 0)     { bc = whir_cfg_binius32_24_r8(16);  return run_binary_case(&bc, threads, runs, 1); }
    if (strcmp(id, "kb24_r8") == 0)      { kc = whir_cfg_kb_24_r8(16);        return run_kb_case(&kc, threads, runs, 1); }

    if (strcmp(id, "ag28_r8") == 0)      { bc = whir_cfg_ag16_28_r8(16);      return run_binary_case(&bc, threads, runs, 1); }
    if (strcmp(id, "bin28_r8") == 0)     { bc = whir_cfg_binius32_28_r8(16);  return run_binary_case(&bc, threads, runs, 1); }

    fprintf(stderr, "Unknown benchmark id: %s\n", id);
    return 0;
}

int main(int argc, char **argv) {
    if (argc >= 2 && strcmp(argv[1], "--crosscheck") == 0) {
        dump_crosscheck();
        return 0;
    }
    if (argc >= 2 && strcmp(argv[1], "--telemetry") == 0) {
        print_hw_telemetry();
        return 0;
    }
    if (argc >= 2 && strcmp(argv[1], "--self-test") == 0) {
        int b3 = b3_self_test();
        int fd = fields_self_test();
        int ft = fft_self_test();
        printf("CORE SELF-TESTS: BLAKE3=%s FIELDS=%s FFT_NTT=%s\n",
               b3 ? "PASS" : "FAIL", fd ? "PASS" : "FAIL", ft ? "PASS" : "FAIL");
        if (!b3 || !fd || !ft) return 1;
        return 0;
    }
    if (argc >= 4 && strcmp(argv[1], "--single") == 0) {
        int threads = atoi(argv[3]);
        int runs = (argc >= 5) ? atoi(argv[4]) : 1;
        int ok = run_single_by_id(argv[2], threads, runs);
        return ok ? 0 : 1;
    }

    print_hw_telemetry();
    int b3 = b3_self_test();
    int fd = fields_self_test();
    int ft = fft_self_test();
    printf("CORE SELF-TESTS: BLAKE3=%s FIELDS=%s FFT_NTT=%s\n",
           b3 ? "PASS" : "FAIL", fd ? "PASS" : "FAIL", ft ? "PASS" : "FAIL");
    if (!b3 || !fd || !ft) return 1;

    int ncpu = 1;
    size_t sz = sizeof(ncpu);
    sysctlbyname("hw.ncpu", &ncpu, &sz, NULL, 0);

    const char *ids[] = {
        "ag20_r16", "int20_r16", "bin20_r16", "kb20_r16",
        "ag20_r8",  "int20_r8",  "bin20_r8",  "kb20_r8",
        "ag24_r8",  "int24_r8",  "bin24_r8",  "kb24_r8"
    };
    int n_ids = (int)(sizeof(ids) / sizeof(ids[0]));
    int ok = 1;
    printf("\n--- SINGLE-THREADED (1T) BENCHMARKS ---\n");
    for (int i = 0; i < n_ids; i++) ok &= run_single_by_id(ids[i], 1, 2);
    printf("\n--- MULTI-THREADED (%dT) BENCHMARKS ---\n", ncpu);
    for (int i = 0; i < n_ids; i++) ok &= run_single_by_id(ids[i], ncpu, 2);
    return ok ? 0 : 1;
}
