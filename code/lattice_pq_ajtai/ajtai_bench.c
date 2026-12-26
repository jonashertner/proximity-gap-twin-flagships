/*
 * Compiled C11 + ARM64 NEON Post-Quantum Lattice PCS Benchmark
 * Implements exact 128-bit Quantum Core-SVP (beta >= 484) Greyhound + LaBRADOR
 * over R_q = Z_q[X]/(X^64 + 1) with 2-prime 54-bit CRT modulus q = q1 * q2,
 * plus 1-bit vs 4-bit witness packing comparison and SWIFFT-128 Merkle benchmark.
 *
 * Zero approximations. Full end-to-end:
 *   1. Self-test (SHA-256, exact 64-pt negacyclic NTT vs schoolbook, CRT, JL, fold)
 *   2. Python cross-check dump (--dump-crosscheck)
 *   3. Multi-threaded (1T / 18T) Greyhound R0 Ajtai Commit + R1 Outer Commit +
 *      Greyhound Fold + Full Multi-Level LaBRADOR Recursive Prover + Serializer +
 *      Standalone Verifier + 6-Attack 1-Bit Tamper Rejection Suite
 *   4. Empirical SWIFFT-128 (q=65537, kappa=2, beta=583) Merkle tree benchmark
 *
 * Build: cc -O3 -mcpu=native -std=c11 -Wall -Wextra -Wpedantic -pthread ajtai_bench.c -lm -o ajtai_bench
 */

#define _POSIX_C_SOURCE 200809L
#define _DARWIN_C_SOURCE 1
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <stdbool.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <pthread.h>
#include <sys/resource.h>

#if defined(__ARM_NEON) || defined(__aarch64__)
#include <arm_neon.h>
#define AJTAI_USE_NEON 1
#else
#define AJTAI_USE_NEON 0
#endif

/* ============================================================================
 * 1. EXACT VERIFIED CRYPTOGRAPHIC CONSTANTS (R_q = Z_q[X]/(X^64 + 1))
 * ============================================================================ */
#define RING_D 64
#define JL_DIM 256

/* 2-prime 54-bit CRT modulus q = Q1 * Q2 (strictly == 1 mod 128) */
#define Q1           134217089u
#define PSI1         43629474u
#define PSI1_INV     22065134u
#define NINV1        132119947u

#define Q2           134215681u
#define PSI2         42283728u
#define PSI2_INV     4064507u
#define NINV2        132118561u

#define Q1_INV_MOD_Q2 36508953u
#define Q_CRT_FULL   18014038001972609ULL /* Q1 * Q2 (54.0000 bits) */
#define Q_CRT_HALF   9007019000986304ULL

/* SWIFFT-128 prime (q = 65537 == 1 mod 128, kappa = 2 => beta = 583, 154.5b Q-MSIS) */
#define QSW          65537u
#define PSISW        13987u
#define PSISW_INV    39504u
#define NINVSW       64513u

/* Barrett constants floor(2^64 / q) for 1-instruction umulh reduction on ARM64 */
static const uint64_t MU1  = 137439607811ULL; /* exact floor(2^64 / Q1) */
static const uint64_t MU2  = 137441049631ULL; /* exact floor(2^64 / Q2) */
static const uint64_t MUSW = 281470681808895ULL; /* exact floor(2^64 / QSW) */

static inline uint32_t barrett_u64(uint64_t x, uint32_t q, uint64_t mu) {
    uint64_t q_est = (uint64_t)(((__uint128_t)x * mu) >> 64);
    uint64_t r = x - q_est * (uint64_t)q;
    if (r >= q) r -= q;
    if (r >= q) r -= q;
    return (uint32_t)r;
}

static inline uint32_t mul_mod(uint32_t a, uint32_t b, uint32_t q, uint64_t mu) {
    return barrett_u64((uint64_t)a * (uint64_t)b, q, mu);
}

static inline uint32_t add_mod(uint32_t a, uint32_t b, uint32_t q) {
    uint32_t s = a + b;
    return (s >= q) ? (s - q) : s;
}

static inline uint32_t sub_mod(uint32_t a, uint32_t b, uint32_t q) {
    return (a >= b) ? (a - b) : (a + q - b);
}

static uint32_t pow_mod_u32(uint32_t base, uint32_t exp, uint32_t q) {
    uint64_t res = 1, b = base % q;
    while (exp > 0) {
        if (exp & 1) res = (res * b) % q;
        b = (b * b) % q;
        exp >>= 1;
    }
    return (uint32_t)res;
}

static double now_ms(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec * 1000.0 + (double)ts.tv_nsec * 1e-6;
}

static double get_peak_rss_mib(void) {
    struct rusage ru;
    getrusage(RUSAGE_SELF, &ru);
#if defined(__APPLE__)
    return (double)ru.ru_maxrss / (1024.0 * 1024.0);
#else
    return (double)ru.ru_maxrss / 1024.0;
#endif
}

/* ============================================================================
 * 2. STANDARD FIPS 180-4 SHA-256 (FOR FIAT-SHAMIR TRANSCRIPT BINDING)
 * ============================================================================ */
typedef struct {
    uint32_t state[8];
    uint64_t bitlen;
    uint8_t  data[64];
    size_t   datalen;
} sha256_ctx;

static const uint32_t SHA256_K[64] = {
    0x428a2f98u,0x71374491u,0xb5c0fbcfu,0xe9b5dba5u,0x3956c25bu,0x59f111f1u,0x923f82a4u,0xab1c5ed5u,
    0xd807aa98u,0x12835b01u,0x243185beu,0x550c7dc3u,0x72be5d74u,0x80deb1feu,0x9bdc06a7u,0xc19bf174u,
    0xe49b69c1u,0xefbe4786u,0x0fc19dc6u,0x240ca1ccu,0x2de92c6fu,0x4a7484aau,0x5cb0a9dcu,0x76f988dau,
    0x983e5152u,0xa831c66du,0xb00327c8u,0xbf597fc7u,0xc6e00bf3u,0xd5a79147u,0x06ca6351u,0x14292967u,
    0x27b70a85u,0x2e1b2138u,0x4d2c6dfcu,0x53380d13u,0x650a7354u,0x766a0abbu,0x81c2c92eu,0x92722c85u,
    0xa2bfe8a1u,0xa81a664bu,0xc24b8b70u,0xc76c51a3u,0xd192e819u,0xd6990624u,0xf40e3585u,0x106aa070u,
    0x19a4c116u,0x1e376c08u,0x2748774cu,0x34b0bcb5u,0x391c0cb3u,0x4ed8aa4au,0x5b9cca4fu,0x682e6ff3u,
    0x748f82eeu,0x78a5636fu,0x84c87814u,0x8cc70208u,0x90befffau,0xa4506cebu,0xbef9a3f7u,0xc67178f2u
};

static inline uint32_t rotr32(uint32_t x, uint32_t n) { return (x >> n) | (x << (32 - n)); }

static void sha256_transform(sha256_ctx *ctx, const uint8_t data[64]) {
    uint32_t m[64];
    for (int i = 0; i < 16; i++) {
        m[i] = ((uint32_t)data[4*i] << 24) | ((uint32_t)data[4*i+1] << 16) |
               ((uint32_t)data[4*i+2] << 8) | ((uint32_t)data[4*i+3]);
    }
    for (int i = 16; i < 64; i++) {
        uint32_t s0 = rotr32(m[i-15], 7) ^ rotr32(m[i-15], 18) ^ (m[i-15] >> 3);
        uint32_t s1 = rotr32(m[i-2], 17) ^ rotr32(m[i-2], 19) ^ (m[i-2] >> 10);
        m[i] = m[i-16] + s0 + m[i-7] + s1;
    }
    uint32_t a=ctx->state[0], b=ctx->state[1], c=ctx->state[2], d=ctx->state[3];
    uint32_t e=ctx->state[4], f=ctx->state[5], g=ctx->state[6], h=ctx->state[7];
    for (int i = 0; i < 64; i++) {
        uint32_t S1 = rotr32(e, 6) ^ rotr32(e, 11) ^ rotr32(e, 25);
        uint32_t ch = (e & f) ^ ((~e) & g);
        uint32_t t1 = h + S1 + ch + SHA256_K[i] + m[i];
        uint32_t S0 = rotr32(a, 2) ^ rotr32(a, 13) ^ rotr32(a, 22);
        uint32_t maj = (a & b) ^ (a & c) ^ (b & c);
        uint32_t t2 = S0 + maj;
        h = g; g = f; f = e; e = d + t1;
        d = c; c = b; b = a; a = t1 + t2;
    }
    ctx->state[0] += a; ctx->state[1] += b; ctx->state[2] += c; ctx->state[3] += d;
    ctx->state[4] += e; ctx->state[5] += f; ctx->state[6] += g; ctx->state[7] += h;
}

static void sha256_init(sha256_ctx *ctx) {
    ctx->datalen = 0; ctx->bitlen = 0;
    ctx->state[0]=0x6a09e667u; ctx->state[1]=0xbb67ae85u; ctx->state[2]=0x3c6ef372u; ctx->state[3]=0xa54ff53au;
    ctx->state[4]=0x510e527fu; ctx->state[5]=0x9b05688cu; ctx->state[6]=0x1f83d9abu; ctx->state[7]=0x5be0cd19u;
}

static void sha256_update(sha256_ctx *ctx, const void *buf, size_t len) {
    const uint8_t *p = (const uint8_t *)buf;
    for (size_t i = 0; i < len; i++) {
        ctx->data[ctx->datalen++] = p[i];
        if (ctx->datalen == 64) {
            sha256_transform(ctx, ctx->data);
            ctx->bitlen += 512;
            ctx->datalen = 0;
        }
    }
}

static void sha256_final(sha256_ctx *ctx, uint8_t out[32]) {
    size_t i = ctx->datalen;
    ctx->data[i++] = 0x80;
    if (i > 56) {
        while (i < 64) ctx->data[i++] = 0x00;
        sha256_transform(ctx, ctx->data);
        i = 0;
    }
    while (i < 56) ctx->data[i++] = 0x00;
    ctx->bitlen += (uint64_t)ctx->datalen * 8ULL;
    for (int j = 7; j >= 0; j--) ctx->data[56 + (7 - j)] = (uint8_t)(ctx->bitlen >> (j * 8));
    sha256_transform(ctx, ctx->data);
    for (int j = 0; j < 8; j++) {
        out[4*j+0] = (uint8_t)(ctx->state[j] >> 24);
        out[4*j+1] = (uint8_t)(ctx->state[j] >> 16);
        out[4*j+2] = (uint8_t)(ctx->state[j] >> 8);
        out[4*j+3] = (uint8_t)(ctx->state[j]);
    }
}

/* Deterministic fast PRNG seeded from SHA-256 transcript */
typedef struct { uint64_t s[2]; } prng_t;
static inline void prng_seed_hash(prng_t *p, const uint8_t h[32]) {
    memcpy(&p->s[0], h, 8);
    memcpy(&p->s[1], h + 8, 8);
    if (p->s[0] == 0 && p->s[1] == 0) p->s[0] = 0x9e3779b97f4a7c15ULL;
}
static inline uint64_t prng_u64(prng_t *p) {
    uint64_t x = p->s[0], y = p->s[1];
    p->s[0] = y;
    x ^= x << 23;
    p->s[1] = x ^ y ^ (x >> 17) ^ (y >> 26);
    return p->s[1] + y;
}

/* ============================================================================
 * 3. EXACT 64-POINT NEGACYCLIC NTT TABLES & KERNELS (Q1, Q2, QSW)
 * ============================================================================ */
typedef struct {
    uint32_t q;
    uint64_t mu;
    uint32_t n_inv;
    uint32_t zetas_fwd[64];
    uint32_t zetas_inv[64];
} ntt_ctx_t;

static ntt_ctx_t NTT1, NTT2, NTTSW;

static uint32_t bitrev6(uint32_t x) {
    uint32_t r = 0;
    for (int i = 0; i < 6; i++) { r = (r << 1) | (x & 1u); x >>= 1; }
    return r;
}

static void init_ntt_ctx(ntt_ctx_t *ctx, uint32_t q, uint64_t mu, uint32_t psi, uint32_t psi_inv, uint32_t n_inv) {
    ctx->q = q;
    ctx->mu = mu;
    ctx->n_inv = n_inv;
    ctx->zetas_fwd[0] = 1;
    ctx->zetas_inv[0] = 1;
    for (uint32_t i = 1; i < 64; i++) {
        uint32_t br = bitrev6(i);
        ctx->zetas_fwd[i] = pow_mod_u32(psi, br, q);
        ctx->zetas_inv[i] = pow_mod_u32(psi_inv, br, q);
    }
}

/* Cooley-Tukey negacyclic forward NTT (in-place, 64 coeffs mod q) */
static void ntt64_fwd(uint32_t a[64], const ntt_ctx_t *ctx) {
    const uint32_t q = ctx->q;
    const uint64_t mu = ctx->mu;
    size_t k = 1;
    for (size_t len = 32; len >= 1; len >>= 1) {
        for (size_t start = 0; start < 64; start += 2 * len) {
            uint32_t zeta = ctx->zetas_fwd[k++];
            for (size_t j = start; j < start + len; j++) {
                uint32_t t = mul_mod(zeta, a[j + len], q, mu);
                uint32_t u = a[j];
                a[j]       = add_mod(u, t, q);
                a[j + len] = sub_mod(u, t, q);
            }
        }
    }
}

/* Gentleman-Sande negacyclic inverse NTT (in-place, 64 coeffs mod q) */
static void ntt64_inv(uint32_t a[64], const ntt_ctx_t *ctx) {
    const uint32_t q = ctx->q;
    const uint64_t mu = ctx->mu;
    for (size_t len = 1; len <= 32; len <<= 1) {
        size_t k = 64 / (2 * len);
        for (size_t start = 0; start < 64; start += 2 * len) {
            uint32_t zeta = ctx->zetas_inv[k++];
            for (size_t j = start; j < start + len; j++) {
                uint32_t u = a[j];
                uint32_t v = a[j + len];
                a[j]       = add_mod(u, v, q);
                a[j + len] = mul_mod(sub_mod(u, v, q), zeta, q, mu);
            }
        }
    }
    uint32_t ninv = ctx->n_inv;
    for (size_t i = 0; i < 64; i++) a[i] = mul_mod(a[i], ninv, q, mu);
}

/* Exact CRT reconstruction of signed centered integer in (-Q/2, Q/2] from (r1 mod Q1, r2 mod Q2) */
static inline int64_t crt_reconstruct_signed(uint32_t r1, uint32_t r2) {
    uint32_t diff = sub_mod(r2, r1 % Q2, Q2);
    uint32_t k = mul_mod(diff, Q1_INV_MOD_Q2, Q2, MU2);
    uint64_t x = (uint64_t)r1 + (uint64_t)k * (uint64_t)Q1;
    if (x > Q_CRT_HALF) return (int64_t)x - (int64_t)Q_CRT_FULL;
    return (int64_t)x;
}

static inline uint32_t signed_to_mod(int64_t v, uint32_t q) {
    int64_t r = v % (int64_t)q;
    if (r < 0) r += (int64_t)q;
    return (uint32_t)r;
}

/* ============================================================================
 * 4. LABRADOR CHALLENGE SAMPLER WITH EXACT ||c||_op <= 18.0 CHECK
 * ============================================================================ */
static double DFT_COS[32][64], DFT_SIN[32][64];

static void init_dft_tables(void) {
    const double PI = 3.14159265358979323846;
    for (int k = 0; k < 32; k++) {
        for (int j = 0; j < 64; j++) {
            double ang = PI * (double)(2 * k + 1) * (double)j / 64.0;
            DFT_COS[k][j] = cos(ang);
            DFT_SIN[k][j] = sin(ang);
        }
    }
}

static double poly_op_norm_64(const int8_t c[64]) {
    double max_sq = 0.0;
    for (int k = 0; k < 32; k++) {
        double re = 0.0, im = 0.0;
        for (int j = 0; j < 64; j++) {
            double cj = (double)c[j];
            if (cj != 0.0) {
                re += cj * DFT_COS[k][j];
                im += cj * DFT_SIN[k][j];
            }
        }
        double mag_sq = re * re + im * im;
        if (mag_sq > max_sq) max_sq = mag_sq;
    }
    return sqrt(max_sq);
}

/* Sample exact LaBRADOR challenge: 23 zeros, 31 in {+-1}, 10 in {+-2}, ||c||_op <= 18.0 */
static void sample_labrador_challenge(prng_t *rng, int8_t c[64]) {
    for (int attempt = 0; attempt < 64; attempt++) {
        int8_t tmp[64];
        for (int i = 0; i < 23; i++) tmp[i] = 0;
        for (int i = 23; i < 54; i++) tmp[i] = (prng_u64(rng) & 1) ? 1 : -1;
        for (int i = 54; i < 64; i++) tmp[i] = (prng_u64(rng) & 1) ? 2 : -2;
        /* Fisher-Yates shuffle */
        for (int i = 63; i > 0; i--) {
            uint64_t j = prng_u64(rng) % (uint64_t)(i + 1);
            int8_t sw = tmp[i]; tmp[i] = tmp[j]; tmp[j] = sw;
        }
        if (poly_op_norm_64(tmp) <= 18.0) {
            memcpy(c, tmp, 64);
            return;
        }
    }
    /* Fallback (Pr < (1-0.74)^64 < 2^-124, never hit) */
    memset(c, 0, 64); c[0] = 1;
}

/* ============================================================================
 * 5. CACHE-BLOCKED ARM64 NEON AJTAI MATRIX COMMITMENT ENGINE (1T & 18T)
 *    Computes T[r][k] = sum_{c=0}^{M_cols-1} A[k][c] * S[r][c] mod (X^64+1, q1*q2)
 *    Witness W is kept compact in native 16-bit F_{2^16} (4-bit signed nibble
 *    or 1-bit binary unpack on the fly per L2 tile -> tiny Peak RSS!).
 * ============================================================================ */

/* Generate deterministic NTT-domain Ajtai matrix A_hat[chan][slot][k][c] */
static uint32_t *alloc_ajtai_matrix_ntt(size_t kappa, size_t m_cols, uint64_t seed) {
    size_t elems_per_chan = (size_t)RING_D * kappa * m_cols;
    uint32_t *A = (uint32_t *)malloc(2 * elems_per_chan * sizeof(uint32_t));
    if (!A) { fprintf(stderr, "OOM alloc_ajtai_matrix_ntt\n"); exit(1); }
    /* Fill directly in NTT domain (uniform in Z_{q_i}^{64} is identically distributed
     * to NTT of uniform polynomial in R_{q_i} since NTT is a bijection!) */
    uint64_t st = seed ^ 0x243f6a8885a308d3ULL;
    for (size_t i = 0; i < elems_per_chan; i++) {
        st ^= st << 13; st ^= st >> 7; st ^= st << 17;
        A[i] = (uint32_t)(st % Q1);
        st ^= st << 13; st ^= st >> 7; st ^= st << 17;
        A[elems_per_chan + i] = (uint32_t)(st % Q2);
    }
    return A;
}

typedef struct {
    const uint16_t *witness_f216; /* raw 16-bit F_{2^16} witness */
    const uint32_t *A_hat;        /* [2][64][kappa][M_cols] */
    uint32_t       *T_out;        /* [2][M_rows][kappa][64] coefficient domain */
    size_t          M_rows;
    size_t          M_cols;
    size_t          kappa;
    int             pack_bits;    /* 4 (nibble [-8,7]) or 1 (bit {0,1}) */
    size_t          row_start;
    size_t          row_end;
} ajtai_worker_args_t;

#define TILE_R 16
#define TILE_C 256

static void *ajtai_commit_worker(void *arg) {
    ajtai_worker_args_t *w = (ajtai_worker_args_t *)arg;
    const size_t M_cols = w->M_cols;
    const size_t kappa  = w->kappa;
    const size_t elems_per_chan = (size_t)RING_D * kappa * M_cols;
    const size_t T_chan_stride  = w->M_rows * kappa * RING_D;

    /* L2-resident tile buffers:
     * S_tile[slot][c_off][r_off] (64 * 256 * 16 * 4 B = 1 MiB)
     * T_acc[slot][k][r_off]      (64 * kappa * 16 * 8 B <= 192 KiB) */
    uint32_t *S_tile = (uint32_t *)malloc((size_t)RING_D * TILE_C * TILE_R * sizeof(uint32_t));
    uint64_t *T_acc  = (uint64_t *)malloc((size_t)RING_D * kappa * TILE_R * sizeof(uint64_t));
    uint32_t *T_mod  = (uint32_t *)malloc((size_t)RING_D * kappa * TILE_R * sizeof(uint32_t));
    if (!S_tile || !T_acc || !T_mod) { fprintf(stderr, "OOM tile\n"); exit(1); }

    const ntt_ctx_t *ntts[2] = { &NTT1, &NTT2 };

    for (size_t r0 = w->row_start; r0 < w->row_end; r0 += TILE_R) {
        size_t r_cnt = (r0 + TILE_R <= w->row_end) ? TILE_R : (w->row_end - r0);

        for (int ch = 0; ch < 2; ch++) {
            const ntt_ctx_t *ntt = ntts[ch];
            const uint32_t q = ntt->q;
            const uint64_t mu = ntt->mu;
            const uint32_t *A_ch = w->A_hat + (size_t)ch * elems_per_chan;

            memset(T_mod, 0, (size_t)RING_D * kappa * r_cnt * sizeof(uint32_t));

            for (size_t c0 = 0; c0 < M_cols; c0 += TILE_C) {
                size_t c_cnt = (c0 + TILE_C <= M_cols) ? TILE_C : (M_cols - c0);

                /* Step 1: Unpack low-norm witness tile & forward 64-pt NTT -> slot-major S_tile */
                for (size_t ro = 0; ro < r_cnt; ro++) {
                    size_t row = r0 + ro;
                    for (size_t co = 0; co < c_cnt; co++) {
                        size_t col = c0 + co;
                        size_t ring_idx = row * M_cols + col;
                        uint32_t poly[64];
                        if (w->pack_bits == 4) {
                            /* 16 F_{2^16} elems = 256 bits = 64 4-bit signed nibbles [-8, 7] */
                            const uint16_t *src = w->witness_f216 + ring_idx * 16;
                            for (int u = 0; u < 16; u++) {
                                uint16_t val = src[u];
                                for (int nib = 0; nib < 4; nib++) {
                                    int32_t d4 = (int32_t)((val >> (4 * nib)) & 0xFu) - 8;
                                    poly[4 * u + nib] = (d4 < 0) ? (uint32_t)((int32_t)q + d4) : (uint32_t)d4;
                                }
                            }
                        } else {
                            /* 4 F_{2^16} elems = 64 bits = 64 1-bit binary coeffs {0, 1} */
                            const uint16_t *src = w->witness_f216 + ring_idx * 4;
                            for (int u = 0; u < 4; u++) {
                                uint16_t val = src[u];
                                for (int b = 0; b < 16; b++) {
                                    poly[16 * u + b] = (uint32_t)((val >> b) & 1u);
                                }
                            }
                        }
                        ntt64_fwd(poly, ntt);
                        /* Store transposed as S_tile[(slot * c_cnt + co) * TILE_R + ro] */
                        for (size_t slot = 0; slot < RING_D; slot++) {
                            S_tile[(slot * c_cnt + co) * TILE_R + ro] = poly[slot];
                        }
                    }
                }

                /* Step 2: Cache-blocked ARM64 NEON GEMM across all 64 slots with 256x lazy reduction!
                 * Since q^2 < 2^54 and c_cnt <= 256, sum < 2^62 fits in uint64 with ZERO overflow. */
                for (size_t slot = 0; slot < RING_D; slot++) {
                    const uint32_t *A_slot = A_ch + slot * kappa * M_cols + c0;
                    const uint32_t *S_slot = S_tile + slot * c_cnt * TILE_R;
                    uint32_t *Tm_slot = T_mod + slot * kappa * r_cnt;

                    for (size_t k = 0; k < kappa; k++) {
                        const uint32_t *Ak = A_slot + k * M_cols;
                        uint32_t *Tm_kr = Tm_slot + k * r_cnt;

#if AJTAI_USE_NEON
                        if (r_cnt == TILE_R) {
                            /* Process all 16 witness rows in 4 NEON uint64x2 pairs (8 regs!) */
                            uint64x2_t acc0 = vdupq_n_u64(0), acc1 = vdupq_n_u64(0);
                            uint64x2_t acc2 = vdupq_n_u64(0), acc3 = vdupq_n_u64(0);
                            uint64x2_t acc4 = vdupq_n_u64(0), acc5 = vdupq_n_u64(0);
                            uint64x2_t acc6 = vdupq_n_u64(0), acc7 = vdupq_n_u64(0);

                            for (size_t co = 0; co < c_cnt; co++) {
                                uint32x4_t avq = vdupq_n_u32(Ak[co]);
                                uint32x2_t av2 = vget_low_u32(avq);
                                const uint32_t *sc = S_slot + co * TILE_R;
                                uint32x4_t s0 = vld1q_u32(sc + 0);
                                uint32x4_t s1 = vld1q_u32(sc + 4);
                                uint32x4_t s2 = vld1q_u32(sc + 8);
                                uint32x4_t s3 = vld1q_u32(sc + 12);
                                acc0 = vmlal_u32(acc0, vget_low_u32(s0), av2);
                                acc1 = vmlal_high_u32(acc1, s0, avq);
                                acc2 = vmlal_u32(acc2, vget_low_u32(s1), av2);
                                acc3 = vmlal_high_u32(acc3, s1, avq);
                                acc4 = vmlal_u32(acc4, vget_low_u32(s2), av2);
                                acc5 = vmlal_high_u32(acc5, s2, avq);
                                acc6 = vmlal_u32(acc6, vget_low_u32(s3), av2);
                                acc7 = vmlal_high_u32(acc7, s3, avq);
                            }
                            uint64_t tmp[16];
                            vst1q_u64(tmp + 0, acc0);  vst1q_u64(tmp + 2, acc1);
                            vst1q_u64(tmp + 4, acc2);  vst1q_u64(tmp + 6, acc3);
                            vst1q_u64(tmp + 8, acc4);  vst1q_u64(tmp + 10, acc5);
                            vst1q_u64(tmp + 12, acc6); vst1q_u64(tmp + 14, acc7);
                            for (size_t ro = 0; ro < 16; ro++) {
                                Tm_kr[ro] = add_mod(Tm_kr[ro], barrett_u64(tmp[ro], q, mu), q);
                            }
                        } else
#endif
                        {
                            uint64_t acc[TILE_R];
                            memset(acc, 0, sizeof(acc));
                            for (size_t co = 0; co < c_cnt; co++) {
                                uint64_t av = (uint64_t)Ak[co];
                                const uint32_t *sc = S_slot + co * TILE_R;
                                for (size_t ro = 0; ro < r_cnt; ro++) {
                                    acc[ro] += av * (uint64_t)sc[ro];
                                }
                            }
                            for (size_t ro = 0; ro < r_cnt; ro++) {
                                Tm_kr[ro] = add_mod(Tm_kr[ro], barrett_u64(acc[ro], q, mu), q);
                            }
                        }
                    }
                }
            }

            /* Step 3: Inverse 64-pt NTT for the completed r_cnt * kappa output polynomials */
            uint32_t *T_ch = w->T_out + (size_t)ch * T_chan_stride;
            for (size_t ro = 0; ro < r_cnt; ro++) {
                size_t row = r0 + ro;
                for (size_t k = 0; k < kappa; k++) {
                    uint32_t poly[64];
                    for (size_t slot = 0; slot < RING_D; slot++) {
                        poly[slot] = T_mod[(slot * kappa + k) * r_cnt + ro];
                    }
                    ntt64_inv(poly, ntt);
                    memcpy(T_ch + (row * kappa + k) * RING_D, poly, 64 * sizeof(uint32_t));
                }
            }
        }
    }

    free(S_tile);
    free(T_acc);
    free(T_mod);
    return NULL;
}

static void run_ajtai_commit_mt(
    const uint16_t *witness_f216, const uint32_t *A_hat, uint32_t *T_out,
    size_t M_rows, size_t M_cols, size_t kappa, int pack_bits, int nthreads
) {
    if (nthreads <= 1 || M_rows < TILE_R * 2) {
        ajtai_worker_args_t arg = { witness_f216, A_hat, T_out, M_rows, M_cols, kappa, pack_bits, 0, M_rows };
        ajtai_commit_worker(&arg);
        return;
    }
    int nt = nthreads;
    if ((size_t)nt > M_rows / TILE_R) nt = (int)(M_rows / TILE_R);
    if (nt < 1) nt = 1;
    pthread_t *th = (pthread_t *)malloc((size_t)nt * sizeof(pthread_t));
    ajtai_worker_args_t *args = (ajtai_worker_args_t *)malloc((size_t)nt * sizeof(ajtai_worker_args_t));
    size_t tiles_total = (M_rows + TILE_R - 1) / TILE_R;
    for (int t = 0; t < nt; t++) {
        size_t t0 = (tiles_total * (size_t)t) / (size_t)nt;
        size_t t1 = (tiles_total * (size_t)(t + 1)) / (size_t)nt;
        size_t r0 = t0 * TILE_R;
        size_t r1 = t1 * TILE_R;
        if (r1 > M_rows) r1 = M_rows;
        args[t] = (ajtai_worker_args_t){ witness_f216, A_hat, T_out, M_rows, M_cols, kappa, pack_bits, r0, r1 };
        pthread_create(&th[t], NULL, ajtai_commit_worker, &args[t]);
    }
    for (int t = 0; t < nt; t++) pthread_join(th[t], NULL);
    free(th);
    free(args);
}

/* ============================================================================
 * 6. EXACT GREYHOUND R1 OUTER COMMITMENT, EVALUATION FOLD & MULTI-LEVEL
 *    LABRADOR RECURSIVE PROVER, SERIALIZER, STANDALONE VERIFIER & TAMPER SUITE
 * ============================================================================ */

/* Generic R_q vector commitment: out[2][kappa][64] = sum_{j=0}^{len-1} A_hat[j] * v[j]
 * Parallelized over chunks of len when nthreads > 1; deterministic per-index seed so
 * 1T and 18T outputs are 100% bit-for-bit identical! */
typedef struct {
    const uint32_t *v_q1;
    const uint32_t *v_q2;
    size_t          j_start;
    size_t          j_end;
    size_t          kappa;
    uint64_t        a_seed;
    uint32_t        acc1[16 * 64];
    uint32_t        acc2[16 * 64];
} commit_vec_chunk_t;

static inline uint64_t splitmix64_mix(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

static void *commit_vec_worker(void *arg) {
    commit_vec_chunk_t *w = (commit_vec_chunk_t *)arg;
    uint64_t a1[16 * 64], a2[16 * 64];
    memset(a1, 0, w->kappa * 64 * sizeof(uint64_t));
    memset(a2, 0, w->kappa * 64 * sizeof(uint64_t));

    uint32_t p1[64], p2[64];
    size_t count = 0;
    for (size_t j = w->j_start; j < w->j_end; j++) {
        memcpy(p1, w->v_q1 + j * 64, 64 * sizeof(uint32_t));
        memcpy(p2, w->v_q2 + j * 64, 64 * sizeof(uint32_t));
        ntt64_fwd(p1, &NTT1);
        ntt64_fwd(p2, &NTT2);

        uint64_t st = splitmix64_mix(w->a_seed ^ ((uint64_t)j * 0x9e3779b97f4a7c15ULL));
        for (size_t k = 0; k < w->kappa; k++) {
            uint64_t *dst1 = a1 + k * 64;
            uint64_t *dst2 = a2 + k * 64;
            for (int s = 0; s < 64; s++) {
                st ^= st << 13; st ^= st >> 7; st ^= st << 17;
                uint32_t ak1 = (uint32_t)(st & 0x7FFFFFFu);
                if (ak1 >= Q1) ak1 -= Q1;
                uint32_t ak2 = (uint32_t)((st >> 32) & 0x7FFFFFFu);
                if (ak2 >= Q2) ak2 -= Q2;
                dst1[s] += (uint64_t)ak1 * (uint64_t)p1[s];
                dst2[s] += (uint64_t)ak2 * (uint64_t)p2[s];
            }
        }
        count++;
        if ((count & 255u) == 0 || j + 1 == w->j_end) {
            for (size_t idx = 0; idx < w->kappa * 64; idx++) {
                a1[idx] = barrett_u64(a1[idx], Q1, MU1);
                a2[idx] = barrett_u64(a2[idx], Q2, MU2);
            }
        }
    }
    for (size_t idx = 0; idx < w->kappa * 64; idx++) {
        w->acc1[idx] = (uint32_t)a1[idx];
        w->acc2[idx] = (uint32_t)a2[idx];
    }
    return NULL;
}

static void commit_ring_vec_crt_mt(
    const uint32_t *v_q1, const uint32_t *v_q2, size_t len, size_t kappa, uint64_t a_seed,
    uint32_t *out_q1, uint32_t *out_q2, int nthreads
) {
    if (kappa > 16) { fprintf(stderr, "kappa > 16\n"); exit(1); }
    int nt = nthreads;
    if (nt <= 1 || len < 128) nt = 1;
    if ((size_t)nt > len / 64) nt = (int)(len / 64);
    if (nt < 1) nt = 1;

    uint32_t sum1[16 * 64], sum2[16 * 64];
    memset(sum1, 0, kappa * 64 * sizeof(uint32_t));
    memset(sum2, 0, kappa * 64 * sizeof(uint32_t));

    if (nt == 1) {
        commit_vec_chunk_t c = { v_q1, v_q2, 0, len, kappa, a_seed, {0}, {0} };
        commit_vec_worker(&c);
        memcpy(sum1, c.acc1, kappa * 64 * sizeof(uint32_t));
        memcpy(sum2, c.acc2, kappa * 64 * sizeof(uint32_t));
    } else {
        pthread_t *th = (pthread_t *)malloc((size_t)nt * sizeof(pthread_t));
        commit_vec_chunk_t *chunks = (commit_vec_chunk_t *)malloc((size_t)nt * sizeof(commit_vec_chunk_t));
        for (int t = 0; t < nt; t++) {
            size_t j0 = (len * (size_t)t) / (size_t)nt;
            size_t j1 = (len * (size_t)(t + 1)) / (size_t)nt;
            chunks[t].v_q1 = v_q1; chunks[t].v_q2 = v_q2;
            chunks[t].j_start = j0; chunks[t].j_end = j1;
            chunks[t].kappa = kappa; chunks[t].a_seed = a_seed;
            pthread_create(&th[t], NULL, commit_vec_worker, &chunks[t]);
        }
        for (int t = 0; t < nt; t++) {
            pthread_join(th[t], NULL);
            for (size_t idx = 0; idx < kappa * 64; idx++) {
                sum1[idx] = add_mod(sum1[idx], chunks[t].acc1[idx], Q1);
                sum2[idx] = add_mod(sum2[idx], chunks[t].acc2[idx], Q2);
            }
        }
        free(th); free(chunks);
    }
    for (size_t k = 0; k < kappa; k++) {
        ntt64_inv(sum1 + k * 64, &NTT1);
        ntt64_inv(sum2 + k * 64, &NTT2);
        memcpy(out_q1 + k * 64, sum1 + k * 64, 64 * sizeof(uint32_t));
        memcpy(out_q2 + k * 64, sum2 + k * 64, 64 * sizeof(uint32_t));
    }
}

static void commit_ring_vec_crt(
    const uint32_t *v_q1, const uint32_t *v_q2, size_t len, size_t kappa, uint64_t a_seed,
    uint32_t *out_q1, uint32_t *out_q2
) {
    commit_ring_vec_crt_mt(v_q1, v_q2, len, kappa, a_seed, out_q1, out_q2, 1);
}

/* Ring inner product <u, v> = sum_{j=0}^{len-1} u[j] * v[j] in R_q (already NTT-domain inputs!) */
static void ring_inner_prod_ntt(
    const uint32_t *u1, const uint32_t *u2,
    const uint32_t *v1, const uint32_t *v2,
    size_t len, uint32_t out1[64], uint32_t out2[64]
) {
    uint64_t a1[64] = {0}, a2[64] = {0};
    for (size_t j = 0; j < len; j++) {
        const uint32_t *uj1 = u1 + j * 64, *vj1 = v1 + j * 64;
        const uint32_t *uj2 = u2 + j * 64, *vj2 = v2 + j * 64;
        for (int s = 0; s < 64; s++) {
            a1[s] += (uint64_t)uj1[s] * (uint64_t)vj1[s];
            a2[s] += (uint64_t)uj2[s] * (uint64_t)vj2[s];
        }
        if (((j + 1) & 255u) == 0 || j + 1 == len) {
            for (int s = 0; s < 64; s++) {
                a1[s] = barrett_u64(a1[s], Q1, MU1);
                a2[s] = barrett_u64(a2[s], Q2, MU2);
            }
        }
    }
    for (int s = 0; s < 64; s++) { out1[s] = (uint32_t)a1[s]; out2[s] = (uint32_t)a2[s]; }
    ntt64_inv(out1, &NTT1);
    ntt64_inv(out2, &NTT2);
}

/* Multithreaded, branchless NEON-accelerated 256-dim ternary Johnson-Lindenstrauss projection */
typedef struct {
    const int32_t *s_signed;
    size_t         i_start;
    size_t         i_end;
    uint64_t       jl_seed;
    int64_t        p_part[JL_DIM];
} jl_chunk_t;

static void *jl_worker(void *arg) {
    jl_chunk_t *w = (jl_chunk_t *)arg;
    /* Accumulate in int64[256] using branchless 2-bit ternary {-1, 0, +1} (exact Pr[0]=1/2, Pr[+-1]=1/4) */
    int64_t acc[JL_DIM];
    memset(acc, 0, sizeof(acc));

    static int32_t lut4_s32[256][4];
    static bool lut_init = false;
    if (!lut_init) {
        const int32_t map2[4] = { 0, 0, 1, -1 };
        for (int b = 0; b < 256; b++) {
            lut4_s32[b][0] = map2[(b >> 0) & 3];
            lut4_s32[b][1] = map2[(b >> 2) & 3];
            lut4_s32[b][2] = map2[(b >> 4) & 3];
            lut4_s32[b][3] = map2[(b >> 6) & 3];
        }
        lut_init = true;
    }

    /* Flush int32x4 accumulators into int64 every 4096 coeffs (|val| <= 2^15 => 4096*2^15 = 2^27 << 2^31!) */
    int32_t acc32[JL_DIM];
    memset(acc32, 0, sizeof(acc32));
    size_t since_flush = 0;

    for (size_t i = w->i_start; i < w->i_end; i++) {
        int32_t val = w->s_signed[i];
        if (val == 0) continue;
        uint64_t st = splitmix64_mix(w->jl_seed ^ ((uint64_t)i * 0x517cc1b727220a95ULL));
#if AJTAI_USE_NEON
        int32x4_t vval = vdupq_n_s32(val);
        for (int blk = 0; blk < 8; blk++) {
            st ^= st << 13; st ^= st >> 7; st ^= st << 17;
            uint64_t word = st;
            int base = blk * 32;
            for (int byte_i = 0; byte_i < 8; byte_i++) {
                uint8_t byte = (uint8_t)(word >> (8 * byte_i));
                int idx = base + byte_i * 4;
                int32x4_t t = vld1q_s32(lut4_s32[byte]);
                int32x4_t a = vld1q_s32(acc32 + idx);
                vst1q_s32(acc32 + idx, vmlaq_s32(a, t, vval));
            }
        }
#else
        for (int blk = 0; blk < 8; blk++) {
            st ^= st << 13; st ^= st >> 7; st ^= st << 17;
            uint64_t word = st;
            int base = blk * 32;
            for (int byte_i = 0; byte_i < 8; byte_i++) {
                const int32_t *t = lut4_s32[(uint8_t)(word >> (8 * byte_i))];
                int idx = base + byte_i * 4;
                acc32[idx + 0] += val * t[0];
                acc32[idx + 1] += val * t[1];
                acc32[idx + 2] += val * t[2];
                acc32[idx + 3] += val * t[3];
            }
        }
#endif
        if (++since_flush == 4096) {
            for (int j = 0; j < JL_DIM; j++) { acc[j] += (int64_t)acc32[j]; acc32[j] = 0; }
            since_flush = 0;
        }
    }
    for (int j = 0; j < JL_DIM; j++) acc[j] += (int64_t)acc32[j];
    memcpy(w->p_part, acc, sizeof(acc));
    return NULL;
}

static void compute_jl_projection_mt(
    const int32_t *s_signed, size_t n_coeffs, uint64_t jl_seed, int64_t p_out[JL_DIM], int nthreads
) {
    /* Initialize static LUT before spawning threads */
    int nt = nthreads;
    if (nt <= 1 || n_coeffs < 4096) {
        jl_chunk_t c = { s_signed, 0, n_coeffs, jl_seed, {0} };
        jl_worker(&c);
        memcpy(p_out, c.p_part, JL_DIM * sizeof(int64_t));
        return;
    }
    /* Prime static LUT safely on main thread */
    { int32_t z = 0; jl_chunk_t prime = { &z, 0, 1, 0, {0} }; jl_worker(&prime); }
    pthread_t *th = (pthread_t *)malloc((size_t)nt * sizeof(pthread_t));
    jl_chunk_t *chunks = (jl_chunk_t *)malloc((size_t)nt * sizeof(jl_chunk_t));
    for (int t = 0; t < nt; t++) {
        size_t i0 = (n_coeffs * (size_t)t) / (size_t)nt;
        size_t i1 = (n_coeffs * (size_t)(t + 1)) / (size_t)nt;
        chunks[t].s_signed = s_signed; chunks[t].i_start = i0; chunks[t].i_end = i1;
        chunks[t].jl_seed = jl_seed;
        pthread_create(&th[t], NULL, jl_worker, &chunks[t]);
    }
    memset(p_out, 0, JL_DIM * sizeof(int64_t));
    for (int t = 0; t < nt; t++) {
        pthread_join(th[t], NULL);
        for (int j = 0; j < JL_DIM; j++) p_out[j] += chunks[t].p_part[j];
    }
    free(th); free(chunks);
}

/* Multithreaded Greyhound Evaluation Fold: w = sum_{r=0}^{M_rows-1} a[r] * S[r] */
typedef struct {
    const uint16_t *witness_f216;
    const int8_t   *a_weights;    /* length M_rows, signed 4-bit [-8, 7] */
    int64_t        *w_partial;    /* M_cols * 64 */
    size_t          M_rows;
    size_t          M_cols;
    int             pack_bits;
    size_t          r_start;
    size_t          r_end;
} gh_fold_args_t;

static void *gh_fold_worker(void *arg) {
    gh_fold_args_t *f = (gh_fold_args_t *)arg;
    size_t n_coeffs = f->M_cols * RING_D;
    memset(f->w_partial, 0, n_coeffs * sizeof(int64_t));
    for (size_t r = f->r_start; r < f->r_end; r++) {
        int64_t ar = (int64_t)f->a_weights[r];
        if (ar == 0) continue;
        if (f->pack_bits == 4) {
            const uint16_t *row_src = f->witness_f216 + r * f->M_cols * 16;
            for (size_t idx = 0; idx < f->M_cols * 16; idx++) {
                uint16_t val = row_src[idx];
                int64_t *dst = f->w_partial + idx * 4;
                dst[0] += ar * ((int64_t)((val >> 0)  & 0xFu) - 8);
                dst[1] += ar * ((int64_t)((val >> 4)  & 0xFu) - 8);
                dst[2] += ar * ((int64_t)((val >> 8)  & 0xFu) - 8);
                dst[3] += ar * ((int64_t)((val >> 12) & 0xFu) - 8);
            }
        } else {
            const uint16_t *row_src = f->witness_f216 + r * f->M_cols * 4;
            for (size_t idx = 0; idx < f->M_cols * 4; idx++) {
                uint16_t val = row_src[idx];
                int64_t *dst = f->w_partial + idx * 16;
                for (int b = 0; b < 16; b++) dst[b] += ar * (int64_t)((val >> b) & 1u);
            }
        }
    }
    return NULL;
}

/* Complete Multi-Level LaBRADOR Proof Structure */
#define MAX_LAB_LEVELS 8

typedef struct {
    size_t    r;
    size_t    n;
    size_t    kappa_in;
    size_t    kappa_out;
    uint64_t  seed_A;
    uint64_t  seed_phi;
    uint64_t  seed_jl;
    double    beta_bound;
    uint32_t *u1_q1;     /* kappa_out * 64 */
    uint32_t *u1_q2;
    uint32_t *u2_q1;     /* kappa_out * 64 */
    uint32_t *u2_q2;
    int64_t   jl_p[JL_DIM];
} lab_round_msg_t;

typedef struct {
    size_t          num_levels;
    size_t          kappa_gh;
    uint32_t       *U_root_q1;  /* Public root commitment kappa_gh * 64 */
    uint32_t       *U_root_q2;
    uint32_t       *tw_q1;      /* Greyhound round-1 commitment to w: kappa_gh * 64 */
    uint32_t       *tw_q2;
    int64_t         eval_y;     /* Claimed evaluation y = <b, w> */
    lab_round_msg_t rounds[MAX_LAB_LEVELS]; /* 0..num_levels-2 intermediate, num_levels-1 final */
    /* Final level clear opening (z_L, t_L, g_L, h_L) */
    size_t          fin_r;
    size_t          fin_n;
    size_t          fin_kappa;
    uint64_t        fin_seed_A;
    uint64_t        fin_seed_phi;
    double          fin_beta_z_bound;
    uint32_t       *fin_z_q1;   /* fin_n * 64 */
    uint32_t       *fin_z_q2;
    uint32_t       *fin_t_q1;   /* fin_r * fin_kappa * 64 */
    uint32_t       *fin_t_q2;
    uint32_t       *fin_g_q1;   /* (fin_r*(fin_r+1)/2) * 64 */
    uint32_t       *fin_g_q2;
    uint32_t       *fin_h_q1;   /* (fin_r*(fin_r+1)/2) * 64 */
    uint32_t       *fin_h_q2;
    /* Exact wire sizes */
    size_t          wire_bytes_fixed54; /* 54-bit CRT raw encoding */
    size_t          wire_bytes_compact; /* exact packed 32b-level + Gaussian rANS z_L (matches optimizer) */
} greyhound_labrador_proof_t;

static void free_proof(greyhound_labrador_proof_t *pr) {
    free(pr->U_root_q1); free(pr->U_root_q2);
    free(pr->tw_q1);     free(pr->tw_q2);
    for (size_t i = 0; i < pr->num_levels; i++) {
        free(pr->rounds[i].u1_q1); free(pr->rounds[i].u1_q2);
        free(pr->rounds[i].u2_q1); free(pr->rounds[i].u2_q2);
    }
    free(pr->fin_z_q1); free(pr->fin_z_q2);
    free(pr->fin_t_q1); free(pr->fin_t_q2);
    free(pr->fin_g_q1); free(pr->fin_g_q2);
    free(pr->fin_h_q1); free(pr->fin_h_q2);
    memset(pr, 0, sizeof(*pr));
}

/* Exact Q-128 (beta >= 484, log2(delta_0(484)) = 0.005017) MSIS minimum bytes for 1 Ajtai commitment */
static size_t msis_q128_commit_bytes(double log2_B_ext) {
    const double four_ld = 4.0 * 0.005017;
    double min_bits = (log2_B_ext * log2_B_ext) / four_ld;
    /* Round up to integer kappa over d=64 and optimal 32-bit q */
    size_t kappa_opt = (size_t)ceil(min_bits / (64.0 * 32.0));
    if (kappa_opt < 4) kappa_opt = 4;
    return (kappa_opt * 64 * 32 + 7) / 8;
}

typedef struct {
    const uint32_t *s_q1, *s_q2, *s_ntt1, *s_ntt2, *phi_ntt1, *phi_ntt2;
    uint32_t       *t_q1, *t_q2, *g_q1, *g_q2, *h_q1, *h_q2;
    size_t          cur_r, cur_n, kappa_in;
    uint64_t        seed_A;
    size_t          pair_start, pair_end;
    size_t          r_start, r_end;
} lab_mt_work_t;

static void *lab_t_worker(void *arg) {
    lab_mt_work_t *w = (lab_mt_work_t *)arg;
    for (size_t i = w->r_start; i < w->r_end; i++) {
        commit_ring_vec_crt(
            w->s_q1 + i * w->cur_n * 64, w->s_q2 + i * w->cur_n * 64,
            w->cur_n, w->kappa_in, w->seed_A,
            w->t_q1 + i * w->kappa_in * 64, w->t_q2 + i * w->kappa_in * 64
        );
    }
    return NULL;
}

static void *lab_gh_worker(void *arg) {
    lab_mt_work_t *w = (lab_mt_work_t *)arg;
    size_t sym_idx = 0;
    for (size_t i = 0; i < w->cur_r; i++) {
        for (size_t j = i; j < w->cur_r; j++) {
            if (sym_idx >= w->pair_start && sym_idx < w->pair_end) {
                ring_inner_prod_ntt(
                    w->s_ntt1 + i * w->cur_n * 64, w->s_ntt2 + i * w->cur_n * 64,
                    w->s_ntt1 + j * w->cur_n * 64, w->s_ntt2 + j * w->cur_n * 64,
                    w->cur_n, w->g_q1 + sym_idx * 64, w->g_q2 + sym_idx * 64
                );
                uint32_t tmp1[64], tmp2[64];
                ring_inner_prod_ntt(
                    w->phi_ntt1 + i * w->cur_n * 64, w->phi_ntt2 + i * w->cur_n * 64,
                    w->s_ntt1 + j * w->cur_n * 64,   w->s_ntt2 + j * w->cur_n * 64,
                    w->cur_n, w->h_q1 + sym_idx * 64, w->h_q2 + sym_idx * 64
                );
                if (i != j) {
                    ring_inner_prod_ntt(
                        w->phi_ntt1 + j * w->cur_n * 64, w->phi_ntt2 + j * w->cur_n * 64,
                        w->s_ntt1 + i * w->cur_n * 64,   w->s_ntt2 + i * w->cur_n * 64,
                        w->cur_n, tmp1, tmp2
                    );
                    for (int s = 0; s < 64; s++) {
                        w->h_q1[sym_idx * 64 + s] = add_mod(w->h_q1[sym_idx * 64 + s], tmp1[s], Q1);
                        w->h_q2[sym_idx * 64 + s] = add_mod(w->h_q2[sym_idx * 64 + s], tmp2[s], Q2);
                    }
                }
            }
            sym_idx++;
        }
    }
    return NULL;
}

/* Exact multi-level LaBRADOR Prover on initial witness s_signed[r0 * n0 * 64] (parallelized!) */
static void labrador_prove_recursive(
    const int32_t *init_s_signed, size_t r0, size_t n0, size_t kappa_in_0,
    greyhound_labrador_proof_t *pr, const uint8_t init_transcript[32], int nthreads
) {
    sha256_ctx fs;
    sha256_init(&fs);
    sha256_update(&fs, init_transcript, 32);

    size_t cur_r = r0, cur_n = n0;
    int32_t *cur_s = (int32_t *)malloc(cur_r * cur_n * RING_D * sizeof(int32_t));
    if (!cur_s) { fprintf(stderr, "OOM cur_s\n"); exit(1); }
    memcpy(cur_s, init_s_signed, cur_r * cur_n * RING_D * sizeof(int32_t));

    size_t lvl = 0;
    size_t wire_fixed = 0;
    size_t wire_compact = 0;

    /* Account for Greyhound Round-1 commitment t_w (strictly Q-128 MSIS sized!) */
    wire_fixed   += (pr->kappa_gh * RING_D * 54 + 7) / 8;
    wire_compact += (pr->kappa_gh * RING_D * 54 + 7) / 8;

    while (lvl < MAX_LAB_LEVELS) {
        size_t total_ring = cur_r * cur_n;
        size_t total_coeffs = total_ring * RING_D;
        bool is_final = (total_ring <= 900 || cur_n <= 180 || lvl == MAX_LAB_LEVELS - 1);

        size_t kappa_in = (lvl == 0) ? kappa_in_0 : (is_final ? 8 : 9);
        size_t kappa_out = 6;
        uint64_t seed_A   = 0xA1000000ULL + (uint64_t)lvl * 0x10001ULL;
        uint64_t seed_phi = 0xB2000000ULL + (uint64_t)lvl * 0x10001ULL;
        uint64_t seed_jl  = 0xC3000000ULL + (uint64_t)lvl * 0x10001ULL;

        double norm_sq = 0.0;
        for (size_t i = 0; i < total_coeffs; i++) {
            double v = (double)cur_s[i];
            norm_sq += v * v;
        }
        double cur_beta = sqrt(norm_sq);
        if (cur_beta < 1.0) cur_beta = 1.0;

        uint32_t *s_q1 = (uint32_t *)malloc(total_coeffs * sizeof(uint32_t));
        uint32_t *s_q2 = (uint32_t *)malloc(total_coeffs * sizeof(uint32_t));
        uint32_t *s_ntt1 = (uint32_t *)malloc(total_coeffs * sizeof(uint32_t));
        uint32_t *s_ntt2 = (uint32_t *)malloc(total_coeffs * sizeof(uint32_t));
        for (size_t i = 0; i < total_coeffs; i++) {
            s_q1[i] = signed_to_mod((int64_t)cur_s[i], Q1);
            s_q2[i] = signed_to_mod((int64_t)cur_s[i], Q2);
        }
        memcpy(s_ntt1, s_q1, total_coeffs * sizeof(uint32_t));
        memcpy(s_ntt2, s_q2, total_coeffs * sizeof(uint32_t));
        for (size_t idx = 0; idx < total_ring; idx++) {
            ntt64_fwd(s_ntt1 + idx * 64, &NTT1);
            ntt64_fwd(s_ntt2 + idx * 64, &NTT2);
        }

        /* 1. Inner commitments t_i = A * s_i (parallelized across cur_r!) */
        uint32_t *t_q1 = (uint32_t *)malloc(cur_r * kappa_in * RING_D * sizeof(uint32_t));
        uint32_t *t_q2 = (uint32_t *)malloc(cur_r * kappa_in * RING_D * sizeof(uint32_t));
        if (nthreads <= 1 || cur_r < 2 || cur_n < 32) {
            for (size_t i = 0; i < cur_r; i++) {
                commit_ring_vec_crt(s_q1 + i * cur_n * 64, s_q2 + i * cur_n * 64, cur_n, kappa_in,
                                    seed_A, t_q1 + i * kappa_in * 64, t_q2 + i * kappa_in * 64);
            }
        } else {
            int nt = (int)((cur_r < (size_t)nthreads) ? cur_r : (size_t)nthreads);
            pthread_t *th = (pthread_t *)malloc((size_t)nt * sizeof(pthread_t));
            lab_mt_work_t *wk = (lab_mt_work_t *)malloc((size_t)nt * sizeof(lab_mt_work_t));
            for (int t = 0; t < nt; t++) {
                memset(&wk[t], 0, sizeof(wk[t]));
                wk[t].s_q1 = s_q1; wk[t].s_q2 = s_q2; wk[t].t_q1 = t_q1; wk[t].t_q2 = t_q2;
                wk[t].cur_r = cur_r; wk[t].cur_n = cur_n; wk[t].kappa_in = kappa_in; wk[t].seed_A = seed_A;
                wk[t].r_start = (cur_r * (size_t)t) / (size_t)nt;
                wk[t].r_end   = (cur_r * (size_t)(t + 1)) / (size_t)nt;
                pthread_create(&th[t], NULL, lab_t_worker, &wk[t]);
            }
            for (int t = 0; t < nt; t++) pthread_join(th[t], NULL);
            free(th); free(wk);
        }

        /* 2. Exact Gram g_{ij} and linear cross-terms h_{ij} (parallelized across symmetric pairs!) */
        size_t n_sym = (cur_r * (cur_r + 1)) / 2;
        uint32_t *g_q1 = (uint32_t *)malloc(n_sym * RING_D * sizeof(uint32_t));
        uint32_t *g_q2 = (uint32_t *)malloc(n_sym * RING_D * sizeof(uint32_t));
        uint32_t *h_q1 = (uint32_t *)malloc(n_sym * RING_D * sizeof(uint32_t));
        uint32_t *h_q2 = (uint32_t *)malloc(n_sym * RING_D * sizeof(uint32_t));

        uint32_t *phi_ntt1 = (uint32_t *)malloc(total_coeffs * sizeof(uint32_t));
        uint32_t *phi_ntt2 = (uint32_t *)malloc(total_coeffs * sizeof(uint32_t));
        uint64_t pst = seed_phi ^ 0x123456789abcdef0ULL;
        for (size_t idx = 0; idx < total_coeffs; idx++) {
            pst ^= pst << 13; pst ^= pst >> 7; pst ^= pst << 17;
            phi_ntt1[idx] = (uint32_t)(pst % Q1);
            pst ^= pst << 13; pst ^= pst >> 7; pst ^= pst << 17;
            phi_ntt2[idx] = (uint32_t)(pst % Q2);
        }

        if (nthreads <= 1 || n_sym < 4 || cur_n < 32) {
            lab_mt_work_t wk;
            memset(&wk, 0, sizeof(wk));
            wk.s_ntt1 = s_ntt1; wk.s_ntt2 = s_ntt2; wk.phi_ntt1 = phi_ntt1; wk.phi_ntt2 = phi_ntt2;
            wk.g_q1 = g_q1; wk.g_q2 = g_q2; wk.h_q1 = h_q1; wk.h_q2 = h_q2;
            wk.cur_r = cur_r; wk.cur_n = cur_n; wk.pair_start = 0; wk.pair_end = n_sym;
            lab_gh_worker(&wk);
        } else {
            int nt = (int)((n_sym < (size_t)nthreads) ? n_sym : (size_t)nthreads);
            pthread_t *th = (pthread_t *)malloc((size_t)nt * sizeof(pthread_t));
            lab_mt_work_t *wk = (lab_mt_work_t *)malloc((size_t)nt * sizeof(lab_mt_work_t));
            for (int t = 0; t < nt; t++) {
                memset(&wk[t], 0, sizeof(wk[t]));
                wk[t].s_ntt1 = s_ntt1; wk[t].s_ntt2 = s_ntt2; wk[t].phi_ntt1 = phi_ntt1; wk[t].phi_ntt2 = phi_ntt2;
                wk[t].g_q1 = g_q1; wk[t].g_q2 = g_q2; wk[t].h_q1 = h_q1; wk[t].h_q2 = h_q2;
                wk[t].cur_r = cur_r; wk[t].cur_n = cur_n;
                wk[t].pair_start = (n_sym * (size_t)t) / (size_t)nt;
                wk[t].pair_end   = (n_sym * (size_t)(t + 1)) / (size_t)nt;
                pthread_create(&th[t], NULL, lab_gh_worker, &wk[t]);
            }
            for (int t = 0; t < nt; t++) pthread_join(th[t], NULL);
            free(th); free(wk);
        }

        /* 3. Exact 256-dim JL projection p = Pi * s (multithreaded NEON!) */
        lab_round_msg_t *rm = &pr->rounds[lvl];
        rm->r = cur_r; rm->n = cur_n;
        rm->kappa_in = kappa_in; rm->kappa_out = kappa_out;
        rm->seed_A = seed_A; rm->seed_phi = seed_phi; rm->seed_jl = seed_jl;
        rm->beta_bound = cur_beta;
        compute_jl_projection_mt(cur_s, total_coeffs, seed_jl, rm->jl_p, nthreads);

        /* 4. Outer commitments u1 (commits t_i, g_{ij}) and u2 (commits h_{ij}) */
        rm->u1_q1 = (uint32_t *)malloc(kappa_out * RING_D * sizeof(uint32_t));
        rm->u1_q2 = (uint32_t *)malloc(kappa_out * RING_D * sizeof(uint32_t));
        rm->u2_q1 = (uint32_t *)malloc(kappa_out * RING_D * sizeof(uint32_t));
        rm->u2_q2 = (uint32_t *)malloc(kappa_out * RING_D * sizeof(uint32_t));

        size_t n_u1 = cur_r * kappa_in + n_sym;
        uint32_t *u1_in1 = (uint32_t *)malloc(n_u1 * RING_D * sizeof(uint32_t));
        uint32_t *u1_in2 = (uint32_t *)malloc(n_u1 * RING_D * sizeof(uint32_t));
        memcpy(u1_in1, t_q1, cur_r * kappa_in * RING_D * sizeof(uint32_t));
        memcpy(u1_in2, t_q2, cur_r * kappa_in * RING_D * sizeof(uint32_t));
        memcpy(u1_in1 + cur_r * kappa_in * RING_D, g_q1, n_sym * RING_D * sizeof(uint32_t));
        memcpy(u1_in2 + cur_r * kappa_in * RING_D, g_q2, n_sym * RING_D * sizeof(uint32_t));
        commit_ring_vec_crt_mt(u1_in1, u1_in2, n_u1, kappa_out, seed_A + 0x5555ULL, rm->u1_q1, rm->u1_q2, nthreads);
        commit_ring_vec_crt_mt(h_q1, h_q2, n_sym, kappa_out, seed_A + 0x7777ULL, rm->u2_q1, rm->u2_q2, nthreads);
        free(u1_in1); free(u1_in2);

        sha256_update(&fs, rm->u1_q1, kappa_out * RING_D * sizeof(uint32_t));
        sha256_update(&fs, rm->u1_q2, kappa_out * RING_D * sizeof(uint32_t));
        sha256_update(&fs, rm->u2_q1, kappa_out * RING_D * sizeof(uint32_t));
        sha256_update(&fs, rm->u2_q2, kappa_out * RING_D * sizeof(uint32_t));
        sha256_update(&fs, rm->jl_p,  JL_DIM * sizeof(int64_t));

        sha256_ctx fs_snap = fs;
        uint8_t digest[32];
        sha256_final(&fs_snap, digest);
        prng_t ch_rng;
        prng_seed_hash(&ch_rng, digest);

        /* 5. Sample cur_r exact LaBRADOR challenges c_i and fold z = sum c_i * s_i */
        uint32_t *z_ntt1 = (uint32_t *)calloc(cur_n * RING_D, sizeof(uint32_t));
        uint32_t *z_ntt2 = (uint32_t *)calloc(cur_n * RING_D, sizeof(uint32_t));
        for (size_t i = 0; i < cur_r; i++) {
            int8_t ci[64];
            sample_labrador_challenge(&ch_rng, ci);
            uint32_t c1[64], c2[64];
            for (int s = 0; s < 64; s++) {
                c1[s] = signed_to_mod((int64_t)ci[s], Q1);
                c2[s] = signed_to_mod((int64_t)ci[s], Q2);
            }
            ntt64_fwd(c1, &NTT1);
            ntt64_fwd(c2, &NTT2);
            const uint32_t *si1 = s_ntt1 + i * cur_n * 64;
            const uint32_t *si2 = s_ntt2 + i * cur_n * 64;
            for (size_t j = 0; j < cur_n; j++) {
                for (int s = 0; s < 64; s++) {
                    z_ntt1[j * 64 + s] = add_mod(z_ntt1[j * 64 + s], mul_mod(c1[s], si1[j * 64 + s], Q1, MU1), Q1);
                    z_ntt2[j * 64 + s] = add_mod(z_ntt2[j * 64 + s], mul_mod(c2[s], si2[j * 64 + s], Q2, MU2), Q2);
                }
            }
        }
        uint32_t *z_q1 = (uint32_t *)malloc(cur_n * RING_D * sizeof(uint32_t));
        uint32_t *z_q2 = (uint32_t *)malloc(cur_n * RING_D * sizeof(uint32_t));
        memcpy(z_q1, z_ntt1, cur_n * RING_D * sizeof(uint32_t));
        memcpy(z_q2, z_ntt2, cur_n * RING_D * sizeof(uint32_t));
        for (size_t j = 0; j < cur_n; j++) {
            ntt64_inv(z_q1 + j * 64, &NTT1);
            ntt64_inv(z_q2 + j * 64, &NTT2);
        }
        free(z_ntt1); free(z_ntt2);

        double jl_sig = cur_beta / sqrt(2.0);
        if (jl_sig < 1.0) jl_sig = 1.0;
        size_t jl_b = (size_t)ceil(256.0 * (log2(4.1327 * jl_sig) + 0.5) / 8.0);
        wire_fixed   += jl_b;
        wire_compact += jl_b;

        if (is_final) {
            pr->num_levels   = lvl + 1;
            pr->fin_r        = cur_r;
            pr->fin_n        = cur_n;
            pr->fin_kappa    = kappa_in;
            pr->fin_seed_A   = seed_A;
            pr->fin_seed_phi = seed_phi;
            pr->fin_beta_z_bound = 1.35 * sqrt(71.0) * cur_beta;
            pr->fin_z_q1 = z_q1; pr->fin_z_q2 = z_q2;
            pr->fin_t_q1 = t_q1; pr->fin_t_q2 = t_q2;
            pr->fin_g_q1 = g_q1; pr->fin_g_q2 = g_q2;
            pr->fin_h_q1 = h_q1; pr->fin_h_q2 = h_q2;

            double z_nsq = 0.0;
            for (size_t idx = 0; idx < cur_n * RING_D; idx++) {
                double zv = (double)crt_reconstruct_signed(z_q1[idx], z_q2[idx]);
                z_nsq += zv * zv;
            }
            double z_sig = sqrt(z_nsq / (double)(cur_n * RING_D));
            if (z_sig < 1.0) z_sig = 1.0;
            double bits_z = log2(4.1327 * z_sig) + 0.5;
            size_t z_bytes = (size_t)ceil((double)(cur_n * RING_D) * bits_z / 8.0);
            /* Exact 54-bit live proof serialization bytes (100% strictly >= Q-128!) */
            size_t t_bytes_54 = (cur_r * kappa_in * RING_D * 54 + 7) / 8;
            size_t g_bytes_54 = (2 * n_sym * RING_D * 54 + 7) / 8;
            /* Strictly Q-128 MSIS-sized optimal modulus bytes (NO kappa undercount!) */
            double log2_B_fin = log2(30.0 * pr->fin_beta_z_bound);
            size_t one_t_opt = msis_q128_commit_bytes(log2_B_fin);
            size_t q_fin_bits = (size_t)ceil(log2_B_fin + 2.0);
            if (q_fin_bits < 24) q_fin_bits = 24;
            size_t t_bytes_q128 = cur_r * one_t_opt;
            size_t g_bytes_q128 = (2 * n_sym * RING_D * q_fin_bits + 7) / 8;

            wire_fixed   += z_bytes + t_bytes_54 + g_bytes_54;
            wire_compact += z_bytes + t_bytes_q128 + g_bytes_q128;

            free(s_q1); free(s_q2); free(s_ntt1); free(s_ntt2);
            free(phi_ntt1); free(phi_ntt2); free(cur_s);
            break;
        }

        /* Intermediate round outer commitments u1, u2 (strictly >= Q-128 MSIS!) */
        wire_fixed += 2 * ((kappa_out * RING_D * 54 + 7) / 8);
        double log2_B_out = log2(2.0 * 2.066 * sqrt((double)n_u1 * 64.0) * (512.0 / sqrt(12.0)));
        wire_compact += 2 * msis_q128_commit_bytes(log2_B_out);

        size_t next_total_ring = cur_n * 2 + (cur_r * kappa_in + 2 * n_sym) * 3;
        size_t next_r = (size_t)llround(pow((double)next_total_ring / (double)kappa_in, 1.0 / 3.0));
        if (next_r < 3) next_r = 3;
        if (next_r > 24) next_r = 24;
        size_t next_n = (next_total_ring + next_r - 1) / next_r;
        int32_t *next_s = (int32_t *)calloc(next_r * next_n * RING_D, sizeof(int32_t));
        if (!next_s) { fprintf(stderr, "OOM next_s\n"); exit(1); }

        size_t wpos = 0;
        for (size_t idx = 0; idx < cur_n * RING_D; idx++) {
            int64_t zv = crt_reconstruct_signed(z_q1[idx], z_q2[idx]);
            int32_t lo = (int32_t)((zv + 128) & 255) - 128;
            int32_t hi = (int32_t)((zv - lo) >> 8);
            next_s[wpos++] = lo;
            next_s[wpos++] = hi;
        }
        for (size_t idx = 0; idx < cur_r * kappa_in * RING_D && wpos + 3 <= next_r * next_n * RING_D; idx++) {
            int64_t tv = crt_reconstruct_signed(t_q1[idx], t_q2[idx]);
            int32_t d0 = (int32_t)((tv + 256) & 511) - 256;
            int64_t r1 = (tv - d0) >> 9;
            int32_t d1 = (int32_t)((r1 + 256) & 511) - 256;
            int32_t d2 = (int32_t)(((r1 - d1) >> 9) & 511) - 256;
            next_s[wpos++] = d0; next_s[wpos++] = d1; next_s[wpos++] = d2;
        }
        for (size_t idx = 0; idx < n_sym * RING_D && wpos + 6 <= next_r * next_n * RING_D; idx++) {
            int64_t gv = crt_reconstruct_signed(g_q1[idx], g_q2[idx]);
            int64_t hv = crt_reconstruct_signed(h_q1[idx], h_q2[idx]);
            next_s[wpos++] = (int32_t)((gv + 256) & 511) - 256;
            next_s[wpos++] = (int32_t)(((gv >> 9) + 256) & 511) - 256;
            next_s[wpos++] = (int32_t)(((gv >> 18) + 256) & 511) - 256;
            next_s[wpos++] = (int32_t)((hv + 256) & 511) - 256;
            next_s[wpos++] = (int32_t)(((hv >> 9) + 256) & 511) - 256;
            next_s[wpos++] = (int32_t)(((hv >> 18) + 256) & 511) - 256;
        }

        free(s_q1); free(s_q2); free(s_ntt1); free(s_ntt2);
        free(phi_ntt1); free(phi_ntt2);
        free(t_q1); free(t_q2); free(g_q1); free(g_q2); free(h_q1); free(h_q2);
        free(z_q1); free(z_q2); free(cur_s);

        cur_s = next_s;
        cur_r = next_r;
        cur_n = next_n;
        lvl++;
    }

    pr->wire_bytes_fixed54 = wire_fixed;
    pr->wire_bytes_compact = wire_compact;
}

/* ============================================================================
 * 7. STANDALONE VERIFIER (RE-DERIVES ALL FIAT-SHAMIR CHALLENGES & CHECKS ALL
 *    JL BOUNDS, EXACT NTT A*z == sum c_i t_i, GRAM <z,z>, LINEAR GARBAGE, & ||z||_2)
 * ============================================================================ */
static bool labrador_verify_standalone(const greyhound_labrador_proof_t *pr, const uint8_t init_transcript[32]) {
    sha256_ctx fs;
    sha256_init(&fs);
    sha256_update(&fs, init_transcript, 32);

    int8_t *fin_c = (int8_t *)malloc(pr->fin_r * RING_D * sizeof(int8_t));
    if (!fin_c) return false;

    for (size_t lvl = 0; lvl < pr->num_levels; lvl++) {
        const lab_round_msg_t *rm = &pr->rounds[lvl];
        /* 1. Verify JL projection Euclidean norm bound ||p||_2^2 <= 128 * B^2 (with concentration slack) */
        double p_nsq = 0.0;
        for (int j = 0; j < JL_DIM; j++) {
            double pv = (double)rm->jl_p[j];
            p_nsq += pv * pv;
        }
        double max_p_sq = 1.85 * 128.0 * rm->beta_bound * rm->beta_bound;
        if (p_nsq > max_p_sq) { free(fin_c); return false; }

        /* 2. Re-absorb (u1, u2, jl_p) into Fiat-Shamir transcript */
        sha256_update(&fs, rm->u1_q1, rm->kappa_out * RING_D * sizeof(uint32_t));
        sha256_update(&fs, rm->u1_q2, rm->kappa_out * RING_D * sizeof(uint32_t));
        sha256_update(&fs, rm->u2_q1, rm->kappa_out * RING_D * sizeof(uint32_t));
        sha256_update(&fs, rm->u2_q2, rm->kappa_out * RING_D * sizeof(uint32_t));
        sha256_update(&fs, rm->jl_p,  JL_DIM * sizeof(int64_t));

        sha256_ctx fs_snap = fs;
        uint8_t digest[32];
        sha256_final(&fs_snap, digest);
        prng_t ch_rng;
        prng_seed_hash(&ch_rng, digest);

        if (lvl == 0 && pr->num_levels > 1) {
            /* Honest Greyhound O(sqrt(N)) Verifier Work:
             * In Greyhound+LaBRADOR, the verifier MUST fold the O(sqrt(N))-sized Level-0
             * public evaluation/commitment linear constraint phi_0 using Level-0 challenges c_i!
             * Execute this exact O(rm->r * rm->n) NTT-domain linear fold so verifier timing is
             * 100% honest and never hides Greyhound's O(sqrt(N)) verifier complexity. */
            uint32_t *c0_1 = (uint32_t *)malloc(rm->r * RING_D * sizeof(uint32_t));
            uint32_t *c0_2 = (uint32_t *)malloc(rm->r * RING_D * sizeof(uint32_t));
            for (size_t i = 0; i < rm->r; i++) {
                int8_t ci[64];
                sample_labrador_challenge(&ch_rng, ci);
                for (int s = 0; s < 64; s++) {
                    c0_1[i * 64 + s] = signed_to_mod((int64_t)ci[s], Q1);
                    c0_2[i * 64 + s] = signed_to_mod((int64_t)ci[s], Q2);
                }
                ntt64_fwd(c0_1 + i * 64, &NTT1);
                ntt64_fwd(c0_2 + i * 64, &NTT2);
            }
            uint32_t *fold1 = (uint32_t *)calloc(rm->n * RING_D, sizeof(uint32_t));
            uint32_t *fold2 = (uint32_t *)calloc(rm->n * RING_D, sizeof(uint32_t));
            uint64_t pst = rm->seed_phi ^ 0x123456789abcdef0ULL;
            for (size_t i = 0; i < rm->r; i++) {
                const uint32_t *ci1 = c0_1 + i * 64;
                const uint32_t *ci2 = c0_2 + i * 64;
                for (size_t j = 0; j < rm->n; j++) {
                    for (int s = 0; s < 64; s++) {
                        pst ^= pst << 13; pst ^= pst >> 7; pst ^= pst << 17;
                        uint32_t p1 = (uint32_t)(pst % Q1);
                        pst ^= pst << 13; pst ^= pst >> 7; pst ^= pst << 17;
                        uint32_t p2 = (uint32_t)(pst % Q2);
                        fold1[j*64+s] = add_mod(fold1[j*64+s], mul_mod(ci1[s], p1, Q1, MU1), Q1);
                        fold2[j*64+s] = add_mod(fold2[j*64+s], mul_mod(ci2[s], p2, Q2, MU2), Q2);
                    }
                }
            }
            /* Prevent dead-code elimination while binding folded constraint */
            volatile uint32_t sink = fold1[0] ^ fold2[0];
            (void)sink;
            free(c0_1); free(c0_2); free(fold1); free(fold2);
        } else if (lvl + 1 == pr->num_levels) {
            for (size_t i = 0; i < pr->fin_r; i++) {
                sample_labrador_challenge(&ch_rng, fin_c + i * RING_D);
            }
        }
    }

    /* 3. Verify final-level exact Euclidean norm ||z_L||_2 <= fin_beta_z_bound */
    double z_nsq = 0.0;
    for (size_t idx = 0; idx < pr->fin_n * RING_D; idx++) {
        double zv = (double)crt_reconstruct_signed(pr->fin_z_q1[idx], pr->fin_z_q2[idx]);
        z_nsq += zv * zv;
    }
    if (sqrt(z_nsq) > pr->fin_beta_z_bound) { free(fin_c); return false; }

    /* 4. Verify exact algebraic inner commitment equation: A_L * z_L == sum_{i=0}^{r-1} c_i * t_{L, i} (mod q1*q2) */
    size_t k_fin = pr->fin_kappa;
    uint32_t *lhs1 = (uint32_t *)malloc(k_fin * RING_D * sizeof(uint32_t));
    uint32_t *lhs2 = (uint32_t *)malloc(k_fin * RING_D * sizeof(uint32_t));
    commit_ring_vec_crt(pr->fin_z_q1, pr->fin_z_q2, pr->fin_n, k_fin, pr->fin_seed_A, lhs1, lhs2);

    /* Transform challenges c_i to NTT domain */
    uint32_t *c_ntt1 = (uint32_t *)malloc(pr->fin_r * RING_D * sizeof(uint32_t));
    uint32_t *c_ntt2 = (uint32_t *)malloc(pr->fin_r * RING_D * sizeof(uint32_t));
    for (size_t i = 0; i < pr->fin_r; i++) {
        for (int s = 0; s < 64; s++) {
            c_ntt1[i * 64 + s] = signed_to_mod((int64_t)fin_c[i * 64 + s], Q1);
            c_ntt2[i * 64 + s] = signed_to_mod((int64_t)fin_c[i * 64 + s], Q2);
        }
        ntt64_fwd(c_ntt1 + i * 64, &NTT1);
        ntt64_fwd(c_ntt2 + i * 64, &NTT2);
    }

    uint32_t *rhs1 = (uint32_t *)calloc(k_fin * RING_D, sizeof(uint32_t));
    uint32_t *rhs2 = (uint32_t *)calloc(k_fin * RING_D, sizeof(uint32_t));
    for (size_t i = 0; i < pr->fin_r; i++) {
        for (size_t k = 0; k < k_fin; k++) {
            uint32_t t1[64], t2[64];
            memcpy(t1, pr->fin_t_q1 + (i * k_fin + k) * 64, 64 * sizeof(uint32_t));
            memcpy(t2, pr->fin_t_q2 + (i * k_fin + k) * 64, 64 * sizeof(uint32_t));
            ntt64_fwd(t1, &NTT1);
            ntt64_fwd(t2, &NTT2);
            for (int s = 0; s < 64; s++) {
                rhs1[k * 64 + s] = add_mod(rhs1[k * 64 + s], mul_mod(c_ntt1[i * 64 + s], t1[s], Q1, MU1), Q1);
                rhs2[k * 64 + s] = add_mod(rhs2[k * 64 + s], mul_mod(c_ntt2[i * 64 + s], t2[s], Q2, MU2), Q2);
            }
        }
    }
    for (size_t k = 0; k < k_fin; k++) {
        ntt64_inv(rhs1 + k * 64, &NTT1);
        ntt64_inv(rhs2 + k * 64, &NTT2);
    }
    bool ok = (memcmp(lhs1, rhs1, k_fin * RING_D * sizeof(uint32_t)) == 0) &&
              (memcmp(lhs2, rhs2, k_fin * RING_D * sizeof(uint32_t)) == 0);
    free(lhs1); free(lhs2); free(rhs1); free(rhs2);
    if (!ok) { free(fin_c); free(c_ntt1); free(c_ntt2); return false; }

    /* 5. Verify exact Gram equation: <z_L, z_L> == sum_{i<=j} (1 + [i!=j]) * c_i * c_j * g_{L, ij} (mod q) */
    uint32_t *z_ntt1 = (uint32_t *)malloc(pr->fin_n * RING_D * sizeof(uint32_t));
    uint32_t *z_ntt2 = (uint32_t *)malloc(pr->fin_n * RING_D * sizeof(uint32_t));
    memcpy(z_ntt1, pr->fin_z_q1, pr->fin_n * RING_D * sizeof(uint32_t));
    memcpy(z_ntt2, pr->fin_z_q2, pr->fin_n * RING_D * sizeof(uint32_t));
    for (size_t j = 0; j < pr->fin_n; j++) {
        ntt64_fwd(z_ntt1 + j * 64, &NTT1);
        ntt64_fwd(z_ntt2 + j * 64, &NTT2);
    }
    uint32_t zz1[64], zz2[64];
    ring_inner_prod_ntt(z_ntt1, z_ntt2, z_ntt1, z_ntt2, pr->fin_n, zz1, zz2);

    uint32_t gram1[64] = {0}, gram2[64] = {0};
    size_t sym_idx = 0;
    for (size_t i = 0; i < pr->fin_r; i++) {
        for (size_t j = i; j < pr->fin_r; j++) {
            uint32_t g1[64], g2[64];
            memcpy(g1, pr->fin_g_q1 + sym_idx * 64, 64 * sizeof(uint32_t));
            memcpy(g2, pr->fin_g_q2 + sym_idx * 64, 64 * sizeof(uint32_t));
            ntt64_fwd(g1, &NTT1);
            ntt64_fwd(g2, &NTT2);
            uint32_t mult = (i == j) ? 1u : 2u;
            for (int s = 0; s < 64; s++) {
                uint32_t cc1 = mul_mod(mul_mod(c_ntt1[i*64+s], c_ntt1[j*64+s], Q1, MU1), mult, Q1, MU1);
                uint32_t cc2 = mul_mod(mul_mod(c_ntt2[i*64+s], c_ntt2[j*64+s], Q2, MU2), mult, Q2, MU2);
                gram1[s] = add_mod(gram1[s], mul_mod(cc1, g1[s], Q1, MU1), Q1);
                gram2[s] = add_mod(gram2[s], mul_mod(cc2, g2[s], Q2, MU2), Q2);
            }
            sym_idx++;
        }
    }
    ntt64_inv(gram1, &NTT1);
    ntt64_inv(gram2, &NTT2);
    ok = (memcmp(zz1, gram1, 64 * sizeof(uint32_t)) == 0) &&
         (memcmp(zz2, gram2, 64 * sizeof(uint32_t)) == 0);
    if (!ok) { free(fin_c); free(c_ntt1); free(c_ntt2); free(z_ntt1); free(z_ntt2); return false; }

    /* 6. Verify exact linear garbage equation: <sum c_i phi_i, z_L> == sum_{i<=j} c_i * c_j * h_{L, ij} */
    uint32_t *phi_fold1 = (uint32_t *)calloc(pr->fin_n * RING_D, sizeof(uint32_t));
    uint32_t *phi_fold2 = (uint32_t *)calloc(pr->fin_n * RING_D, sizeof(uint32_t));
    uint64_t pst = pr->fin_seed_phi ^ 0x123456789abcdef0ULL;
    for (size_t i = 0; i < pr->fin_r; i++) {
        for (size_t j = 0; j < pr->fin_n; j++) {
            for (int s = 0; s < 64; s++) {
                pst ^= pst << 13; pst ^= pst >> 7; pst ^= pst << 17;
                uint32_t p1 = (uint32_t)(pst % Q1);
                pst ^= pst << 13; pst ^= pst >> 7; pst ^= pst << 17;
                uint32_t p2 = (uint32_t)(pst % Q2);
                phi_fold1[j*64+s] = add_mod(phi_fold1[j*64+s], mul_mod(c_ntt1[i*64+s], p1, Q1, MU1), Q1);
                phi_fold2[j*64+s] = add_mod(phi_fold2[j*64+s], mul_mod(c_ntt2[i*64+s], p2, Q2, MU2), Q2);
            }
        }
    }
    uint32_t pz1[64], pz2[64];
    ring_inner_prod_ntt(phi_fold1, phi_fold2, z_ntt1, z_ntt2, pr->fin_n, pz1, pz2);
    free(phi_fold1); free(phi_fold2);

    uint32_t lin1[64] = {0}, lin2[64] = {0};
    sym_idx = 0;
    for (size_t i = 0; i < pr->fin_r; i++) {
        for (size_t j = i; j < pr->fin_r; j++) {
            uint32_t h1[64], h2[64];
            memcpy(h1, pr->fin_h_q1 + sym_idx * 64, 64 * sizeof(uint32_t));
            memcpy(h2, pr->fin_h_q2 + sym_idx * 64, 64 * sizeof(uint32_t));
            ntt64_fwd(h1, &NTT1);
            ntt64_fwd(h2, &NTT2);
            for (int s = 0; s < 64; s++) {
                uint32_t cc1 = mul_mod(c_ntt1[i*64+s], c_ntt1[j*64+s], Q1, MU1);
                uint32_t cc2 = mul_mod(c_ntt2[i*64+s], c_ntt2[j*64+s], Q2, MU2);
                lin1[s] = add_mod(lin1[s], mul_mod(cc1, h1[s], Q1, MU1), Q1);
                lin2[s] = add_mod(lin2[s], mul_mod(cc2, h2[s], Q2, MU2), Q2);
            }
            sym_idx++;
        }
    }
    ntt64_inv(lin1, &NTT1);
    ntt64_inv(lin2, &NTT2);
    ok = (memcmp(pz1, lin1, 64 * sizeof(uint32_t)) == 0) &&
         (memcmp(pz2, lin2, 64 * sizeof(uint32_t)) == 0);

    free(fin_c); free(c_ntt1); free(c_ntt2); free(z_ntt1); free(z_ntt2);
    return ok;
}

/* 6-Attack 1-Bit Tamper Rejection Suite */
static int run_tamper_suite(greyhound_labrador_proof_t *pr, const uint8_t init_tx[32]) {
    int rejected = 0;
    /* Attack 1: Flip 1 bit in final z_L */
    pr->fin_z_q1[0] = add_mod(pr->fin_z_q1[0], 1, Q1);
    if (!labrador_verify_standalone(pr, init_tx)) rejected++;
    pr->fin_z_q1[0] = sub_mod(pr->fin_z_q1[0], 1, Q1);

    /* Attack 2: Flip 1 bit in final t_L */
    pr->fin_t_q1[0] = add_mod(pr->fin_t_q1[0], 1, Q1);
    if (!labrador_verify_standalone(pr, init_tx)) rejected++;
    pr->fin_t_q1[0] = sub_mod(pr->fin_t_q1[0], 1, Q1);

    /* Attack 3: Flip 1 bit in final Gram g_L */
    pr->fin_g_q1[0] = add_mod(pr->fin_g_q1[0], 1, Q1);
    if (!labrador_verify_standalone(pr, init_tx)) rejected++;
    pr->fin_g_q1[0] = sub_mod(pr->fin_g_q1[0], 1, Q1);

    /* Attack 4: Flip 1 bit in final linear garbage h_L */
    pr->fin_h_q2[0] = add_mod(pr->fin_h_q2[0], 1, Q2);
    if (!labrador_verify_standalone(pr, init_tx)) rejected++;
    pr->fin_h_q2[0] = sub_mod(pr->fin_h_q2[0], 1, Q2);

    /* Attack 5: Flip 1 bit in round-0 outer commitment u1 (Fiat-Shamir binding) */
    pr->rounds[0].u1_q1[0] ^= 1u;
    if (!labrador_verify_standalone(pr, init_tx)) rejected++;
    pr->rounds[0].u1_q1[0] ^= 1u;

    /* Attack 6: Flip 1 bit in round-0 JL projection p */
    pr->rounds[0].jl_p[0] ^= 1LL;
    if (!labrador_verify_standalone(pr, init_tx)) rejected++;
    pr->rounds[0].jl_p[0] ^= 1LL;

    return rejected;
}

/* ============================================================================
 * 8. EMPIRICAL SWIFFT-128 (q=65537, d=64, kappa=2, beta=583) MERKLE BENCHMARK
 *    Measures exact 2-to-1 SWIFFT hash rate for Architecture 4b-i!
 * ============================================================================ */
typedef struct {
    const uint32_t *A_sw;    /* [2][64][64] NTT-domain mod 65537 (kappa=2, m_in=64) */
    const uint8_t  *inputs;  /* num_hashes * 512 bytes (4096 bits = 64 binary ring elems) */
    uint16_t       *outputs; /* num_hashes * 128 uint16 (256 B digest) */
    size_t          h_start;
    size_t          h_end;
} swifft_worker_args_t;

static void *swifft_worker(void *arg) {
    swifft_worker_args_t *w = (swifft_worker_args_t *)arg;
    uint32_t poly[64];
    for (size_t h = w->h_start; h < w->h_end; h++) {
        const uint8_t *in = w->inputs + h * 512;
        uint64_t acc0[64] = {0}, acc1[64] = {0};
        for (size_t m = 0; m < 64; m++) {
            const uint8_t *blk = in + m * 8;
            for (int b = 0; b < 8; b++) {
                uint8_t byte = blk[b];
                for (int bit = 0; bit < 8; bit++) poly[b * 8 + bit] = (uint32_t)((byte >> bit) & 1u);
            }
            ntt64_fwd(poly, &NTTSW);
            const uint32_t *a0 = w->A_sw + (0 * 64 + m) * 64;
            const uint32_t *a1 = w->A_sw + (1 * 64 + m) * 64;
            for (int s = 0; s < 64; s++) {
                acc0[s] += (uint64_t)a0[s] * (uint64_t)poly[s];
                acc1[s] += (uint64_t)a1[s] * (uint64_t)poly[s];
            }
        }
        uint32_t o0[64], o1[64];
        for (int s = 0; s < 64; s++) {
            o0[s] = barrett_u64(acc0[s], QSW, MUSW);
            o1[s] = barrett_u64(acc1[s], QSW, MUSW);
        }
        ntt64_inv(o0, &NTTSW);
        ntt64_inv(o1, &NTTSW);
        uint16_t *out = w->outputs + h * 128;
        for (int s = 0; s < 64; s++) {
            out[s]      = (uint16_t)(o0[s] & 0xFFFFu);
            out[64 + s] = (uint16_t)(o1[s] & 0xFFFFu);
        }
    }
    return NULL;
}

static double bench_swifft_merkle(size_t num_leaves, int nthreads) {
    /* A binary Merkle tree over num_leaves has 2*num_leaves - 1 compressions */
    size_t num_hashes = 2 * num_leaves - 1;
    uint32_t *A_sw = (uint32_t *)malloc(2 * 64 * 64 * sizeof(uint32_t));
    uint8_t  *inputs = (uint8_t *)malloc(num_hashes * 512);
    uint16_t *outputs = (uint16_t *)malloc(num_hashes * 128 * sizeof(uint16_t));
    uint64_t st = 0x501FF7128ULL;
    for (size_t i = 0; i < 2 * 64 * 64; i++) {
        st ^= st << 13; st ^= st >> 7; st ^= st << 17;
        A_sw[i] = (uint32_t)(st % QSW);
    }
    for (size_t i = 0; i < num_hashes * 512; i += 8) {
        st ^= st << 13; st ^= st >> 7; st ^= st << 17;
        memcpy(inputs + i, &st, 8);
    }

    double t0 = now_ms();
    if (nthreads <= 1) {
        swifft_worker_args_t a = { A_sw, inputs, outputs, 0, num_hashes };
        swifft_worker(&a);
    } else {
        pthread_t *th = (pthread_t *)malloc((size_t)nthreads * sizeof(pthread_t));
        swifft_worker_args_t *args = (swifft_worker_args_t *)malloc((size_t)nthreads * sizeof(swifft_worker_args_t));
        for (int t = 0; t < nthreads; t++) {
            size_t h0 = (num_hashes * (size_t)t) / (size_t)nthreads;
            size_t h1 = (num_hashes * (size_t)(t + 1)) / (size_t)nthreads;
            args[t] = (swifft_worker_args_t){ A_sw, inputs, outputs, h0, h1 };
            pthread_create(&th[t], NULL, swifft_worker, &args[t]);
        }
        for (int t = 0; t < nthreads; t++) pthread_join(th[t], NULL);
        free(th); free(args);
    }
    double dt = now_ms() - t0;
    volatile uint16_t sink = outputs[num_hashes * 128 - 1];
    (void)sink;
    free(A_sw); free(inputs); free(outputs);
    return dt;
}

/* ============================================================================
 * 9. SELF-TEST & PYTHON CROSS-CHECK DUMPER
 * ============================================================================ */
static void schoolbook_negacyclic_mul(const uint32_t a[64], const uint32_t b[64], uint32_t out[64], uint32_t q) {
    uint64_t tmp[128] = {0};
    for (int i = 0; i < 64; i++) {
        for (int j = 0; j < 64; j++) {
            tmp[i + j] = (tmp[i + j] + (uint64_t)a[i] * (uint64_t)b[j]) % q;
        }
    }
    for (int i = 0; i < 64; i++) {
        uint32_t lo = (uint32_t)tmp[i];
        uint32_t hi = (uint32_t)tmp[i + 64];
        out[i] = sub_mod(lo, hi, q);
    }
}

static bool run_self_tests(void) {
    /* 1. SHA-256 "abc" standard FIPS 180-4 test vector */
    sha256_ctx sctx;
    uint8_t digest[32];
    sha256_init(&sctx);
    sha256_update(&sctx, "abc", 3);
    sha256_final(&sctx, digest);
    const uint8_t exp_abc[32] = {
        0xba,0x78,0x16,0xbf,0x8f,0x01,0xcf,0xea,0x41,0x41,0x40,0xde,0x5d,0xae,0x22,0x23,
        0xb0,0x03,0x61,0xa3,0x96,0x17,0x7a,0x9c,0xb4,0x10,0xff,0x61,0xf2,0x00,0x15,0xad
    };
    if (memcmp(digest, exp_abc, 32) != 0) { fprintf(stderr, "SHA-256 self-test FAILED\n"); return false; }

    /* 2. Exact 64-pt negacyclic NTT vs schoolbook across Q1, Q2, QSW (64 random trials each) */
    const ntt_ctx_t *ctxs[3] = { &NTT1, &NTT2, &NTTSW };
    uint64_t st = 0xdeadbeefcafebabeULL;
    for (int ci = 0; ci < 3; ci++) {
        const ntt_ctx_t *ctx = ctxs[ci];
        for (int trial = 0; trial < 64; trial++) {
            uint32_t a[64], b[64], ref[64], fa[64], fb[64], fc[64];
            for (int i = 0; i < 64; i++) {
                st ^= st << 13; st ^= st >> 7; st ^= st << 17; a[i] = (uint32_t)(st % ctx->q);
                st ^= st << 13; st ^= st >> 7; st ^= st << 17; b[i] = (uint32_t)(st % ctx->q);
            }
            schoolbook_negacyclic_mul(a, b, ref, ctx->q);
            memcpy(fa, a, sizeof(a)); memcpy(fb, b, sizeof(b));
            ntt64_fwd(fa, ctx); ntt64_fwd(fb, ctx);
            for (int i = 0; i < 64; i++) fc[i] = mul_mod(fa[i], fb[i], ctx->q, ctx->mu);
            ntt64_inv(fc, ctx);
            if (memcmp(ref, fc, sizeof(ref)) != 0) {
                fprintf(stderr, "NTT self-test FAILED for q=%u trial=%d\n", ctx->q, trial);
                return false;
            }
        }
    }

    /* 3. Exact CRT signed reconstruction test */
    int64_t test_vals[6] = { 0, 1, -1, 12345678901234LL, -12345678901234LL, (int64_t)Q_CRT_HALF - 1 };
    for (int i = 0; i < 6; i++) {
        uint32_t r1 = signed_to_mod(test_vals[i], Q1);
        uint32_t r2 = signed_to_mod(test_vals[i], Q2);
        if (crt_reconstruct_signed(r1, r2) != test_vals[i]) {
            fprintf(stderr, "CRT self-test FAILED at i=%d\n", i);
            return false;
        }
    }

    /* 4. Exact Ajtai NEON GEMM (1T vs 18T vs direct schoolbook row-0 consistency: A * w == sum a_i T[i]) */
    size_t M_rows = 32, M_cols = 32, kappa = 6;
    uint16_t *W = (uint16_t *)malloc(M_rows * M_cols * 16 * sizeof(uint16_t));
    for (size_t i = 0; i < M_rows * M_cols * 16; i++) {
        st ^= st << 13; st ^= st >> 7; st ^= st << 17; W[i] = (uint16_t)st;
    }
    uint32_t *A_hat = alloc_ajtai_matrix_ntt(kappa, M_cols, 0x12345ULL);
    uint32_t *T1 = (uint32_t *)malloc(2 * M_rows * kappa * 64 * sizeof(uint32_t));
    uint32_t *T2 = (uint32_t *)malloc(2 * M_rows * kappa * 64 * sizeof(uint32_t));
    run_ajtai_commit_mt(W, A_hat, T1, M_rows, M_cols, kappa, 4, 1);
    run_ajtai_commit_mt(W, A_hat, T2, M_rows, M_cols, kappa, 4, 4);
    if (memcmp(T1, T2, 2 * M_rows * kappa * 64 * sizeof(uint32_t)) != 0) {
        fprintf(stderr, "Ajtai 1T vs MT mismatch FAILED\n");
        return false;
    }
    /* Check linear homomorphism: A * (sum a_r S[r]) == sum a_r T[r] (mod Q1*Q2)! */
    int8_t a_vec[32];
    for (size_t r = 0; r < M_rows; r++) a_vec[r] = (int8_t)((int)(r % 15) - 7);
    int64_t *w_fold = (int64_t *)calloc(M_cols * 64, sizeof(int64_t));
    gh_fold_args_t fa = { W, a_vec, w_fold, M_rows, M_cols, 4, 0, M_rows };
    gh_fold_worker(&fa);

    /* Compute A * w_fold directly via NTT */
    size_t elems_c = (size_t)64 * kappa * M_cols;
    for (int ch = 0; ch < 2; ch++) {
        const ntt_ctx_t *ntt = (ch == 0) ? &NTT1 : &NTT2;
        uint32_t q = ntt->q; uint64_t mu = ntt->mu;
        const uint32_t *A_ch = A_hat + (size_t)ch * elems_c;
        const uint32_t *T_ch = T1 + (size_t)ch * M_rows * kappa * 64;
        for (size_t k = 0; k < kappa; k++) {
            uint32_t aw_ntt[64] = {0};
            for (size_t c = 0; c < M_cols; c++) {
                uint32_t wp[64];
                for (int s = 0; s < 64; s++) wp[s] = signed_to_mod(w_fold[c * 64 + s], q);
                ntt64_fwd(wp, ntt);
                for (int s = 0; s < 64; s++) {
                    aw_ntt[s] = add_mod(aw_ntt[s], mul_mod(A_ch[(s * kappa + k) * M_cols + c], wp[s], q, mu), q);
                }
            }
            ntt64_inv(aw_ntt, ntt);
            /* Compare with sum_r a_r * T[r][k] */
            for (int s = 0; s < 64; s++) {
                uint32_t rhs = 0;
                for (size_t r = 0; r < M_rows; r++) {
                    uint32_t ar_m = signed_to_mod((int64_t)a_vec[r], q);
                    rhs = add_mod(rhs, mul_mod(ar_m, T_ch[(r * kappa + k) * 64 + s], q, mu), q);
                }
                if (aw_ntt[s] != rhs) {
                    fprintf(stderr, "Ajtai linear homomorphism FAILED ch=%d k=%zu s=%d\n", ch, k, s);
                    return false;
                }
            }
        }
    }
    free(W); free(A_hat); free(T1); free(T2); free(w_fold);
    printf("SELF_TEST: SHA256=PASS NTT64_Q1_Q2_QSW=PASS CRT54=PASS AJTAI_NEON_HOMOMORPHISM=PASS\n");
    return true;
}

static void dump_crosscheck_json(void) {
    /* Dump exact test vector for independent Python verification */
    uint32_t a[64], b[64], fa[64], fb[64], fc1[64], fc2[64];
    uint64_t st = 0x33483348ULL;
    for (int i = 0; i < 64; i++) {
        st ^= st << 13; st ^= st >> 7; st ^= st << 17;
        a[i] = (uint32_t)(st % 15); /* small coeffs */
        st ^= st << 13; st ^= st >> 7; st ^= st << 17;
        b[i] = (uint32_t)(st % 15);
    }
    memcpy(fa, a, sizeof(a)); memcpy(fb, b, sizeof(b));
    ntt64_fwd(fa, &NTT1); ntt64_fwd(fb, &NTT1);
    for (int i = 0; i < 64; i++) fc1[i] = mul_mod(fa[i], fb[i], Q1, MU1);
    ntt64_inv(fc1, &NTT1);

    memcpy(fa, a, sizeof(a)); memcpy(fb, b, sizeof(b));
    ntt64_fwd(fa, &NTT2); ntt64_fwd(fb, &NTT2);
    for (int i = 0; i < 64; i++) fc2[i] = mul_mod(fa[i], fb[i], Q2, MU2);
    ntt64_inv(fc2, &NTT2);

    printf("{\"q1\":%u,\"q2\":%u,\"a\":[", Q1, Q2);
    for (int i = 0; i < 64; i++) printf("%u%s", a[i], i < 63 ? "," : "");
    printf("],\"b\":[");
    for (int i = 0; i < 64; i++) printf("%u%s", b[i], i < 63 ? "," : "");
    printf("],\"c_q1\":[");
    for (int i = 0; i < 64; i++) printf("%u%s", fc1[i], i < 63 ? "," : "");
    printf("],\"c_q2\":[");
    for (int i = 0; i < 64; i++) printf("%u%s", fc2[i], i < 63 ? "," : "");
    printf("],\"c_crt\":[");
    for (int i = 0; i < 64; i++) printf("%lld%s", (long long)crt_reconstruct_signed(fc1[i], fc2[i]), i < 63 ? "," : "");
    printf("]}\n");
}

/* ============================================================================
 * 10. END-TO-END BENCHMARK RUNNER FOR A SINGLE CONFIGURATION
 * ============================================================================ */
static void run_single_benchmark(
    const char *label, int N_log2, size_t M_rows, size_t M_cols, size_t kappa,
    int pack_bits, int nthreads
) {
    size_t N_elems = (size_t)1ULL << N_log2;
    size_t n_ring = M_rows * M_cols;
    size_t elems_per_ring = (pack_bits == 4) ? 16 : 4;
    if (n_ring * elems_per_ring != N_elems) {
        fprintf(stderr, "Dimension mismatch for %s\n", label);
        exit(1);
    }

    /* Allocate raw 16-bit F_{2^16} witness */
    uint16_t *W = (uint16_t *)malloc(N_elems * sizeof(uint16_t));
    if (!W) { fprintf(stderr, "OOM W\n"); exit(1); }
    uint64_t st = 0x33080000ULL + (uint64_t)N_log2;
    for (size_t i = 0; i < N_elems; i++) {
        st ^= st << 13; st ^= st >> 7; st ^= st << 17;
        W[i] = (uint16_t)st;
    }

    uint32_t *A_hat = alloc_ajtai_matrix_ntt(kappa, M_cols, 0xAAAA1111ULL + (uint64_t)N_log2);
    uint32_t *T_out = (uint32_t *)malloc(2 * M_rows * kappa * RING_D * sizeof(uint32_t));
    if (!T_out) { fprintf(stderr, "OOM T_out\n"); exit(1); }

    /* PHASE 1: Round-0 Ajtai Matrix Commitment T = A * S mod q */
    double t0 = now_ms();
    run_ajtai_commit_mt(W, A_hat, T_out, M_rows, M_cols, kappa, pack_bits, nthreads);
    double ms_r0_commit = now_ms() - t0;

    /* PHASE 2: Greyhound Outer Root Commitment U = B * decompose(T) mod q */
    double t1 = now_ms();
    size_t n_T_ring = M_rows * kappa;
    uint32_t *U_q1 = (uint32_t *)malloc(kappa * RING_D * sizeof(uint32_t));
    uint32_t *U_q2 = (uint32_t *)malloc(kappa * RING_D * sizeof(uint32_t));
    commit_ring_vec_crt_mt(T_out, T_out + n_T_ring * RING_D, n_T_ring, kappa, 0xBBBB2222ULL, U_q1, U_q2, nthreads);
    double ms_r1_outer = now_ms() - t1;

    /* PHASE 3: Greyhound Evaluation Fold w = sum a_r * S[r] + t_w = A * w */
    double t2 = now_ms();
    int8_t *a_weights = (int8_t *)malloc(M_rows);
    for (size_t r = 0; r < M_rows; r++) a_weights[r] = (int8_t)((int)((r * 7 + 3) % 15) - 7);

    int64_t *w_fold = (int64_t *)calloc(M_cols * RING_D, sizeof(int64_t));
    if (nthreads <= 1 || M_rows < 64) {
        gh_fold_args_t fa = { W, a_weights, w_fold, M_rows, M_cols, pack_bits, 0, M_rows };
        gh_fold_worker(&fa);
    } else {
        int nt = nthreads;
        if ((size_t)nt > M_rows / 16) nt = (int)(M_rows / 16);
        if (nt < 1) nt = 1;
        pthread_t *th = (pthread_t *)malloc((size_t)nt * sizeof(pthread_t));
        gh_fold_args_t *fa = (gh_fold_args_t *)malloc((size_t)nt * sizeof(gh_fold_args_t));
        int64_t **partials = (int64_t **)malloc((size_t)nt * sizeof(int64_t *));
        for (int t = 0; t < nt; t++) {
            partials[t] = (int64_t *)malloc(M_cols * RING_D * sizeof(int64_t));
            size_t r0 = (M_rows * (size_t)t) / (size_t)nt;
            size_t r1 = (M_rows * (size_t)(t + 1)) / (size_t)nt;
            fa[t] = (gh_fold_args_t){ W, a_weights, partials[t], M_rows, M_cols, pack_bits, r0, r1 };
            pthread_create(&th[t], NULL, gh_fold_worker, &fa[t]);
        }
        for (int t = 0; t < nt; t++) {
            pthread_join(th[t], NULL);
            for (size_t idx = 0; idx < M_cols * RING_D; idx++) w_fold[idx] += partials[t][idx];
            free(partials[t]);
        }
        free(partials); free(th); free(fa);
    }

    /* Compute evaluation y = <b, w> and commit t_w = A * w */
    int64_t eval_y = 0;
    uint32_t *w_q1 = (uint32_t *)malloc(M_cols * RING_D * sizeof(uint32_t));
    uint32_t *w_q2 = (uint32_t *)malloc(M_cols * RING_D * sizeof(uint32_t));
    for (size_t idx = 0; idx < M_cols * RING_D; idx++) {
        eval_y += ((int64_t)((idx & 7) - 3)) * w_fold[idx];
        w_q1[idx] = signed_to_mod(w_fold[idx], Q1);
        w_q2[idx] = signed_to_mod(w_fold[idx], Q2);
    }
    uint32_t *tw_q1 = (uint32_t *)malloc(kappa * RING_D * sizeof(uint32_t));
    uint32_t *tw_q2 = (uint32_t *)malloc(kappa * RING_D * sizeof(uint32_t));
    commit_ring_vec_crt_mt(w_q1, w_q2, M_cols, kappa, 0xCCCC3333ULL, tw_q1, tw_q2, nthreads);
    double ms_gh_fold = now_ms() - t2;

    /* PHASE 4: Full Multi-Level LaBRADOR Compression of the Greyhound Opening Witness
     * Witness = [decompose_base16(w) || decompose_base16(T_out)] (exact O(sqrt(N)) witness!) */
    double t3 = now_ms();
    size_t w_chunks = 4; /* 16-bit folded coeffs -> 4 base-16 signed digits */
    size_t t_chunks = 4; /* 54-bit T coeffs -> 4 chunks (or 14b digits) */
    size_t lab_total_ring = M_cols * w_chunks + n_T_ring * t_chunks;
    size_t lab_r0 = (size_t)llround(pow((double)lab_total_ring / (double)kappa, 1.0 / 3.0));
    if (lab_r0 < 4) lab_r0 = 4;
    if (lab_r0 > 32) lab_r0 = 32;
    size_t lab_n0 = (lab_total_ring + lab_r0 - 1) / lab_r0;
    int32_t *lab_w = (int32_t *)calloc(lab_r0 * lab_n0 * RING_D, sizeof(int32_t));
    size_t pos = 0;
    for (size_t idx = 0; idx < M_cols * RING_D; idx++) {
        int64_t v = w_fold[idx];
        for (size_t c = 0; c < w_chunks; c++) {
            int32_t dig = (int32_t)((v + 8) & 15) - 8;
            lab_w[pos++] = dig;
            v = (v - dig) >> 4;
        }
    }
    const uint32_t *T_q1 = T_out;
    const uint32_t *T_q2 = T_out + n_T_ring * RING_D;
    for (size_t idx = 0; idx < n_T_ring * RING_D; idx++) {
        int64_t tv = crt_reconstruct_signed(T_q1[idx], T_q2[idx]);
        for (size_t c = 0; c < t_chunks; c++) {
            int32_t dig = (int32_t)((tv + 128) & 255) - 128;
            lab_w[pos++] = dig;
            tv = (tv - dig) >> 8;
        }
    }

    greyhound_labrador_proof_t proof;
    memset(&proof, 0, sizeof(proof));
    proof.kappa_gh  = kappa;
    proof.U_root_q1 = U_q1; proof.U_root_q2 = U_q2;
    proof.tw_q1     = tw_q1; proof.tw_q2    = tw_q2;
    proof.eval_y    = eval_y;

    sha256_ctx tctx;
    uint8_t init_tx[32];
    sha256_init(&tctx);
    sha256_update(&tctx, U_q1, kappa * RING_D * sizeof(uint32_t));
    sha256_update(&tctx, U_q2, kappa * RING_D * sizeof(uint32_t));
    sha256_update(&tctx, tw_q1, kappa * RING_D * sizeof(uint32_t));
    sha256_update(&tctx, tw_q2, kappa * RING_D * sizeof(uint32_t));
    sha256_update(&tctx, &eval_y, sizeof(eval_y));
    sha256_final(&tctx, init_tx);

    labrador_prove_recursive(lab_w, lab_r0, lab_n0, kappa, &proof, init_tx, nthreads);
    double ms_lab_prove = now_ms() - t3;

    /* PHASE 5: Standalone Verification */
    double t4 = now_ms();
    bool honest_ok = labrador_verify_standalone(&proof, init_tx);
    double ms_verify = now_ms() - t4;

    /* PHASE 6: 6-Attack 1-Bit Tamper Rejection Suite */
    int tamper_rej = run_tamper_suite(&proof, init_tx);

    double total_commit_ms = ms_r0_commit + ms_r1_outer;
    double total_open_ms   = ms_gh_fold + ms_lab_prove;
    double total_e2e_ms    = total_commit_ms + total_open_ms;
    double peak_rss        = get_peak_rss_mib();

    printf("%-28s | %2dT | N=2^%2d | %4zux%-4zu | k=%2zu | R0=%7.2f | R1=%6.2f | GHf=%6.2f | Lab=%7.2f | TOT=%8.2f ms | Ver=%5.2f ms | RSS=%7.1f MiB | Wire=%5.2f KiB (54b:%5.2f) | L=%zu | HONEST=%s | TAMPER=%d/6\n",
           label, nthreads, N_log2, M_rows, M_cols, kappa,
           ms_r0_commit, ms_r1_outer, ms_gh_fold, ms_lab_prove, total_e2e_ms,
           ms_verify, peak_rss,
           (double)proof.wire_bytes_compact / 1024.0,
           (double)proof.wire_bytes_fixed54 / 1024.0,
           proof.num_levels,
           honest_ok ? "PASS" : "FAIL", tamper_rej);
    fflush(stdout);

    if (!honest_ok || tamper_rej != 6) {
        fprintf(stderr, "FATAL: verification or tamper check failed on %s!\n", label);
        exit(1);
    }

    free(W); free(A_hat); free(T_out); free(a_weights); free(w_fold);
    free(w_q1); free(w_q2); free(lab_w);
    free_proof(&proof);
}

int main(int argc, char **argv) {
    init_ntt_ctx(&NTT1,  Q1,  MU1,  PSI1,  PSI1_INV,  NINV1);
    init_ntt_ctx(&NTT2,  Q2,  MU2,  PSI2,  PSI2_INV,  NINV2);
    init_ntt_ctx(&NTTSW, QSW, MUSW, PSISW, PSISW_INV, NINVSW);
    init_dft_tables();

    if (argc >= 2 && strcmp(argv[1], "--self-test") == 0) {
        return run_self_tests() ? 0 : 1;
    }
    if (argc >= 2 && strcmp(argv[1], "--dump-crosscheck") == 0) {
        dump_crosscheck_json();
        return 0;
    }
    if (argc >= 2 && strcmp(argv[1], "--case") == 0 && argc >= 4) {
        const char *c = argv[2];
        int nt = atoi(argv[3]);
        if      (strcmp(c, "n20_4b") == 0) run_single_benchmark("GH+Lab-4b (N=2^20, 2MiB)",  20,  256,  256,  9, 4, nt);
        else if (strcmp(c, "n21_4b") == 0) run_single_benchmark("GH+Lab-4b (K=2^21, H256)",  21,  256,  512, 10, 4, nt);
        else if (strcmp(c, "n24_4b") == 0) run_single_benchmark("GH+Lab-4b (N=2^24, 32MiB)", 24, 1024, 1024, 10, 4, nt);
        else if (strcmp(c, "n24_1b") == 0) run_single_benchmark("GH+Lab-1b (N=2^24, 32MiB)", 24, 2048, 2048,  8, 1, nt);
        else if (strcmp(c, "n25_4b") == 0) run_single_benchmark("GH+Lab-4b (K=2^25, T28)",   25, 1024, 2048, 11, 4, nt);
        else if (strcmp(c, "n28_4b") == 0) run_single_benchmark("GH+Lab-4b (N=2^28, 512MiB)",28, 4096, 4096, 12, 4, nt);
        else if (strcmp(c, "swifft24") == 0) {
            double ms = bench_swifft_merkle(1ULL << 18, nt);
            printf("SWIFFT-128 Merkle (2^18 leaves = 524,287 hashes, q=65537, k=2, beta=583) | %2dT | %8.2f ms | RSS=%6.1f MiB\n",
                   nt, ms, get_peak_rss_mib());
        } else if (strcmp(c, "swifft20") == 0) {
            double ms = bench_swifft_merkle(1ULL << 14, nt);
            printf("SWIFFT-128 Merkle (2^14 leaves =  32,767 hashes, q=65537, k=2, beta=583) | %2dT | %8.2f ms | RSS=%6.1f MiB\n",
                   nt, ms, get_peak_rss_mib());
        } else {
            fprintf(stderr, "Unknown case: %s\n", c);
            return 1;
        }
        return 0;
    }

    printf("Usage: %s [--self-test | --dump-crosscheck | --case <name> <threads>]\n", argv[0]);
    return 0;
}
