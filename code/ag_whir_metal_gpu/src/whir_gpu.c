#include "whir_gpu.h"
#include "ag_constants.h"
#include "blake3.h"
#include "fields.h"
#include "fft.h"
#include "merkle.h"
#include "threadpool.h"
#include <CommonCrypto/CommonDigest.h>
#include <stdatomic.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static double now_ms(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec * 1000.0 + (double)ts.tv_nsec * 1e-6;
}

void compute_sha256(const uint8_t *data, size_t len, uint8_t out[32]) {
    CC_SHA256(data, (CC_LONG)len, out);
}

/* ============================================================================
 * Precomputed Powers for Fast 4-Bit Nibble LUTs: emb(x) * v in GF(2^192)
 * ============================================================================ */
static gf192_t g_pow16[16];
static gf192_t g_pow32[32];
static gf192_t g_xbasis_frob8[24];
static gf192_t g_solve_lc6_scaled[24][256]; /* inv_a6 * SOLVE_LC6(rhs) in one lookup! */
static gf192_t g_solve_lc3_scaled[24][256]; /* inv_a3 * SOLVE_LC3(rhs) in one lookup! */
static int     g_pows_inited = 0;

static void build_scaled_solver_lut(const uint64_t mat[192][3], gf192_t scale, gf192_t lut[24][256]) {
    for (int bi = 0; bi < 24; bi++) {
        lut[bi][0] = gf192_zero();
        for (int b = 0; b < 8; b++) {
            gf192_t raw = {{mat[bi * 8 + b][0], mat[bi * 8 + b][1], mat[bi * 8 + b][2]}};
            gf192_t col = gf192_mul(raw, scale);
            int step = 1 << b;
            for (int v = 0; v < step; v++) lut[bi][v | step] = gf192_add(lut[bi][v], col);
        }
    }
}

static inline gf192_t apply_lut24(const gf192_t lut[24][256], gf192_t c) {
    uint64_t r0 = 0, r1 = 0, r2 = 0;
    for (int w = 0; w < 3; w++) {
        uint64_t x = c.w[w];
        for (int k = 0; k < 8; k++) {
            const gf192_t *e = &lut[w * 8 + k][(uint8_t)(x >> (k * 8))];
            r0 ^= e->w[0]; r1 ^= e->w[1]; r2 ^= e->w[2];
        }
    }
    return (gf192_t){{r0, r1, r2}};
}

static void init_emb_pows(void) {
    if (g_pows_inited) return;
    g_pows_inited = 1;
    fft_init();
    gf192_t a16 = {{GF192_ALPHA16[0], GF192_ALPHA16[1], GF192_ALPHA16[2]}};
    g_pow16[0] = gf192_one();
    for (int i = 1; i < 16; i++) g_pow16[i] = gf192_mul(g_pow16[i - 1], a16);
    gf192_t b32 = {{GF192_BETA32[0], GF192_BETA32[1], GF192_BETA32[2]}};
    g_pow32[0] = gf192_one();
    for (int i = 1; i < 32; i++) g_pow32[i] = gf192_mul(g_pow32[i - 1], b32);
    for (int i = 0; i < 24; i++) {
        gf192_t bv = {{X_BASIS_24[i][0], X_BASIS_24[i][1], X_BASIS_24[i][2]}};
        g_xbasis_frob8[i] = gf192_frob(bv, 8);
    }
    gf192_t inv_a6 = gf192_from_gf16(gf16_inv(FLAG16_Y8.unnorm_a[6]));
    gf192_t inv_a3 = gf192_from_gf16(gf16_inv(FLAG16_Y8.unnorm_a[3]));
    build_scaled_solver_lut(SOLVER_LC6, inv_a6, g_solve_lc6_scaled);
    build_scaled_solver_lut(SOLVER_LC3, inv_a3, g_solve_lc3_scaled);
}

/* Build 4x16 nibble LUT for x -> emb16(x) * v (used for compact GPU L2 LUTs!) */
static inline void build_gf192_nib16(gf192_t v, gf192_t T[4][16]) {
    gf192_t col[16];
    col[0] = v;
    for (int i = 1; i < 16; i++) col[i] = gf192_mul(v, g_pow16[i]);
    for (int n = 0; n < 4; n++) {
        gf192_t b0 = col[n * 4 + 0], b1 = col[n * 4 + 1], b2 = col[n * 4 + 2], b3 = col[n * 4 + 3];
        gf192_t *t = T[n];
        t[0] = gf192_zero(); t[1] = b0; t[2] = b1; t[3] = gf192_add(b0, b1);
        t[4] = b2; t[5] = gf192_add(b2, b0); t[6] = gf192_add(b2, b1); t[7] = gf192_add(b2, t[3]);
        t[8] = b3; t[9] = gf192_add(b3, b0); t[10] = gf192_add(b3, b1); t[11] = gf192_add(b3, t[3]);
        t[12] = gf192_add(b3, b2); t[13] = gf192_add(t[12], b0); t[14] = gf192_add(t[12], b1); t[15] = gf192_add(t[12], t[3]);
    }
}

/* Build 2x256 byte LUT for x -> emb16(x) * v (15 gf192_mul + 496 XORs; ONLY 2 lookups/elem!) */
static inline void build_gf192_byte16(gf192_t v, gf192_t lo[256], gf192_t hi[256]) {
    gf192_t col[16];
    col[0] = v;
    for (int i = 1; i < 16; i++) col[i] = gf192_mul(v, g_pow16[i]);
    lo[0] = gf192_zero();
    hi[0] = gf192_zero();
    for (int b = 0; b < 8; b++) {
        int st = 1 << b;
        gf192_t clo = col[b], chi = col[b + 8];
        for (int j = 0; j < st; j++) {
            lo[j | st] = gf192_add(lo[j], clo);
            hi[j | st] = gf192_add(hi[j], chi);
        }
    }
}

static inline void build_gf192_nib32(gf192_t v, gf192_t T[8][16]) {
    gf192_t col[32];
    col[0] = v;
    for (int i = 1; i < 32; i++) col[i] = gf192_mul(v, g_pow32[i]);
    for (int n = 0; n < 8; n++) {
        gf192_t b0 = col[n * 4 + 0];
        gf192_t b1 = col[n * 4 + 1];
        gf192_t b2 = col[n * 4 + 2];
        gf192_t b3 = col[n * 4 + 3];
        gf192_t *t = T[n];
        t[0]  = gf192_zero();
        t[1]  = b0;
        t[2]  = b1;
        t[3]  = gf192_add(b0, b1);
        t[4]  = b2;
        t[5]  = gf192_add(b2, b0);
        t[6]  = gf192_add(b2, b1);
        t[7]  = gf192_add(b2, t[3]);
        t[8]  = b3;
        t[9]  = gf192_add(b3, b0);
        t[10] = gf192_add(b3, b1);
        t[11] = gf192_add(b3, t[3]);
        t[12] = gf192_add(b3, b2);
        t[13] = gf192_add(t[12], b0);
        t[14] = gf192_add(t[12], b1);
        t[15] = gf192_add(t[12], t[3]);
    }
}

/* ============================================================================
 * Exact Fiat-Shamir Transcript (Bit-Identical to CPU Reference!)
 *   + Ultra-Fast Deterministic Minimum-Nonce 18T NEON PoW Grinder!
 * ============================================================================ */
typedef struct {
    uint8_t  state[32];
    uint64_t squeeze_ctr;
} fs_tr_t;

static void fs_init_g(fs_tr_t *tr, const whir_bin_cfg_t *cfg, const whir_bin_stmt_t *stmt) {
    const char *domain_sep = "AG_WHIR_BINARY_V1";
    b3_hasher_t h;
    b3_hasher_init(&h);
    b3_hasher_update(&h, domain_sep, strlen(domain_sep));
    uint32_t hdr[4] = {(uint32_t)cfg->kind, (uint32_t)cfg->logN0,
                       (uint32_t)cfg->logM0, (uint32_t)cfg->pow_bits};
    b3_hasher_update(&h, hdr, sizeof(hdr));
    b3_hasher_update(&h, stmt->z_init, (size_t)cfg->logM0 * sizeof(gf192_t));
    b3_hasher_update(&h, &stmt->y_init, sizeof(gf192_t));
    b3_hasher_finalize(&h, tr->state);
    tr->squeeze_ctr = 0;
}

static void fs_absorb_g(fs_tr_t *tr, const void *data, size_t len) {
    b3_hasher_t h;
    b3_hasher_init(&h);
    b3_hasher_update(&h, tr->state, 32);
    b3_hasher_update(&h, data, len);
    b3_hasher_finalize(&h, tr->state);
    tr->squeeze_ctr = 0;
}

static void fs_squeeze_bytes_g(fs_tr_t *tr, uint8_t *out, size_t len) {
    uint8_t msg[40];
    memcpy(msg, tr->state, 32);
    size_t off = 0;
    while (off < len) {
        uint64_t c = tr->squeeze_ctr++;
        memcpy(msg + 32, &c, 8);
        uint8_t blk[32];
        b3_hash_leaf(msg, 40, blk);
        size_t take = (len - off < 32) ? (len - off) : 32;
        memcpy(out + off, blk, take);
        off += take;
    }
}

static gf192_t fs_squeeze_gf192_g(fs_tr_t *tr) {
    gf192_t r;
    fs_squeeze_bytes_g(tr, (uint8_t *)&r, 24);
    return r;
}

static gf192_t fs_squeeze_f96_g(fs_tr_t *tr) {
    gf192_t z = fs_squeeze_gf192_g(tr);
    return gf192_add(z, gf192_frob(z, 96));
}

static uint32_t fs_squeeze_index_g(fs_tr_t *tr, uint32_t mask) {
    uint32_t v;
    fs_squeeze_bytes_g(tr, (uint8_t *)&v, 4);
    return v & mask;
}

/* 4-way NEON BLAKE3 deterministic minimum-nonce PoW over batch [base .. base + batch_size - 1] */
typedef struct {
    const uint8_t *state;
    uint64_t       base;
    uint32_t       batch_size;
    uint32_t       mask;
    atomic_uint   *min_off;
} cpu_pow_ctx_t;

static inline int check_pow_u32(uint32_t v, uint32_t mask) { return (v & mask) == 0u; }

/* Specialized fast 40-byte 4-way NEON BLAKE3 for PoW grinding! */
#if defined(__ARM_NEON) || defined(__aarch64__)
#include <arm_neon.h>
static const uint32_t POW_B3_IV[8] = {
    0x6A09E667u, 0xBB67AE85u, 0x3C6EF372u, 0xA54FF53Au,
    0x510E527Fu, 0x9B05688Cu, 0x1F83D9ABu, 0x5BE0CD19u
};
static const uint8_t POW_MSG_SCH[7][16] = {
    { 0,  1,  2,  3,  4,  5,  6,  7,  8,  9, 10, 11, 12, 13, 14, 15},
    { 2,  6,  3, 10,  7,  0,  4, 13,  1, 11, 12,  5,  9, 14, 15,  8},
    { 3,  4, 10, 12, 13,  2,  7, 14,  6,  5,  9,  0, 11, 15,  8,  1},
    {10,  7, 12,  9, 14,  3, 13, 15,  4,  0, 11,  2,  5,  8,  1,  6},
    {12, 13,  9, 11, 15, 10, 14,  8,  7,  2,  5,  3,  0,  1,  6,  4},
    { 9, 14, 11,  5,  8, 12, 15,  1, 13,  3,  0, 10,  2,  6,  4,  7},
    {11, 15,  5,  0,  1,  9,  8,  6, 14, 10,  2, 12,  3,  4,  7, 13},
};
static inline uint32x4_t p_rotr16(uint32x4_t x) { return vreinterpretq_u32_u16(vrev32q_u16(vreinterpretq_u16_u32(x))); }
static inline uint32x4_t p_rotr12(uint32x4_t x) { return vsliq_n_u32(vshrq_n_u32(x, 12), x, 20); }
static inline uint32x4_t p_rotr8(uint32x4_t x)  { return vsliq_n_u32(vshrq_n_u32(x, 8), x, 24); }
static inline uint32x4_t p_rotr7(uint32x4_t x)  { return vsliq_n_u32(vshrq_n_u32(x, 7), x, 25); }
#define PG_N(s, a, b, c, d, mx, my) do { \
    (s)[a] = vaddq_u32(vaddq_u32((s)[a], (s)[b]), mx); \
    (s)[d] = p_rotr16(veorq_u32((s)[d], (s)[a])); \
    (s)[c] = vaddq_u32((s)[c], (s)[d]); \
    (s)[b] = p_rotr12(veorq_u32((s)[b], (s)[c])); \
    (s)[a] = vaddq_u32(vaddq_u32((s)[a], (s)[b]), my); \
    (s)[d] = p_rotr8(veorq_u32((s)[d], (s)[a])); \
    (s)[c] = vaddq_u32((s)[c], (s)[d]); \
    (s)[b] = p_rotr7(veorq_u32((s)[b], (s)[c])); \
} while (0)

static inline uint32x4_t pow_b3_word0_4x(const uint32x4_t m_state[8], uint64_t n0, uint64_t n1, uint64_t n2, uint64_t n3) {
    uint32x4_t m[16];
    for (int i = 0; i < 8; i++) m[i] = m_state[i];
    uint32_t lo[4] = {(uint32_t)n0, (uint32_t)n1, (uint32_t)n2, (uint32_t)n3};
    uint32_t hi[4] = {(uint32_t)(n0>>32), (uint32_t)(n1>>32), (uint32_t)(n2>>32), (uint32_t)(n3>>32)};
    m[8]  = vld1q_u32(lo);
    m[9]  = vld1q_u32(hi);
    uint32x4_t z = vdupq_n_u32(0u);
    m[10] = z; m[11] = z; m[12] = z; m[13] = z; m[14] = z; m[15] = z;

    uint32x4_t s[16];
    for (int i = 0; i < 8; i++) s[i] = vdupq_n_u32(POW_B3_IV[i]);
    s[8]  = vdupq_n_u32(POW_B3_IV[0]); s[9]  = vdupq_n_u32(POW_B3_IV[1]);
    s[10] = vdupq_n_u32(POW_B3_IV[2]); s[11] = vdupq_n_u32(POW_B3_IV[3]);
    s[12] = z; s[13] = z;
    s[14] = vdupq_n_u32(40u);
    s[15] = vdupq_n_u32(11u);
    for (int r = 0; r < 7; r++) {
        const uint8_t *sc = POW_MSG_SCH[r];
        PG_N(s, 0, 4,  8, 12, m[sc[ 0]], m[sc[ 1]]);
        PG_N(s, 1, 5,  9, 13, m[sc[ 2]], m[sc[ 3]]);
        PG_N(s, 2, 6, 10, 14, m[sc[ 4]], m[sc[ 5]]);
        PG_N(s, 3, 7, 11, 15, m[sc[ 6]], m[sc[ 7]]);
        PG_N(s, 0, 5, 10, 15, m[sc[ 8]], m[sc[ 9]]);
        PG_N(s, 1, 6, 11, 12, m[sc[10]], m[sc[11]]);
        PG_N(s, 2, 7,  8, 13, m[sc[12]], m[sc[13]]);
        PG_N(s, 3, 4,  9, 14, m[sc[14]], m[sc[15]]);
    }
    return veorq_u32(s[0], s[8]);
}
#endif

static void cpu_pow_det_worker(int tid, int nt, void *vctx) {
    cpu_pow_ctx_t *c = (cpu_pow_ctx_t *)vctx;
    uint32_t st[8];
    memcpy(st, c->state, 32);
#if defined(__ARM_NEON) || defined(__aarch64__)
    uint32x4_t mst[8];
    for (int i = 0; i < 8; i++) mst[i] = vdupq_n_u32(st[i]);
    uint32_t step = (uint32_t)nt * 4u;
    for (uint32_t off = (uint32_t)tid * 4u; off < c->batch_size; off += step) {
        if (off >= atomic_load_explicit(c->min_off, memory_order_relaxed)) break;
        uint64_t n = c->base + (uint64_t)off;
        uint32x4_t w0 = pow_b3_word0_4x(mst, n, n + 1, n + 2, n + 3);
        uint32_t vals[4];
        vst1q_u32(vals, w0);
        for (uint32_t k = 0; k < 4u; k++) {
            if (off + k < c->batch_size && check_pow_u32(vals[k], c->mask)) {
                uint32_t cand = off + k;
                uint32_t cur = atomic_load_explicit(c->min_off, memory_order_relaxed);
                while (cand < cur && !atomic_compare_exchange_weak_explicit(
                        c->min_off, &cur, cand, memory_order_relaxed, memory_order_relaxed)) {}
                return;
            }
        }
    }
#else
    uint8_t msg[40], d[32];
    memcpy(msg, c->state, 32);
    for (uint32_t off = (uint32_t)tid; off < c->batch_size; off += (uint32_t)nt) {
        if (off >= atomic_load_explicit(c->min_off, memory_order_relaxed)) break;
        uint64_t n = c->base + (uint64_t)off;
        memcpy(msg + 32, &n, 8);
        b3_hash_leaf(msg, 40, d);
        uint32_t v; memcpy(&v, d, 4);
        if (check_pow_u32(v, c->mask)) {
            uint32_t cur = atomic_load_explicit(c->min_off, memory_order_relaxed);
            while (off < cur && !atomic_compare_exchange_weak_explicit(
                    c->min_off, &cur, off, memory_order_relaxed, memory_order_relaxed)) {}
            return;
        }
    }
#endif
}

static uint64_t grind_pow_det(fs_tr_t *tr, int pow_bits, int n_threads, int use_gpu_pow) {
    if (pow_bits <= 0) return 0;
    uint64_t winner = 0;
    if (use_gpu_pow) {
        winner = metal_pow_grind_det(tr->state, pow_bits);
    } else {
        uint32_t mask = (pow_bits >= 32) ? 0xFFFFFFFFu : ((1u << (uint32_t)pow_bits) - 1u);
        uint32_t batch = (pow_bits >= 20) ? (1u << 21) : ((pow_bits >= 12) ? (1u << (pow_bits + 1)) : 8192u);
        for (uint64_t base = 0;; base += (uint64_t)batch) {
            atomic_uint min_off = 0xFFFFFFFFu;
            cpu_pow_ctx_t ctx = { tr->state, base, batch, mask, &min_off };
            tp_run(cpu_pow_det_worker, &ctx, n_threads);
            uint32_t found = atomic_load(&min_off);
            if (found != 0xFFFFFFFFu) {
                winner = base + (uint64_t)found;
                break;
            }
        }
    }
    fs_absorb_g(tr, &winner, 8);
    return winner;
}

/* ============================================================================
 * Proof Buffer & Domain Helpers (Exact Match to CPU Reference!)
 * ============================================================================ */
static void pbuf_reserve_g(whir_proof_t *p, size_t need) {
    if (p->len + need <= p->cap) return;
    size_t ncap = p->cap ? p->cap * 2 : 262144;
    while (ncap < p->len + need) ncap *= 2;
    p->data = (uint8_t *)realloc(p->data, ncap);
    p->cap = ncap;
}

static void pbuf_write_g(whir_proof_t *p, const void *src, size_t n) {
    pbuf_reserve_g(p, n);
    memcpy(p->data + p->len, src, n);
    p->len += n;
}

typedef struct {
    int     is_ag_quot;
    int     y2_bits;
    int     y1_start_r;
    int     y1_bits;
    int     x_start_r;
    int     x_d;
    int     x_k;
    int     row_bits;
    gf192_t x_coset_raw;
    gf192_t hat_x_coset;
    const lch_flag192_t *x_flag;
} g_round_dom_t;

static g_round_dom_t describe_round_g(const whir_bin_cfg_t *cfg, int rnd) {
    g_round_dom_t d;
    memset(&d, 0, sizeof(d));
    int k_done = 0;
    for (int j = 0; j < rnd; j++) k_done += cfg->log_s[j];

    if (cfg->kind == BIN_PROTO_BINIUS32) {
        d.x_flag = &FLAG192_B32;
        d.x_start_r = k_done;
        d.x_d = cfg->logN[rnd];
        d.x_k = cfg->logM[rnd];
        if (rnd == 0) {
            d.hat_x_coset = gf192_zero();
        } else {
            gf192_t sh = {{B32_COSET_SHIFTS_6[rnd - 1][0],
                           B32_COSET_SHIFTS_6[rnd - 1][1],
                           B32_COSET_SHIFTS_6[rnd - 1][2]}};
            d.hat_x_coset = lch192_eval_hat_L(&FLAG192_B32, sh, k_done);
        }
        return d;
    }

    d.x_flag = &FLAG192_X;
    int total_y = cfg->ag_y1_bits + cfg->ag_y2_bits;
    int dx_k0 = cfg->logM0 - total_y;

    if (rnd == 0) {
        d.is_ag_quot = 1;
        d.y2_bits = cfg->ag_y2_bits;
        d.y1_start_r = 0;
        d.y1_bits = cfg->ag_y1_bits;
        d.x_start_r = 0;
        d.x_d = 16;
        d.x_k = dx_k0;
        return d;
    }
    if (k_done < total_y) {
        d.is_ag_quot = 1;
        d.y2_bits = 0;
        d.y1_start_r = k_done - cfg->ag_y2_bits;
        d.y1_bits = cfg->ag_y1_bits - d.y1_start_r;
        d.x_start_r = 0;
        d.x_d = cfg->logN[rnd] - d.y1_bits;
        d.x_k = dx_k0;
        d.x_coset_raw = (gf192_t){{X_COSET_SHIFTS_6[rnd - 1][0],
                                   X_COSET_SHIFTS_6[rnd - 1][1],
                                   X_COSET_SHIFTS_6[rnd - 1][2]}};
        d.hat_x_coset = lch192_eval_hat_L(&FLAG192_X, d.x_coset_raw, 0);
    } else {
        int kx_done = k_done - total_y;
        d.is_ag_quot = 0;
        d.x_start_r = kx_done;
        d.x_d = cfg->logN[rnd];
        d.x_k = cfg->logM[rnd];
        gf192_t sh = {{X_COSET_SHIFTS_6[rnd - 1][0],
                       X_COSET_SHIFTS_6[rnd - 1][1],
                       X_COSET_SHIFTS_6[rnd - 1][2]}};
        d.hat_x_coset = lch192_eval_hat_L(&FLAG192_X, sh, kx_done);
    }
    return d;
}

static void sample_ood_point_g(fs_tr_t *tr, const whir_bin_cfg_t *cfg,
                               const g_round_dom_t *dom, gf192_t *u_out) {
    (void)cfg;
    if (!dom->is_ag_quot) {
        gf192_t hat_x = fs_squeeze_gf192_g(tr);
        lch192_tower_coords_from_hat(dom->x_flag, hat_x, dom->x_start_r, dom->x_k, u_out);
        return;
    }
    gf192_t x = fs_squeeze_f96_g(tr);
    gf192_t rhs = gf192_mul(x, gf192_frob(x, 8));
    if (dom->y2_bits > 0) {
        gf192_t y1 = fs_squeeze_f96_g(tr);
        gf192_t y2 = gf192_solve_L4(gf192_mul(y1, gf192_frob(y1, 8)));
        lch192_tower_coords(&FLAG192_Y4, y2, 0, 4, u_out);
        lch192_tower_coords(&FLAG192_Y8, y1, 0, 8, u_out + 4);
        lch192_tower_coords(&FLAG192_X,  x,  0, dom->x_k, u_out + 12);
        return;
    }
    if (dom->y1_start_r == 0 && dom->y1_bits == 4) {
        gf192_t y = gf192_solve_L4(rhs);
        lch192_tower_coords(&FLAG192_Y4, y, 0, 4, u_out);
        lch192_tower_coords(&FLAG192_X,  x, 0, dom->x_k, u_out + 4);
    } else if (dom->y1_start_r == 0 && dom->y1_bits == 8) {
        gf192_t y = gf192_solve_L8(rhs);
        lch192_tower_coords(&FLAG192_Y8, y, 0, 8, u_out);
        lch192_tower_coords(&FLAG192_X,  x, 0, dom->x_k, u_out + 8);
    } else {
        gf192_t inv_ay = gf192_from_gf16(gf16_inv(FLAG16_Y8.unnorm_a[dom->y1_start_r]));
        gf192_t y_un = (dom->y1_start_r == 6) ? gf192_solve_LC6(rhs) : gf192_solve_LC3(rhs);
        gf192_t hat_y = gf192_mul(y_un, inv_ay);
        lch192_tower_coords_from_hat(&FLAG192_Y8, hat_y, dom->y1_start_r, dom->y1_bits, u_out);
        lch192_tower_coords(&FLAG192_X, x, 0, dom->x_k, u_out + dom->y1_bits);
    }
}

static gf192_t lch192_fold_local_g(const lch_flag192_t *fl, int start_r, int k,
                                   gf192_t hat_base, gf192_t *buf, const gf192_t *alphas) {
    gf192_t hb[16];
    lch192_tower_coords_from_hat(fl, hat_base, start_r, k, hb);
    for (int r = 0; r < k; r++) {
        int fr = start_r + r;
        size_t pairs = 1ULL << (k - 1 - r);
        gf192_t z_cur = hb[r];
        gf192_t al = alphas[r];
        for (size_t m = 0; m < pairs; m++) {
            gf192_t v0 = buf[2 * m], v1 = buf[2 * m + 1];
            buf[m] = gf192_add(v0, gf192_mul(gf192_add(z_cur, al), gf192_add(v0, v1)));
            if (m + 1 < pairs) {
                uint32_t diff = (uint32_t)(m ^ (m + 1));
                while (diff) {
                    int bit = __builtin_ctz(diff);
                    z_cur = gf192_add(z_cur, fl->beta[fr][fr + 1 + bit]);
                    diff &= diff - 1;
                }
            }
        }
    }
    return buf[0];
}

static gf192_t fold_round_leaf_g(const whir_bin_cfg_t *cfg, int rnd, const g_round_dom_t *dom,
                                 uint32_t leaf_idx, const uint8_t *leaf_bytes,
                                 const gf192_t *alphas, gf192_t *u_shift) {
    int k = cfg->log_s[rnd];
    size_t s = 1ULL << k;
    gf192_t buf[256];
    if (rnd == 0) {
        if (cfg->kind == BIN_PROTO_BINIUS32) {
            const uint32_t *w32 = (const uint32_t *)leaf_bytes;
            for (size_t j = 0; j < s; j++) buf[j] = gf192_from_gf32(w32[j]);
            uint32_t x_base32 = leaf_idx << k;
            gf192_t hat_base = lch192_eval_hat_L(&FLAG192_B32, gf192_from_gf32(x_base32), 0);
            gf192_t y_sh = lch192_fold_local_g(&FLAG192_B32, 0, k, hat_base, buf, alphas);
            gf192_t hat_next = lch192_step_hat_L(&FLAG192_B32, hat_base, 0, k);
            lch192_tower_coords_from_hat(&FLAG192_B32, hat_next, k, cfg->logM[0] - k, u_shift);
            return y_sh;
        }
        const uint16_t *w16 = (const uint16_t *)leaf_bytes;
        if (dom->y2_bits > 0) {
            uint16_t x_val = (uint16_t)(leaf_idx >> 5);
            uint32_t y1_idx_base = (leaf_idx & 31u) << 3;
            uint16_t y1_base = H256_Y0[x_val];
            for (int b = 3; b < 8; b++) if ((y1_idx_base >> b) & 1u) y1_base ^= F8_BASIS16[b];
            gf192_t mid[8];
            for (uint32_t ly1 = 0; ly1 < 8; ly1++) {
                uint16_t y1_val = y1_base;
                for (int b = 0; b < 3; b++) if ((ly1 >> b) & 1u) y1_val ^= F8_BASIS16[b];
                for (int j = 0; j < 16; j++) buf[j] = gf192_from_gf16(w16[ly1 * 16 + j]);
                gf192_t hy2 = lch192_eval_hat_L(&FLAG192_Y4, gf192_from_gf16(C20_Y0[y1_val]), 0);
                mid[ly1] = lch192_fold_local_g(&FLAG192_Y4, 0, 4, hy2, buf, alphas);
            }
            gf192_t hy1_0 = lch192_eval_hat_L(&FLAG192_Y8, gf192_from_gf16(y1_base), 0);
            gf192_t y_sh = lch192_fold_local_g(&FLAG192_Y8, 0, 3, hy1_0, mid, alphas + 4);
            gf192_t hy1_3 = lch192_step_hat_L(&FLAG192_Y8, hy1_0, 0, 3);
            lch192_tower_coords_from_hat(&FLAG192_Y8, hy1_3, 3, 5, u_shift);
            lch192_tower_coords(&FLAG192_X, gf192_from_gf16(x_val), 0, dom->x_k, u_shift + 5);
            return y_sh;
        }
        if (dom->y1_bits == 4) {
            int kx = k - 4;
            size_t nx = 1ULL << kx;
            uint16_t x_base16 = (uint16_t)(leaf_idx << kx);
            gf192_t mid[16];
            for (size_t lx = 0; lx < nx; lx++) {
                uint16_t x_val = (uint16_t)(x_base16 + lx);
                for (int j = 0; j < 16; j++) buf[j] = gf192_from_gf16(w16[lx * 16 + j]);
                gf192_t hy0 = lch192_eval_hat_L(&FLAG192_Y4, gf192_from_gf16(C20_Y0[x_val]), 0);
                mid[lx] = lch192_fold_local_g(&FLAG192_Y4, 0, 4, hy0, buf, alphas);
            }
            gf192_t hx0 = lch192_eval_hat_L(&FLAG192_X, gf192_from_gf16(x_base16), 0);
            gf192_t y_sh = lch192_fold_local_g(&FLAG192_X, 0, kx, hx0, mid, alphas + 4);
            gf192_t hxk = lch192_step_hat_L(&FLAG192_X, hx0, 0, kx);
            lch192_tower_coords_from_hat(&FLAG192_X, hxk, kx, dom->x_k - kx, u_shift);
            return y_sh;
        }
        uint16_t x_val = (uint16_t)(leaf_idx >> 2);
        uint32_t y_hi2 = leaf_idx & 3u;
        uint16_t y_base = H256_Y0[x_val];
        if (y_hi2 & 1u) y_base ^= F8_BASIS16[6];
        if (y_hi2 & 2u) y_base ^= F8_BASIS16[7];
        for (size_t j = 0; j < 64; j++) buf[j] = gf192_from_gf16(w16[j]);
        gf192_t hy0 = lch192_eval_hat_L(&FLAG192_Y8, gf192_from_gf16(y_base), 0);
        gf192_t y_sh = lch192_fold_local_g(&FLAG192_Y8, 0, 6, hy0, buf, alphas);
        gf192_t hy6 = lch192_step_hat_L(&FLAG192_Y8, hy0, 0, 6);
        lch192_tower_coords_from_hat(&FLAG192_Y8, hy6, 6, 2, u_shift);
        lch192_tower_coords(&FLAG192_X, gf192_from_gf16(x_val), 0, dom->x_k, u_shift + 2);
        return y_sh;
    }

    const gf192_t *w192 = (const gf192_t *)leaf_bytes;
    if (!dom->is_ag_quot) {
        memcpy(buf, w192, s * sizeof(gf192_t));
        uint32_t idx_base = leaf_idx << k;
        gf192_t hat_base = dom->hat_x_coset;
        for (int b = k; b < dom->x_d; b++) {
            if ((idx_base >> b) & 1u) {
                hat_base = gf192_add(hat_base, dom->x_flag->beta[dom->x_start_r][dom->x_start_r + b]);
            }
        }
        gf192_t y_sh = lch192_fold_local_g(dom->x_flag, dom->x_start_r, k, hat_base, buf, alphas);
        gf192_t hat_next = lch192_step_hat_L(dom->x_flag, hat_base, dom->x_start_r, dom->x_start_r + k);
        lch192_tower_coords_from_hat(dom->x_flag, hat_next, dom->x_start_r + k, dom->x_k - k, u_shift);
        return y_sh;
    }

    gf192_t inv_ay = gf192_from_gf16(gf16_inv(FLAG16_Y8.unnorm_a[dom->y1_start_r]));
    if (k <= dom->y1_bits) {
        int rem_y = dom->y1_bits - k;
        uint32_t x_idx = leaf_idx >> rem_y;
        uint32_t y_hi = leaf_idx & ((1u << rem_y) - 1u);
        gf192_t x_val = dom->x_coset_raw;
        for (int b = 0; b < dom->x_d; b++) {
            if ((x_idx >> b) & 1u) {
                gf192_t bv = {{X_BASIS_24[b][0], X_BASIS_24[b][1], X_BASIS_24[b][2]}};
                x_val = gf192_add(x_val, bv);
            }
        }
        gf192_t rhs = gf192_mul(x_val, gf192_frob(x_val, 8));
        gf192_t hat_y = gf192_mul(gf192_solve_LC3(rhs), inv_ay);
        for (int b = 0; b < rem_y; b++) {
            if ((y_hi >> b) & 1u) hat_y = gf192_add(hat_y, FLAG192_Y8.beta[dom->y1_start_r][dom->y1_start_r + k + b]);
        }
        memcpy(buf, w192, s * sizeof(gf192_t));
        gf192_t y_sh = lch192_fold_local_g(&FLAG192_Y8, dom->y1_start_r, k, hat_y, buf, alphas);
        gf192_t hat_yn = lch192_step_hat_L(&FLAG192_Y8, hat_y, dom->y1_start_r, dom->y1_start_r + k);
        lch192_tower_coords_from_hat(&FLAG192_Y8, hat_yn, dom->y1_start_r + k, rem_y, u_shift);
        lch192_tower_coords(&FLAG192_X, x_val, 0, dom->x_k, u_shift + rem_y);
        return y_sh;
    } else {
        int kx = k - dom->y1_bits;
        size_t nx = 1ULL << kx, ny = 1ULL << dom->y1_bits;
        uint32_t x_idx_base = leaf_idx << kx;
        gf192_t x_base = dom->x_coset_raw;
        for (int b = 0; b < dom->x_d; b++) {
            if ((x_idx_base >> b) & 1u) {
                gf192_t bv = {{X_BASIS_24[b][0], X_BASIS_24[b][1], X_BASIS_24[b][2]}};
                x_base = gf192_add(x_base, bv);
            }
        }
        gf192_t mid[8];
        for (size_t lx = 0; lx < nx; lx++) {
            gf192_t x_val = x_base;
            for (int b = 0; b < kx; b++) {
                if ((lx >> b) & 1u) {
                    gf192_t bv = {{X_BASIS_24[b][0], X_BASIS_24[b][1], X_BASIS_24[b][2]}};
                    x_val = gf192_add(x_val, bv);
                }
            }
            gf192_t rhs = gf192_mul(x_val, gf192_frob(x_val, 8));
            gf192_t hat_y = gf192_mul(gf192_solve_LC6(rhs), inv_ay);
            memcpy(buf, w192 + lx * ny, ny * sizeof(gf192_t));
            mid[lx] = lch192_fold_local_g(&FLAG192_Y8, dom->y1_start_r, dom->y1_bits, hat_y, buf, alphas);
        }
        gf192_t hx0 = lch192_eval_hat_L(&FLAG192_X, x_base, 0);
        gf192_t y_sh = lch192_fold_local_g(&FLAG192_X, 0, kx, hx0, mid, alphas + dom->y1_bits);
        gf192_t hxk = lch192_step_hat_L(&FLAG192_X, hx0, 0, kx);
        lch192_tower_coords_from_hat(&FLAG192_X, hxk, kx, dom->x_k - kx, u_shift);
        return y_sh;
    }
}

/* ============================================================================
 * STAGE 3: Factored Rank-1 Round-0 Sumcheck Engine (18-Core ARM64 vmull_p64 + 4-Bit Nibble LUTs!)
 *   - ZERO 768 MiB W array allocation!
 *   - 8.5x fewer GF(2^192) multiplies for AG16, 4.1x fewer for Binius32!
 *   - 100.000% Bit-Exact to CPU Reference!
 * ============================================================================ */
static void build_tensor_vec(const gf192_t *u, int bits, gf192_t scale, gf192_t *out) {
    out[0] = scale;
    for (int b = 0; b < bits; b++) {
        size_t st = 1ULL << b;
        gf192_t ub = u[b];
        for (size_t j = 0; j < st; j++) out[j | st] = gf192_mul(out[j], ub);
    }
}

/* Compute G_single[0..s_proj-1] = sum_{h=0}^{n_rows-1} emb(f[h*s_proj + l]) * v_hi[h]
 * Uses L1-resident 2x256 byte LUT (s_proj=512 -> 2 lookups/elem, 34x fewer PMULLs!) for GF(2^16)
 * and 4x256 byte LUT (s_proj=256 -> 4 lookups/elem, 8x fewer PMULLs!) for GF(2^32)! */
static inline void build_gf192_byte32(gf192_t v, gf192_t b0[256], gf192_t b1[256],
                                      gf192_t b2[256], gf192_t b3[256]) {
    gf192_t col[32];
    col[0] = v;
    for (int i = 1; i < 32; i++) col[i] = gf192_mul(v, g_pow32[i]);
    b0[0] = b1[0] = b2[0] = b3[0] = gf192_zero();
    for (int b = 0; b < 8; b++) {
        int st = 1 << b;
        gf192_t c0 = col[b], c1 = col[b + 8], c2 = col[b + 16], c3 = col[b + 24];
        for (int j = 0; j < st; j++) {
            b0[j | st] = gf192_add(b0[j], c0);
            b1[j | st] = gf192_add(b1[j], c1);
            b2[j | st] = gf192_add(b2[j], c2);
            b3[j | st] = gf192_add(b3[j], c3);
        }
    }
}

typedef struct {
    const void    *wit;
    int            eb;       /* 2 or 4 */
    size_t         s_proj;   /* up to 512 */
    size_t         n_rows;   /* M0 / s_proj */
    const gf192_t *v_hi0;
    const gf192_t *v_hi1;
    gf192_t        partials0[64][512];
    gf192_t        partials1[64][512];
} proj_ctx_t;

static void proj_worker(int tid, int nt, void *vctx) {
    proj_ctx_t *c = (proj_ctx_t *)vctx;
    size_t start = (c->n_rows * (size_t)tid) / (size_t)nt;
    size_t end   = (c->n_rows * (size_t)(tid + 1)) / (size_t)nt;
    size_t S = c->s_proj;
    gf192_t acc0[512], acc1[512];
    memset(acc0, 0, S * sizeof(gf192_t));
    if (c->v_hi1) memset(acc1, 0, S * sizeof(gf192_t));

    if (c->eb == 2) {
        const uint16_t *w16 = (const uint16_t *)c->wit;
        gf192_t lo0[256], hi0[256], lo1[256], hi1[256];
        for (size_t h = start; h < end; h++) {
            const uint16_t *row = w16 + h * S;
            build_gf192_byte16(c->v_hi0[h], lo0, hi0);
            if (!c->v_hi1) {
                for (size_t l = 0; l < S; l++) {
                    uint16_t x = row[l];
                    const gf192_t *e0 = &lo0[x & 0xFFu];
                    const gf192_t *e1 = &hi0[x >> 8];
                    acc0[l].w[0] ^= e0->w[0] ^ e1->w[0];
                    acc0[l].w[1] ^= e0->w[1] ^ e1->w[1];
                    acc0[l].w[2] ^= e0->w[2] ^ e1->w[2];
                }
            } else {
                build_gf192_byte16(c->v_hi1[h], lo1, hi1);
                for (size_t l = 0; l < S; l++) {
                    uint16_t x = row[l];
                    uint32_t xl = x & 0xFFu, xh = x >> 8;
                    const gf192_t *a0 = &lo0[xl], *a1 = &hi0[xh];
                    const gf192_t *b0 = &lo1[xl], *b1 = &hi1[xh];
                    acc0[l].w[0] ^= a0->w[0] ^ a1->w[0];
                    acc0[l].w[1] ^= a0->w[1] ^ a1->w[1];
                    acc0[l].w[2] ^= a0->w[2] ^ a1->w[2];
                    acc1[l].w[0] ^= b0->w[0] ^ b1->w[0];
                    acc1[l].w[1] ^= b0->w[1] ^ b1->w[1];
                    acc1[l].w[2] ^= b0->w[2] ^ b1->w[2];
                }
            }
        }
    } else {
        const uint32_t *w32 = (const uint32_t *)c->wit;
        gf192_t B0[256], B1[256], B2[256], B3[256];
        for (size_t h = start; h < end; h++) {
            const uint32_t *row = w32 + h * S;
            build_gf192_byte32(c->v_hi0[h], B0, B1, B2, B3);
            for (size_t l = 0; l < S; l++) {
                uint32_t x = row[l];
                const gf192_t *e0 = &B0[x & 0xFFu];
                const gf192_t *e1 = &B1[(x >> 8) & 0xFFu];
                const gf192_t *e2 = &B2[(x >> 16) & 0xFFu];
                const gf192_t *e3 = &B3[x >> 24];
                acc0[l].w[0] ^= e0->w[0] ^ e1->w[0] ^ e2->w[0] ^ e3->w[0];
                acc0[l].w[1] ^= e0->w[1] ^ e1->w[1] ^ e2->w[1] ^ e3->w[1];
                acc0[l].w[2] ^= e0->w[2] ^ e1->w[2] ^ e2->w[2] ^ e3->w[2];
            }
            if (c->v_hi1) {
                build_gf192_byte32(c->v_hi1[h], B0, B1, B2, B3);
                for (size_t l = 0; l < S; l++) {
                    uint32_t x = row[l];
                    const gf192_t *e0 = &B0[x & 0xFFu];
                    const gf192_t *e1 = &B1[(x >> 8) & 0xFFu];
                    const gf192_t *e2 = &B2[(x >> 16) & 0xFFu];
                    const gf192_t *e3 = &B3[x >> 24];
                    acc1[l].w[0] ^= e0->w[0] ^ e1->w[0] ^ e2->w[0] ^ e3->w[0];
                    acc1[l].w[1] ^= e0->w[1] ^ e1->w[1] ^ e2->w[1] ^ e3->w[1];
                    acc1[l].w[2] ^= e0->w[2] ^ e1->w[2] ^ e2->w[2] ^ e3->w[2];
                }
            }
        }
    }
    memcpy(c->partials0[tid], acc0, S * sizeof(gf192_t));
    if (c->v_hi1) memcpy(c->partials1[tid], acc1, S * sizeof(gf192_t));
}

static void run_r0_proj(const void *wit, int eb, int mu, int k0,
                        const gf192_t *u0, const gf192_t *u1,
                        gf192_t *v_hi0_out, gf192_t *v_hi1_out,
                        gf192_t *G0_out, gf192_t *G1_out, int n_threads) {
    size_t s0 = 1ULL << k0;
    int hi_bits = mu - k0;
    size_t n_hi = 1ULL << hi_bits;

    build_tensor_vec(u0 + k0, hi_bits, gf192_one(), v_hi0_out);
    if (u1) build_tensor_vec(u1 + k0, hi_bits, gf192_one(), v_hi1_out);

    /* Choose s_proj = 512 (9 bits) when mu >= 15 (keeps >= 64 rows for 18T while amortizing 2-byte LUT!) */
    int target_bits = (mu >= 17) ? 9 : ((mu >= 15) ? 8 : k0);
    int extra_bits = (target_bits > k0) ? (target_bits - k0) : 0;
    if (extra_bits > hi_bits) extra_bits = hi_bits;
    size_t s_proj = s0 << extra_bits;
    size_t n_rows = n_hi >> extra_bits;

    gf192_t *vr0 = NULL, *vr1 = NULL;
    const gf192_t *use_v0 = v_hi0_out;
    const gf192_t *use_v1 = v_hi1_out;
    if (extra_bits > 0) {
        vr0 = (gf192_t *)malloc(n_rows * sizeof(gf192_t));
        for (size_t r = 0; r < n_rows; r++) vr0[r] = v_hi0_out[r << extra_bits];
        use_v0 = vr0;
        if (u1) {
            vr1 = (gf192_t *)malloc(n_rows * sizeof(gf192_t));
            for (size_t r = 0; r < n_rows; r++) vr1[r] = v_hi1_out[r << extra_bits];
            use_v1 = vr1;
        }
    }

    proj_ctx_t *ctx = (proj_ctx_t *)calloc(1, sizeof(proj_ctx_t));
    ctx->wit = wit; ctx->eb = eb; ctx->s_proj = s_proj; ctx->n_rows = n_rows;
    ctx->v_hi0 = use_v0; ctx->v_hi1 = use_v1;
    int nt = (n_threads > 1 && n_rows >= 64) ? n_threads : 1;
    if (nt > 64) nt = 64;
    tp_run(proj_worker, ctx, nt);

    gf192_t ext0[512], ext1[512];
    memset(ext0, 0, s_proj * sizeof(gf192_t));
    for (int t = 0; t < nt; t++) {
        for (size_t l = 0; l < s_proj; l++) ext0[l] = gf192_add(ext0[l], ctx->partials0[t][l]);
    }
    if (extra_bits == 0) {
        memcpy(G0_out, ext0, s0 * sizeof(gf192_t));
    } else {
        gf192_t mid_t[32];
        build_tensor_vec(u0 + k0, extra_bits, gf192_one(), mid_t);
        size_t n_e = 1ULL << extra_bits;
        for (size_t l = 0; l < s0; l++) {
            gf192_t acc = gf192_zero();
            for (size_t e = 0; e < n_e; e++) acc = gf192_add(acc, gf192_mul(ext0[e * s0 + l], mid_t[e]));
            G0_out[l] = acc;
        }
    }

    if (u1) {
        memset(ext1, 0, s_proj * sizeof(gf192_t));
        for (int t = 0; t < nt; t++) {
            for (size_t l = 0; l < s_proj; l++) ext1[l] = gf192_add(ext1[l], ctx->partials1[t][l]);
        }
        if (extra_bits == 0) {
            memcpy(G1_out, ext1, s0 * sizeof(gf192_t));
        } else {
            gf192_t mid_t[32];
            build_tensor_vec(u1 + k0, extra_bits, gf192_one(), mid_t);
            size_t n_e = 1ULL << extra_bits;
            for (size_t l = 0; l < s0; l++) {
                gf192_t acc = gf192_zero();
                for (size_t e = 0; e < n_e; e++) acc = gf192_add(acc, gf192_mul(ext1[e * s0 + l], mid_t[e]));
                G1_out[l] = acc;
            }
        }
    }
    free(ctx);
    free(vr0);
    free(vr1);
}

/* Fused Pass 2 of Round-0 Folding: 2-Byte L2-resident LUT for GF(2^16) (ONLY 2 lookups/elem, ZERO branches!) */
typedef struct {
    const void    *wit;
    int            eb;
    size_t         s0;
    size_t         n_hi;
    const gf192_t *lut16_b;  /* s0 * 512 gf192_t: lo[256], hi[256] per l (if eb == 2) */
    const gf192_t *lut32;    /* s0 * 128 gf192_t (if eb == 4) */
    const gf192_t *v_hi0;
    const gf192_t *v_hi1;
    const gf192_t *v_hi2;
    gf192_t        s0_fin;
    gf192_t        s1_fin;
    gf192_t        s2_fin;
    gf192_t       *cur_f;
    gf192_t       *cur_W;
} r0_fold_ctx_t;

static void r0_fold_worker(int tid, int nt, void *vctx) {
    r0_fold_ctx_t *c = (r0_fold_ctx_t *)vctx;
    size_t start = (c->n_hi * (size_t)tid) / (size_t)nt;
    size_t end   = (c->n_hi * (size_t)(tid + 1)) / (size_t)nt;
    size_t S = c->s0;
    if (c->eb == 2) {
        const uint16_t *w16 = (const uint16_t *)c->wit;
        for (size_t h = start; h < end; h++) {
            const uint16_t *row = w16 + h * S;
            uint64_t r0 = 0, r1 = 0, r2 = 0;
            for (size_t l = 0; l < S; l++) {
                uint16_t x = row[l];
                const gf192_t *T = c->lut16_b + l * 512u;
                const gf192_t *e0 = &T[x & 0xFFu];
                const gf192_t *e1 = &T[256u + (x >> 8)];
                r0 ^= e0->w[0] ^ e1->w[0];
                r1 ^= e0->w[1] ^ e1->w[1];
                r2 ^= e0->w[2] ^ e1->w[2];
            }
            c->cur_f[h] = (gf192_t){{r0, r1, r2}};
            gf192_t w = gf192_mul(c->s0_fin, c->v_hi0[h]);
            w = gf192_add(w, gf192_mul(c->s1_fin, c->v_hi1[h]));
            w = gf192_add(w, gf192_mul(c->s2_fin, c->v_hi2[h]));
            c->cur_W[h] = w;
        }
    } else {
        const uint32_t *w32 = (const uint32_t *)c->wit;
        for (size_t h = start; h < end; h++) {
            const uint32_t *row = w32 + h * S;
            uint64_t r0 = 0, r1 = 0, r2 = 0;
            for (size_t l = 0; l < S; l++) {
                uint32_t x = row[l];
                const gf192_t *T = c->lut32 + l * 128u;
                const gf192_t *e0 = &T[0   + (x & 0xFu)];
                const gf192_t *e1 = &T[16  + ((x >> 4) & 0xFu)];
                const gf192_t *e2 = &T[32  + ((x >> 8) & 0xFu)];
                const gf192_t *e3 = &T[48  + ((x >> 12) & 0xFu)];
                const gf192_t *e4 = &T[64  + ((x >> 16) & 0xFu)];
                const gf192_t *e5 = &T[80  + ((x >> 20) & 0xFu)];
                const gf192_t *e6 = &T[96  + ((x >> 24) & 0xFu)];
                const gf192_t *e7 = &T[112 + (x >> 28)];
                r0 ^= e0->w[0] ^ e1->w[0] ^ e2->w[0] ^ e3->w[0] ^ e4->w[0] ^ e5->w[0] ^ e6->w[0] ^ e7->w[0];
                r1 ^= e0->w[1] ^ e1->w[1] ^ e2->w[1] ^ e3->w[1] ^ e4->w[1] ^ e5->w[1] ^ e6->w[1] ^ e7->w[1];
                r2 ^= e0->w[2] ^ e1->w[2] ^ e2->w[2] ^ e3->w[2] ^ e4->w[2] ^ e5->w[2] ^ e6->w[2] ^ e7->w[2];
            }
            c->cur_f[h] = (gf192_t){{r0, r1, r2}};
            gf192_t w = gf192_mul(c->s0_fin, c->v_hi0[h]);
            w = gf192_add(w, gf192_mul(c->s1_fin, c->v_hi1[h]));
            w = gf192_add(w, gf192_mul(c->s2_fin, c->v_hi2[h]));
            c->cur_W[h] = w;
        }
    }
}

/* Parallel LUT builders for GPU Rank-1 projection & fold */
typedef struct {
    const gf192_t *v0;
    const gf192_t *v1;
    gf192_t       *lut0;
    gf192_t       *lut1;
    size_t         count;
    int            mode; /* 0 = nib16 (64), 1 = byte16 (512), 2 = nib32 (128) */
} build_lut_ctx_t;

static void build_lut_worker(int tid, int nt, void *vctx) {
    build_lut_ctx_t *c = (build_lut_ctx_t *)vctx;
    for (size_t i = (size_t)tid; i < c->count; i += (size_t)nt) {
        if (c->mode == 0) {
            build_gf192_nib16(c->v0[i], (gf192_t (*)[16])(c->lut0 + i * 64u));
            if (c->v1) build_gf192_nib16(c->v1[i], (gf192_t (*)[16])(c->lut1 + i * 64u));
        } else if (c->mode == 1) {
            build_gf192_byte16(c->v0[i], c->lut0 + i * 512u, c->lut0 + i * 512u + 256u);
        } else {
            build_gf192_nib32(c->v0[i], (gf192_t (*)[16])(c->lut0 + i * 128u));
            if (c->v1) build_gf192_nib32(c->v1[i], (gf192_t (*)[16])(c->lut1 + i * 128u));
        }
    }
}

typedef struct {
    const gf192_t *P0;
    const gf192_t *P1;
    const gf192_t *va0;
    const gf192_t *va1;
    size_t         s0;
    size_t         n_bhi;
    gf192_t       *G0;
    gf192_t       *G1;
} reduce_proj_ctx_t;

static void reduce_proj_worker(int tid, int nt, void *vctx) {
    reduce_proj_ctx_t *c = (reduce_proj_ctx_t *)vctx;
    for (size_t l = (size_t)tid; l < c->s0; l += (size_t)nt) {
        gf192_t a0 = gf192_zero(), a1 = gf192_zero();
        for (size_t h = 0; h < c->n_bhi; h++) {
            size_t idx = h * c->s0 + l;
            a0 = gf192_add(a0, gf192_mul(c->P0[idx], c->va0[h]));
            if (c->P1) a1 = gf192_add(a1, gf192_mul(c->P1[idx], c->va1[h]));
        }
        c->G0[l] = a0;
        if (c->G1) c->G1[l] = a1;
    }
}

typedef struct {
    const gf192_t *va;
    const gf192_t *vb;
    size_t         n_blo;
    size_t         n_bhi;
    gf192_t       *v_hi;
} expand_vhi_ctx_t;

static void expand_vhi_worker(int tid, int nt, void *vctx) {
    expand_vhi_ctx_t *c = (expand_vhi_ctx_t *)vctx;
    for (size_t h = (size_t)tid; h < c->n_bhi; h += (size_t)nt) {
        gf192_t ah = c->va[h];
        gf192_t *dst = c->v_hi + h * c->n_blo;
        for (size_t l = 0; l < c->n_blo; l++) dst[l] = gf192_mul(ah, c->vb[l]);
    }
}

/* Hybrid GPU Rank-1 Projection: builds compact L2 LUTs on 18T CPU (~0.01ms), runs coalesced GPU kernel (~0.8ms),
 * reduces tiny (n_bhi * s0) output on 18T CPU (~0.03ms)! 100% Bit-Exact! */
static void run_r0_proj_gpu(metal_shared_buf_t *wit_buf, int eb, int mu, int k0,
                            const gf192_t *u0, const gf192_t *u1,
                            whir_gpu_workspace_t *ws,
                            gf192_t *v_hi0_out, gf192_t *v_hi1_out,
                            gf192_t *G0_out, gf192_t *G1_out, int n_threads) {
    size_t s0 = 1ULL << k0;
    int hi_bits = mu - k0;
    int b_lo = (hi_bits >= 18) ? 8 : ((hi_bits >= 14) ? 7 : (hi_bits / 2));
    int b_hi = hi_bits - b_lo;
    size_t n_blo = 1ULL << b_lo;
    size_t n_bhi = 1ULL << b_hi;

    gf192_t vb0[256], vb1[256];
    gf192_t *va0 = (gf192_t *)malloc(n_bhi * sizeof(gf192_t));
    gf192_t *va1 = u1 ? (gf192_t *)malloc(n_bhi * sizeof(gf192_t)) : NULL;

    build_tensor_vec(u0 + k0, b_lo, gf192_one(), vb0);
    build_tensor_vec(u0 + k0 + b_lo, b_hi, gf192_one(), va0);
    if (u1) {
        build_tensor_vec(u1 + k0, b_lo, gf192_one(), vb1);
        build_tensor_vec(u1 + k0 + b_lo, b_hi, gf192_one(), va1);
    }

    /* 1. Build L2 LUTs on 18T CPU (~0.01 ms) */
    build_lut_ctx_t lctx = {
        vb0, u1 ? vb1 : NULL,
        (gf192_t *)metal_buf_ptr(ws->lut_buf[0]),
        u1 ? (gf192_t *)metal_buf_ptr(ws->lut_buf[1]) : NULL,
        n_blo, (eb == 2) ? 0 : 2
    };
    tp_run(build_lut_worker, &lctx, n_threads);

    /* 2. Run coalesced GPU projection kernel (~0.7 - 1.2 ms at 2^28!) */
    metal_r0_proj_run(wit_buf, eb,
                      ws->lut_buf[0], u1 ? ws->lut_buf[1] : NULL,
                      ws->proj_out[0], u1 ? ws->proj_out[1] : NULL,
                      (uint32_t)s0, (uint32_t)k0, (uint32_t)n_blo, (uint32_t)n_bhi);

    /* 3. Reduce P[n_bhi * s0] -> G[s0] AND expand full v_hi[n_hi] on 18T CPU (~0.08 ms!) */
    reduce_proj_ctx_t rctx = {
        (const gf192_t *)metal_buf_ptr(ws->proj_out[0]),
        u1 ? (const gf192_t *)metal_buf_ptr(ws->proj_out[1]) : NULL,
        va0, va1, s0, n_bhi, G0_out, G1_out
    };
    tp_run(reduce_proj_worker, &rctx, n_threads);

    expand_vhi_ctx_t e0 = { va0, vb0, n_blo, n_bhi, v_hi0_out };
    tp_run(expand_vhi_worker, &e0, n_threads);
    if (u1) {
        expand_vhi_ctx_t e1 = { va1, vb1, n_blo, n_bhi, v_hi1_out };
        tp_run(expand_vhi_worker, &e1, n_threads);
    }
    free(va0);
    free(va1);
}

/* CPU cur_W computation callback overlapped with GPU cur_f fold! */
typedef struct {
    const gf192_t *v0, *v1, *v2;
    gf192_t s0, s1, s2;
    gf192_t *cur_W;
    size_t n_hi;
    int n_threads;
} cur_w_ctx_t;

static void cur_w_worker(int tid, int nt, void *vctx) {
    cur_w_ctx_t *c = (cur_w_ctx_t *)vctx;
    size_t start = (c->n_hi * (size_t)tid) / (size_t)nt;
    size_t end   = (c->n_hi * (size_t)(tid + 1)) / (size_t)nt;
    for (size_t h = start; h < end; h++) {
        gf192_t w = gf192_mul(c->s0, c->v0[h]);
        w = gf192_add(w, gf192_mul(c->s1, c->v1[h]));
        w = gf192_add(w, gf192_mul(c->s2, c->v2[h]));
        c->cur_W[h] = w;
    }
}

static void cur_w_cb(void *vctx) {
    cur_w_ctx_t *c = (cur_w_ctx_t *)vctx;
    int nt = (c->n_threads > 1 && c->n_hi >= 2048) ? c->n_threads : 1;
    tp_run(cur_w_worker, c, nt);
}

/* ============================================================================
 * Fast Persistent-Threadpool L1/L2-Blocked GF(2^192) FFT + R1+ Sumcheck Helpers!
 * ============================================================================ */
static inline void gf192_bf_fast(gf192_t *e, gf192_t *o, gf192_t y, size_t n) {
    if (gf192_is_zero(y)) {
        for (size_t i = 0; i < n; i++) o[i] = gf192_add(o[i], e[i]);
        return;
    }
    for (size_t i = 0; i < n; i++) {
        gf192_t oi = o[i];
        gf192_t v0 = gf192_add(e[i], gf192_mul(y, oi));
        e[i] = v0;
        o[i] = gf192_add(v0, oi);
    }
}

/* Fused Replication + First Top Stage (r = dx_k - 1) in parallel -> cuts DRAM copy pass! */
typedef struct {
    const lch_flag192_t *fl;
    int      start_r;
    gf192_t  hc_top;
    const gf192_t *coeffs;
    gf192_t *evals;
    size_t   row_len;
    int      dx_k;
    int      dx_d;
} lch192_rep_top_ctx_t;

static void lch192_rep_top_worker(int tid, int nt, void *vctx) {
    lch192_rep_top_ctx_t *c = (lch192_rep_top_ctx_t *)vctx;
    int r = c->dx_k - 1;
    int fr = c->start_r + r;
    size_t half = 1ULL << r;
    size_t step = half << 1; /* == Mx */
    size_t n_cosets = 1ULL << (c->dx_d - c->dx_k);
    size_t total_pairs = n_cosets * half;
    size_t start = (total_pairs * (size_t)tid) / (size_t)nt;
    size_t end   = (total_pairs * (size_t)(tid + 1)) / (size_t)nt;
    size_t cur = start;
    while (cur < end) {
        size_t b = cur / half;
        size_t off = cur % half;
        size_t take = half - off;
        if (cur + take > end) take = end - cur;
        gf192_t yb = c->hc_top;
        size_t bb = b;
        while (bb) {
            int bit = __builtin_ctzll(bb);
            yb = gf192_add(yb, c->fl->beta[fr][fr + 1 + bit]);
            bb &= bb - 1;
        }
        const gf192_t *ce = c->coeffs + off * c->row_len;
        const gf192_t *co = c->coeffs + (off + half) * c->row_len;
        gf192_t       *de = c->evals  + (b * step + off) * c->row_len;
        gf192_t       *do_ = de + half * c->row_len;
        size_t count = take * c->row_len;
        if (gf192_is_zero(yb)) {
            for (size_t i = 0; i < count; i++) {
                gf192_t ev = ce[i], ov = co[i];
                de[i] = ev;
                do_[i] = gf192_add(ev, ov);
            }
        } else {
            for (size_t i = 0; i < count; i++) {
                gf192_t ev = ce[i], ov = co[i];
                gf192_t v0 = gf192_add(ev, gf192_mul(yb, ov));
                de[i] = v0;
                do_[i] = gf192_add(v0, ov);
            }
        }
        cur += take;
    }
}

typedef struct {
    const lch_flag192_t *fl;
    int      start_r;
    gf192_t  hc[32];
    gf192_t *evals;
    size_t   row_len;
    int      d;
    int      r;
} lch192_tp_top_ctx_t;

static void lch192_tp_top_worker(int tid, int nt, void *vctx) {
    lch192_tp_top_ctx_t *j = (lch192_tp_top_ctx_t *)vctx;
    int r = j->r;
    int fr = j->start_r + r;
    size_t half = 1ULL << r;
    size_t step = half << 1;
    size_t n_blocks = (1ULL << j->d) >> (r + 1);
    size_t total_pairs = n_blocks * half;
    size_t start = (total_pairs * (size_t)tid) / (size_t)nt;
    size_t end   = (total_pairs * (size_t)(tid + 1)) / (size_t)nt;
    size_t cur = start;
    while (cur < end) {
        size_t b = cur / half;
        size_t off = cur % half;
        size_t take = half - off;
        if (cur + take > end) take = end - cur;
        gf192_t yb = j->hc[r];
        size_t bb = b;
        while (bb) {
            int bit = __builtin_ctzll(bb);
            yb = gf192_add(yb, j->fl->beta[fr][fr + 1 + bit]);
            bb &= bb - 1;
        }
        gf192_bf_fast(j->evals + (b * step + off) * j->row_len,
                      j->evals + (b * step + off + half) * j->row_len,
                      yb, take * j->row_len);
        cur += take;
    }
}

typedef struct {
    const lch_flag192_t *fl;
    int      start_r;
    gf192_t  hc[32];
    gf192_t *evals;
    size_t   row_len;
    int      d;
    int      split_r;
    int      y_start_r;
    int      y_bits;
    gf192_t  x_coset_shift;
} lch192_tp_sub_ctx_t;

/* 2-Level Cache-Blocked GF(2^192) Sub-Worker:
 *   Each thread processes an L2-resident chunk (`2^split_r` rows <= 3 MiB),
 *   running upper stages down to `l1_r` in L2 and lower stages `l1_r-1..0` + y-FFT inside 48 KiB L1D! */
static void lch192_run_sub_block(const lch_flag192_t *fl, int start_r, const gf192_t hc[32],
                                 gf192_t *ptr, size_t base, size_t row_len, int r_hi, int r_lo) {
    size_t chunk = 1ULL << r_hi;
    for (int r = r_hi - 1; r >= r_lo; r--) {
        int fr = start_r + r;
        size_t half = 1ULL << r;
        size_t step = half << 1;
        size_t lb_cnt = chunk >> (r + 1);
        size_t b_base = base >> (r + 1);
        gf192_t yb = hc[r];
        size_t bb = b_base;
        while (bb) {
            int bit = __builtin_ctzll(bb);
            yb = gf192_add(yb, fl->beta[fr][fr + 1 + bit]);
            bb &= bb - 1;
        }
        for (size_t lb = 0; lb < lb_cnt; lb++) {
            gf192_bf_fast(ptr + (lb * step) * row_len,
                          ptr + (lb * step + half) * row_len,
                          yb, half * row_len);
            if (lb + 1 < lb_cnt) {
                size_t gb = b_base + lb;
                uint64_t diff = gb ^ (gb + 1);
                while (diff) {
                    int bit = __builtin_ctzll(diff);
                    yb = gf192_add(yb, fl->beta[fr][fr + 1 + bit]);
                    diff &= diff - 1;
                }
            }
        }
    }
}

static void lch192_tp_sub_worker(int tid, int nt, void *vctx) {
    lch192_tp_sub_ctx_t *j = (lch192_tp_sub_ctx_t *)vctx;
    size_t chunk = 1ULL << j->split_r;
    size_t n_chunks = (1ULL << j->d) >> j->split_r;
    size_t row_len = j->row_len;

    /* L1 sub-blocking inside each L2 chunk (48 KiB L1D!) */
    int l1_r = j->split_r;
    while (l1_r > 0 && (1ULL << l1_r) * row_len * 24u > 49152u) l1_r--;
    size_t l1_chunk = 1ULL << l1_r;
    size_t n_l1 = chunk >> l1_r;

    for (size_t c = (size_t)tid; c < n_chunks; c += (size_t)nt) {
        size_t base = c * chunk;
        gf192_t *ptr = j->evals + base * row_len;
        /* Upper stages inside L2 */
        if (j->split_r > l1_r) {
            lch192_run_sub_block(j->fl, j->start_r, j->hc, ptr, base, row_len, j->split_r, l1_r);
        }
        /* Lower stages + optional y-FFT inside L1D */
        for (size_t s1 = 0; s1 < n_l1; s1++) {
            size_t sbase = base + s1 * l1_chunk;
            gf192_t *sptr = ptr + (s1 * l1_chunk) * row_len;
            if (l1_r > 0) {
                lch192_run_sub_block(j->fl, j->start_r, j->hc, sptr, sbase, row_len, l1_r, 0);
            }
            if (j->y_bits > 0) {
                /* Maintain x_cur AND x256_cur = x_cur^256 via 1-XOR Gray code -> ZERO squarings!
                 * Use pre-scaled SOLVE_LC6/LC3 LUT -> ZERO inv_ay multiplications! */
                gf192_t x_cur = j->x_coset_shift;
                gf192_t x256_cur = gf192_frob(j->x_coset_shift, 8);
                size_t xb = sbase;
                while (xb) {
                    int bit = __builtin_ctzll(xb);
                    gf192_t bv = {{X_BASIS_24[bit][0], X_BASIS_24[bit][1], X_BASIS_24[bit][2]}};
                    x_cur = gf192_add(x_cur, bv);
                    x256_cur = gf192_add(x256_cur, g_xbasis_frob8[bit]);
                    xb &= xb - 1;
                }
                const gf192_t (*slv_lut)[256] = (j->y_start_r == 6) ? g_solve_lc6_scaled : g_solve_lc3_scaled;
                for (size_t lx = 0; lx < l1_chunk; lx++) {
                    gf192_t rhs = gf192_mul(x_cur, x256_cur);
                    gf192_t hat_y0 = apply_lut24(slv_lut, rhs);
                    gf192_t hy[8];
                    lch192_tower_coords_from_hat(&FLAG192_Y8, hat_y0, j->y_start_r, j->y_bits, hy);
                    gf192_t *slice = sptr + lx * row_len;
                    for (int r = j->y_bits - 1; r >= 0; r--) {
                        int fr = j->y_start_r + r;
                        size_t half = 1ULL << r;
                        size_t step = half << 1;
                        size_t nb = row_len >> (r + 1);
                        gf192_t yb = hy[r];
                        for (size_t b = 0; b < nb; b++) {
                            gf192_bf_fast(slice + b * step, slice + b * step + half, yb, half);
                            if (b + 1 < nb) {
                                uint32_t diff = (uint32_t)(b ^ (b + 1));
                                while (diff) {
                                    int bit = __builtin_ctz(diff);
                                    yb = gf192_add(yb, FLAG192_Y8.beta[fr][fr + 1 + bit]);
                                    diff &= diff - 1;
                                }
                            }
                        }
                    }
                    if (lx + 1 < l1_chunk) {
                        uint64_t diff = (sbase + lx) ^ (sbase + lx + 1);
                        while (diff) {
                            int bit = __builtin_ctzll(diff);
                            gf192_t bv = {{X_BASIS_24[bit][0], X_BASIS_24[bit][1], X_BASIS_24[bit][2]}};
                            x_cur = gf192_add(x_cur, bv);
                            x256_cur = gf192_add(x256_cur, g_xbasis_frob8[bit]);
                            diff &= diff - 1;
                        }
                    }
                }
            }
        }
    }
}

static void run_lch192_fast(const lch_flag192_t *fl, int start_r, gf192_t hat_c0,
                            int y_start_r, int y_bits, gf192_t x_coset_shift,
                            const gf192_t *coeffs, gf192_t *evals,
                            int dx_k, int dx_d, int n_threads) {
    size_t row_len = 1ULL << y_bits;
    size_t Nx = 1ULL << dx_d;
    int nt = (n_threads > 1 && Nx * row_len >= 4096) ? n_threads : 1;

    gf192_t hc[32];
    if (dx_k > 0) lch192_tower_coords_from_hat(fl, hat_c0, start_r, dx_k, hc);

    /* Choose split_r so L2 chunk <= 3 MiB and >= 64 chunks -> minimizes full-DRAM passes! */
    int split_r = dx_k - 1;
    while (split_r > 0 && ((1ULL << split_r) * row_len * 24u > 3145728u || (dx_d - split_r) < 6)) {
        split_r--;
    }
    if (split_r < 0) split_r = 0;

    if (dx_k > 0) {
        /* Fused parallel replication + top stage r = dx_k - 1 (eliminates full-buffer memcpy!) */
        lch192_rep_top_ctx_t rctx = { fl, start_r, hc[dx_k - 1], coeffs, evals, row_len, dx_k, dx_d };
        tp_run(lch192_rep_top_worker, &rctx, nt);
    } else {
        for (size_t off = 0; off < Nx; off++) memcpy(evals + off * row_len, coeffs, row_len * sizeof(gf192_t));
    }

    for (int r = dx_k - 2; r >= split_r; r--) {
        lch192_tp_top_ctx_t tctx = { fl, start_r, {{0}}, evals, row_len, dx_d, r };
        memcpy(tctx.hc, hc, sizeof(hc));
        tp_run(lch192_tp_top_worker, &tctx, nt);
    }

    lch192_tp_sub_ctx_t sctx = { fl, start_r, {{0}}, evals, row_len, dx_d, split_r, y_start_r, y_bits, x_coset_shift };
    memcpy(sctx.hc, hc, sizeof(hc));
    tp_run(lch192_tp_sub_worker, &sctx, nt);
}

/* Fast persistent-threadpool R1+ OOD evaluation, rank-1 weight batching, and sumcheck! */
typedef struct {
    const gf192_t *f;
    const gf192_t *v_lo;
    const gf192_t *v_hi;
    size_t n_lo, n_hi;
    gf192_t partials[64];
} eval192_ctx_t;

static void eval192_worker(int tid, int nt, void *vctx) {
    eval192_ctx_t *c = (eval192_ctx_t *)vctx;
    size_t start = (c->n_hi * (size_t)tid) / (size_t)nt;
    size_t end   = (c->n_hi * (size_t)(tid + 1)) / (size_t)nt;
    gf192_t acc = gf192_zero();
    for (size_t h = start; h < end; h++) {
        gf192_t inner = gf192_zero();
        const gf192_t *row = c->f + h * c->n_lo;
        for (size_t l = 0; l < c->n_lo; l++) inner = gf192_add(inner, gf192_mul(row[l], c->v_lo[l]));
        acc = gf192_add(acc, gf192_mul(inner, c->v_hi[h]));
    }
    c->partials[tid] = acc;
}

static gf192_t eval_multilin_192_tp(const gf192_t *f, int mu, const gf192_t *u, int n_threads) {
    int lo = mu / 2, hi = mu - lo;
    size_t n_lo = 1ULL << lo, n_hi = 1ULL << hi;
    gf192_t v_lo[4096], v_hi[4096];
    gf192_t *plo = (n_lo <= 4096) ? v_lo : (gf192_t *)malloc(n_lo * sizeof(gf192_t));
    gf192_t *phi = (n_hi <= 4096) ? v_hi : (gf192_t *)malloc(n_hi * sizeof(gf192_t));
    build_tensor_vec(u, lo, gf192_one(), plo);
    build_tensor_vec(u + lo, hi, gf192_one(), phi);
    eval192_ctx_t ctx = { f, plo, phi, n_lo, n_hi, {{0}} };
    int nt = (n_threads > 1 && (1ULL << mu) >= 8192) ? n_threads : 1;
    if (nt > 64) nt = 64;
    tp_run(eval192_worker, &ctx, nt);
    gf192_t res = gf192_zero();
    for (int t = 0; t < nt; t++) res = gf192_add(res, ctx.partials[t]);
    if (plo != v_lo) free(plo);
    if (phi != v_hi) free(phi);
    return res;
}

/* L1-Tiled Rank-1 Weight Batching: precomputes v_lo/v_hi ONCE, then touches W in ONE SINGLE DRAM PASS! */
typedef struct {
    gf192_t       *W;
    size_t         n_lo;
    size_t         n_hi;
    int            n_pts;
    const gf192_t *all_v_lo; /* n_pts * n_lo */
    const gf192_t *all_v_hi; /* n_pts * n_hi */
} add_w_tiled_ctx_t;

static void add_w_tiled_worker(int tid, int nt, void *vctx) {
    add_w_tiled_ctx_t *j = (add_w_tiled_ctx_t *)vctx;
    size_t h_start = (j->n_hi * (size_t)tid) / (size_t)nt;
    size_t h_end   = (j->n_hi * (size_t)(tid + 1)) / (size_t)nt;
    if (h_start >= h_end) return;
    size_t n_lo = j->n_lo;
    size_t n_hi = j->n_hi;
    int n_pts = j->n_pts;

    /* Tile over h in blocks of 4 rows (keeps W slice hot in L1D across ALL n_pts points!) */
    for (size_t h0 = h_start; h0 < h_end; h0 += 4) {
        size_t h1 = (h0 + 4 < h_end) ? (h0 + 4) : h_end;
        for (int p = 0; p < n_pts; p++) {
            const gf192_t *vlo = j->all_v_lo + (size_t)p * n_lo;
            const gf192_t *vhi = j->all_v_hi + (size_t)p * n_hi;
            for (size_t h = h0; h < h1; h++) {
                gf192_t sh = vhi[h];
                gf192_t *dst = j->W + h * n_lo;
                for (size_t l = 0; l < n_lo; l++) {
                    dst[l] = gf192_add(dst[l], gf192_mul(sh, vlo[l]));
                }
            }
        }
    }
}

typedef struct {
    int            lo, hi, n_pts;
    size_t         n_lo, n_hi;
    const gf192_t *scales;
    const gf192_t *u_flat;
    gf192_t       *all_v_lo;
    gf192_t       *all_v_hi;
} build_all_v_ctx_t;

static void build_all_v_worker(int tid, int nt, void *vctx) {
    build_all_v_ctx_t *c = (build_all_v_ctx_t *)vctx;
    for (int p = tid; p < c->n_pts; p += nt) {
        const gf192_t *up = c->u_flat + (size_t)p * 32u;
        build_tensor_vec(up, c->lo, gf192_one(), c->all_v_lo + (size_t)p * c->n_lo);
        build_tensor_vec(up + c->lo, c->hi, c->scales[p], c->all_v_hi + (size_t)p * c->n_hi);
    }
}

static void add_rank1_weights_fast(gf192_t *W, int mu, int n_pts,
                                   const gf192_t *scales, const gf192_t *u_flat, int n_threads) {
    if (n_pts <= 0) return;
    int lo = mu / 2;
    if (lo > 9) lo = 9;
    int hi = mu - lo;
    size_t n_lo = 1ULL << lo, n_hi = 1ULL << hi;
    gf192_t *all_v_lo = (gf192_t *)malloc((size_t)n_pts * n_lo * sizeof(gf192_t));
    gf192_t *all_v_hi = (gf192_t *)malloc((size_t)n_pts * n_hi * sizeof(gf192_t));
    build_all_v_ctx_t bctx = { lo, hi, n_pts, n_lo, n_hi, scales, u_flat, all_v_lo, all_v_hi };
    int nt_b = (n_threads > 1 && n_pts >= 8 && (n_lo + n_hi) >= 128) ? n_threads : 1;
    tp_run(build_all_v_worker, &bctx, nt_b);

    add_w_tiled_ctx_t ctx = { W, n_lo, n_hi, n_pts, all_v_lo, all_v_hi };
    int nt = (n_threads > 1 && ((1ULL << mu) * (size_t)n_pts) >= 32768) ? n_threads : 1;
    tp_run(add_w_tiled_worker, &ctx, nt);
    free(all_v_lo);
    free(all_v_hi);
}

typedef struct {
    const gf192_t *f_in;
    const gf192_t *W_in;
    gf192_t       *f_out;
    gf192_t       *W_out;
    gf192_t        alpha;
    size_t         n_pairs;
    gf192_t        c0[64];
    gf192_t        c1[64];
} sc192_tp_ctx_t;

static void sc192_eval_tp_worker(int tid, int nt, void *vctx) {
    sc192_tp_ctx_t *j = (sc192_tp_ctx_t *)vctx;
    size_t start = (j->n_pairs * (size_t)tid) / (size_t)nt;
    size_t end   = (j->n_pairs * (size_t)(tid + 1)) / (size_t)nt;
    gf192_t c0 = gf192_zero(), c1 = gf192_zero();
    for (size_t m = start; m < end; m++) {
        gf192_t f0 = j->f_in[2 * m], f1 = j->f_in[2 * m + 1];
        gf192_t w0 = j->W_in[2 * m], w1 = j->W_in[2 * m + 1];
        c0 = gf192_add(c0, gf192_mul(f0, w0));
        c1 = gf192_add(c1, gf192_add(gf192_mul(f0, w1), gf192_mul(f1, w0)));
    }
    j->c0[tid] = c0;
    j->c1[tid] = c1;
}

static void sc192_fold_tp_worker(int tid, int nt, void *vctx) {
    sc192_tp_ctx_t *j = (sc192_tp_ctx_t *)vctx;
    size_t start = (j->n_pairs * (size_t)tid) / (size_t)nt;
    size_t end   = (j->n_pairs * (size_t)(tid + 1)) / (size_t)nt;
    gf192_t al = j->alpha;
    for (size_t m = start; m < end; m++) {
        j->f_out[m] = gf192_add(j->f_in[2 * m], gf192_mul(al, j->f_in[2 * m + 1]));
        j->W_out[m] = gf192_add(j->W_in[2 * m], gf192_mul(al, j->W_in[2 * m + 1]));
    }
}

/* ============================================================================
 * Workspace Creation / Destruction (Minimum Peak RSS Ping-Pong Unified Memory!)
 * ============================================================================ */
static size_t max_r1_cw_bytes(const whir_bin_cfg_t *cfg) {
    size_t max_b = 64;
    for (int rnd = 1; rnd < cfg->n_rounds; rnd++) {
        size_t b = (1ULL << cfg->logN[rnd]) * sizeof(gf192_t);
        if (b > max_b) max_b = b;
    }
    return max_b;
}

static size_t max_r0_top_bytes(const whir_bin_cfg_t *cfg) {
    size_t n_leaves = 1ULL << (cfg->logN[0] - cfg->log_s[0]);
    size_t sub = 64;
    if (cfg->kind == BIN_PROTO_AG16 && cfg->logN0 == 20) sub = 32;
    size_t n_sub = n_leaves / sub;
    if (n_sub < 1) n_sub = 1;
    return 2u * n_sub * 32u;
}

static size_t max_r1_top_bytes(const whir_bin_cfg_t *cfg) {
    size_t max_b = 65536;
    for (int rnd = 1; rnd < cfg->n_rounds; rnd++) {
        size_t nl = 1ULL << (cfg->logN[rnd] - cfg->log_s[rnd]);
        size_t leaf_b = (1ULL << cfg->log_s[rnd]) * 24u;
        int use_gpu = (nl >= 4096 && (nl * leaf_b) >= (8ULL * 1024ULL * 1024ULL) &&
                       (leaf_b & 63u) == 0 && leaf_b <= 1024);
        size_t b = use_gpu ? (2u * (nl / 64u) * 32u) : (2u * nl * 32u);
        if (b > max_b) max_b = b;
    }
    return max_b;
}

whir_gpu_workspace_t *whir_gpu_workspace_create(const whir_bin_cfg_t *cfg) {
    init_emb_pows();
    whir_gpu_workspace_t *ws = (whir_gpu_workspace_t *)calloc(1, sizeof(whir_gpu_workspace_t));
    ws->cfg = *cfg;
    size_t base_eb = (cfg->kind == BIN_PROTO_BINIUS32) ? 4u : 2u;
    size_t r0_cw_b = (1ULL << cfg->logN[0]) * base_eb;
    size_t r1_cw_b = max_r1_cw_bytes(cfg);

    size_t t0_b = max_r0_top_bytes(cfg);
    size_t t1_b = max_r1_top_bytes(cfg);
    /* Slot 0 is reused by even rounds R2, R4, ..., so size it for max(t0_b, t1_b)! */
    if (t1_b > t0_b) t0_b = t1_b;

    ws->cw_buf[0]  = metal_buf_alloc(r0_cw_b);
    ws->cw_buf[1]  = metal_buf_alloc(r1_cw_b);
    ws->top_buf[0] = metal_buf_alloc(t0_b);
    ws->top_buf[1] = metal_buf_alloc(t1_b);

    size_t M1 = 1ULL << cfg->logM[1];
    if (M1 < 64) M1 = 64;
    ws->M1 = M1;
    ws->f_shared = metal_buf_alloc(M1 * sizeof(gf192_t));
    ws->f_buf[0] = (gf192_t *)metal_buf_ptr(ws->f_shared);
    ws->W_buf[0] = (gf192_t *)aligned_alloc(64, M1 * sizeof(gf192_t));
    for (int i = 0; i < 3; i++) {
        ws->v_hi_buf[i] = (gf192_t *)aligned_alloc(64, M1 * sizeof(gf192_t));
    }
    /* Reuse v_hi_buf[1..2] (dead after Round 0) as ping-pong f_buf[1], W_buf[1] -> saves 12..48 MiB RSS! */
    ws->f_buf[1] = ws->v_hi_buf[1];
    ws->W_buf[1] = ws->v_hi_buf[2];

    /* Compact shared GPU LUT & partial output buffers for GPU Rank-1 projection & fold (N >= 2^24) */
    size_t lut_bytes = (cfg->logN0 >= 24) ? (128u * 512u * sizeof(gf192_t)) : 65536u;
    size_t proj_bytes = (cfg->logN0 >= 28) ? (131072u * sizeof(gf192_t))
                      : ((cfg->logN0 >= 24) ? (32768u * sizeof(gf192_t)) : 65536u);
    ws->lut_buf[0]  = metal_buf_alloc(lut_bytes);
    ws->lut_buf[1]  = metal_buf_alloc(lut_bytes);
    ws->proj_out[0] = metal_buf_alloc(proj_bytes);
    ws->proj_out[1] = metal_buf_alloc(proj_bytes);
    return ws;
}

void whir_gpu_workspace_destroy(whir_gpu_workspace_t *ws) {
    if (!ws) return;
    metal_buf_free(ws->cw_buf[0]);
    metal_buf_free(ws->cw_buf[1]);
    metal_buf_free(ws->top_buf[0]);
    metal_buf_free(ws->top_buf[1]);
    metal_buf_free(ws->f_shared);
    metal_buf_free(ws->lut_buf[0]);
    metal_buf_free(ws->lut_buf[1]);
    metal_buf_free(ws->proj_out[0]);
    metal_buf_free(ws->proj_out[1]);
    free(ws->W_buf[0]);
    for (int i = 0; i < 3; i++) free(ws->v_hi_buf[i]);
    free(ws);
}

/* ============================================================================
 * COMPLETE END-TO-END METAL GPU + ZERO-COPY HYBRID PROVER!
 * ============================================================================ */
void whir_gpu_prove_ex(const whir_bin_cfg_t *cfg,
                       metal_shared_buf_t *wit_buf,
                       const whir_bin_stmt_t *stmt,
                       whir_gpu_workspace_t *ws_in,
                       int n_threads,
                       int enable_overlap,
                       int use_gpu_pow,
                       int r0_sc_mode,
                       whir_proof_t *proof_out,
                       whir_gpu_metrics_t *m) {
    init_emb_pows();
    memset(proof_out, 0, sizeof(*proof_out));
    memset(m, 0, sizeof(*m));
    double t_total0 = now_ms();

    /* Cold allocation if ws_in == NULL */
    whir_gpu_workspace_t *ws = ws_in;
    int owns_ws = 0;
    if (!ws) {
        double ta0 = now_ms();
        ws = whir_gpu_workspace_create(cfg);
        m->alloc_ms = now_ms() - ta0;
        owns_ws = 1;
    }

    fs_tr_t tr;
    fs_init_g(&tr, cfg, stmt);

    int base_eb = (cfg->kind == BIN_PROTO_BINIUS32) ? 4 : 2;
    int R = cfg->n_rounds;

    /* Worst-case Table 12 byte tracking */
    size_t leaf_bytes_tot = 0, wc_mrkl_b = 0, sc_ood_root_b = 0;
    for (int rnd = 0; rnd < R; rnd++) {
        int h = cfg->logN[rnd] - cfg->log_s[rnd];
        size_t eb = (rnd == 0) ? (size_t)base_eb : 24u;
        size_t s = 1ULL << cfg->log_s[rnd];
        size_t wc_h = merkle_dedup_worst_case(h, (size_t)cfg->q[rnd]);
        leaf_bytes_tot += (size_t)cfg->q[rnd] * s * eb;
        m->wc_merkle_hashes += wc_h;
        wc_mrkl_b += wc_h * 32u;
        sc_ood_root_b += 32u + (size_t)(2 * cfg->log_s[rnd] + 2) * 24u;
    }
    size_t fin_poly_b = (1ULL << cfg->logM_fin) * 24u;
    m->proof_bytes_table12_wc = leaf_bytes_tot + wc_mrkl_b + sc_ood_root_b + fin_poly_b;

    /* ========================================================================
     * ROUND 0: GPU Fused AG-FFT + BLAKE3 Merkle OVERLAPPED with CPU G_0!
     * ======================================================================== */
    g_round_dom_t dom0 = describe_round_g(cfg, 0);
    int k0 = cfg->log_s[0];
    size_t s0 = 1ULL << k0;
    size_t n_hi0 = 1ULL << (cfg->logM0 - k0);
    const void *wit_ptr = metal_buf_ptr(wit_buf);

    compact_merkle_t prev_mt;
    memset(&prev_mt, 0, sizeof(prev_mt));

    double t_r0_start = now_ms();
    metal_async_job_t *gpu_r0 = metal_r0_submit((int)cfg->kind, cfg->logM0, cfg->logN0, k0,
                                                wit_buf, ws->cw_buf[0], ws->top_buf[0], &prev_mt);

    gf192_t G0[128], G1[128], G2[128];
    double t_g0_start = now_ms();
    if (enable_overlap) {
        /* OVERLAPPED EXECUTION: 18-core ARM64 computes G_0 while 20-core Metal GPU computes R0 FFT+Merkle! */
        run_r0_proj(wit_ptr, base_eb, cfg->logM0, k0, stmt->z_init, NULL,
                    ws->v_hi_buf[0], NULL, G0, NULL, n_threads);
    }
    double t_g0_done = now_ms();

    metal_r0_wait_and_finish(gpu_r0, &prev_mt);
    double t_r0_done = now_ms();
    m->r0_gpu_submit_wait_ms = t_r0_done - t_r0_start;
    if (enable_overlap) {
        m->r0_overlap_saved_ms = t_g0_done - t_g0_start;
    }

    const uint8_t *root0 = compact_merkle_root(&prev_mt);
    pbuf_write_g(proof_out, root0, 32);
    fs_absorb_g(&tr, root0, 32);

    /* Sample 2 OOD points, compute G_1 & G_2 (and G_0 if not overlapped!) -> free OOD evaluations! */
    double t_sc0 = now_ms();
    int use_gpu_r0_sc = (r0_sc_mode < 0) ? (cfg->logN0 >= 24) : (r0_sc_mode != 0);
    if (!enable_overlap) {
        if (use_gpu_r0_sc) {
            run_r0_proj_gpu(wit_buf, base_eb, cfg->logM0, k0, stmt->z_init, NULL, ws,
                            ws->v_hi_buf[0], NULL, G0, NULL, n_threads);
        } else {
            run_r0_proj(wit_ptr, base_eb, cfg->logM0, k0, stmt->z_init, NULL,
                        ws->v_hi_buf[0], NULL, G0, NULL, n_threads);
        }
    }
    gf192_t ood_u0[2][32];
    for (int o = 0; o < 2; o++) sample_ood_point_g(&tr, cfg, &dom0, ood_u0[o]);

    if (use_gpu_r0_sc) {
        run_r0_proj_gpu(wit_buf, base_eb, cfg->logM0, k0, ood_u0[0], ood_u0[1], ws,
                        ws->v_hi_buf[1], ws->v_hi_buf[2], G1, G2, n_threads);
    } else {
        run_r0_proj(wit_ptr, base_eb, cfg->logM0, k0, ood_u0[0], ood_u0[1],
                    ws->v_hi_buf[1], ws->v_hi_buf[2], G1, G2, n_threads);
    }

    gf192_t vlo0[128], vlo1[128], vlo2[128];
    build_tensor_vec(stmt->z_init, k0, gf192_one(), vlo0);
    build_tensor_vec(ood_u0[0],    k0, gf192_one(), vlo1);
    build_tensor_vec(ood_u0[1],    k0, gf192_one(), vlo2);

    /* OOD answers directly from G1, G2 in 1 microsecond! */
    gf192_t ood_y0[2] = { gf192_zero(), gf192_zero() };
    for (size_t l = 0; l < s0; l++) {
        ood_y0[0] = gf192_add(ood_y0[0], gf192_mul(G1[l], vlo1[l]));
        ood_y0[1] = gf192_add(ood_y0[1], gf192_mul(G2[l], vlo2[l]));
    }
    proof_out->off_ood0 = proof_out->len;
    pbuf_write_g(proof_out, ood_y0, 2 * sizeof(gf192_t));
    fs_absorb_g(&tr, ood_y0, 2 * sizeof(gf192_t));

    gf192_t gamma0 = fs_squeeze_gf192_g(&tr);
    gf192_t gamma0_sq = gf192_mul(gamma0, gamma0);

    /* Scale G1 by gamma0 and G2 by gamma0^2 */
    for (size_t l = 0; l < s0; l++) {
        G1[l] = gf192_mul(G1[l], gamma0);
        G2[l] = gf192_mul(G2[l], gamma0_sq);
    }

    /* ALL k0 Round-0 Sumcheck rounds in ~3 microseconds strictly on 128-element G0, G1, G2! */
    gf192_t prev_alphas[16];
    size_t cur_len = s0;
    for (int j = 0; j < k0; j++) {
        size_t pairs = cur_len >> 1;
        gf192_t c0 = gf192_zero(), c1 = gf192_zero();
        for (size_t idx = 0; idx < pairs; idx++) {
            size_t e = 2 * idx, o = 2 * idx + 1;
            c0 = gf192_add(c0, gf192_mul(G0[e], vlo0[e]));
            c0 = gf192_add(c0, gf192_mul(G1[e], vlo1[e]));
            c0 = gf192_add(c0, gf192_mul(G2[e], vlo2[e]));

            c1 = gf192_add(c1, gf192_add(gf192_mul(G0[e], vlo0[o]), gf192_mul(G0[o], vlo0[e])));
            c1 = gf192_add(c1, gf192_add(gf192_mul(G1[e], vlo1[o]), gf192_mul(G1[o], vlo1[e])));
            c1 = gf192_add(c1, gf192_add(gf192_mul(G2[e], vlo2[o]), gf192_mul(G2[o], vlo2[e])));
        }
        gf192_t sc_pair[2] = { c0, c1 };
        if (j == 0) proof_out->off_sc0 = proof_out->len;
        pbuf_write_g(proof_out, sc_pair, sizeof(sc_pair));
        fs_absorb_g(&tr, sc_pair, sizeof(sc_pair));

        gf192_t al = fs_squeeze_gf192_g(&tr);
        prev_alphas[j] = al;

        for (size_t idx = 0; idx < pairs; idx++) {
            size_t e = 2 * idx, o = 2 * idx + 1;
            G0[idx]   = gf192_add(G0[e],   gf192_mul(al, G0[o]));
            G1[idx]   = gf192_add(G1[e],   gf192_mul(al, G1[o]));
            G2[idx]   = gf192_add(G2[e],   gf192_mul(al, G2[o]));
            vlo0[idx] = gf192_add(vlo0[e], gf192_mul(al, vlo0[o]));
            vlo1[idx] = gf192_add(vlo1[e], gf192_mul(al, vlo1[o]));
            vlo2[idx] = gf192_add(vlo2[e], gf192_mul(al, vlo2[o]));
        }
        cur_len = pairs;
    }

    /* Single-pass GPU 2-byte/nibble LUT fold of witness -> cur_f (0.57ms at 2^28!)
     * OVERLAPPED with 18T CPU cur_W computation! */
    gf192_t A_vec[128];
    build_tensor_vec(prev_alphas, k0, gf192_one(), A_vec);
    int fw_slot = 0;

    if (use_gpu_r0_sc) {
        build_lut_ctx_t flctx = {
            A_vec, NULL, (gf192_t *)metal_buf_ptr(ws->lut_buf[0]), NULL,
            s0, (base_eb == 2) ? 1 : 2
        };
        tp_run(build_lut_worker, &flctx, n_threads);

        cur_w_ctx_t wcb = {
            ws->v_hi_buf[0], ws->v_hi_buf[1], ws->v_hi_buf[2],
            vlo0[0], gf192_mul(gamma0, vlo1[0]), gf192_mul(gamma0_sq, vlo2[0]),
            ws->W_buf[fw_slot], n_hi0, n_threads
        };
        metal_r0_fold_submit_and_run(wit_buf, base_eb, ws->lut_buf[0], ws->f_shared,
                                     (uint32_t)s0, (uint32_t)n_hi0, cur_w_cb, &wcb);
    } else {
        gf192_t *lut16_b = NULL, *lut32 = NULL;
        if (base_eb == 2) {
            lut16_b = (gf192_t *)malloc(s0 * 512u * sizeof(gf192_t));
            for (size_t l = 0; l < s0; l++) {
                build_gf192_byte16(A_vec[l], lut16_b + l * 512u, lut16_b + l * 512u + 256u);
            }
        } else {
            lut32 = (gf192_t *)malloc(s0 * 128u * sizeof(gf192_t));
            for (size_t l = 0; l < s0; l++) build_gf192_nib32(A_vec[l], (gf192_t (*)[16])(lut32 + l * 128u));
        }
        r0_fold_ctx_t fctx = {
            wit_ptr, base_eb, s0, n_hi0, lut16_b, lut32,
            ws->v_hi_buf[0], ws->v_hi_buf[1], ws->v_hi_buf[2],
            vlo0[0], gf192_mul(gamma0, vlo1[0]), gf192_mul(gamma0_sq, vlo2[0]),
            ws->f_buf[fw_slot], ws->W_buf[fw_slot]
        };
        int nt_f0 = (n_threads > 1 && n_hi0 >= 1024) ? n_threads : 1;
        tp_run(r0_fold_worker, &fctx, nt_f0);
        free(lut16_b);
        free(lut32);
    }
    m->r0_sc_fold_ms = now_ms() - t_sc0;

    /* Track ping-pong codeword & compact Merkle slot: Round 0 is in slot 0 */
    int prev_cw_slot = 0;
    g_round_dom_t prev_dom = dom0;
    int prev_eb = base_eb;
    size_t pow_nonce_bytes = 0;

    gf192_t batch_scales[256];
    gf192_t batch_u[256 * 32];

    /* ========================================================================
     * ROUNDS 1 .. R - 1: L2-Blocked 18T GF(2^192) FFT + Zero-Copy GPU BLAKE3 Merkle!
     * ======================================================================== */
    for (int rnd = 1; rnd < R; rnd++) {
        g_round_dom_t dom = describe_round_g(cfg, rnd);
        size_t N_i = 1ULL << cfg->logN[rnd];
        int k_i = cfg->log_s[rnd];
        size_t s_i = 1ULL << k_i;
        size_t n_leaves = N_i >> k_i;
        int cur_cw_slot = (rnd & 1); /* R1 -> slot 1, R2 -> slot 0 (reuses freed R0!), R3 -> slot 1, ... */

        /* 1. Encode GF(2^192) codeword directly into zero-copy shared cw_buf[cur_cw_slot] */
        double t0 = now_ms();
        gf192_t *cw_ptr = (gf192_t *)metal_buf_ptr(ws->cw_buf[cur_cw_slot]);
        if (dom.is_ag_quot) {
            gf192_t hat_x0 = lch192_eval_hat_L(&FLAG192_X, dom.x_coset_raw, 0);
            run_lch192_fast(&FLAG192_X, 0, hat_x0, dom.y1_start_r, dom.y1_bits, dom.x_coset_raw,
                            ws->f_buf[fw_slot], cw_ptr, dom.x_k, dom.x_d, n_threads);
        } else {
            run_lch192_fast(dom.x_flag, dom.x_start_r, dom.hat_x_coset, 0, 0, gf192_zero(),
                            ws->f_buf[fw_slot], cw_ptr, dom.x_k, dom.x_d, n_threads);
        }
        m->later_fft_ms += now_ms() - t0;

        /* 2. Zero-Copy Metal GPU BLAKE3 Merkle directly over shared cw_buf[cur_cw_slot]! */
        t0 = now_ms();
        compact_merkle_t cur_mt;
        metal_merkle_build_shared(ws->cw_buf[cur_cw_slot], ws->top_buf[cur_cw_slot],
                                  n_leaves, s_i * 24u, &cur_mt);
        m->later_merkle_ms += now_ms() - t0;

        const uint8_t *root = compact_merkle_root(&cur_mt);
        pbuf_write_g(proof_out, root, 32);
        fs_absorb_g(&tr, root, 32);

        /* 3. Sample 2 OOD points & evaluate */
        double t_sc = now_ms();
        gf192_t ood_u[2][32], ood_y[2];
        for (int o = 0; o < 2; o++) {
            sample_ood_point_g(&tr, cfg, &dom, ood_u[o]);
            ood_y[o] = eval_multilin_192_tp(ws->f_buf[fw_slot], cfg->logM[rnd], ood_u[o], n_threads);
        }
        pbuf_write_g(proof_out, ood_y, 2 * sizeof(gf192_t));
        fs_absorb_g(&tr, ood_y, 2 * sizeof(gf192_t));
        m->later_sc_fold_ms += now_ms() - t_sc;

        /* 4. Deterministic Minimum-Nonce PoW */
        double t_pow = now_ms();
        uint64_t nonce = grind_pow_det(&tr, cfg->pow_bits, n_threads, use_gpu_pow);
        m->pow_ms += now_ms() - t_pow;
        if (cfg->pow_bits > 0) {
            if (rnd == 1) proof_out->off_pow0 = proof_out->len;
            pbuf_write_g(proof_out, &nonce, 8);
            pow_nonce_bytes += 8;
        }

        /* 5. Sample prev round's queries & open prev_mt (compact bit-exact opener!) */
        double t_op = now_ms();
        int q_prev = cfg->q[rnd - 1];
        uint32_t prev_nleaves = (uint32_t)(1ULL << (cfg->logN[rnd - 1] - cfg->log_s[rnd - 1]));
        uint32_t q_idx[256];
        for (int t = 0; t < q_prev; t++) q_idx[t] = fs_squeeze_index_g(&tr, prev_nleaves - 1u);

        size_t prev_leaf_B = (1ULL << cfg->log_s[rnd - 1]) * (size_t)prev_eb;
        const uint8_t *prev_cw_bytes = (const uint8_t *)metal_buf_ptr(ws->cw_buf[prev_cw_slot]);
        if (rnd == 1) proof_out->off_leaf0 = proof_out->len;
        for (int t = 0; t < q_prev; t++) {
            pbuf_write_g(proof_out, prev_cw_bytes + (size_t)q_idx[t] * prev_leaf_B, prev_leaf_B);
        }
        size_t max_sibs = merkle_dedup_worst_case(prev_mt.height, (size_t)q_prev) + 16;
        uint8_t sib_stack[4096 * 32];
        uint8_t *sib_buf = (max_sibs <= 4096) ? sib_stack : (uint8_t *)malloc(max_sibs * 32u);
        size_t n_sibs = compact_merkle_open_dedup(&prev_mt, prev_cw_bytes, prev_leaf_B,
                                                  q_idx, (size_t)q_prev, sib_buf, max_sibs, n_threads);
        if (rnd == 1) proof_out->off_sib0 = proof_out->len;
        pbuf_write_g(proof_out, sib_buf, n_sibs * 32u);
        if (sib_buf != sib_stack) free(sib_buf);
        m->actual_merkle_hashes += n_sibs;
        m->open_ser_ms += now_ms() - t_op;

        /* 6. Fold opened prev leaves -> shift constraints & batch into cur_W */
        double t_sc1 = now_ms();
        gf192_t gamma = fs_squeeze_gf192_g(&tr);
        gf192_t gpow = gamma;
        batch_scales[0] = gpow;
        memcpy(batch_u + 0 * 32, ood_u[0], (size_t)cfg->logM[rnd] * sizeof(gf192_t));
        gpow = gf192_mul(gpow, gamma);
        batch_scales[1] = gpow;
        memcpy(batch_u + 1 * 32, ood_u[1], (size_t)cfg->logM[rnd] * sizeof(gf192_t));
        int n_batch = 2;
        for (int t = 0; t < q_prev; t++) {
            gpow = gf192_mul(gpow, gamma);
            const uint8_t *lp = prev_cw_bytes + (size_t)q_idx[t] * prev_leaf_B;
            gf192_t u_sh[32];
            (void)fold_round_leaf_g(cfg, rnd - 1, &prev_dom, q_idx[t], lp, prev_alphas, u_sh);
            batch_scales[n_batch] = gpow;
            memcpy(batch_u + (size_t)n_batch * 32, u_sh, (size_t)cfg->logM[rnd] * sizeof(gf192_t));
            n_batch++;
        }
        add_rank1_weights_fast(ws->W_buf[fw_slot], cfg->logM[rnd], n_batch, batch_scales, batch_u, n_threads);

        /* 7. Run k_i Sumcheck & Folding rounds using ping-pong f_buf / W_buf (ZERO malloc!) */
        int cur_mu = cfg->logM[rnd];
        gf192_t round_alphas[16];
        for (int j = 0; j < k_i; j++) {
            size_t n_pairs = 1ULL << (cur_mu - 1);
            int nt_sc = (n_threads > 1 && n_pairs >= 4096) ? n_threads : 1;
            if (nt_sc > 64) nt_sc = 64;
            int next_slot = fw_slot ^ 1;
            sc192_tp_ctx_t sctx;
            sctx.f_in = ws->f_buf[fw_slot]; sctx.W_in = ws->W_buf[fw_slot];
            sctx.f_out = ws->f_buf[next_slot]; sctx.W_out = ws->W_buf[next_slot];
            sctx.n_pairs = n_pairs;
            tp_run(sc192_eval_tp_worker, &sctx, nt_sc);
            gf192_t c0 = gf192_zero(), c1 = gf192_zero();
            for (int t = 0; t < nt_sc; t++) {
                c0 = gf192_add(c0, sctx.c0[t]);
                c1 = gf192_add(c1, sctx.c1[t]);
            }
            gf192_t sc_pair[2] = { c0, c1 };
            pbuf_write_g(proof_out, sc_pair, sizeof(sc_pair));
            fs_absorb_g(&tr, sc_pair, sizeof(sc_pair));

            gf192_t al = fs_squeeze_gf192_g(&tr);
            round_alphas[j] = al;
            sctx.alpha = al;
            tp_run(sc192_fold_tp_worker, &sctx, nt_sc);

            fw_slot = next_slot;
            cur_mu--;
        }
        m->later_sc_fold_ms += now_ms() - t_sc1;

        prev_cw_slot = cur_cw_slot;
        prev_mt = cur_mt;
        prev_dom = dom;
        prev_eb = 24;
        memcpy(prev_alphas, round_alphas, sizeof(round_alphas));
    }

    /* ========================================================================
     * FINAL ROUND: Write f_fin, grind final deterministic PoW, open last tree!
     * ======================================================================== */
    size_t M_fin = 1ULL << cfg->logM_fin;
    proof_out->off_fin0 = proof_out->len;
    pbuf_write_g(proof_out, ws->f_buf[fw_slot], M_fin * sizeof(gf192_t));
    fs_absorb_g(&tr, ws->f_buf[fw_slot], M_fin * sizeof(gf192_t));

    double t_pow = now_ms();
    uint64_t fin_nonce = grind_pow_det(&tr, cfg->pow_bits, n_threads, use_gpu_pow);
    m->pow_ms += now_ms() - t_pow;
    if (cfg->pow_bits > 0) {
        pbuf_write_g(proof_out, &fin_nonce, 8);
        pow_nonce_bytes += 8;
    }

    double t_op = now_ms();
    int last = R - 1;
    int q_last = cfg->q[last];
    uint32_t last_nleaves = (uint32_t)(1ULL << (cfg->logN[last] - cfg->log_s[last]));
    uint32_t q_idx[256];
    for (int t = 0; t < q_last; t++) q_idx[t] = fs_squeeze_index_g(&tr, last_nleaves - 1u);

    size_t last_leaf_B = (1ULL << cfg->log_s[last]) * (size_t)prev_eb;
    const uint8_t *last_cw_bytes = (const uint8_t *)metal_buf_ptr(ws->cw_buf[prev_cw_slot]);
    for (int t = 0; t < q_last; t++) {
        pbuf_write_g(proof_out, last_cw_bytes + (size_t)q_idx[t] * last_leaf_B, last_leaf_B);
    }
    size_t max_sibs = merkle_dedup_worst_case(prev_mt.height, (size_t)q_last) + 16;
    uint8_t sib_stack[4096 * 32];
    uint8_t *sib_buf = (max_sibs <= 4096) ? sib_stack : (uint8_t *)malloc(max_sibs * 32u);
    size_t n_sibs = compact_merkle_open_dedup(&prev_mt, last_cw_bytes, last_leaf_B,
                                              q_idx, (size_t)q_last, sib_buf, max_sibs, n_threads);
    pbuf_write_g(proof_out, sib_buf, n_sibs * 32u);
    if (sib_buf != sib_stack) free(sib_buf);
    m->actual_merkle_hashes += n_sibs;
    m->open_ser_ms += now_ms() - t_op;

    if (owns_ws) {
        whir_gpu_workspace_destroy(ws);
    }

    m->total_prove_ms = now_ms() - t_total0;
    m->proof_bytes_actual = proof_out->len;
    m->proof_bytes_payload_only = proof_out->len - pow_nonce_bytes;
    compute_sha256(proof_out->data, proof_out->len, m->proof_sha256);
}

void whir_gpu_prove(const whir_bin_cfg_t *cfg,
                    metal_shared_buf_t *wit_buf,
                    const whir_bin_stmt_t *stmt,
                    whir_gpu_workspace_t *ws_in,
                    int n_threads,
                    int enable_overlap,
                    int use_gpu_pow,
                    whir_proof_t *proof_out,
                    whir_gpu_metrics_t *m) {
    whir_gpu_prove_ex(cfg, wit_buf, stmt, ws_in, n_threads, enable_overlap, use_gpu_pow, -1, proof_out, m);
}
