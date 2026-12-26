#include "whir_binary.h"
#include "ag_constants.h"
#include "blake3.h"
#include <pthread.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static double now_ms(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec * 1000.0 + (double)ts.tv_nsec * 1e-6;
}

/* ============================================================================
 * Fiat-Shamir BLAKE3 Sponge Transcript + PoW Grinder
 * ============================================================================ */
typedef struct {
    uint8_t  state[32];
    uint64_t squeeze_ctr;
} fs_transcript_t;

static void fs_init(fs_transcript_t *tr, const char *domain_sep,
                    const whir_bin_cfg_t *cfg, const whir_bin_stmt_t *stmt) {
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

static void fs_absorb(fs_transcript_t *tr, const void *data, size_t len) {
    b3_hasher_t h;
    b3_hasher_init(&h);
    b3_hasher_update(&h, tr->state, 32);
    b3_hasher_update(&h, data, len);
    b3_hasher_finalize(&h, tr->state);
    tr->squeeze_ctr = 0;
}

static void fs_squeeze_bytes(fs_transcript_t *tr, uint8_t *out, size_t len) {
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

static gf192_t fs_squeeze_gf192(fs_transcript_t *tr) {
    gf192_t r;
    fs_squeeze_bytes(tr, (uint8_t *)&r, 24);
    return r;
}

/* Sample x in F_{2^96} = span(X_BASIS_24[0..15]...) -> wait: any linear comb of X_BASIS_24
 * is in F_{2^96}, or even simpler: for any z in GF(2^192), z ^ z^{2^96} is ALWAYS in F_{2^96}!!
 * Check: (z + z^{2^96})^{2^96} = z^{2^96} + z^{2^192} = z^{2^96} + z!
 * That's uniform over ALL of F_{2^96} (2^96 points!) in just 96 squarings (~0.6 us)! */
static gf192_t fs_squeeze_f96(fs_transcript_t *tr) {
    gf192_t z = fs_squeeze_gf192(tr);
    return gf192_add(z, gf192_frob(z, 96));
}

static uint32_t fs_squeeze_index(fs_transcript_t *tr, uint32_t mask) {
    uint32_t v;
    fs_squeeze_bytes(tr, (uint8_t *)&v, 4);
    return v & mask;
}

static inline int check_pow_digest(const uint8_t d[32], int pow_bits) {
    if (pow_bits <= 0) return 1;
    uint32_t v = ((uint32_t)d[0]) | ((uint32_t)d[1] << 8) |
                 ((uint32_t)d[2] << 16) | ((uint32_t)d[3] << 24);
    uint32_t mask = (pow_bits >= 32) ? 0xFFFFFFFFu : ((1u << pow_bits) - 1u);
    return (v & mask) == 0;
}

#include <stdatomic.h>

typedef struct {
    const uint8_t *state;
    int            pow_bits;
    int            tid;
    int            n_threads;
    atomic_int    *found;
    uint64_t       winning_nonce;
    int            did_find;
} pow_job_t;

static void *pow_worker(void *arg) {
    pow_job_t *j = (pow_job_t *)arg;
    uint8_t msg[40], d[32];
    memcpy(msg, j->state, 32);
    uint64_t step = (uint64_t)j->n_threads;
    for (uint64_t nonce = (uint64_t)j->tid; ; nonce += step) {
        if ((nonce & 1023ULL) == (uint64_t)j->tid && atomic_load_explicit(j->found, memory_order_relaxed)) {
            return NULL;
        }
        memcpy(msg + 32, &nonce, 8);
        b3_hash_leaf(msg, 40, d);
        if (check_pow_digest(d, j->pow_bits)) {
            atomic_store_explicit(j->found, 1, memory_order_relaxed);
            j->winning_nonce = nonce;
            j->did_find = 1;
            return NULL;
        }
    }
}

static uint64_t fs_grind_pow(fs_transcript_t *tr, int pow_bits, int n_threads) {
    if (pow_bits <= 0) return 0;
    if (n_threads <= 1 || pow_bits < 12) {
        uint8_t msg[40];
        memcpy(msg, tr->state, 32);
        for (uint64_t nonce = 0;; nonce++) {
            memcpy(msg + 32, &nonce, 8);
            uint8_t d[32];
            b3_hash_leaf(msg, 40, d);
            if (check_pow_digest(d, pow_bits)) {
                fs_absorb(tr, &nonce, 8);
                return nonce;
            }
        }
    }
    int nt = n_threads > 64 ? 64 : n_threads;
    pthread_t ths[64];
    pow_job_t jobs[64];
    atomic_int found = 0;
    for (int t = 0; t < nt; t++) {
        jobs[t] = (pow_job_t){tr->state, pow_bits, t, nt, &found, 0, 0};
    }
    for (int t = 1; t < nt; t++) pthread_create(&ths[t], NULL, pow_worker, &jobs[t]);
    pow_worker(&jobs[0]);
    for (int t = 1; t < nt; t++) pthread_join(ths[t], NULL);
    uint64_t winner = 0;
    for (int t = 0; t < nt; t++) {
        if (jobs[t].did_find) { winner = jobs[t].winning_nonce; break; }
    }
    fs_absorb(tr, &winner, 8);
    return winner;
}

static int fs_verify_pow(fs_transcript_t *tr, uint64_t nonce, int pow_bits) {
    if (pow_bits <= 0) return 1;
    uint8_t msg[40], d[32];
    memcpy(msg, tr->state, 32);
    memcpy(msg + 32, &nonce, 8);
    b3_hash_leaf(msg, 40, d);
    if (!check_pow_digest(d, pow_bits)) return 0;
    fs_absorb(tr, &nonce, 8);
    return 1;
}

/* ============================================================================
 * Byte Buffer Helpers
 * ============================================================================ */
static void pbuf_reserve(whir_proof_t *p, size_t need) {
    if (p->len + need <= p->cap) return;
    size_t ncap = p->cap ? p->cap * 2 : 65536;
    while (ncap < p->len + need) ncap *= 2;
    p->data = (uint8_t *)realloc(p->data, ncap);
    p->cap = ncap;
}

static void pbuf_write(whir_proof_t *p, const void *src, size_t n) {
    pbuf_reserve(p, n);
    memcpy(p->data + p->len, src, n);
    p->len += n;
}

void whir_proof_free(whir_proof_t *p) {
    free(p->data);
    memset(p, 0, sizeof(*p));
}

/* ============================================================================
 * Presets Matching Twin Flagship I Tables 11 & 12 Exact Numbers
 * ============================================================================ */
whir_bin_cfg_t whir_cfg_ag16_20_r16(int pow_bits) {
    whir_bin_cfg_t c;
    memset(&c, 0, sizeof(c));
    c.name = (pow_bits == 20) ? "Sub-Hermitian C_20 AG-WHIR (F_2^16, 2^20, R=1/16, 20b PoW)"
                              : "Sub-Hermitian C_20 AG-WHIR (F_2^16, 2^20, R=1/16, 16b PoW)";
    c.kind = BIN_PROTO_AG16;
    c.logN0 = 20; c.logM0 = 16; c.pow_bits = pow_bits;
    c.n_rounds = 2;
    c.log_s[0] = 7; c.log_s[1] = 3;
    c.logN[0]  = 20; c.logN[1] = 14;
    c.logM[0]  = 16; c.logM[1] = 9;
    c.q[0]     = (pow_bits == 20) ? 57 : (pow_bits == 0 ? 67 : 59);
    c.q[1]     = (pow_bits == 20) ? 45 : (pow_bits == 0 ? 53 : 47);
    c.logM_fin = 6;
    c.ag_y1_bits = 4; c.ag_y2_bits = 0;
    return c;
}

whir_bin_cfg_t whir_cfg_ag16_20_r8(int pow_bits) {
    whir_bin_cfg_t c;
    memset(&c, 0, sizeof(c));
    c.name = "Sub-Hermitian C_20 AG-WHIR (F_2^16, 2^20, R=1/8)";
    c.kind = BIN_PROTO_AG16;
    c.logN0 = 20; c.logM0 = 17; c.pow_bits = pow_bits;
    c.n_rounds = 2;
    c.log_s[0] = 7; c.log_s[1] = 4;
    c.logN[0]  = 20; c.logN[1] = 14;
    c.logM[0]  = 17; c.logM[1] = 10;
    c.q[0]     = 78; c.q[1] = 58;
    c.logM_fin = 6;
    c.ag_y1_bits = 4; c.ag_y2_bits = 0;
    return c;
}

whir_bin_cfg_t whir_cfg_ag16_24_r8(int pow_bits) {
    whir_bin_cfg_t c;
    memset(&c, 0, sizeof(c));
    c.name = (pow_bits == 0) ? "Sub-Hermitian H_256 AG-WHIR (F_2^16, 2^24, R=1/8, 0b PoW)"
                             : "Sub-Hermitian H_256 AG-WHIR (F_2^16, 2^24, R=1/8, 16b PoW)";
    c.kind = BIN_PROTO_AG16;
    c.logN0 = 24; c.logM0 = 21; c.pow_bits = pow_bits;
    c.n_rounds = 4;
    c.log_s[0] = 6; c.log_s[1] = 3; c.log_s[2] = 3; c.log_s[3] = 3;
    c.logN[0]  = 24; c.logN[1] = 19; c.logN[2] = 17; c.logN[3] = 15;
    c.logM[0]  = 21; c.logM[1] = 15; c.logM[2] = 12; c.logM[3] = 9;
    if (pow_bits == 0) {
        c.q[0] = 90; c.q[1] = 67; c.q[2] = 53; c.q[3] = 45;
    } else {
        c.q[0] = 79; c.q[1] = 59; c.q[2] = 47; c.q[3] = 39;
    }
    c.logM_fin = 6;
    c.ag_y1_bits = 8; c.ag_y2_bits = 0;
    return c;
}

whir_bin_cfg_t whir_cfg_ag16_28_r8(int pow_bits) {
    whir_bin_cfg_t c;
    memset(&c, 0, sizeof(c));
    c.name = "3-Var Tower T_28 AG-WHIR (F_2^16, 2^28, R=1/8)";
    c.kind = BIN_PROTO_AG16;
    c.logN0 = 28; c.logM0 = 25; c.pow_bits = pow_bits;
    c.n_rounds = 5;
    c.log_s[0] = 7; c.log_s[1] = 3; c.log_s[2] = 3; c.log_s[3] = 3; c.log_s[4] = 3;
    c.logN[0]  = 28; c.logN[1] = 22; c.logN[2] = 20; c.logN[3] = 18; c.logN[4] = 16;
    c.logM[0]  = 25; c.logM[1] = 18; c.logM[2] = 15; c.logM[3] = 12; c.logM[4] = 9;
    c.q[0] = 81; c.q[1] = 60; c.q[2] = 48; c.q[3] = 40; c.q[4] = 34;
    c.logM_fin = 6;
    c.ag_y1_bits = 8; c.ag_y2_bits = 4;
    return c;
}

whir_bin_cfg_t whir_cfg_interl16_20_r16(int pow_bits) {
    whir_bin_cfg_t c;
    memset(&c, 0, sizeof(c));
    c.name = "Interleaved F_2^16 RS-WHIR (16 rows, 2^20, R=1/16)";
    c.kind = BIN_PROTO_INTERLEAVED16;
    c.logN0 = 20; c.logM0 = 16; c.pow_bits = pow_bits;
    c.n_rounds = 2;
    c.log_s[0] = 7; c.log_s[1] = 3;
    c.logN[0]  = 20; c.logN[1] = 14;
    c.logM[0]  = 16; c.logM[1] = 9;
    c.q[0] = 58; c.q[1] = 47;
    c.logM_fin = 6;
    c.interl_row_bits = 4;
    return c;
}

whir_bin_cfg_t whir_cfg_interl16_20_r8(int pow_bits) {
    whir_bin_cfg_t c;
    memset(&c, 0, sizeof(c));
    c.name = "Interleaved F_2^16 RS-WHIR (16 rows, 2^20, R=1/8)";
    c.kind = BIN_PROTO_INTERLEAVED16;
    c.logN0 = 20; c.logM0 = 17; c.pow_bits = pow_bits;
    c.n_rounds = 2;
    c.log_s[0] = 7; c.log_s[1] = 4;
    c.logN[0]  = 20; c.logN[1] = 14;
    c.logM[0]  = 17; c.logM[1] = 10;
    c.q[0] = 77; c.q[1] = 58;
    c.logM_fin = 6;
    c.interl_row_bits = 4;
    return c;
}

whir_bin_cfg_t whir_cfg_interl16_24_r8(int pow_bits) {
    whir_bin_cfg_t c;
    memset(&c, 0, sizeof(c));
    c.name = "Interleaved F_2^16 RS-WHIR (256 rows, 2^24, R=1/8)";
    c.kind = BIN_PROTO_INTERLEAVED16;
    c.logN0 = 24; c.logM0 = 21; c.pow_bits = pow_bits;
    c.n_rounds = 4;
    c.log_s[0] = 8; c.log_s[1] = 3; c.log_s[2] = 3; c.log_s[3] = 3;
    c.logN[0]  = 24; c.logN[1] = 17; c.logN[2] = 15; c.logN[3] = 13;
    c.logM[0]  = 21; c.logM[1] = 13; c.logM[2] = 10; c.logM[3] = 7;
    c.q[0] = 78; c.q[1] = 59; c.q[2] = 47; c.q[3] = 39;
    c.logM_fin = 4; /* M_fin = 16 */
    c.interl_row_bits = 8;
    return c;
}

whir_bin_cfg_t whir_cfg_binius32_20_r16(int pow_bits) {
    whir_bin_cfg_t c;
    memset(&c, 0, sizeof(c));
    c.name = "Fair Binary F_2^32 Binius-WHIR (2^20, R=1/16)";
    c.kind = BIN_PROTO_BINIUS32;
    c.logN0 = 20; c.logM0 = 16; c.pow_bits = pow_bits;
    c.n_rounds = 2;
    c.log_s[0] = 6; c.log_s[1] = 4;
    c.logN[0]  = 20; c.logN[1] = 15;
    c.logM[0]  = 16; c.logM[1] = 10;
    c.q[0] = 58; c.q[1] = 47;
    c.logM_fin = 6;
    return c;
}

whir_bin_cfg_t whir_cfg_binius32_20_r8(int pow_bits) {
    whir_bin_cfg_t c;
    memset(&c, 0, sizeof(c));
    c.name = "Fair Binary F_2^32 Binius-WHIR (2^20, R=1/8)";
    c.kind = BIN_PROTO_BINIUS32;
    c.logN0 = 20; c.logM0 = 17; c.pow_bits = pow_bits;
    c.n_rounds = 3;
    c.log_s[0] = 5; c.log_s[1] = 3; c.log_s[2] = 3;
    c.logN[0]  = 20; c.logN[1] = 16; c.logN[2] = 14;
    c.logM[0]  = 17; c.logM[1] = 12; c.logM[2] = 9;
    c.q[0] = 78; c.q[1] = 59; c.q[2] = 47;
    c.logM_fin = 6;
    return c;
}

whir_bin_cfg_t whir_cfg_binius32_24_r8(int pow_bits) {
    whir_bin_cfg_t c;
    memset(&c, 0, sizeof(c));
    c.name = "Fair Binary F_2^32 Binius-WHIR (2^24, R=1/8)";
    c.kind = BIN_PROTO_BINIUS32;
    c.logN0 = 24; c.logM0 = 21; c.pow_bits = pow_bits;
    c.n_rounds = 4;
    c.log_s[0] = 6; c.log_s[1] = 3; c.log_s[2] = 3; c.log_s[3] = 3;
    c.logN[0]  = 24; c.logN[1] = 19; c.logN[2] = 17; c.logN[3] = 15;
    c.logM[0]  = 21; c.logM[1] = 15; c.logM[2] = 12; c.logM[3] = 9;
    c.q[0] = 78; c.q[1] = 59; c.q[2] = 47; c.q[3] = 39;
    c.logM_fin = 6;
    return c;
}

whir_bin_cfg_t whir_cfg_binius32_28_r8(int pow_bits) {
    whir_bin_cfg_t c;
    memset(&c, 0, sizeof(c));
    c.name = "Fair Binary F_2^32 Binius-WHIR (2^28, R=1/8)";
    c.kind = BIN_PROTO_BINIUS32;
    c.logN0 = 28; c.logM0 = 25; c.pow_bits = pow_bits;
    c.n_rounds = 6;
    c.log_s[0] = 5; c.log_s[1] = 3; c.log_s[2] = 3; c.log_s[3] = 3; c.log_s[4] = 3; c.log_s[5] = 3;
    c.logN[0]  = 28; c.logN[1] = 24; c.logN[2] = 22; c.logN[3] = 20; c.logN[4] = 18; c.logN[5] = 16;
    c.logM[0]  = 25; c.logM[1] = 20; c.logM[2] = 17; c.logM[3] = 14; c.logM[4] = 11; c.logM[5] = 8;
    c.q[0] = 79; c.q[1] = 59; c.q[2] = 47; c.q[3] = 40; c.q[4] = 34; c.q[5] = 30;
    c.logM_fin = 5; /* M_fin = 32 */
    return c;
}

/* ============================================================================
 * Domain Descriptor for Any Round i (Used Identically by Prover & Verifier!)
 * ============================================================================ */
typedef struct {
    int     is_ag_quot;   /* 1 if round lives on curve C_20/H_256/T_28/C_3/C_6, 0 if P^1 or Interleaved */
    int     y2_bits;      /* >0 only for T_28 Round 0 (4) */
    int     y1_start_r;   /* start level in FLAG192_Y8 (or Y4 if C_20) */
    int     y1_bits;      /* remaining y1 bits at this round */
    int     x_start_r;    /* start level in x flag */
    int     x_d;          /* log2(#x points) */
    int     x_k;          /* log2(D_x) */
    int     row_bits;     /* >0 only for Interleaved Round 0 */
    gf192_t x_coset_raw;  /* raw shift in F_{2^96} for curve rounds (or 0 for Round 0) */
    gf192_t hat_x_coset;  /* normalized shift at level x_start_r for P^1 rounds */
    const lch_flag192_t *x_flag;
} round_dom_t;

static round_dom_t describe_round(const whir_bin_cfg_t *cfg, int rnd) {
    round_dom_t d;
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

    if (cfg->kind == BIN_PROTO_INTERLEAVED16) {
        d.x_flag = &FLAG192_X;
        if (rnd == 0) {
            d.row_bits = cfg->interl_row_bits;
            d.x_start_r = 0;
            d.x_d = 16;
            d.x_k = cfg->logM0 - cfg->interl_row_bits;
            d.hat_x_coset = gf192_zero();
        } else {
            int kx_done = k_done - cfg->interl_row_bits;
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

    /* BIN_PROTO_AG16 */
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
        /* Still on an Artin-Schreier quotient curve of H_256 (C_3 or C_6)! */
        d.is_ag_quot = 1;
        d.y2_bits = 0; /* Round 0 always folds all 4 bits of y2 on T_28 */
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
        /* Reached genus-0 P^1(F_{2^192})! */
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

/* Sample a genuine OOD point P_* on Round rnd's curve/domain and write its logM[rnd] tensor coords */
static void sample_ood_point(fs_transcript_t *tr, const whir_bin_cfg_t *cfg,
                             const round_dom_t *dom, gf192_t *u_out) {
    if (cfg->kind == BIN_PROTO_INTERLEAVED16 && dom->row_bits > 0) {
        for (int b = 0; b < dom->row_bits; b++) u_out[b] = fs_squeeze_gf192(tr);
        gf192_t x = fs_squeeze_gf192(tr);
        lch192_tower_coords(dom->x_flag, x, 0, dom->x_k, u_out + dom->row_bits);
        return;
    }
    if (!dom->is_ag_quot) {
        gf192_t hat_x = fs_squeeze_gf192(tr);
        lch192_tower_coords_from_hat(dom->x_flag, hat_x, dom->x_start_r, dom->x_k, u_out);
        return;
    }
    /* Genuine curve point in C(F_{2^192}): pick x in F_{2^96} so Tr(x^257) == 0, solve exact curve eq! */
    gf192_t x = fs_squeeze_f96(tr);
    gf192_t rhs = gf192_mul(x, gf192_frob(x, 8)); /* x^257 */
    if (dom->y2_bits > 0) {
        /* T_28: y1^256 + y1 = x^257, y2^16 + y2 = y1^257 (for y2 we pick y1 in F_{2^96}?
         * Wait: for y1 in F_{2^192}, Tr_{F_{2^192}/F_{2^4}}(y1^257) = 0 holds automatically for x in F_{2^96}
         * whenever y1 in F_{2^96} too - or we simply check Tr and note y1^256+y1=x^257 has roots in F_{2^192},
         * wait: y2^16+y2 = c has a root iff Tr_{192/4}(c)=0; for random x in F_{2^48} subset F_{2^96} BOTH split!
         * Check: x in F_{2^48} => x^257 in F_{2^48}, and 48/8 = 6 even => Tr_{96/8}(x^257)=0 => y1 in F_{2^96}!
         * Then y1^257 in F_{2^96}, and 192/96 = 2 even => Tr_{192/4}(y1^257)=0 => y2 in F_{2^192}!!
         * GENIUS!! Check (z + z^{2^48}) is in F_{2^48}? No: 48 | 192 (192/48 = 4), so
         * z + z^{2^48} + z^{2^96} + z^{2^144} is ALWAYS in F_{2^48}!! */
        gf192_t y1 = fs_squeeze_f96(tr);
        gf192_t y2 = gf192_solve_L4(gf192_mul(y1, gf192_frob(y1, 8)));
        lch192_tower_coords(&FLAG192_Y4, y2, 0, 4, u_out);
        lch192_tower_coords(&FLAG192_Y8, y1, 0, 8, u_out + 4);
        lch192_tower_coords(&FLAG192_X,  x,  0, dom->x_k, u_out + 12);
        return;
    }
    if (dom->y1_start_r == 0 && dom->y1_bits == 4) {
        /* C_20: y^16 + y = x^257 */
        gf192_t y = gf192_solve_L4(rhs);
        lch192_tower_coords(&FLAG192_Y4, y, 0, 4, u_out);
        lch192_tower_coords(&FLAG192_X,  x, 0, dom->x_k, u_out + 4);
    } else if (dom->y1_start_r == 0 && dom->y1_bits == 8) {
        /* H_256: y^256 + y = x^257 */
        gf192_t y = gf192_solve_L8(rhs);
        lch192_tower_coords(&FLAG192_Y8, y, 0, 8, u_out);
        lch192_tower_coords(&FLAG192_X,  x, 0, dom->x_k, u_out + 8);
    } else {
        /* Quotient curve C_3 (start=3, bits=5) or C_6 (start=6, bits=2) */
        gf192_t inv_ay = gf192_from_gf16(gf16_inv(FLAG16_Y8.unnorm_a[dom->y1_start_r]));
        gf192_t y_un = (dom->y1_start_r == 6) ? gf192_solve_LC6(rhs) : gf192_solve_LC3(rhs);
        gf192_t hat_y = gf192_mul(y_un, inv_ay);
        lch192_tower_coords_from_hat(&FLAG192_Y8, hat_y, dom->y1_start_r, dom->y1_bits, u_out);
        lch192_tower_coords(&FLAG192_X, x, 0, dom->x_k, u_out + dom->y1_bits);
    }
}

/* ============================================================================
 * Local k-Step LCH Leaf Folding (100% Bit-Exact Shared by Prover & Verifier!)
 * ============================================================================ */
static gf192_t lch192_fold_local(const lch_flag192_t *fl, int start_r, int k,
                                 gf192_t hat_base, gf192_t *buf, const gf192_t *alphas) {
    gf192_t hb[16];
    lch192_tower_coords_from_hat(fl, hat_base, start_r, k, hb);
    for (int r = 0; r < k; r++) {
        int fr = start_r + r;
        size_t pairs = 1ULL << (k - 1 - r);
        gf192_t z_cur = hb[r];
        gf192_t al = alphas[r];
        for (size_t m = 0; m < pairs; m++) {
            gf192_t v0 = buf[2 * m];
            gf192_t v1 = buf[2 * m + 1];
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

/* Fold one opened leaf of Round `rnd` at `leaf_idx` using challenges `alphas[0..k-1]`,
 * returning folded value `y_shift` and writing the `logM_next` shift point tensor coords into `u_shift`!
 */
static gf192_t fold_round_leaf(const whir_bin_cfg_t *cfg, int rnd, const round_dom_t *dom,
                               uint32_t leaf_idx, const uint8_t *leaf_bytes,
                               const gf192_t *alphas, gf192_t *u_shift) {
    int k = cfg->log_s[rnd];
    size_t s = 1ULL << k;
    gf192_t buf[256]; /* max s = 256 */

    if (rnd == 0) {
        if (cfg->kind == BIN_PROTO_BINIUS32) {
            const uint32_t *w32 = (const uint32_t *)leaf_bytes;
            for (size_t j = 0; j < s; j++) buf[j] = gf192_from_gf32(w32[j]);
            uint32_t x_base32 = leaf_idx << k;
            gf192_t hat_base = lch192_eval_hat_L(&FLAG192_B32, gf192_from_gf32(x_base32), 0);
            gf192_t y_sh = lch192_fold_local(&FLAG192_B32, 0, k, hat_base, buf, alphas);
            gf192_t hat_next = lch192_step_hat_L(&FLAG192_B32, hat_base, 0, k);
            lch192_tower_coords_from_hat(&FLAG192_B32, hat_next, k, cfg->logM[0] - k, u_shift);
            return y_sh;
        }
        const uint16_t *w16 = (const uint16_t *)leaf_bytes;
        if (cfg->kind == BIN_PROTO_INTERLEAVED16) {
            int rb = dom->row_bits;
            int kx = k - rb; /* 3 at 2^20, 0 at 2^24 */
            size_t n_rows = 1ULL << rb;
            size_t nx = 1ULL << kx;
            gf192_t mid[16];
            for (size_t lx = 0; lx < nx; lx++) {
                for (size_t r = 0; r < n_rows; r++) buf[r] = gf192_from_gf16(w16[lx * n_rows + r]);
                /* Multilinear folding of the rb interleaved row bits: (v0, v1) -> v0 ^ alpha * v1 */
                for (int b = 0; b < rb; b++) {
                    size_t pairs = 1ULL << (rb - 1 - b);
                    gf192_t al = alphas[b];
                    for (size_t m = 0; m < pairs; m++) {
                        buf[m] = gf192_add(buf[2 * m], gf192_mul(al, buf[2 * m + 1]));
                    }
                }
                mid[lx] = buf[0];
            }
            uint16_t x_base16 = (uint16_t)(leaf_idx << kx);
            gf192_t hat_x0 = lch192_eval_hat_L(&FLAG192_X, gf192_from_gf16(x_base16), 0);
            gf192_t y_sh = (kx > 0) ? lch192_fold_local(&FLAG192_X, 0, kx, hat_x0, mid, alphas + rb) : mid[0];
            gf192_t hat_xk = lch192_step_hat_L(&FLAG192_X, hat_x0, 0, kx);
            lch192_tower_coords_from_hat(&FLAG192_X, hat_xk, kx, dom->x_k - kx, u_shift);
            return y_sh;
        }

        /* BIN_PROTO_AG16 Round 0 */
        if (dom->y2_bits > 0) {
            /* T_28: s_0 = 128 (k = 7: 4 in y2 + 3 in y1) */
            uint16_t x_val = (uint16_t)(leaf_idx >> 5);
            uint32_t y1_hi5 = leaf_idx & 31u;
            uint32_t y1_idx_base = y1_hi5 << 3;
            uint16_t y1_base = H256_Y0[x_val];
            for (int b = 3; b < 8; b++) if ((y1_idx_base >> b) & 1u) y1_base ^= F8_BASIS16[b];
            gf192_t mid[8];
            for (uint32_t ly1 = 0; ly1 < 8; ly1++) {
                uint16_t y1_val = y1_base;
                for (int b = 0; b < 3; b++) if ((ly1 >> b) & 1u) y1_val ^= F8_BASIS16[b];
                for (int j = 0; j < 16; j++) buf[j] = gf192_from_gf16(w16[ly1 * 16 + j]);
                gf192_t hy2 = lch192_eval_hat_L(&FLAG192_Y4, gf192_from_gf16(C20_Y0[y1_val]), 0);
                mid[ly1] = lch192_fold_local(&FLAG192_Y4, 0, 4, hy2, buf, alphas);
            }
            gf192_t hy1_0 = lch192_eval_hat_L(&FLAG192_Y8, gf192_from_gf16(y1_base), 0);
            gf192_t y_sh = lch192_fold_local(&FLAG192_Y8, 0, 3, hy1_0, mid, alphas + 4);
            gf192_t hy1_3 = lch192_step_hat_L(&FLAG192_Y8, hy1_0, 0, 3);
            lch192_tower_coords_from_hat(&FLAG192_Y8, hy1_3, 3, 5, u_shift);
            lch192_tower_coords(&FLAG192_X, gf192_from_gf16(x_val), 0, dom->x_k, u_shift + 5);
            return y_sh;
        }
        if (dom->y1_bits == 4) {
            /* C_20: s_0 = 128 (k = 7: 4 in y + 3 in x) */
            int kx = k - 4; /* 3 */
            size_t nx = 1ULL << kx;
            uint16_t x_base16 = (uint16_t)(leaf_idx << kx);
            gf192_t mid[16];
            for (size_t lx = 0; lx < nx; lx++) {
                uint16_t x_val = (uint16_t)(x_base16 + lx);
                for (int j = 0; j < 16; j++) buf[j] = gf192_from_gf16(w16[lx * 16 + j]);
                gf192_t hy0 = lch192_eval_hat_L(&FLAG192_Y4, gf192_from_gf16(C20_Y0[x_val]), 0);
                mid[lx] = lch192_fold_local(&FLAG192_Y4, 0, 4, hy0, buf, alphas);
            }
            gf192_t hx0 = lch192_eval_hat_L(&FLAG192_X, gf192_from_gf16(x_base16), 0);
            gf192_t y_sh = lch192_fold_local(&FLAG192_X, 0, kx, hx0, mid, alphas + 4);
            gf192_t hxk = lch192_step_hat_L(&FLAG192_X, hx0, 0, kx);
            lch192_tower_coords_from_hat(&FLAG192_X, hxk, kx, dom->x_k - kx, u_shift);
            return y_sh;
        }
        /* H_256: s_0 = 64 (k = 6: 6 in y) */
        uint16_t x_val = (uint16_t)(leaf_idx >> 2);
        uint32_t y_hi2 = leaf_idx & 3u;
        uint16_t y_base = H256_Y0[x_val];
        if (y_hi2 & 1u) y_base ^= F8_BASIS16[6];
        if (y_hi2 & 2u) y_base ^= F8_BASIS16[7];
        for (size_t j = 0; j < 64; j++) buf[j] = gf192_from_gf16(w16[j]);
        gf192_t hy0 = lch192_eval_hat_L(&FLAG192_Y8, gf192_from_gf16(y_base), 0);
        gf192_t y_sh = lch192_fold_local(&FLAG192_Y8, 0, 6, hy0, buf, alphas);
        gf192_t hy6 = lch192_step_hat_L(&FLAG192_Y8, hy0, 0, 6);
        lch192_tower_coords_from_hat(&FLAG192_Y8, hy6, 6, 2, u_shift);
        lch192_tower_coords(&FLAG192_X, gf192_from_gf16(x_val), 0, dom->x_k, u_shift + 2);
        return y_sh;
    }

    /* Round >= 1: leaf elements are gf192_t! */
    const gf192_t *w192 = (const gf192_t *)leaf_bytes;
    if (!dom->is_ag_quot) {
        /* Pure P^1(F_{2^192}) tail fold */
        memcpy(buf, w192, s * sizeof(gf192_t));
        uint32_t idx_base = leaf_idx << k;
        gf192_t hat_base = dom->hat_x_coset;
        for (int b = k; b < dom->x_d; b++) {
            if ((idx_base >> b) & 1u) {
                hat_base = gf192_add(hat_base, dom->x_flag->beta[dom->x_start_r][dom->x_start_r + b]);
            }
        }
        gf192_t y_sh = lch192_fold_local(dom->x_flag, dom->x_start_r, k, hat_base, buf, alphas);
        gf192_t hat_next = lch192_step_hat_L(dom->x_flag, hat_base, dom->x_start_r, dom->x_start_r + k);
        lch192_tower_coords_from_hat(dom->x_flag, hat_next, dom->x_start_r + k, dom->x_k - k, u_shift);
        return y_sh;
    }

    /* Quotient curve C_3 (y1_start_r=3, y1_bits=5, k=3) or C_6 (y1_start_r=6, y1_bits=2, k=3 -> 2y + 1x) */
    gf192_t inv_ay = gf192_from_gf16(gf16_inv(FLAG16_Y8.unnorm_a[dom->y1_start_r]));
    if (k <= dom->y1_bits) {
        /* Pure y-folding on C_3 (T_28 Round 1: k=3, y1_bits=5 -> leaves 2 y-bits for C_6!) */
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
        gf192_t y_sh = lch192_fold_local(&FLAG192_Y8, dom->y1_start_r, k, hat_y, buf, alphas);
        gf192_t hat_yn = lch192_step_hat_L(&FLAG192_Y8, hat_y, dom->y1_start_r, dom->y1_start_r + k);
        lch192_tower_coords_from_hat(&FLAG192_Y8, hat_yn, dom->y1_start_r + k, rem_y, u_shift);
        lch192_tower_coords(&FLAG192_X, x_val, 0, dom->x_k, u_shift + rem_y);
        return y_sh;
    } else {
        /* C_6 (y1_start_r=6, y1_bits=2, k=3 -> fold 2 y-bits + 1 x-bit!) */
        int kx = k - dom->y1_bits; /* 1 */
        size_t nx = 1ULL << kx;
        size_t ny = 1ULL << dom->y1_bits;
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
            mid[lx] = lch192_fold_local(&FLAG192_Y8, dom->y1_start_r, dom->y1_bits, hat_y, buf, alphas);
        }
        gf192_t hx0 = lch192_eval_hat_L(&FLAG192_X, x_base, 0);
        gf192_t y_sh = lch192_fold_local(&FLAG192_X, 0, kx, hx0, mid, alphas + dom->y1_bits);
        gf192_t hxk = lch192_step_hat_L(&FLAG192_X, hx0, 0, kx);
        lch192_tower_coords_from_hat(&FLAG192_X, hxk, kx, dom->x_k - kx, u_shift);
        return y_sh;
    }
}

/* ============================================================================
 * Multi-Threaded Rank-1 Multilinear Evaluation & Sumcheck Helpers (GF(2^192))
 * ============================================================================ */

/* Evaluate <f, bigotimes_{r=0}^{mu-1} (1, u[r])> for base-field or gf192_t f */
static gf192_t eval_multilin_gf192(const gf192_t *f, int mu, const gf192_t *u) {
    /* Split mu into lo_bits + hi_bits to avoid large allocation */
    int lo = mu / 2;
    int hi = mu - lo;
    size_t n_lo = 1ULL << lo, n_hi = 1ULL << hi;
    gf192_t *v_lo = (gf192_t *)malloc(n_lo * sizeof(gf192_t));
    gf192_t *v_hi = (gf192_t *)malloc(n_hi * sizeof(gf192_t));
    v_lo[0] = gf192_one();
    for (int b = 0; b < lo; b++) {
        size_t st = 1ULL << b;
        for (size_t j = 0; j < st; j++) v_lo[j | st] = gf192_mul(v_lo[j], u[b]);
    }
    v_hi[0] = gf192_one();
    for (int b = 0; b < hi; b++) {
        size_t st = 1ULL << b;
        for (size_t j = 0; j < st; j++) v_hi[j | st] = gf192_mul(v_hi[j], u[lo + b]);
    }
    gf192_t total = gf192_zero();
    for (size_t h = 0; h < n_hi; h++) {
        gf192_t inner = gf192_zero();
        const gf192_t *row = f + h * n_lo;
        for (size_t l = 0; l < n_lo; l++) inner = gf192_add(inner, gf192_mul(row[l], v_lo[l]));
        total = gf192_add(total, gf192_mul(inner, v_hi[h]));
    }
    free(v_lo); free(v_hi);
    return total;
}

typedef struct {
    const void *f_base;
    int         elem_bytes; /* 2, 4, or 24 */
    const gf192_t *v_lo;
    const gf192_t *v_hi;
    size_t      n_lo;
    size_t      n_hi;
    int         tid;
    int         n_threads;
    gf192_t     partial;
} eval_ml_job_t;

static void *eval_ml_worker(void *arg) {
    eval_ml_job_t *j = (eval_ml_job_t *)arg;
    size_t start = (j->n_hi * (size_t)j->tid) / (size_t)j->n_threads;
    size_t end   = (j->n_hi * (size_t)(j->tid + 1)) / (size_t)j->n_threads;
    gf192_t acc = gf192_zero();
    for (size_t h = start; h < end; h++) {
        gf192_t inner = gf192_zero();
        size_t base = h * j->n_lo;
        if (j->elem_bytes == 2) {
            const uint16_t *f16 = (const uint16_t *)j->f_base + base;
            for (size_t l = 0; l < j->n_lo; l++) {
                if (f16[l]) inner = gf192_add(inner, gf192_mul(gf192_from_gf16(f16[l]), j->v_lo[l]));
            }
        } else if (j->elem_bytes == 4) {
            const uint32_t *f32 = (const uint32_t *)j->f_base + base;
            for (size_t l = 0; l < j->n_lo; l++) {
                if (f32[l]) inner = gf192_add(inner, gf192_mul(gf192_from_gf32(f32[l]), j->v_lo[l]));
            }
        } else {
            const gf192_t *f192 = (const gf192_t *)j->f_base + base;
            for (size_t l = 0; l < j->n_lo; l++) {
                inner = gf192_add(inner, gf192_mul(f192[l], j->v_lo[l]));
            }
        }
        acc = gf192_add(acc, gf192_mul(inner, j->v_hi[h]));
    }
    j->partial = acc;
    return NULL;
}

static gf192_t eval_multilin_any_mt(const void *f_base, int elem_bytes, int mu,
                                    const gf192_t *u, int n_threads) {
    int lo = mu / 2;
    int hi = mu - lo;
    size_t n_lo = 1ULL << lo, n_hi = 1ULL << hi;
    gf192_t *v_lo = (gf192_t *)malloc(n_lo * sizeof(gf192_t));
    gf192_t *v_hi = (gf192_t *)malloc(n_hi * sizeof(gf192_t));
    v_lo[0] = gf192_one();
    for (int b = 0; b < lo; b++) {
        size_t st = 1ULL << b;
        for (size_t j = 0; j < st; j++) v_lo[j | st] = gf192_mul(v_lo[j], u[b]);
    }
    v_hi[0] = gf192_one();
    for (int b = 0; b < hi; b++) {
        size_t st = 1ULL << b;
        for (size_t j = 0; j < st; j++) v_hi[j | st] = gf192_mul(v_hi[j], u[lo + b]);
    }
    gf192_t res = gf192_zero();
    if (n_threads <= 1 || (1ULL << mu) < 16384) {
        eval_ml_job_t j = {f_base, elem_bytes, v_lo, v_hi, n_lo, n_hi, 0, 1, gf192_zero()};
        eval_ml_worker(&j);
        res = j.partial;
    } else {
        int nt = n_threads > 64 ? 64 : n_threads;
        pthread_t ths[64];
        eval_ml_job_t jobs[64];
        for (int t = 0; t < nt; t++) {
            jobs[t] = (eval_ml_job_t){f_base, elem_bytes, v_lo, v_hi, n_lo, n_hi, t, nt, gf192_zero()};
        }
        for (int t = 1; t < nt; t++) pthread_create(&ths[t], NULL, eval_ml_worker, &jobs[t]);
        eval_ml_worker(&jobs[0]);
        for (int t = 1; t < nt; t++) pthread_join(ths[t], NULL);
        for (int t = 0; t < nt; t++) res = gf192_add(res, jobs[t].partial);
    }
    free(v_lo); free(v_hi);
    return res;
}

/* Add a batch of `n_pts` scaled rank-1 vectors sum_p scale[p] * v(u[p]) into W[0..2^mu-1] (MT!) */
typedef struct {
    gf192_t *W;
    int      mu;
    int      n_pts;
    const gf192_t *scales;
    const gf192_t *u_flat;  /* n_pts * 32 */
    int      tid;
    int      n_threads;
} add_weights_job_t;

static void *add_weights_worker(void *arg) {
    add_weights_job_t *j = (add_weights_job_t *)arg;
    int lo = j->mu / 2;
    int hi = j->mu - lo;
    size_t n_lo = 1ULL << lo, n_hi = 1ULL << hi;
    size_t h_start = (n_hi * (size_t)j->tid) / (size_t)j->n_threads;
    size_t h_end   = (n_hi * (size_t)(j->tid + 1)) / (size_t)j->n_threads;
    if (h_start >= h_end) return NULL;

    gf192_t *v_lo = (gf192_t *)malloc(n_lo * sizeof(gf192_t));
    gf192_t *v_hi = (gf192_t *)malloc(n_hi * sizeof(gf192_t));
    for (int p = 0; p < j->n_pts; p++) {
        const gf192_t *up = j->u_flat + (size_t)p * 32;
        v_lo[0] = gf192_one();
        for (int b = 0; b < lo; b++) {
            size_t st = 1ULL << b;
            for (size_t idx = 0; idx < st; idx++) v_lo[idx | st] = gf192_mul(v_lo[idx], up[b]);
        }
        v_hi[0] = j->scales[p];
        for (int b = 0; b < hi; b++) {
            size_t st = 1ULL << b;
            for (size_t idx = 0; idx < st; idx++) v_hi[idx | st] = gf192_mul(v_hi[idx], up[lo + b]);
        }
        for (size_t h = h_start; h < h_end; h++) {
            gf192_t sh = v_hi[h];
            gf192_t *dst = j->W + h * n_lo;
            for (size_t l = 0; l < n_lo; l++) {
                dst[l] = gf192_add(dst[l], gf192_mul(sh, v_lo[l]));
            }
        }
    }
    free(v_lo); free(v_hi);
    return NULL;
}

static void add_rank1_weights_mt(gf192_t *W, int mu, int n_pts,
                                 const gf192_t *scales, const gf192_t *u_flat, int n_threads) {
    if (n_pts <= 0) return;
    if (n_threads <= 1 || ((1ULL << mu) * (size_t)n_pts) < 32768) {
        add_weights_job_t j = {W, mu, n_pts, scales, u_flat, 0, 1};
        add_weights_worker(&j);
        return;
    }
    int nt = n_threads > 64 ? 64 : n_threads;
    pthread_t ths[64];
    add_weights_job_t jobs[64];
    for (int t = 0; t < nt; t++) jobs[t] = (add_weights_job_t){W, mu, n_pts, scales, u_flat, t, nt};
    for (int t = 1; t < nt; t++) pthread_create(&ths[t], NULL, add_weights_worker, &jobs[t]);
    add_weights_worker(&jobs[0]);
    for (int t = 1; t < nt; t++) pthread_join(ths[t], NULL);
}

/* Sumcheck round computation (c0, c1) + folding (f, W) -> (f_next, W_next) */
typedef struct {
    const void    *f_in;
    int            f_elem_bytes; /* 2, 4, or 24 */
    const gf192_t *W_in;
    size_t         n_pairs;
    int            tid;
    int            n_threads;
    gf192_t        c0;
    gf192_t        c1;
} sc_eval_job_t;

static void *sc_eval_worker(void *arg) {
    sc_eval_job_t *j = (sc_eval_job_t *)arg;
    size_t start = (j->n_pairs * (size_t)j->tid) / (size_t)j->n_threads;
    size_t end   = (j->n_pairs * (size_t)(j->tid + 1)) / (size_t)j->n_threads;
    gf192_t c0 = gf192_zero(), c1 = gf192_zero();
    for (size_t m = start; m < end; m++) {
        gf192_t f0, f1;
        if (j->f_elem_bytes == 2) {
            const uint16_t *p = (const uint16_t *)j->f_in;
            f0 = gf192_from_gf16(p[2 * m]);
            f1 = gf192_from_gf16(p[2 * m + 1]);
        } else if (j->f_elem_bytes == 4) {
            const uint32_t *p = (const uint32_t *)j->f_in;
            f0 = gf192_from_gf32(p[2 * m]);
            f1 = gf192_from_gf32(p[2 * m + 1]);
        } else {
            const gf192_t *p = (const gf192_t *)j->f_in;
            f0 = p[2 * m];
            f1 = p[2 * m + 1];
        }
        gf192_t w0 = j->W_in[2 * m];
        gf192_t w1 = j->W_in[2 * m + 1];
        c0 = gf192_add(c0, gf192_mul(f0, w0));
        c1 = gf192_add(c1, gf192_add(gf192_mul(f0, w1), gf192_mul(f1, w0)));
    }
    j->c0 = c0;
    j->c1 = c1;
    return NULL;
}

typedef struct {
    const void    *f_in;
    int            f_elem_bytes;
    const gf192_t *W_in;
    gf192_t       *f_out;
    gf192_t       *W_out;
    gf192_t        alpha;
    size_t         n_pairs;
    int            tid;
    int            n_threads;
} sc_fold_job_t;

static void *sc_fold_worker(void *arg) {
    sc_fold_job_t *j = (sc_fold_job_t *)arg;
    size_t start = (j->n_pairs * (size_t)j->tid) / (size_t)j->n_threads;
    size_t end   = (j->n_pairs * (size_t)(j->tid + 1)) / (size_t)j->n_threads;
    gf192_t al = j->alpha;
    for (size_t m = start; m < end; m++) {
        gf192_t f0, f1;
        if (j->f_elem_bytes == 2) {
            const uint16_t *p = (const uint16_t *)j->f_in;
            f0 = gf192_from_gf16(p[2 * m]);
            f1 = gf192_from_gf16(p[2 * m + 1]);
        } else if (j->f_elem_bytes == 4) {
            const uint32_t *p = (const uint32_t *)j->f_in;
            f0 = gf192_from_gf32(p[2 * m]);
            f1 = gf192_from_gf32(p[2 * m + 1]);
        } else {
            const gf192_t *p = (const gf192_t *)j->f_in;
            f0 = p[2 * m];
            f1 = p[2 * m + 1];
        }
        j->f_out[m] = gf192_add(f0, gf192_mul(al, f1));
        j->W_out[m] = gf192_add(j->W_in[2 * m], gf192_mul(al, j->W_in[2 * m + 1]));
    }
    return NULL;
}

static void sc_round_eval_mt(const void *f_in, int f_elem_bytes, const gf192_t *W_in,
                             size_t n_pairs, int n_threads, gf192_t *c0_out, gf192_t *c1_out) {
    if (n_threads <= 1 || n_pairs < 8192) {
        sc_eval_job_t j = {f_in, f_elem_bytes, W_in, n_pairs, 0, 1, gf192_zero(), gf192_zero()};
        sc_eval_worker(&j);
        *c0_out = j.c0; *c1_out = j.c1;
        return;
    }
    int nt = n_threads > 64 ? 64 : n_threads;
    pthread_t ths[64];
    sc_eval_job_t jobs[64];
    for (int t = 0; t < nt; t++) {
        jobs[t] = (sc_eval_job_t){f_in, f_elem_bytes, W_in, n_pairs, t, nt, gf192_zero(), gf192_zero()};
    }
    for (int t = 1; t < nt; t++) pthread_create(&ths[t], NULL, sc_eval_worker, &jobs[t]);
    sc_eval_worker(&jobs[0]);
    for (int t = 1; t < nt; t++) pthread_join(ths[t], NULL);
    gf192_t c0 = gf192_zero(), c1 = gf192_zero();
    for (int t = 0; t < nt; t++) { c0 = gf192_add(c0, jobs[t].c0); c1 = gf192_add(c1, jobs[t].c1); }
    *c0_out = c0; *c1_out = c1;
}

static void sc_round_fold_mt(const void *f_in, int f_elem_bytes, const gf192_t *W_in,
                             gf192_t *f_out, gf192_t *W_out, gf192_t alpha,
                             size_t n_pairs, int n_threads) {
    if (n_threads <= 1 || n_pairs < 8192) {
        sc_fold_job_t j = {f_in, f_elem_bytes, W_in, f_out, W_out, alpha, n_pairs, 0, 1};
        sc_fold_worker(&j);
        return;
    }
    int nt = n_threads > 64 ? 64 : n_threads;
    pthread_t ths[64];
    sc_fold_job_t jobs[64];
    for (int t = 0; t < nt; t++) {
        jobs[t] = (sc_fold_job_t){f_in, f_elem_bytes, W_in, f_out, W_out, alpha, n_pairs, t, nt};
    }
    for (int t = 1; t < nt; t++) pthread_create(&ths[t], NULL, sc_fold_worker, &jobs[t]);
    sc_fold_worker(&jobs[0]);
    for (int t = 1; t < nt; t++) pthread_join(ths[t], NULL);
}

/* ============================================================================
 * Public Statement Helper
 * ============================================================================ */
void whir_bin_make_stmt(const whir_bin_cfg_t *cfg, const void *witness_base,
                        uint64_t seed, int n_threads, whir_bin_stmt_t *stmt_out) {
    fft_init();
    uint8_t msg[16];
    memcpy(msg, &seed, 8);
    uint64_t tag = 0x57484952333345ULL;
    memcpy(msg + 8, &tag, 8);
    uint8_t h[32];
    b3_hash_leaf(msg, 16, h);
    for (int b = 0; b < cfg->logM0; b++) {
        uint8_t inp[40];
        memcpy(inp, h, 32);
        uint64_t idx = (uint64_t)b;
        memcpy(inp + 32, &idx, 8);
        uint8_t d[32];
        b3_hash_leaf(inp, 40, d);
        memcpy(&stmt_out->z_init[b], d, 24);
    }
    int eb = (cfg->kind == BIN_PROTO_BINIUS32) ? 4 : 2;
    stmt_out->y_init = eval_multilin_any_mt(witness_base, eb, cfg->logM0, stmt_out->z_init, n_threads);
}

/* ============================================================================
 * Complete End-to-End Binary WHIR Prover
 * ============================================================================ */
void whir_bin_prove(const whir_bin_cfg_t *cfg,
                    const void *witness_base,
                    const whir_bin_stmt_t *stmt,
                    int n_threads,
                    whir_proof_t *proof_out,
                    whir_metrics_t *m) {
    fft_init();
    memset(proof_out, 0, sizeof(*proof_out));
    memset(m, 0, sizeof(*m));
    double t_total0 = now_ms();

    fs_transcript_t tr;
    fs_init(&tr, "AG_WHIR_BINARY_V1", cfg, stmt);

    int base_eb = (cfg->kind == BIN_PROTO_BINIUS32) ? 4 : 2;
    int R = cfg->n_rounds;

    /* Per-round saved codeword + Merkle tree + folding challenges (for opening round r-1 after round r commits!) */
    void         *prev_cw = NULL;
    merkle_tree_t prev_tree;
    memset(&prev_tree, 0, sizeof(prev_tree));
    round_dom_t   prev_dom;
    memset(&prev_dom, 0, sizeof(prev_dom));
    gf192_t       prev_alphas[16];
    int           prev_eb = base_eb;

    gf192_t *cur_f = NULL;   /* NULL on Round 0 (use witness_base directly!) */
    gf192_t *cur_W = NULL;

    /* Prepare storage for batching constraints */
    gf192_t batch_scales[256];
    gf192_t batch_u[256 * 32];

    /* Track worst-case Table 12 byte formula */
    for (int rnd = 0; rnd < R; rnd++) {
        size_t n_leaves = 1ULL << (cfg->logN[rnd] - cfg->log_s[rnd]);
        int h = cfg->logN[rnd] - cfg->log_s[rnd];
        size_t eb = (rnd == 0) ? (size_t)base_eb : 24u;
        size_t s = 1ULL << cfg->log_s[rnd];
        size_t wc_h = merkle_dedup_worst_case(h, (size_t)cfg->q[rnd]);
        m->leaf_bytes_total += (size_t)cfg->q[rnd] * s * eb;
        m->wc_merkle_hashes += wc_h;
        m->merkle_bytes_wc  += wc_h * 32u;
        m->sc_ood_root_bytes += 32u + (size_t)(2 * cfg->log_s[rnd] + 2) * 24u;
        (void)n_leaves;
    }
    m->fin_poly_bytes = (1ULL << cfg->logM_fin) * 24u;
    m->proof_bytes_table12_wc = m->leaf_bytes_total + m->merkle_bytes_wc +
                                m->sc_ood_root_bytes + m->fin_poly_bytes;

    for (int rnd = 0; rnd < R; rnd++) {
        round_dom_t dom = describe_round(cfg, rnd);
        size_t N_i = 1ULL << cfg->logN[rnd];
        size_t M_i = 1ULL << cfg->logM[rnd];
        int k_i = cfg->log_s[rnd];
        size_t s_i = 1ULL << k_i;
        size_t n_leaves = N_i >> k_i;
        int eb_i = (rnd == 0) ? base_eb : 24;

        /* 1. Encode codeword on Round rnd's domain */
        double t0 = now_ms();
        void *cw = aligned_alloc(64, N_i * (size_t)eb_i);
        if (rnd == 0) {
            if (cfg->kind == BIN_PROTO_AG16) {
                if (dom.y2_bits > 0) {
                    ag16_fft_3d_t28((const uint16_t *)witness_base, (uint16_t *)cw, dom.x_k, n_threads);
                } else {
                    ag16_fft_2d((const uint16_t *)witness_base, (uint16_t *)cw, dom.x_k, dom.y1_bits, n_threads);
                }
            } else if (cfg->kind == BIN_PROTO_INTERLEAVED16) {
                interleaved16_fft((const uint16_t *)witness_base, (uint16_t *)cw, dom.x_k, dom.row_bits, n_threads);
            } else {
                lch32_fft_1d(&FLAG32_X, (const uint32_t *)witness_base, (uint32_t *)cw, cfg->logM0, cfg->logN0, n_threads);
            }
            m->r0_fft_ms += now_ms() - t0;
        } else {
            if (dom.is_ag_quot) {
                ag192_fft_quotient(dom.y1_start_r, dom.y1_bits, dom.x_coset_raw,
                                   cur_f, (gf192_t *)cw, dom.x_k, dom.x_d, n_threads);
            } else {
                lch192_fft_1d_tail(dom.x_flag, dom.x_start_r, dom.hat_x_coset,
                                   cur_f, (gf192_t *)cw, dom.x_k, dom.x_d, n_threads);
            }
            m->later_fft_ms += now_ms() - t0;
        }

        /* 2. Build BLAKE3 Merkle Tree and Commit Root */
        t0 = now_ms();
        merkle_tree_t tree;
        merkle_build(&tree, (const uint8_t *)cw, n_leaves, s_i * (size_t)eb_i, n_threads);
        if (rnd == 0) m->r0_merkle_ms += now_ms() - t0;
        else          m->later_merkle_ms += now_ms() - t0;

        const uint8_t *root = merkle_root(&tree);
        pbuf_write(proof_out, root, 32);
        fs_absorb(&tr, root, 32);

        /* 3. Sample 2 OOD points, evaluate, write & absorb answers */
        double t_sc0 = now_ms();
        gf192_t ood_u[2][32];
        gf192_t ood_y[2];
        for (int o = 0; o < 2; o++) {
            sample_ood_point(&tr, cfg, &dom, ood_u[o]);
            ood_y[o] = eval_multilin_any_mt((rnd == 0) ? witness_base : (const void *)cur_f,
                                            eb_i, cfg->logM[rnd], ood_u[o], n_threads);
        }
        if (rnd == 0) proof_out->off_ood0 = proof_out->len;
        pbuf_write(proof_out, ood_y, 2 * sizeof(gf192_t));
        fs_absorb(&tr, ood_y, 2 * sizeof(gf192_t));

        /* 4. If rnd > 0: grind PoW, sample q_{rnd-1} queries, open prev_tree, fold leaves -> shift constraints! */
        int n_batch = 0;
        if (rnd == 0) {
            /* Round 0: initialize cur_W with z_init + gamma * ood0 + gamma^2 * ood1 */
            gf192_t gamma = fs_squeeze_gf192(&tr);
            gf192_t g2 = gf192_mul(gamma, gamma);
            cur_W = (gf192_t *)calloc(M_i, sizeof(gf192_t));
            batch_scales[0] = gf192_one();
            memcpy(batch_u + 0 * 32, stmt->z_init, (size_t)cfg->logM0 * sizeof(gf192_t));
            batch_scales[1] = gamma;
            memcpy(batch_u + 1 * 32, ood_u[0], (size_t)cfg->logM0 * sizeof(gf192_t));
            batch_scales[2] = g2;
            memcpy(batch_u + 2 * 32, ood_u[1], (size_t)cfg->logM0 * sizeof(gf192_t));
            add_rank1_weights_mt(cur_W, cfg->logM0, 3, batch_scales, batch_u, n_threads);
            m->r0_sc_fold_ms += now_ms() - t_sc0;
        } else {
            m->later_sc_fold_ms += now_ms() - t_sc0;

            /* PoW grinding before sampling prev round's queries */
            double t_pow = now_ms();
            uint64_t nonce = fs_grind_pow(&tr, cfg->pow_bits, n_threads);
            m->pow_ms += now_ms() - t_pow;
            if (cfg->pow_bits > 0) {
                if (rnd == 1) proof_out->off_pow0 = proof_out->len;
                pbuf_write(proof_out, &nonce, 8);
                m->pow_nonce_bytes += 8;
            }

            /* Sample prev round's queries and open prev_tree */
            double t_op = now_ms();
            int q_prev = cfg->q[rnd - 1];
            uint32_t prev_nleaves = (uint32_t)(1ULL << (cfg->logN[rnd - 1] - cfg->log_s[rnd - 1]));
            uint32_t q_idx[256];
            for (int t = 0; t < q_prev; t++) q_idx[t] = fs_squeeze_index(&tr, prev_nleaves - 1u);

            size_t prev_leaf_B = (1ULL << cfg->log_s[rnd - 1]) * (size_t)prev_eb;
            if (rnd == 1) proof_out->off_leaf0 = proof_out->len;
            for (int t = 0; t < q_prev; t++) {
                const uint8_t *lp = (const uint8_t *)prev_cw + (size_t)q_idx[t] * prev_leaf_B;
                pbuf_write(proof_out, lp, prev_leaf_B);
            }
            size_t max_sibs = merkle_dedup_worst_case(prev_tree.height, (size_t)q_prev) + 16;
            uint8_t *sib_buf = (uint8_t *)malloc(max_sibs * 32);
            size_t n_sibs = merkle_open_dedup(&prev_tree, q_idx, (size_t)q_prev, sib_buf, max_sibs);
            if (rnd == 1) proof_out->off_sib0 = proof_out->len;
            pbuf_write(proof_out, sib_buf, n_sibs * 32);
            free(sib_buf);
            m->actual_merkle_hashes += n_sibs;
            m->merkle_bytes_actual += n_sibs * 32;
            m->open_ser_ms += now_ms() - t_op;

            /* Fold opened prev leaves to produce shift points & batch with OOD into cur_W */
            double t_sc1 = now_ms();
            gf192_t gamma = fs_squeeze_gf192(&tr);
            gf192_t gpow = gamma;
            batch_scales[0] = gpow;
            memcpy(batch_u + 0 * 32, ood_u[0], (size_t)cfg->logM[rnd] * sizeof(gf192_t));
            gpow = gf192_mul(gpow, gamma);
            batch_scales[1] = gpow;
            memcpy(batch_u + 1 * 32, ood_u[1], (size_t)cfg->logM[rnd] * sizeof(gf192_t));
            n_batch = 2;
            for (int t = 0; t < q_prev; t++) {
                gpow = gf192_mul(gpow, gamma);
                const uint8_t *lp = (const uint8_t *)prev_cw + (size_t)q_idx[t] * prev_leaf_B;
                gf192_t u_sh[32];
                (void)fold_round_leaf(cfg, rnd - 1, &prev_dom, q_idx[t], lp, prev_alphas, u_sh);
                batch_scales[n_batch] = gpow;
                memcpy(batch_u + (size_t)n_batch * 32, u_sh, (size_t)cfg->logM[rnd] * sizeof(gf192_t));
                n_batch++;
            }
            add_rank1_weights_mt(cur_W, cfg->logM[rnd], n_batch, batch_scales, batch_u, n_threads);
            m->later_sc_fold_ms += now_ms() - t_sc1;

            /* Free prev codeword & prev Merkle tree now! */
            free(prev_cw);
            merkle_free(&prev_tree);
        }

        /* 5. Run k_i Sumcheck & Folding Rounds */
        double t_sc = now_ms();
        int cur_mu = cfg->logM[rnd];
        gf192_t round_alphas[16];
        for (int j = 0; j < k_i; j++) {
            size_t n_pairs = 1ULL << (cur_mu - 1);
            const void *f_src = (rnd == 0 && j == 0) ? witness_base : (const void *)cur_f;
            int f_eb = (rnd == 0 && j == 0) ? base_eb : 24;

            gf192_t c0, c1;
            sc_round_eval_mt(f_src, f_eb, cur_W, n_pairs, n_threads, &c0, &c1);
            gf192_t sc_pair[2] = {c0, c1};
            if (rnd == 0 && j == 0) proof_out->off_sc0 = proof_out->len;
            pbuf_write(proof_out, sc_pair, sizeof(sc_pair));
            fs_absorb(&tr, sc_pair, sizeof(sc_pair));

            gf192_t al = fs_squeeze_gf192(&tr);
            round_alphas[j] = al;

            gf192_t *next_f = (gf192_t *)aligned_alloc(64, (n_pairs < 4 ? 4 : n_pairs) * sizeof(gf192_t));
            gf192_t *next_W = (gf192_t *)aligned_alloc(64, (n_pairs < 4 ? 4 : n_pairs) * sizeof(gf192_t));
            sc_round_fold_mt(f_src, f_eb, cur_W, next_f, next_W, al, n_pairs, n_threads);

            free(cur_f);
            free(cur_W);
            cur_f = next_f;
            cur_W = next_W;
            cur_mu--;
        }
        if (rnd == 0) m->r0_sc_fold_ms += now_ms() - t_sc;
        else          m->later_sc_fold_ms += now_ms() - t_sc;

        /* Save current round's codeword & Merkle tree to be opened after next round commits */
        prev_cw = cw;
        prev_tree = tree;
        prev_dom = dom;
        prev_eb = eb_i;
        memcpy(prev_alphas, round_alphas, sizeof(round_alphas));
    }

    /* 6. Final Round: write final polynomial f_fin, grind final PoW, open last round's tree! */
    size_t M_fin = 1ULL << cfg->logM_fin;
    proof_out->off_fin0 = proof_out->len;
    pbuf_write(proof_out, cur_f, M_fin * sizeof(gf192_t));
    fs_absorb(&tr, cur_f, M_fin * sizeof(gf192_t));

    double t_pow = now_ms();
    uint64_t fin_nonce = fs_grind_pow(&tr, cfg->pow_bits, n_threads);
    m->pow_ms += now_ms() - t_pow;
    if (cfg->pow_bits > 0) {
        pbuf_write(proof_out, &fin_nonce, 8);
        m->pow_nonce_bytes += 8;
    }

    double t_op = now_ms();
    int last = R - 1;
    int q_last = cfg->q[last];
    uint32_t last_nleaves = (uint32_t)(1ULL << (cfg->logN[last] - cfg->log_s[last]));
    uint32_t q_idx[256];
    for (int t = 0; t < q_last; t++) q_idx[t] = fs_squeeze_index(&tr, last_nleaves - 1u);

    size_t last_leaf_B = (1ULL << cfg->log_s[last]) * (size_t)prev_eb;
    for (int t = 0; t < q_last; t++) {
        const uint8_t *lp = (const uint8_t *)prev_cw + (size_t)q_idx[t] * last_leaf_B;
        pbuf_write(proof_out, lp, last_leaf_B);
    }
    size_t max_sibs = merkle_dedup_worst_case(prev_tree.height, (size_t)q_last) + 16;
    uint8_t *sib_buf = (uint8_t *)malloc(max_sibs * 32);
    size_t n_sibs = merkle_open_dedup(&prev_tree, q_idx, (size_t)q_last, sib_buf, max_sibs);
    pbuf_write(proof_out, sib_buf, n_sibs * 32);
    free(sib_buf);
    m->actual_merkle_hashes += n_sibs;
    m->merkle_bytes_actual += n_sibs * 32;
    m->open_ser_ms += now_ms() - t_op;

    free(prev_cw);
    merkle_free(&prev_tree);
    free(cur_f);
    free(cur_W);

    m->total_prove_ms = now_ms() - t_total0;
    m->proof_bytes_actual = proof_out->len;
    m->proof_bytes_payload_only = proof_out->len - m->pow_nonce_bytes;
}

/* ============================================================================
 * Complete Standalone Binary WHIR Verifier (Zero Prover State!)
 * ============================================================================ */
typedef struct {
    gf192_t scale;      /* accumulated batching weight * prod(1 + alpha_r * u_r) */
    gf192_t u[32];      /* coordinates from start_var..logM0-1 */
    int     start_var;  /* global variable index where u[0] starts */
    int     n_vars;     /* number of remaining coords in u[] */
} verif_pt_t;

static int cmp_u32_v(const void *a, const void *b) {
    uint32_t x = *(const uint32_t *)a, y = *(const uint32_t *)b;
    return (x > y) - (x < y);
}

/* Deterministic exact count of deduplicated sibling hashes for given query indices */
static size_t exact_dedup_sib_count(int height, const uint32_t *query_indices, size_t n_queries) {
    uint32_t cur[256], nxt[256];
    memcpy(cur, query_indices, n_queries * sizeof(uint32_t));
    qsort(cur, n_queries, sizeof(uint32_t), cmp_u32_v);
    size_t m = 0;
    for (size_t i = 0; i < n_queries; i++) {
        if (i == 0 || cur[i] != cur[i - 1]) cur[m++] = cur[i];
    }
    size_t cnt = 0;
    for (int lvl = height; lvl >= 1; lvl--) {
        size_t nm = 0, i = 0;
        while (i < m) {
            uint32_t u = cur[i];
            if (i + 1 < m && cur[i + 1] == (u ^ 1u)) {
                nxt[nm++] = u >> 1;
                i += 2;
            } else {
                cnt++;
                nxt[nm++] = u >> 1;
                i += 1;
            }
        }
        memcpy(cur, nxt, nm * sizeof(uint32_t));
        m = nm;
    }
    return cnt;
}

int whir_bin_verify(const whir_bin_cfg_t *cfg,
                    const whir_bin_stmt_t *stmt,
                    const uint8_t *proof_bytes, size_t proof_len,
                    double *verify_ms_out) {
    fft_init();
    double t0 = now_ms();
    size_t pos = 0;
    int base_eb = (cfg->kind == BIN_PROTO_BINIUS32) ? 4 : 2;
    int R = cfg->n_rounds;

    #define READ_BYTES(dst, n) do { \
        if (pos + (n) > proof_len) return 0; \
        memcpy((dst), proof_bytes + pos, (n)); \
        pos += (n); \
    } while (0)

    fs_transcript_t tr;
    fs_init(&tr, "AG_WHIR_BINARY_V1", cfg, stmt);

    /* Track all accumulated rank-1 constraints for final O(M_fin) check */
    verif_pt_t pts[512];
    int n_pts = 0;
    gf192_t sigma = gf192_zero();

    uint8_t prev_root[32] = {0};
    round_dom_t prev_dom;
    memset(&prev_dom, 0, sizeof(prev_dom));
    gf192_t prev_alphas[16];
    int prev_eb = base_eb;
    int global_var = 0;

    for (int rnd = 0; rnd < R; rnd++) {
        round_dom_t dom = describe_round(cfg, rnd);
        int k_i = cfg->log_s[rnd];
        int eb_i = (rnd == 0) ? base_eb : 24;

        /* 1. Read root & absorb */
        uint8_t root[32];
        READ_BYTES(root, 32);
        fs_absorb(&tr, root, 32);

        /* 2. Sample 2 OOD points, read 2 OOD answers & absorb */
        gf192_t ood_u[2][32];
        gf192_t ood_y[2];
        for (int o = 0; o < 2; o++) sample_ood_point(&tr, cfg, &dom, ood_u[o]);
        READ_BYTES(ood_y, 2 * sizeof(gf192_t));
        fs_absorb(&tr, ood_y, 2 * sizeof(gf192_t));

        /* 3. Verify prev round's PoW + Merkle proof + leaf folds -> add shift constraints */
        if (rnd == 0) {
            gf192_t gamma = fs_squeeze_gf192(&tr);
            gf192_t g2 = gf192_mul(gamma, gamma);
            pts[0].scale = gf192_one();
            memcpy(pts[0].u, stmt->z_init, (size_t)cfg->logM0 * sizeof(gf192_t));
            pts[0].start_var = 0; pts[0].n_vars = cfg->logM0;

            pts[1].scale = gamma;
            memcpy(pts[1].u, ood_u[0], (size_t)cfg->logM0 * sizeof(gf192_t));
            pts[1].start_var = 0; pts[1].n_vars = cfg->logM0;

            pts[2].scale = g2;
            memcpy(pts[2].u, ood_u[1], (size_t)cfg->logM0 * sizeof(gf192_t));
            pts[2].start_var = 0; pts[2].n_vars = cfg->logM0;
            n_pts = 3;

            sigma = gf192_add(stmt->y_init, gf192_add(gf192_mul(gamma, ood_y[0]),
                                                      gf192_mul(g2, ood_y[1])));
        } else {
            if (cfg->pow_bits > 0) {
                uint64_t nonce;
                READ_BYTES(&nonce, 8);
                if (!fs_verify_pow(&tr, nonce, cfg->pow_bits)) return 0;
            }
            int q_prev = cfg->q[rnd - 1];
            int prev_h = cfg->logN[rnd - 1] - cfg->log_s[rnd - 1];
            uint32_t prev_nleaves = 1u << prev_h;
            uint32_t q_idx[256];
            for (int t = 0; t < q_prev; t++) q_idx[t] = fs_squeeze_index(&tr, prev_nleaves - 1u);

            size_t prev_leaf_B = (1ULL << cfg->log_s[rnd - 1]) * (size_t)prev_eb;
            size_t leaves_total = (size_t)q_prev * prev_leaf_B;
            if (pos + leaves_total > proof_len) return 0;
            const uint8_t *leaves_ptr = proof_bytes + pos;
            pos += leaves_total;

            size_t n_sibs = exact_dedup_sib_count(prev_h, q_idx, (size_t)q_prev);
            if (pos + n_sibs * 32 > proof_len) return 0;
            const uint8_t *sibs_ptr = proof_bytes + pos;
            pos += n_sibs * 32;

            if (!merkle_verify_dedup(prev_root, prev_nleaves, prev_leaf_B,
                                     q_idx, (size_t)q_prev, leaves_ptr, sibs_ptr, n_sibs)) {
                return 0;
            }

            gf192_t gamma = fs_squeeze_gf192(&tr);
            gf192_t gpow = gamma;
            /* Add 2 OOD constraints */
            for (int o = 0; o < 2; o++) {
                pts[n_pts].scale = gpow;
                memcpy(pts[n_pts].u, ood_u[o], (size_t)cfg->logM[rnd] * sizeof(gf192_t));
                pts[n_pts].start_var = global_var;
                pts[n_pts].n_vars = cfg->logM[rnd];
                n_pts++;
                sigma = gf192_add(sigma, gf192_mul(gpow, ood_y[o]));
                gpow = gf192_mul(gpow, gamma);
            }
            /* Fold each opened leaf and add shift constraint */
            for (int t = 0; t < q_prev; t++) {
                const uint8_t *lp = leaves_ptr + (size_t)t * prev_leaf_B;
                gf192_t u_sh[32];
                gf192_t y_sh = fold_round_leaf(cfg, rnd - 1, &prev_dom, q_idx[t], lp, prev_alphas, u_sh);
                pts[n_pts].scale = gpow;
                memcpy(pts[n_pts].u, u_sh, (size_t)cfg->logM[rnd] * sizeof(gf192_t));
                pts[n_pts].start_var = global_var;
                pts[n_pts].n_vars = cfg->logM[rnd];
                n_pts++;
                sigma = gf192_add(sigma, gf192_mul(gpow, y_sh));
                gpow = gf192_mul(gpow, gamma);
            }
        }

        /* 4. Verify k_i Sumcheck Rounds & fold verifier-side point scalars */
        gf192_t round_alphas[16];
        for (int j = 0; j < k_i; j++) {
            gf192_t sc_pair[2];
            READ_BYTES(sc_pair, sizeof(sc_pair));
            fs_absorb(&tr, sc_pair, sizeof(sc_pair));
            gf192_t c0 = sc_pair[0];
            gf192_t c1 = sc_pair[1];
            gf192_t c2 = gf192_add(sigma, c0); /* c0 + c2 == sigma in char 2! */
            gf192_t al = fs_squeeze_gf192(&tr);
            round_alphas[j] = al;
            /* sigma_next = c0 + c1*al + c2*al^2 */
            sigma = gf192_add(c0, gf192_mul(al, gf192_add(c1, gf192_mul(al, c2))));

            /* Update every tracked point's scalar factor by (1 + al * u_cur) */
            for (int p = 0; p < n_pts; p++) {
                int local_idx = global_var - pts[p].start_var;
                gf192_t fac = gf192_add(gf192_one(), gf192_mul(al, pts[p].u[local_idx]));
                pts[p].scale = gf192_mul(pts[p].scale, fac);
            }
            global_var++;
        }

        memcpy(prev_root, root, 32);
        prev_dom = dom;
        prev_eb = eb_i;
        memcpy(prev_alphas, round_alphas, sizeof(round_alphas));
    }

    /* 5. Read Final Polynomial f_fin */
    size_t M_fin = 1ULL << cfg->logM_fin;
    gf192_t f_fin[128];
    READ_BYTES(f_fin, M_fin * sizeof(gf192_t));
    fs_absorb(&tr, f_fin, M_fin * sizeof(gf192_t));

    /* 6. Verify Final PoW & Final Round's Merkle Openings + Direct Fold Consistency vs f_fin! */
    if (cfg->pow_bits > 0) {
        uint64_t fin_nonce;
        READ_BYTES(&fin_nonce, 8);
        if (!fs_verify_pow(&tr, fin_nonce, cfg->pow_bits)) return 0;
    }
    int last = R - 1;
    int q_last = cfg->q[last];
    int last_h = cfg->logN[last] - cfg->log_s[last];
    uint32_t last_nleaves = 1u << last_h;
    uint32_t q_idx[256];
    for (int t = 0; t < q_last; t++) q_idx[t] = fs_squeeze_index(&tr, last_nleaves - 1u);

    size_t last_leaf_B = (1ULL << cfg->log_s[last]) * (size_t)prev_eb;
    size_t leaves_total = (size_t)q_last * last_leaf_B;
    if (pos + leaves_total > proof_len) return 0;
    const uint8_t *leaves_ptr = proof_bytes + pos;
    pos += leaves_total;

    size_t n_sibs = exact_dedup_sib_count(last_h, q_idx, (size_t)q_last);
    if (pos + n_sibs * 32 > proof_len) return 0;
    const uint8_t *sibs_ptr = proof_bytes + pos;
    pos += n_sibs * 32;

    if (pos != proof_len) return 0; /* Reject trailing garbage bytes! */

    if (!merkle_verify_dedup(prev_root, last_nleaves, last_leaf_B,
                             q_idx, (size_t)q_last, leaves_ptr, sibs_ptr, n_sibs)) {
        return 0;
    }

    for (int t = 0; t < q_last; t++) {
        const uint8_t *lp = leaves_ptr + (size_t)t * last_leaf_B;
        gf192_t u_sh[32];
        gf192_t y_sh = fold_round_leaf(cfg, last, &prev_dom, q_idx[t], lp, prev_alphas, u_sh);
        gf192_t direct = eval_multilin_gf192(f_fin, cfg->logM_fin, u_sh);
        if (!gf192_eq(y_sh, direct)) return 0;
    }

    /* 7. Final Sumcheck Consistency Equation: sum_p pts[p].scale * f_fin(u_rem) == sigma! */
    gf192_t lhs = gf192_zero();
    for (int p = 0; p < n_pts; p++) {
        int off = global_var - pts[p].start_var;
        gf192_t eval_p = eval_multilin_gf192(f_fin, cfg->logM_fin, pts[p].u + off);
        lhs = gf192_add(lhs, gf192_mul(pts[p].scale, eval_p));
    }
    int ok = gf192_eq(lhs, sigma);
    if (verify_ms_out) *verify_ms_out = now_ms() - t0;
    #undef READ_BYTES
    return ok;
}

void whir_bin_run_tamper_suite(const whir_bin_cfg_t *cfg,
                               const whir_bin_stmt_t *stmt,
                               const whir_proof_t *proof,
                               whir_metrics_t *m) {
    uint8_t *copy = (uint8_t *)malloc(proof->len);
    double dummy = 0.0;

    #define CHECK_TAMPER(field, offset) do { \
        memcpy(copy, proof->data, proof->len); \
        copy[(offset)] ^= 0x01u; \
        m->field = !whir_bin_verify(cfg, stmt, copy, proof->len, &dummy); \
    } while (0)

    CHECK_TAMPER(tamper_leaf_rejected, proof->off_leaf0 + 5);
    CHECK_TAMPER(tamper_sib_rejected,  proof->off_sib0  + 3);
    CHECK_TAMPER(tamper_sc_rejected,   proof->off_sc0   + 7);
    CHECK_TAMPER(tamper_ood_rejected,  proof->off_ood0  + 1);
    CHECK_TAMPER(tamper_fin_rejected,  proof->off_fin0  + 11);
    if (cfg->pow_bits > 0) {
        CHECK_TAMPER(tamper_pow_rejected, proof->off_pow0);
    } else {
        m->tamper_pow_rejected = 1;
    }

    #undef CHECK_TAMPER
    free(copy);
}
