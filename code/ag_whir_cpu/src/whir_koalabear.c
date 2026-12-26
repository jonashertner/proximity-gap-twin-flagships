#include "whir_koalabear.h"
#include "blake3.h"
#include <pthread.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static double kb_now_ms(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec * 1000.0 + (double)ts.tv_nsec * 1e-6;
}

/* ============================================================================
 * KoalaBear Fiat-Shamir Transcript & PoW (Exact Same BLAKE3 Sponge!)
 * ============================================================================ */
typedef struct {
    uint8_t  state[32];
    uint64_t ctr;
} kb_fs_t;

static void kb_fs_init(kb_fs_t *tr, const whir_kb_cfg_t *cfg, const whir_kb_stmt_t *stmt) {
    b3_hasher_t h;
    b3_hasher_init(&h);
    const char *tag = "AG_WHIR_KOALABEAR_V1";
    b3_hasher_update(&h, tag, strlen(tag));
    uint32_t hdr[3] = {(uint32_t)cfg->logN0, (uint32_t)cfg->logM0, (uint32_t)cfg->pow_bits};
    b3_hasher_update(&h, hdr, sizeof(hdr));
    b3_hasher_update(&h, stmt->z_init, (size_t)cfg->logM0 * sizeof(kb6_t));
    b3_hasher_update(&h, &stmt->y_init, sizeof(kb6_t));
    b3_hasher_finalize(&h, tr->state);
    tr->ctr = 0;
}

static void kb_fs_absorb(kb_fs_t *tr, const void *data, size_t len) {
    b3_hasher_t h;
    b3_hasher_init(&h);
    b3_hasher_update(&h, tr->state, 32);
    b3_hasher_update(&h, data, len);
    b3_hasher_finalize(&h, tr->state);
    tr->ctr = 0;
}

static void kb_fs_squeeze(kb_fs_t *tr, uint8_t *out, size_t len) {
    uint8_t msg[40];
    memcpy(msg, tr->state, 32);
    size_t off = 0;
    while (off < len) {
        uint64_t c = tr->ctr++;
        memcpy(msg + 32, &c, 8);
        uint8_t blk[32];
        b3_hash_leaf(msg, 40, blk);
        size_t take = (len - off < 32) ? (len - off) : 32;
        memcpy(out + off, blk, take);
        off += take;
    }
}

static kb6_t kb_fs_squeeze_kb6(kb_fs_t *tr) {
    uint32_t raw[6];
    kb_fs_squeeze(tr, (uint8_t *)raw, sizeof(raw));
    kb6_t r;
    for (int i = 0; i < 6; i++) r.c[i] = raw[i] % KB_P;
    return r;
}

static uint32_t kb_fs_squeeze_idx(kb_fs_t *tr, uint32_t mask) {
    uint32_t v;
    kb_fs_squeeze(tr, (uint8_t *)&v, 4);
    return v & mask;
}

static inline int kb_check_pow(const uint8_t d[32], int pow_bits) {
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
} kb_pow_job_t;

static void *kb_pow_worker(void *arg) {
    kb_pow_job_t *j = (kb_pow_job_t *)arg;
    uint8_t msg[40], d[32];
    memcpy(msg, j->state, 32);
    uint64_t step = (uint64_t)j->n_threads;
    for (uint64_t nonce = (uint64_t)j->tid; ; nonce += step) {
        if ((nonce & 1023ULL) == (uint64_t)j->tid && atomic_load_explicit(j->found, memory_order_relaxed)) {
            return NULL;
        }
        memcpy(msg + 32, &nonce, 8);
        b3_hash_leaf(msg, 40, d);
        if (kb_check_pow(d, j->pow_bits)) {
            atomic_store_explicit(j->found, 1, memory_order_relaxed);
            j->winning_nonce = nonce;
            j->did_find = 1;
            return NULL;
        }
    }
}

static uint64_t kb_fs_grind_pow(kb_fs_t *tr, int pow_bits, int n_threads) {
    if (pow_bits <= 0) return 0;
    if (n_threads <= 1 || pow_bits < 12) {
        uint8_t msg[40];
        memcpy(msg, tr->state, 32);
        for (uint64_t nonce = 0;; nonce++) {
            memcpy(msg + 32, &nonce, 8);
            uint8_t d[32];
            b3_hash_leaf(msg, 40, d);
            if (kb_check_pow(d, pow_bits)) {
                kb_fs_absorb(tr, &nonce, 8);
                return nonce;
            }
        }
    }
    int nt = n_threads > 64 ? 64 : n_threads;
    pthread_t ths[64];
    kb_pow_job_t jobs[64];
    atomic_int found = 0;
    for (int t = 0; t < nt; t++) jobs[t] = (kb_pow_job_t){tr->state, pow_bits, t, nt, &found, 0, 0};
    for (int t = 1; t < nt; t++) pthread_create(&ths[t], NULL, kb_pow_worker, &jobs[t]);
    kb_pow_worker(&jobs[0]);
    for (int t = 1; t < nt; t++) pthread_join(ths[t], NULL);
    uint64_t winner = 0;
    for (int t = 0; t < nt; t++) if (jobs[t].did_find) { winner = jobs[t].winning_nonce; break; }
    kb_fs_absorb(tr, &winner, 8);
    return winner;
}

static int kb_fs_verify_pow(kb_fs_t *tr, uint64_t nonce, int pow_bits) {
    if (pow_bits <= 0) return 1;
    uint8_t msg[40], d[32];
    memcpy(msg, tr->state, 32);
    memcpy(msg + 32, &nonce, 8);
    b3_hash_leaf(msg, 40, d);
    if (!kb_check_pow(d, pow_bits)) return 0;
    kb_fs_absorb(tr, &nonce, 8);
    return 1;
}

static void kb_pbuf_write(whir_proof_t *p, const void *src, size_t n) {
    if (p->len + n > p->cap) {
        size_t nc = p->cap ? p->cap * 2 : 65536;
        while (nc < p->len + n) nc *= 2;
        p->data = (uint8_t *)realloc(p->data, nc);
        p->cap = nc;
    }
    memcpy(p->data + p->len, src, n);
    p->len += n;
}

/* ============================================================================
 * Presets Matching Twin Flagship I Table 12 Exact Numbers
 * ============================================================================ */
whir_kb_cfg_t whir_cfg_kb_20_r16(int pow_bits) {
    whir_kb_cfg_t c;
    memset(&c, 0, sizeof(c));
    c.name = "Fair KoalaBear 31-bit RS-WHIR (F_p^6, 2^20, R=1/16)";
    c.logN0 = 20; c.logM0 = 16; c.pow_bits = pow_bits;
    c.n_rounds = 2;
    c.log_s[0] = 6; c.log_s[1] = 4;
    c.logN[0]  = 20; c.logN[1] = 15;
    c.logM[0]  = 16; c.logM[1] = 10;
    c.q[0] = 58; c.q[1] = 47;
    c.logM_fin = 6;
    return c;
}

whir_kb_cfg_t whir_cfg_kb_20_r8(int pow_bits) {
    whir_kb_cfg_t c;
    memset(&c, 0, sizeof(c));
    c.name = "Fair KoalaBear 31-bit RS-WHIR (F_p^6, 2^20, R=1/8)";
    c.logN0 = 20; c.logM0 = 17; c.pow_bits = pow_bits;
    c.n_rounds = 3;
    c.log_s[0] = 5; c.log_s[1] = 3; c.log_s[2] = 3;
    c.logN[0]  = 20; c.logN[1] = 16; c.logN[2] = 14;
    c.logM[0]  = 17; c.logM[1] = 12; c.logM[2] = 9;
    c.q[0] = 78; c.q[1] = 59; c.q[2] = 47;
    c.logM_fin = 6;
    return c;
}

whir_kb_cfg_t whir_cfg_kb_24_r8(int pow_bits) {
    whir_kb_cfg_t c;
    memset(&c, 0, sizeof(c));
    c.name = "Fair KoalaBear 31-bit RS-WHIR (F_p^6, 2^24, R=1/8)";
    c.logN0 = 24; c.logM0 = 21; c.pow_bits = pow_bits;
    c.n_rounds = 4;
    c.log_s[0] = 6; c.log_s[1] = 3; c.log_s[2] = 3; c.log_s[3] = 3;
    c.logN[0]  = 24; c.logN[1] = 19; c.logN[2] = 17; c.logN[3] = 15;
    c.logM[0]  = 21; c.logM[1] = 15; c.logM[2] = 12; c.logM[3] = 9;
    c.q[0] = 79; c.q[1] = 59; c.q[2] = 47; c.q[3] = 39;
    c.logM_fin = 6;
    return c;
}

/* Disjoint multiplicative coset shifts in F_p^* for Rounds 0..3 */
static const uint32_t KB_COSETS[8] = {1u, 3u, 5u, 7u, 11u, 13u, 17u, 19u};

static void kb6_pow2_coords(kb6_t x, int mu, kb6_t *u_out) {
    kb6_t cur = x;
    for (int i = 0; i < mu; i++) {
        u_out[i] = cur;
        cur = kb6_sq(cur);
    }
}

/* Local k-step 2-to-1 FRI leaf folding on bit-reversed NTT coset leaf! */
static kb6_t kb_fold_leaf(int rnd, int logN, int k, uint32_t leaf_idx,
                          const uint8_t *leaf_bytes, const kb6_t *alphas,
                          int logM_next, kb6_t *u_shift) {
    size_t s = 1ULL << k;
    kb6_t buf[128];
    if (rnd == 0) {
        const uint32_t *w32 = (const uint32_t *)leaf_bytes;
        for (size_t j = 0; j < s; j++) buf[j] = kb6_from_base(w32[j]);
    } else {
        memcpy(buf, leaf_bytes, s * sizeof(kb6_t));
    }
    uint32_t inv2 = (KB_P + 1u) / 2u;
    uint32_t coset = KB_COSETS[rnd];
    uint32_t omega_N = kb_pow(KB_OMEGA24, 1ULL << (24 - logN));
    uint32_t base_exp = bitrev_u32(leaf_idx, logN - k);

    uint32_t cur_coset = coset;
    uint32_t cur_omega = omega_N;
    uint32_t cur_base_exp = base_exp;
    int cur_logN = logN;

    for (int r = 0; r < k; r++) {
        int rem_k = k - r;
        size_t pairs = 1ULL << (rem_k - 1);
        uint32_t x_base = kb_mul(cur_coset, kb_pow(cur_omega, cur_base_exp));
        /* Exponent step for pair m: bitrev(2m, rem_k) * 2^{cur_logN - rem_k} */
        uint32_t w_sub = kb_pow(cur_omega, 1ULL << (cur_logN - rem_k));
        for (size_t m = 0; m < pairs; m++) {
            uint32_t sub_exp = bitrev_u32((uint32_t)(2 * m), rem_k);
            uint32_t x = kb_mul(x_base, kb_pow(w_sub, sub_exp));
            uint32_t inv_2x = kb_mul(inv2, kb_inv(x));
            kb6_t vp = buf[2 * m];
            kb6_t vn = buf[2 * m + 1];
            kb6_t f_ev = kb6_scale_base(kb6_add(vp, vn), inv2);
            kb6_t f_od = kb6_scale_base(kb6_sub(vp, vn), inv_2x);
            buf[m] = kb6_add(f_ev, kb6_mul(alphas[r], f_od));
        }
        cur_coset = kb_mul(cur_coset, cur_coset);
        cur_omega = kb_mul(cur_omega, cur_omega);
        cur_logN--;
    }
    /* Folded point is x_fold = cur_coset * cur_omega^{cur_base_exp} */
    uint32_t x_fold = kb_mul(cur_coset, kb_pow(cur_omega, cur_base_exp));
    kb6_pow2_coords(kb6_from_base(x_fold), logM_next, u_shift);
    return buf[0];
}

/* ============================================================================
 * Multi-Threaded Multilinear Evaluation, Weight Addition, & Sumcheck (kb6_t)
 * ============================================================================ */
static kb6_t kb6_eval_multilin(const kb6_t *f, int mu, const kb6_t *u) {
    int lo = mu / 2, hi = mu - lo;
    size_t n_lo = 1ULL << lo, n_hi = 1ULL << hi;
    kb6_t *v_lo = (kb6_t *)malloc(n_lo * sizeof(kb6_t));
    kb6_t *v_hi = (kb6_t *)malloc(n_hi * sizeof(kb6_t));
    v_lo[0] = kb6_one();
    for (int b = 0; b < lo; b++) {
        size_t st = 1ULL << b;
        for (size_t j = 0; j < st; j++) v_lo[j | st] = kb6_mul(v_lo[j], u[b]);
    }
    v_hi[0] = kb6_one();
    for (int b = 0; b < hi; b++) {
        size_t st = 1ULL << b;
        for (size_t j = 0; j < st; j++) v_hi[j | st] = kb6_mul(v_hi[j], u[lo + b]);
    }
    kb6_t tot = kb6_zero();
    for (size_t h = 0; h < n_hi; h++) {
        kb6_t in = kb6_zero();
        const kb6_t *row = f + h * n_lo;
        for (size_t l = 0; l < n_lo; l++) in = kb6_add(in, kb6_mul(row[l], v_lo[l]));
        tot = kb6_add(tot, kb6_mul(in, v_hi[h]));
    }
    free(v_lo); free(v_hi);
    return tot;
}

typedef struct {
    const void  *f;
    int          is_base;
    const kb6_t *v_lo;
    const kb6_t *v_hi;
    size_t       n_lo;
    size_t       n_hi;
    int          tid;
    int          n_threads;
    kb6_t        partial;
} kb_eval_job_t;

static void *kb_eval_worker(void *arg) {
    kb_eval_job_t *j = (kb_eval_job_t *)arg;
    size_t start = (j->n_hi * (size_t)j->tid) / (size_t)j->n_threads;
    size_t end   = (j->n_hi * (size_t)(j->tid + 1)) / (size_t)j->n_threads;
    kb6_t acc = kb6_zero();
    for (size_t h = start; h < end; h++) {
        kb6_t in = kb6_zero();
        size_t base = h * j->n_lo;
        if (j->is_base) {
            const uint32_t *fb = (const uint32_t *)j->f + base;
            for (size_t l = 0; l < j->n_lo; l++) in = kb6_add(in, kb6_scale_base(j->v_lo[l], fb[l]));
        } else {
            const kb6_t *fe = (const kb6_t *)j->f + base;
            for (size_t l = 0; l < j->n_lo; l++) in = kb6_add(in, kb6_mul(fe[l], j->v_lo[l]));
        }
        acc = kb6_add(acc, kb6_mul(in, j->v_hi[h]));
    }
    j->partial = acc;
    return NULL;
}

static kb6_t kb_eval_any_mt(const void *f, int is_base, int mu, const kb6_t *u, int n_threads) {
    int lo = mu / 2, hi = mu - lo;
    size_t n_lo = 1ULL << lo, n_hi = 1ULL << hi;
    kb6_t *v_lo = (kb6_t *)malloc(n_lo * sizeof(kb6_t));
    kb6_t *v_hi = (kb6_t *)malloc(n_hi * sizeof(kb6_t));
    v_lo[0] = kb6_one();
    for (int b = 0; b < lo; b++) {
        size_t st = 1ULL << b;
        for (size_t j = 0; j < st; j++) v_lo[j | st] = kb6_mul(v_lo[j], u[b]);
    }
    v_hi[0] = kb6_one();
    for (int b = 0; b < hi; b++) {
        size_t st = 1ULL << b;
        for (size_t j = 0; j < st; j++) v_hi[j | st] = kb6_mul(v_hi[j], u[lo + b]);
    }
    kb6_t res = kb6_zero();
    if (n_threads <= 1 || (1ULL << mu) < 16384) {
        kb_eval_job_t j = {f, is_base, v_lo, v_hi, n_lo, n_hi, 0, 1, kb6_zero()};
        kb_eval_worker(&j);
        res = j.partial;
    } else {
        int nt = n_threads > 64 ? 64 : n_threads;
        pthread_t ths[64];
        kb_eval_job_t jobs[64];
        for (int t = 0; t < nt; t++) jobs[t] = (kb_eval_job_t){f, is_base, v_lo, v_hi, n_lo, n_hi, t, nt, kb6_zero()};
        for (int t = 1; t < nt; t++) pthread_create(&ths[t], NULL, kb_eval_worker, &jobs[t]);
        kb_eval_worker(&jobs[0]);
        for (int t = 1; t < nt; t++) pthread_join(ths[t], NULL);
        for (int t = 0; t < nt; t++) res = kb6_add(res, jobs[t].partial);
    }
    free(v_lo); free(v_hi);
    return res;
}

typedef struct {
    kb6_t       *W;
    int          mu;
    int          n_pts;
    const kb6_t *scales;
    const kb6_t *u_flat;
    int          tid;
    int          n_threads;
} kb_addw_job_t;

static void *kb_addw_worker(void *arg) {
    kb_addw_job_t *j = (kb_addw_job_t *)arg;
    int lo = j->mu / 2, hi = j->mu - lo;
    size_t n_lo = 1ULL << lo, n_hi = 1ULL << hi;
    size_t h0 = (n_hi * (size_t)j->tid) / (size_t)j->n_threads;
    size_t h1 = (n_hi * (size_t)(j->tid + 1)) / (size_t)j->n_threads;
    if (h0 >= h1) return NULL;
    kb6_t *v_lo = (kb6_t *)malloc(n_lo * sizeof(kb6_t));
    kb6_t *v_hi = (kb6_t *)malloc(n_hi * sizeof(kb6_t));
    for (int p = 0; p < j->n_pts; p++) {
        const kb6_t *up = j->u_flat + (size_t)p * 32;
        v_lo[0] = kb6_one();
        for (int b = 0; b < lo; b++) {
            size_t st = 1ULL << b;
            for (size_t idx = 0; idx < st; idx++) v_lo[idx | st] = kb6_mul(v_lo[idx], up[b]);
        }
        v_hi[0] = j->scales[p];
        for (int b = 0; b < hi; b++) {
            size_t st = 1ULL << b;
            for (size_t idx = 0; idx < st; idx++) v_hi[idx | st] = kb6_mul(v_hi[idx], up[lo + b]);
        }
        for (size_t h = h0; h < h1; h++) {
            kb6_t sh = v_hi[h];
            kb6_t *dst = j->W + h * n_lo;
            for (size_t l = 0; l < n_lo; l++) dst[l] = kb6_add(dst[l], kb6_mul(sh, v_lo[l]));
        }
    }
    free(v_lo); free(v_hi);
    return NULL;
}

static void kb_add_weights_mt(kb6_t *W, int mu, int n_pts, const kb6_t *scales,
                              const kb6_t *u_flat, int n_threads) {
    if (n_pts <= 0) return;
    if (n_threads <= 1 || ((1ULL << mu) * (size_t)n_pts) < 32768) {
        kb_addw_job_t j = {W, mu, n_pts, scales, u_flat, 0, 1};
        kb_addw_worker(&j);
        return;
    }
    int nt = n_threads > 64 ? 64 : n_threads;
    pthread_t ths[64];
    kb_addw_job_t jobs[64];
    for (int t = 0; t < nt; t++) jobs[t] = (kb_addw_job_t){W, mu, n_pts, scales, u_flat, t, nt};
    for (int t = 1; t < nt; t++) pthread_create(&ths[t], NULL, kb_addw_worker, &jobs[t]);
    kb_addw_worker(&jobs[0]);
    for (int t = 1; t < nt; t++) pthread_join(ths[t], NULL);
}

typedef struct {
    const void  *f_in;
    int          is_base;
    const kb6_t *W_in;
    size_t       n_pairs;
    int          tid;
    int          n_threads;
    kb6_t        c0;
    kb6_t        c1;
} kb_sc_eval_job_t;

static void *kb_sc_eval_worker(void *arg) {
    kb_sc_eval_job_t *j = (kb_sc_eval_job_t *)arg;
    size_t start = (j->n_pairs * (size_t)j->tid) / (size_t)j->n_threads;
    size_t end   = (j->n_pairs * (size_t)(j->tid + 1)) / (size_t)j->n_threads;
    kb6_t c0 = kb6_zero(), c1 = kb6_zero();
    for (size_t m = start; m < end; m++) {
        kb6_t w0 = j->W_in[2 * m], w1 = j->W_in[2 * m + 1];
        if (j->is_base) {
            const uint32_t *fb = (const uint32_t *)j->f_in;
            uint32_t f0 = fb[2 * m], f1 = fb[2 * m + 1];
            c0 = kb6_add(c0, kb6_scale_base(w0, f0));
            c1 = kb6_add(c1, kb6_add(kb6_scale_base(w1, f0), kb6_scale_base(w0, f1)));
        } else {
            const kb6_t *fe = (const kb6_t *)j->f_in;
            kb6_t f0 = fe[2 * m], f1 = fe[2 * m + 1];
            c0 = kb6_add(c0, kb6_mul(f0, w0));
            c1 = kb6_add(c1, kb6_add(kb6_mul(f0, w1), kb6_mul(f1, w0)));
        }
    }
    j->c0 = c0; j->c1 = c1;
    return NULL;
}

typedef struct {
    const void  *f_in;
    int          is_base;
    const kb6_t *W_in;
    kb6_t       *f_out;
    kb6_t       *W_out;
    kb6_t        alpha;
    size_t       n_pairs;
    int          tid;
    int          n_threads;
} kb_sc_fold_job_t;

static void *kb_sc_fold_worker(void *arg) {
    kb_sc_fold_job_t *j = (kb_sc_fold_job_t *)arg;
    size_t start = (j->n_pairs * (size_t)j->tid) / (size_t)j->n_threads;
    size_t end   = (j->n_pairs * (size_t)(j->tid + 1)) / (size_t)j->n_threads;
    kb6_t al = j->alpha;
    for (size_t m = start; m < end; m++) {
        if (j->is_base) {
            const uint32_t *fb = (const uint32_t *)j->f_in;
            j->f_out[m] = kb6_add(kb6_from_base(fb[2 * m]), kb6_scale_base(al, fb[2 * m + 1]));
        } else {
            const kb6_t *fe = (const kb6_t *)j->f_in;
            j->f_out[m] = kb6_add(fe[2 * m], kb6_mul(al, fe[2 * m + 1]));
        }
        j->W_out[m] = kb6_add(j->W_in[2 * m], kb6_mul(al, j->W_in[2 * m + 1]));
    }
    return NULL;
}

void whir_kb_make_stmt(const whir_kb_cfg_t *cfg, const uint32_t *witness_base,
                       uint64_t seed, int n_threads, whir_kb_stmt_t *stmt_out) {
    fft_init();
    kb_init_twiddles(cfg->logN0);
    uint8_t msg[16];
    memcpy(msg, &seed, 8);
    uint64_t tag = 0x4B42333345ULL;
    memcpy(msg + 8, &tag, 8);
    uint8_t h[32];
    b3_hash_leaf(msg, 16, h);
    for (int b = 0; b < cfg->logM0; b++) {
        uint8_t inp[40], d[32];
        memcpy(inp, h, 32);
        uint64_t idx = (uint64_t)b;
        memcpy(inp + 32, &idx, 8);
        b3_hash_leaf(inp, 40, d);
        uint32_t raw[6];
        memcpy(raw, d, 24);
        for (int l = 0; l < 6; l++) stmt_out->z_init[b].c[l] = raw[l] % KB_P;
    }
    stmt_out->y_init = kb_eval_any_mt(witness_base, 1, cfg->logM0, stmt_out->z_init, n_threads);
}

/* ============================================================================
 * Complete End-to-End KoalaBear RS-WHIR Prover
 * ============================================================================ */
void whir_kb_prove(const whir_kb_cfg_t *cfg,
                   const uint32_t *witness_base,
                   const whir_kb_stmt_t *stmt,
                   int n_threads,
                   whir_proof_t *proof_out,
                   whir_metrics_t *m) {
    fft_init();
    memset(proof_out, 0, sizeof(*proof_out));
    memset(m, 0, sizeof(*m));
    double t_tot0 = kb_now_ms();

    kb_fs_t tr;
    kb_fs_init(&tr, cfg, stmt);

    int R = cfg->n_rounds;
    for (int rnd = 0; rnd < R; rnd++) {
        int h = cfg->logN[rnd] - cfg->log_s[rnd];
        size_t eb = (rnd == 0) ? 4u : 24u;
        size_t s = 1ULL << cfg->log_s[rnd];
        size_t wc_h = merkle_dedup_worst_case(h, (size_t)cfg->q[rnd]);
        m->leaf_bytes_total += (size_t)cfg->q[rnd] * s * eb;
        m->wc_merkle_hashes += wc_h;
        m->merkle_bytes_wc  += wc_h * 32u;
        m->sc_ood_root_bytes += 32u + (size_t)(2 * cfg->log_s[rnd] + 2) * 24u;
    }
    m->fin_poly_bytes = (1ULL << cfg->logM_fin) * 24u;
    m->proof_bytes_table12_wc = m->leaf_bytes_total + m->merkle_bytes_wc +
                                m->sc_ood_root_bytes + m->fin_poly_bytes;

    void         *prev_cw = NULL;
    merkle_tree_t prev_tree;
    memset(&prev_tree, 0, sizeof(prev_tree));
    kb6_t         prev_alphas[16];
    int           prev_eb = 4;

    kb6_t *cur_f = NULL;
    kb6_t *cur_W = NULL;
    kb6_t  batch_scales[256];
    kb6_t  batch_u[256 * 32];

    for (int rnd = 0; rnd < R; rnd++) {
        size_t N_i = 1ULL << cfg->logN[rnd];
        size_t M_i = 1ULL << cfg->logM[rnd];
        int k_i = cfg->log_s[rnd];
        size_t s_i = 1ULL << k_i;
        size_t n_leaves = N_i >> k_i;
        int eb_i = (rnd == 0) ? 4 : 24;

        /* 1. Encode via KoalaBear Radix-2 NTT (Bit-Reversed) */
        double t0 = kb_now_ms();
        void *cw = aligned_alloc(64, N_i * (size_t)eb_i);
        if (rnd == 0) {
            kb_ntt_base_bitrev(witness_base, (uint32_t *)cw, cfg->logM0, cfg->logN0, n_threads);
            m->r0_fft_ms += kb_now_ms() - t0;
        } else {
            kb6_ntt_coset_bitrev(cur_f, (kb6_t *)cw, KB_COSETS[rnd], cfg->logM[rnd], cfg->logN[rnd], n_threads);
            m->later_fft_ms += kb_now_ms() - t0;
        }

        /* 2. Merkle tree commitment */
        t0 = kb_now_ms();
        merkle_tree_t tree;
        merkle_build(&tree, (const uint8_t *)cw, n_leaves, s_i * (size_t)eb_i, n_threads);
        if (rnd == 0) m->r0_merkle_ms += kb_now_ms() - t0;
        else          m->later_merkle_ms += kb_now_ms() - t0;

        const uint8_t *root = merkle_root(&tree);
        kb_pbuf_write(proof_out, root, 32);
        kb_fs_absorb(&tr, root, 32);

        /* 3. OOD points & evaluations */
        double t_sc0 = kb_now_ms();
        kb6_t ood_u[2][32];
        kb6_t ood_y[2];
        for (int o = 0; o < 2; o++) {
            kb6_t x_ood = kb_fs_squeeze_kb6(&tr);
            kb6_pow2_coords(x_ood, cfg->logM[rnd], ood_u[o]);
            ood_y[o] = kb_eval_any_mt((rnd == 0) ? (const void *)witness_base : (const void *)cur_f,
                                      (rnd == 0), cfg->logM[rnd], ood_u[o], n_threads);
        }
        if (rnd == 0) proof_out->off_ood0 = proof_out->len;
        kb_pbuf_write(proof_out, ood_y, 2 * sizeof(kb6_t));
        kb_fs_absorb(&tr, ood_y, 2 * sizeof(kb6_t));

        /* 4. Open prev round / build weights */
        if (rnd == 0) {
            kb6_t gamma = kb_fs_squeeze_kb6(&tr);
            kb6_t g2 = kb6_mul(gamma, gamma);
            cur_W = (kb6_t *)calloc(M_i, sizeof(kb6_t));
            batch_scales[0] = kb6_one();
            memcpy(batch_u + 0 * 32, stmt->z_init, (size_t)cfg->logM0 * sizeof(kb6_t));
            batch_scales[1] = gamma;
            memcpy(batch_u + 1 * 32, ood_u[0], (size_t)cfg->logM0 * sizeof(kb6_t));
            batch_scales[2] = g2;
            memcpy(batch_u + 2 * 32, ood_u[1], (size_t)cfg->logM0 * sizeof(kb6_t));
            kb_add_weights_mt(cur_W, cfg->logM0, 3, batch_scales, batch_u, n_threads);
            m->r0_sc_fold_ms += kb_now_ms() - t_sc0;
        } else {
            m->later_sc_fold_ms += kb_now_ms() - t_sc0;

            double t_pow = kb_now_ms();
            uint64_t nonce = kb_fs_grind_pow(&tr, cfg->pow_bits, n_threads);
            m->pow_ms += kb_now_ms() - t_pow;
            if (cfg->pow_bits > 0) {
                if (rnd == 1) proof_out->off_pow0 = proof_out->len;
                kb_pbuf_write(proof_out, &nonce, 8);
                m->pow_nonce_bytes += 8;
            }

            double t_op = kb_now_ms();
            int q_prev = cfg->q[rnd - 1];
            uint32_t prev_nleaves = (uint32_t)(1ULL << (cfg->logN[rnd - 1] - cfg->log_s[rnd - 1]));
            uint32_t q_idx[256];
            for (int t = 0; t < q_prev; t++) q_idx[t] = kb_fs_squeeze_idx(&tr, prev_nleaves - 1u);

            size_t prev_leaf_B = (1ULL << cfg->log_s[rnd - 1]) * (size_t)prev_eb;
            if (rnd == 1) proof_out->off_leaf0 = proof_out->len;
            for (int t = 0; t < q_prev; t++) {
                kb_pbuf_write(proof_out, (const uint8_t *)prev_cw + (size_t)q_idx[t] * prev_leaf_B, prev_leaf_B);
            }
            size_t max_sibs = merkle_dedup_worst_case(prev_tree.height, (size_t)q_prev) + 16;
            uint8_t *sib_buf = (uint8_t *)malloc(max_sibs * 32);
            size_t n_sibs = merkle_open_dedup(&prev_tree, q_idx, (size_t)q_prev, sib_buf, max_sibs);
            if (rnd == 1) proof_out->off_sib0 = proof_out->len;
            kb_pbuf_write(proof_out, sib_buf, n_sibs * 32);
            free(sib_buf);
            m->actual_merkle_hashes += n_sibs;
            m->merkle_bytes_actual += n_sibs * 32;
            m->open_ser_ms += kb_now_ms() - t_op;

            double t_sc1 = kb_now_ms();
            kb6_t gamma = kb_fs_squeeze_kb6(&tr);
            kb6_t gpow = gamma;
            batch_scales[0] = gpow;
            memcpy(batch_u + 0 * 32, ood_u[0], (size_t)cfg->logM[rnd] * sizeof(kb6_t));
            gpow = kb6_mul(gpow, gamma);
            batch_scales[1] = gpow;
            memcpy(batch_u + 1 * 32, ood_u[1], (size_t)cfg->logM[rnd] * sizeof(kb6_t));
            int n_batch = 2;
            for (int t = 0; t < q_prev; t++) {
                gpow = kb6_mul(gpow, gamma);
                const uint8_t *lp = (const uint8_t *)prev_cw + (size_t)q_idx[t] * prev_leaf_B;
                kb6_t u_sh[32];
                (void)kb_fold_leaf(rnd - 1, cfg->logN[rnd - 1], cfg->log_s[rnd - 1],
                                   q_idx[t], lp, prev_alphas, cfg->logM[rnd], u_sh);
                batch_scales[n_batch] = gpow;
                memcpy(batch_u + (size_t)n_batch * 32, u_sh, (size_t)cfg->logM[rnd] * sizeof(kb6_t));
                n_batch++;
            }
            kb_add_weights_mt(cur_W, cfg->logM[rnd], n_batch, batch_scales, batch_u, n_threads);
            m->later_sc_fold_ms += kb_now_ms() - t_sc1;

            free(prev_cw);
            merkle_free(&prev_tree);
        }

        /* 5. Sumcheck & folding */
        double t_sc = kb_now_ms();
        int cur_mu = cfg->logM[rnd];
        kb6_t round_alphas[16];
        for (int j = 0; j < k_i; j++) {
            size_t n_pairs = 1ULL << (cur_mu - 1);
            const void *f_src = (rnd == 0 && j == 0) ? (const void *)witness_base : (const void *)cur_f;
            int is_b = (rnd == 0 && j == 0);

            kb6_t c0 = kb6_zero(), c1 = kb6_zero();
            if (n_threads <= 1 || n_pairs < 8192) {
                kb_sc_eval_job_t ej = {f_src, is_b, cur_W, n_pairs, 0, 1, kb6_zero(), kb6_zero()};
                kb_sc_eval_worker(&ej);
                c0 = ej.c0; c1 = ej.c1;
            } else {
                int nt = n_threads > 64 ? 64 : n_threads;
                pthread_t ths[64];
                kb_sc_eval_job_t jobs[64];
                for (int t = 0; t < nt; t++) jobs[t] = (kb_sc_eval_job_t){f_src, is_b, cur_W, n_pairs, t, nt, kb6_zero(), kb6_zero()};
                for (int t = 1; t < nt; t++) pthread_create(&ths[t], NULL, kb_sc_eval_worker, &jobs[t]);
                kb_sc_eval_worker(&jobs[0]);
                for (int t = 1; t < nt; t++) pthread_join(ths[t], NULL);
                for (int t = 0; t < nt; t++) { c0 = kb6_add(c0, jobs[t].c0); c1 = kb6_add(c1, jobs[t].c1); }
            }
            kb6_t sc_pair[2] = {c0, c1};
            if (rnd == 0 && j == 0) proof_out->off_sc0 = proof_out->len;
            kb_pbuf_write(proof_out, sc_pair, sizeof(sc_pair));
            kb_fs_absorb(&tr, sc_pair, sizeof(sc_pair));

            kb6_t al = kb_fs_squeeze_kb6(&tr);
            round_alphas[j] = al;

            kb6_t *next_f = (kb6_t *)aligned_alloc(64, (n_pairs < 4 ? 4 : n_pairs) * sizeof(kb6_t));
            kb6_t *next_W = (kb6_t *)aligned_alloc(64, (n_pairs < 4 ? 4 : n_pairs) * sizeof(kb6_t));
            if (n_threads <= 1 || n_pairs < 8192) {
                kb_sc_fold_job_t fj = {f_src, is_b, cur_W, next_f, next_W, al, n_pairs, 0, 1};
                kb_sc_fold_worker(&fj);
            } else {
                int nt = n_threads > 64 ? 64 : n_threads;
                pthread_t ths[64];
                kb_sc_fold_job_t jobs[64];
                for (int t = 0; t < nt; t++) jobs[t] = (kb_sc_fold_job_t){f_src, is_b, cur_W, next_f, next_W, al, n_pairs, t, nt};
                for (int t = 1; t < nt; t++) pthread_create(&ths[t], NULL, kb_sc_fold_worker, &jobs[t]);
                kb_sc_fold_worker(&jobs[0]);
                for (int t = 1; t < nt; t++) pthread_join(ths[t], NULL);
            }
            free(cur_f); free(cur_W);
            cur_f = next_f; cur_W = next_W;
            cur_mu--;
        }
        if (rnd == 0) m->r0_sc_fold_ms += kb_now_ms() - t_sc;
        else          m->later_sc_fold_ms += kb_now_ms() - t_sc;

        prev_cw = cw;
        prev_tree = tree;
        prev_eb = eb_i;
        memcpy(prev_alphas, round_alphas, sizeof(round_alphas));
    }

    /* 6. Final polynomial + PoW + last round opening */
    size_t M_fin = 1ULL << cfg->logM_fin;
    proof_out->off_fin0 = proof_out->len;
    kb_pbuf_write(proof_out, cur_f, M_fin * sizeof(kb6_t));
    kb_fs_absorb(&tr, cur_f, M_fin * sizeof(kb6_t));

    double t_pow = kb_now_ms();
    uint64_t fin_nonce = kb_fs_grind_pow(&tr, cfg->pow_bits, n_threads);
    m->pow_ms += kb_now_ms() - t_pow;
    if (cfg->pow_bits > 0) {
        kb_pbuf_write(proof_out, &fin_nonce, 8);
        m->pow_nonce_bytes += 8;
    }

    double t_op = kb_now_ms();
    int last = R - 1;
    int q_last = cfg->q[last];
    uint32_t last_nleaves = (uint32_t)(1ULL << (cfg->logN[last] - cfg->log_s[last]));
    uint32_t q_idx[256];
    for (int t = 0; t < q_last; t++) q_idx[t] = kb_fs_squeeze_idx(&tr, last_nleaves - 1u);

    size_t last_leaf_B = (1ULL << cfg->log_s[last]) * (size_t)prev_eb;
    for (int t = 0; t < q_last; t++) {
        kb_pbuf_write(proof_out, (const uint8_t *)prev_cw + (size_t)q_idx[t] * last_leaf_B, last_leaf_B);
    }
    size_t max_sibs = merkle_dedup_worst_case(prev_tree.height, (size_t)q_last) + 16;
    uint8_t *sib_buf = (uint8_t *)malloc(max_sibs * 32);
    size_t n_sibs = merkle_open_dedup(&prev_tree, q_idx, (size_t)q_last, sib_buf, max_sibs);
    kb_pbuf_write(proof_out, sib_buf, n_sibs * 32);
    free(sib_buf);
    m->actual_merkle_hashes += n_sibs;
    m->merkle_bytes_actual += n_sibs * 32;
    m->open_ser_ms += kb_now_ms() - t_op;

    free(prev_cw);
    merkle_free(&prev_tree);
    free(cur_f);
    free(cur_W);

    m->total_prove_ms = kb_now_ms() - t_tot0;
    m->proof_bytes_actual = proof_out->len;
    m->proof_bytes_payload_only = proof_out->len - m->pow_nonce_bytes;
}

/* ============================================================================
 * Complete Standalone KoalaBear RS-WHIR Verifier
 * ============================================================================ */
typedef struct {
    kb6_t scale;
    kb6_t u[32];
    int   start_var;
} kb_vpt_t;

static int cmp_u32_kb(const void *a, const void *b) {
    uint32_t x = *(const uint32_t *)a, y = *(const uint32_t *)b;
    return (x > y) - (x < y);
}

static size_t kb_exact_dedup_sibs(int height, const uint32_t *qs, size_t nq) {
    uint32_t cur[256], nxt[256];
    memcpy(cur, qs, nq * sizeof(uint32_t));
    qsort(cur, nq, sizeof(uint32_t), cmp_u32_kb);
    size_t m = 0;
    for (size_t i = 0; i < nq; i++) if (i == 0 || cur[i] != cur[i - 1]) cur[m++] = cur[i];
    size_t cnt = 0;
    for (int lvl = height; lvl >= 1; lvl--) {
        size_t nm = 0, i = 0;
        while (i < m) {
            uint32_t u = cur[i];
            if (i + 1 < m && cur[i + 1] == (u ^ 1u)) { nxt[nm++] = u >> 1; i += 2; }
            else { cnt++; nxt[nm++] = u >> 1; i += 1; }
        }
        memcpy(cur, nxt, nm * sizeof(uint32_t));
        m = nm;
    }
    return cnt;
}

static int kb6_canonical(kb6_t a) {
    for (int i = 0; i < 6; i++) if (a.c[i] >= KB_P) return 0;
    return 1;
}

int whir_kb_verify(const whir_kb_cfg_t *cfg,
                   const whir_kb_stmt_t *stmt,
                   const uint8_t *proof_bytes, size_t proof_len,
                   double *verify_ms_out) {
    fft_init();
    double t0 = kb_now_ms();
    size_t pos = 0;
    int R = cfg->n_rounds;

    #define KB_READ(dst, n) do { \
        if (pos + (n) > proof_len) return 0; \
        memcpy((dst), proof_bytes + pos, (n)); \
        pos += (n); \
    } while (0)

    kb_fs_t tr;
    kb_fs_init(&tr, cfg, stmt);

    kb_vpt_t pts[512];
    int n_pts = 0;
    kb6_t sigma = kb6_zero();
    uint8_t prev_root[32] = {0};
    kb6_t prev_alphas[16];
    int prev_eb = 4;
    int global_var = 0;

    for (int rnd = 0; rnd < R; rnd++) {
        int k_i = cfg->log_s[rnd];
        int eb_i = (rnd == 0) ? 4 : 24;

        uint8_t root[32];
        KB_READ(root, 32);
        kb_fs_absorb(&tr, root, 32);

        kb6_t ood_u[2][32], ood_y[2];
        for (int o = 0; o < 2; o++) {
            kb6_t x_ood = kb_fs_squeeze_kb6(&tr);
            kb6_pow2_coords(x_ood, cfg->logM[rnd], ood_u[o]);
        }
        KB_READ(ood_y, 2 * sizeof(kb6_t));
        if (!kb6_canonical(ood_y[0]) || !kb6_canonical(ood_y[1])) return 0;
        kb_fs_absorb(&tr, ood_y, 2 * sizeof(kb6_t));

        if (rnd == 0) {
            kb6_t gamma = kb_fs_squeeze_kb6(&tr);
            kb6_t g2 = kb6_mul(gamma, gamma);
            pts[0].scale = kb6_one(); memcpy(pts[0].u, stmt->z_init, (size_t)cfg->logM0 * sizeof(kb6_t)); pts[0].start_var = 0;
            pts[1].scale = gamma;     memcpy(pts[1].u, ood_u[0],     (size_t)cfg->logM0 * sizeof(kb6_t)); pts[1].start_var = 0;
            pts[2].scale = g2;        memcpy(pts[2].u, ood_u[1],     (size_t)cfg->logM0 * sizeof(kb6_t)); pts[2].start_var = 0;
            n_pts = 3;
            sigma = kb6_add(stmt->y_init, kb6_add(kb6_mul(gamma, ood_y[0]), kb6_mul(g2, ood_y[1])));
        } else {
            if (cfg->pow_bits > 0) {
                uint64_t nonce;
                KB_READ(&nonce, 8);
                if (!kb_fs_verify_pow(&tr, nonce, cfg->pow_bits)) return 0;
            }
            int q_prev = cfg->q[rnd - 1];
            int prev_h = cfg->logN[rnd - 1] - cfg->log_s[rnd - 1];
            uint32_t prev_nleaves = 1u << prev_h;
            uint32_t q_idx[256];
            for (int t = 0; t < q_prev; t++) q_idx[t] = kb_fs_squeeze_idx(&tr, prev_nleaves - 1u);

            size_t prev_leaf_B = (1ULL << cfg->log_s[rnd - 1]) * (size_t)prev_eb;
            size_t leaves_total = (size_t)q_prev * prev_leaf_B;
            if (pos + leaves_total > proof_len) return 0;
            const uint8_t *leaves_ptr = proof_bytes + pos;
            pos += leaves_total;

            size_t n_sibs = kb_exact_dedup_sibs(prev_h, q_idx, (size_t)q_prev);
            if (pos + n_sibs * 32 > proof_len) return 0;
            const uint8_t *sibs_ptr = proof_bytes + pos;
            pos += n_sibs * 32;

            if (!merkle_verify_dedup(prev_root, prev_nleaves, prev_leaf_B,
                                     q_idx, (size_t)q_prev, leaves_ptr, sibs_ptr, n_sibs)) return 0;

            kb6_t gamma = kb_fs_squeeze_kb6(&tr);
            kb6_t gpow = gamma;
            for (int o = 0; o < 2; o++) {
                pts[n_pts].scale = gpow;
                memcpy(pts[n_pts].u, ood_u[o], (size_t)cfg->logM[rnd] * sizeof(kb6_t));
                pts[n_pts].start_var = global_var;
                n_pts++;
                sigma = kb6_add(sigma, kb6_mul(gpow, ood_y[o]));
                gpow = kb6_mul(gpow, gamma);
            }
            for (int t = 0; t < q_prev; t++) {
                const uint8_t *lp = leaves_ptr + (size_t)t * prev_leaf_B;
                kb6_t u_sh[32];
                kb6_t y_sh = kb_fold_leaf(rnd - 1, cfg->logN[rnd - 1], cfg->log_s[rnd - 1],
                                          q_idx[t], lp, prev_alphas, cfg->logM[rnd], u_sh);
                pts[n_pts].scale = gpow;
                memcpy(pts[n_pts].u, u_sh, (size_t)cfg->logM[rnd] * sizeof(kb6_t));
                pts[n_pts].start_var = global_var;
                n_pts++;
                sigma = kb6_add(sigma, kb6_mul(gpow, y_sh));
                gpow = kb6_mul(gpow, gamma);
            }
        }

        kb6_t round_alphas[16];
        for (int j = 0; j < k_i; j++) {
            kb6_t sc_pair[2];
            KB_READ(sc_pair, sizeof(sc_pair));
            if (!kb6_canonical(sc_pair[0]) || !kb6_canonical(sc_pair[1])) return 0;
            kb_fs_absorb(&tr, sc_pair, sizeof(sc_pair));
            kb6_t c0 = sc_pair[0], c1 = sc_pair[1];
            kb6_t c2 = kb6_sub(sigma, c0); /* c0 + c2 == sigma in odd char too! */
            kb6_t al = kb_fs_squeeze_kb6(&tr);
            round_alphas[j] = al;
            sigma = kb6_add(c0, kb6_mul(al, kb6_add(c1, kb6_mul(al, c2))));
            for (int p = 0; p < n_pts; p++) {
                int lidx = global_var - pts[p].start_var;
                kb6_t fac = kb6_add(kb6_one(), kb6_mul(al, pts[p].u[lidx]));
                pts[p].scale = kb6_mul(pts[p].scale, fac);
            }
            global_var++;
        }

        memcpy(prev_root, root, 32);
        prev_eb = eb_i;
        memcpy(prev_alphas, round_alphas, sizeof(round_alphas));
    }

    size_t M_fin = 1ULL << cfg->logM_fin;
    kb6_t f_fin[128];
    KB_READ(f_fin, M_fin * sizeof(kb6_t));
    for (size_t i = 0; i < M_fin; i++) if (!kb6_canonical(f_fin[i])) return 0;
    kb_fs_absorb(&tr, f_fin, M_fin * sizeof(kb6_t));

    if (cfg->pow_bits > 0) {
        uint64_t fin_nonce;
        KB_READ(&fin_nonce, 8);
        if (!kb_fs_verify_pow(&tr, fin_nonce, cfg->pow_bits)) return 0;
    }
    int last = R - 1;
    int q_last = cfg->q[last];
    int last_h = cfg->logN[last] - cfg->log_s[last];
    uint32_t last_nleaves = 1u << last_h;
    uint32_t q_idx[256];
    for (int t = 0; t < q_last; t++) q_idx[t] = kb_fs_squeeze_idx(&tr, last_nleaves - 1u);

    size_t last_leaf_B = (1ULL << cfg->log_s[last]) * (size_t)prev_eb;
    size_t leaves_total = (size_t)q_last * last_leaf_B;
    if (pos + leaves_total > proof_len) return 0;
    const uint8_t *leaves_ptr = proof_bytes + pos;
    pos += leaves_total;

    size_t n_sibs = kb_exact_dedup_sibs(last_h, q_idx, (size_t)q_last);
    if (pos + n_sibs * 32 > proof_len) return 0;
    const uint8_t *sibs_ptr = proof_bytes + pos;
    pos += n_sibs * 32;

    if (pos != proof_len) return 0;
    if (!merkle_verify_dedup(prev_root, last_nleaves, last_leaf_B,
                             q_idx, (size_t)q_last, leaves_ptr, sibs_ptr, n_sibs)) return 0;

    for (int t = 0; t < q_last; t++) {
        const uint8_t *lp = leaves_ptr + (size_t)t * last_leaf_B;
        kb6_t u_sh[32];
        kb6_t y_sh = kb_fold_leaf(last, cfg->logN[last], cfg->log_s[last],
                                  q_idx[t], lp, prev_alphas, cfg->logM_fin, u_sh);
        if (!kb6_eq(y_sh, kb6_eval_multilin(f_fin, cfg->logM_fin, u_sh))) return 0;
    }

    kb6_t lhs = kb6_zero();
    for (int p = 0; p < n_pts; p++) {
        int off = global_var - pts[p].start_var;
        kb6_t ev = kb6_eval_multilin(f_fin, cfg->logM_fin, pts[p].u + off);
        lhs = kb6_add(lhs, kb6_mul(pts[p].scale, ev));
    }
    int ok = kb6_eq(lhs, sigma);
    if (verify_ms_out) *verify_ms_out = kb_now_ms() - t0;
    #undef KB_READ
    return ok;
}

void whir_kb_run_tamper_suite(const whir_kb_cfg_t *cfg,
                              const whir_kb_stmt_t *stmt,
                              const whir_proof_t *proof,
                              whir_metrics_t *m) {
    uint8_t *copy = (uint8_t *)malloc(proof->len);
    double dummy = 0.0;
    #define KB_TAMPER(field, offset) do { \
        memcpy(copy, proof->data, proof->len); \
        copy[(offset)] ^= 0x01u; \
        m->field = !whir_kb_verify(cfg, stmt, copy, proof->len, &dummy); \
    } while (0)
    KB_TAMPER(tamper_leaf_rejected, proof->off_leaf0 + 5);
    KB_TAMPER(tamper_sib_rejected,  proof->off_sib0  + 3);
    KB_TAMPER(tamper_sc_rejected,   proof->off_sc0   + 7);
    KB_TAMPER(tamper_ood_rejected,  proof->off_ood0  + 1);
    KB_TAMPER(tamper_fin_rejected,  proof->off_fin0  + 11);
    m->tamper_pow_rejected = 1;
    if (cfg->pow_bits > 0) { KB_TAMPER(tamper_pow_rejected, proof->off_pow0); }
    #undef KB_TAMPER
    free(copy);
}
