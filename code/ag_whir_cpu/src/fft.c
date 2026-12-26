#include "fft.h"
#include "ag_constants.h"
#include <pthread.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

lch_flag16_t  FLAG16_X;
lch_flag16_t  FLAG16_Y8;
lch_flag16_t  FLAG16_Y4;
lch_flag32_t  FLAG32_X;
lch_flag192_t FLAG192_X;
lch_flag192_t FLAG192_Y8;
lch_flag192_t FLAG192_Y4;
lch_flag192_t FLAG192_B32;

static void build_flag16(lch_flag16_t *fl, const uint16_t *basis, int dim) {
    fl->dim = dim;
    fl->inv_e0 = gf16_inv(basis[0]);
    uint16_t unnorm[16];
    for (int u = 0; u < dim; u++) {
        fl->beta[0][u] = gf16_mul(basis[u], fl->inv_e0);
        unnorm[u] = basis[u];
    }
    for (int r = 0; r < dim; r++) {
        uint16_t ar = unnorm[r];
        fl->unnorm_a[r] = ar;
        for (int u = r; u < dim; u++) {
            unnorm[u] = gf16_mul(unnorm[u], (uint16_t)(unnorm[u] ^ ar));
        }
        if (r + 1 < dim) {
            uint16_t b_next = fl->beta[r][r + 1];
            uint16_t s = gf16_mul(b_next, (uint16_t)(b_next ^ 1u));
            uint16_t lam = gf16_inv(s);
            fl->lambda[r] = lam;
            for (int u = r + 1; u < dim; u++) {
                uint16_t bu = fl->beta[r][u];
                fl->beta[r + 1][u] = gf16_mul(lam, gf16_mul(bu, (uint16_t)(bu ^ 1u)));
            }
        }
    }
}

static void build_flag32(lch_flag32_t *fl, const uint32_t *basis, int dim) {
    fl->dim = dim;
    fl->inv_e0 = gf32_inv(basis[0]);
    for (int u = 0; u < dim; u++) fl->beta[0][u] = gf32_mul(basis[u], fl->inv_e0);
    for (int r = 0; r + 1 < dim; r++) {
        uint32_t b_next = fl->beta[r][r + 1];
        uint32_t s = gf32_mul(b_next, b_next ^ 1u);
        uint32_t lam = gf32_inv(s);
        fl->lambda[r] = lam;
        for (int u = r + 1; u < dim; u++) {
            uint32_t bu = fl->beta[r][u];
            fl->beta[r + 1][u] = gf32_mul(lam, gf32_mul(bu, bu ^ 1u));
        }
    }
}

static void build_flag192(lch_flag192_t *fl, const gf192_t *basis, int dim) {
    fl->dim = dim;
    fl->inv_e0 = gf192_inv(basis[0]);
    for (int u = 0; u < dim; u++) fl->beta[0][u] = gf192_mul(basis[u], fl->inv_e0);
    for (int r = 0; r + 1 < dim; r++) {
        gf192_t b_next = fl->beta[r][r + 1];
        gf192_t s = gf192_mul(b_next, gf192_add(b_next, gf192_one()));
        gf192_t lam = gf192_inv(s);
        fl->lambda[r] = lam;
        for (int u = r + 1; u < dim; u++) {
            gf192_t bu = fl->beta[r][u];
            fl->beta[r + 1][u] = gf192_mul(lam, gf192_mul(bu, gf192_add(bu, gf192_one())));
        }
    }
}

static int g_fft_inited = 0;
static void kb_ensure_twiddles(int max_logN);

void fft_init(void) {
    if (g_fft_inited) return;
    g_fft_inited = 1;
    fields_init();

    uint16_t b16[16];
    for (int i = 0; i < 16; i++) b16[i] = (uint16_t)(1u << i);
    build_flag16(&FLAG16_X,  b16, 16);
    build_flag16(&FLAG16_Y8, F8_BASIS16, 8);
    build_flag16(&FLAG16_Y4, F4_BASIS16, 4);

    uint32_t b32[32];
    for (int i = 0; i < 32; i++) b32[i] = (1u << i);
    build_flag32(&FLAG32_X, b32, 32);

    gf192_t bx[24];
    for (int i = 0; i < 24; i++) {
        bx[i].w[0] = X_BASIS_24[i][0];
        bx[i].w[1] = X_BASIS_24[i][1];
        bx[i].w[2] = X_BASIS_24[i][2];
    }
    build_flag192(&FLAG192_X, bx, 24);

    gf192_t by8[8];
    for (int i = 0; i < 8; i++) by8[i] = gf192_from_gf16(F8_BASIS16[i]);
    build_flag192(&FLAG192_Y8, by8, 8);

    gf192_t by4[4];
    for (int i = 0; i < 4; i++) by4[i] = gf192_from_gf16(F4_BASIS16[i]);
    build_flag192(&FLAG192_Y4, by4, 4);

    gf192_t bb32[32];
    for (int i = 0; i < 32; i++) bb32[i] = gf192_from_gf32(1u << i);
    build_flag192(&FLAG192_B32, bb32, 32);
}

void kb_init_twiddles(int max_logN) {
    kb_ensure_twiddles(max_logN);
}

/* ============================================================================
 * Tower Coordinate Helpers
 * ============================================================================ */
uint16_t lch16_eval_hat_L(const lch_flag16_t *fl, uint16_t z, int r) {
    uint16_t cur = gf16_mul(z, fl->inv_e0);
    for (int i = 0; i < r; i++) {
        cur = gf16_mul(fl->lambda[i], gf16_mul(cur, (uint16_t)(cur ^ 1u)));
    }
    return cur;
}

void lch16_tower_coords(const lch_flag16_t *fl, uint16_t z, int start_r, int count, uint16_t *out) {
    if (count <= 0) return;
    uint16_t cur = lch16_eval_hat_L(fl, z, start_r);
    out[0] = cur;
    for (int i = 1; i < count; i++) {
        cur = gf16_mul(fl->lambda[start_r + i - 1], gf16_mul(cur, (uint16_t)(cur ^ 1u)));
        out[i] = cur;
    }
}

gf192_t lch192_eval_hat_L(const lch_flag192_t *fl, gf192_t z, int r) {
    gf192_t cur = gf192_mul(z, fl->inv_e0);
    for (int i = 0; i < r; i++) {
        cur = gf192_mul(fl->lambda[i], gf192_mul(cur, gf192_add(cur, gf192_one())));
    }
    return cur;
}

gf192_t lch192_step_hat_L(const lch_flag192_t *fl, gf192_t hat_z, int from_r, int to_r) {
    gf192_t cur = hat_z;
    for (int i = from_r; i < to_r; i++) {
        cur = gf192_mul(fl->lambda[i], gf192_mul(cur, gf192_add(cur, gf192_one())));
    }
    return cur;
}

void lch192_tower_coords(const lch_flag192_t *fl, gf192_t z, int start_r, int count, gf192_t *out) {
    if (count <= 0) return;
    gf192_t cur = lch192_eval_hat_L(fl, z, start_r);
    out[0] = cur;
    for (int i = 1; i < count; i++) {
        cur = gf192_mul(fl->lambda[start_r + i - 1], gf192_mul(cur, gf192_add(cur, gf192_one())));
        out[i] = cur;
    }
}

void lch192_tower_coords_from_hat(const lch_flag192_t *fl, gf192_t hat_z_start, int start_r, int count, gf192_t *out) {
    if (count <= 0) return;
    gf192_t cur = hat_z_start;
    out[0] = cur;
    for (int i = 1; i < count; i++) {
        cur = gf192_mul(fl->lambda[start_r + i - 1], gf192_mul(cur, gf192_add(cur, gf192_one())));
        out[i] = cur;
    }
}

/* ============================================================================
 * 1D GF(2^16) LCH FFT (in-place, buf size 2^d, coeffs in buf[0..2^k-1])
 * ============================================================================ */
void lch16_fft_1d(const lch_flag16_t *fl, uint16_t c0, uint16_t *buf, int k, int d) {
    size_t M = 1ULL << k;
    size_t N = 1ULL << d;
    /* Replicate zero-odd stages r = d-1 down to k */
    for (size_t off = M; off < N; off += M) {
        memcpy(buf + off, buf, M * sizeof(uint16_t));
    }
    /* Compute hat_L_r(c0) for r = 0..k-1 */
    uint16_t hc[16];
    if (k > 0) lch16_tower_coords(fl, c0, 0, k, hc);

    /* Stages r = k-1 down to 0 */
    for (int r = k - 1; r >= 0; r--) {
        size_t half = 1ULL << r;
        size_t step = half << 1;
        size_t n_blocks = N >> (r + 1);
        uint16_t y_blk = hc[r];
        for (size_t b = 0; b < n_blocks; b++) {
            gf16_lch_butterfly_vec(buf + b * step, buf + b * step + half, y_blk, half);
            /* Incremental Gray-like update to next block's twiddle:
             * b -> b+1 flips bits 0..ctz(b+1) of b! */
            if (b + 1 < n_blocks) {
                uint32_t diff = (uint32_t)(b ^ (b + 1));
                while (diff) {
                    int bit = __builtin_ctz(diff);
                    y_blk ^= fl->beta[r][r + 1 + bit];
                    diff &= diff - 1;
                }
            }
        }
    }
}

/* Fast specialized in-place 1D LCH FFT for small sizes (d = k = 4 or 8) with precomputed twiddles */
static inline void lch16_fft_small_y(const lch_flag16_t *fl, uint16_t c0, uint16_t *buf, int d) {
    uint16_t hc[8];
    lch16_tower_coords(fl, c0, 0, d, hc);
    size_t N = 1ULL << d;
    for (int r = d - 1; r >= 0; r--) {
        size_t half = 1ULL << r;
        size_t step = half << 1;
        size_t n_blocks = N >> (r + 1);
        uint16_t y_blk = hc[r];
        for (size_t b = 0; b < n_blocks; b++) {
            uint16_t *e = buf + b * step;
            uint16_t *o = e + half;
            if (half >= 16) {
                gf16_lch_butterfly_vec(e, o, y_blk, half);
            } else if (y_blk == 0) {
                for (size_t i = 0; i < half; i++) o[i] ^= e[i];
            } else {
                uint32_t ly = gf16_log[y_blk];
                for (size_t i = 0; i < half; i++) {
                    uint16_t oi = o[i];
                    uint16_t v0 = (uint16_t)(e[i] ^ (oi ? gf16_exp[ly + gf16_log[oi]] : 0));
                    e[i] = v0;
                    o[i] = (uint16_t)(v0 ^ oi);
                }
            }
            if (b + 1 < n_blocks) {
                uint32_t diff = (uint32_t)(b ^ (b + 1));
                while (diff) {
                    int bit = __builtin_ctz(diff);
                    y_blk ^= fl->beta[r][r + 1 + bit];
                    diff &= diff - 1;
                }
            }
        }
    }
}

/* ============================================================================
 * Vectorized 2D Sub-Hermitian AG-FFT over GF(2^16) (C_20 and H_256)
 * & Interleaved GF(2^16) RS-WHIR FFT (same Pass-1 x-FFT, skipping Pass-2!)
 * ============================================================================ */
typedef struct {
    uint16_t *evals;
    size_t    row_len;   /* 1 << dy_bits */
    int       dx_k;
    int       dy_bits;
    int       do_y_fft;
    int       tid;
    int       n_threads;
    int       stage_r;
} ag16_job_t;

/* Pass 1: x-FFT on evals[x_idx * row_len + iy] (vectorized across row_len contiguous elements!).
 * Notice: when dx_k < 16, replicating [0..2^{dx_k}-1] into the 2^{16 - dx_k} cosets gives
 * 2^{16 - dx_k} COMPLETELY INDEPENDENT sub-FFTs of size 2^{dx_k} (each with a different coset shift c_x)!
 * For R_0 = 1/8, that's 8 independent sub-FFTs; wait: even better, for ANY r < dx_k,
 * the 2^{16 - 1 - r} blocks are 100% independent! So we can split across n_threads cleanly!
 */
typedef struct {
    uint16_t *evals;
    size_t    row_len;
    int       dx_k;
    int       tid;
    int       n_threads;
} xfft_chunk_job_t;

/* Even simpler and BETTER cache locality (zero barriers!):
 * Since evals has 2^16 rows of `row_len` elements (512B for H_256, 32B for C_20):
 * Split `row_len` columns across threads? Wait: for C_20 row_len = 16 (< 18 threads!).
 * Instead, split the 2^{16 - dx_k} top cosets? At R_0 = 1/8, there are only 8 cosets (< 18 threads!).
 * WAIT A SECOND! How do you parallelize a 2^{16} x-FFT across 18 threads with ZERO thread stalls AND L2 cache residency?!
 * Easy! Run top levels r = dx_k - 1 down to r = 10 (only 3 levels: r = 12, 11, 10! That's 2^6 = 64 independent chunks of 1024 x-rows = 512 KiB each!),
 * and then each thread runs ALL remaining levels r = 9 down to 0 PLUS the entire Pass-2 y-FFT on its assigned chunks (each chunk fits ENTIRELY in L2 cache -> ZERO DRAM traffic for the last 10 x-levels + all 8 y-levels!!)!
 * WHOA!! THAT'S CACHE-OBLIVIOUS / L2-FUSED PARALLEL AG-FFT!!
 */

typedef struct {
    uint16_t *evals;
    size_t    row_len;
    int       dx_k;
    int       split_r;     /* chunks have 2^{split_r} x-rows */
    int       dy_bits;
    int       do_y_fft;    /* 0 = interleaved RS, 1 = C_20/H_256 2D, 2 = T_28 3D */
    int       tid;
    int       n_threads;
} ag16_fused_job_t;

typedef struct {
    uint16_t *evals;
    size_t    row_len;
    int       r;
    int       tid;
    int       n_threads;
} ag16_top_stage_job_t;

static void *ag16_top_stage_worker(void *arg) {
    ag16_top_stage_job_t *j = (ag16_top_stage_job_t *)arg;
    int r = j->r;
    size_t half = 1ULL << r;
    size_t step = half << 1;
    size_t n_blocks = (1ULL << 16) >> (r + 1);
    size_t row_len = j->row_len;

    /* Total work units: n_blocks * half rows of length row_len!
     * Slice evenly across n_threads so all 18 cores are 100% utilized even at r = 12 (8 blocks)! */
    size_t total_pairs = n_blocks * half;
    size_t start = (total_pairs * (size_t)j->tid) / (size_t)j->n_threads;
    size_t end   = (total_pairs * (size_t)(j->tid + 1)) / (size_t)j->n_threads;

    size_t cur = start;
    while (cur < end) {
        size_t b = cur / half;
        size_t off = cur % half;
        size_t take = half - off;
        if (cur + take > end) take = end - cur;

        /* Compute twiddle y_blk for block b */
        uint16_t y_blk = 0;
        size_t bb = b;
        while (bb) {
            int bit = __builtin_ctzll(bb);
            y_blk ^= FLAG16_X.beta[r][r + 1 + bit];
            bb &= bb - 1;
        }
        uint16_t *e = j->evals + (b * step + off) * row_len;
        uint16_t *o = e + half * row_len;
        gf16_lch_butterfly_vec(e, o, y_blk, take * row_len);
        cur += take;
    }
    return NULL;
}

static void *ag16_fused_worker(void *arg) {
    ag16_fused_job_t *j = (ag16_fused_job_t *)arg;
    size_t chunk_x = 1ULL << j->split_r;
    size_t n_chunks = (1ULL << 16) >> j->split_r;
    size_t row_len = j->row_len;

    for (size_t c = (size_t)j->tid; c < n_chunks; c += (size_t)j->n_threads) {
        size_t x_base = c * chunk_x;
        uint16_t *chunk_ptr = j->evals + x_base * row_len;

        /* Remaining x-FFT levels r = split_r - 1 down to 0, ALL inside L2 cache! */
        for (int r = j->split_r - 1; r >= 0; r--) {
            size_t half = 1ULL << r;
            size_t step = half << 1;
            size_t local_blocks = chunk_x >> (r + 1);
            size_t b_base = x_base >> (r + 1);
            /* Compute initial y_blk for block b_base */
            uint16_t y_blk = 0;
            size_t bb = b_base;
            while (bb) {
                int bit = __builtin_ctzll(bb);
                y_blk ^= FLAG16_X.beta[r][r + 1 + bit];
                bb &= bb - 1;
            }
            for (size_t lb = 0; lb < local_blocks; lb++) {
                uint16_t *e = chunk_ptr + (lb * step) * row_len;
                uint16_t *o = e + half * row_len;
                gf16_lch_butterfly_vec(e, o, y_blk, half * row_len);
                if (lb + 1 < local_blocks) {
                    size_t gb = b_base + lb;
                    uint32_t diff = (uint32_t)(gb ^ (gb + 1));
                    while (diff) {
                        int bit = __builtin_ctz(diff);
                        y_blk ^= FLAG16_X.beta[r][r + 1 + bit];
                        diff &= diff - 1;
                    }
                }
            }
        }

        /* Pass 2: In-cache y-FFT (or y1+y2 FFT for T_28) on every x in this chunk! */
        if (j->do_y_fft == 1) {
            const lch_flag16_t *yfl = (j->dy_bits == 8) ? &FLAG16_Y8 : &FLAG16_Y4;
            const uint16_t *y0_tbl = (j->dy_bits == 8) ? H256_Y0 : C20_Y0;
            for (size_t lx = 0; lx < chunk_x; lx++) {
                uint16_t x_val = (uint16_t)(x_base + lx); /* canonical basis: x_idx == field element! */
                lch16_fft_small_y(yfl, y0_tbl[x_val], chunk_ptr + lx * row_len, j->dy_bits);
            }
        } else if (j->do_y_fft == 2) {
            /* 3-Variable Tower T_28: row_len = 4096 = 256 * 16 (y1_idx * 16 + y2_idx) */
            for (size_t lx = 0; lx < chunk_x; lx++) {
                uint16_t x_val = (uint16_t)(x_base + lx);
                uint16_t *x_slice = chunk_ptr + lx * 4096;
                uint16_t y1_c0 = H256_Y0[x_val];
                /* Step 2a: y1-FFT (8 levels, each row is 16 contiguous uint16_t!) */
                uint16_t hc1[8];
                lch16_tower_coords(&FLAG16_Y8, y1_c0, 0, 8, hc1);
                for (int r = 7; r >= 0; r--) {
                    size_t half = 1ULL << r;
                    size_t step = half << 1;
                    size_t nb = 256u >> (r + 1);
                    uint16_t yb = hc1[r];
                    for (size_t b = 0; b < nb; b++) {
                        gf16_lch_butterfly_vec(x_slice + (b * step) * 16,
                                               x_slice + (b * step + half) * 16, yb, half * 16);
                        if (b + 1 < nb) {
                            uint32_t diff = (uint32_t)(b ^ (b + 1));
                            while (diff) {
                                int bit = __builtin_ctz(diff);
                                yb ^= FLAG16_Y8.beta[r][r + 1 + bit];
                                diff &= diff - 1;
                            }
                        }
                    }
                }
                /* Step 2b: y2-FFT (4 levels on each 16-element fiber above y1) */
                /* Reconstruct y1(y1_idx) = y1_c0 ^ sum bits of F8_BASIS16 */
                uint16_t y1_cur = y1_c0;
                for (uint32_t iy1 = 0; iy1 < 256; iy1++) {
                    lch16_fft_small_y(&FLAG16_Y4, C20_Y0[y1_cur], x_slice + iy1 * 16, 4);
                    if (iy1 + 1 < 256) {
                        uint32_t diff = iy1 ^ (iy1 + 1);
                        while (diff) {
                            int bit = __builtin_ctz(diff);
                            y1_cur ^= F8_BASIS16[bit];
                            diff &= diff - 1;
                        }
                    }
                }
            }
        }
    }
    return NULL;
}

static void run_ag16_pipeline(const uint16_t *coeffs, uint16_t *evals,
                              int dx_k, int dy_bits, int do_y_fft, int n_threads) {
    size_t row_len = 1ULL << dy_bits;
    size_t Mx = 1ULL << dx_k;
    size_t Nx = 1ULL << 16;

    /* Copy coeffs into [0..Mx-1] and replicate across all 2^{16 - dx_k} cosets */
    memcpy(evals, coeffs, Mx * row_len * sizeof(uint16_t));
    for (size_t off = Mx; off < Nx; off += Mx) {
        memcpy(evals + off * row_len, evals, Mx * row_len * sizeof(uint16_t));
    }

    int split_r = dx_k;
    if (n_threads > 1) {
        /* Choose split_r so there are at least 4 * n_threads chunks (64 or 128 chunks) */
        split_r = 9; /* 128 chunks of 512 x-rows -> fits nicely in L2 cache! */
        if (do_y_fft == 2) split_r = 7; /* 512 chunks of 128 x-rows = 1 MiB each for T_28! */
        if (split_r > dx_k) split_r = dx_k;
    } else {
        split_r = (do_y_fft == 2) ? 7 : 9;
        if (split_r > dx_k) split_r = dx_k;
    }

    /* Top x-stages r = dx_k - 1 down to split_r */
    for (int r = dx_k - 1; r >= split_r; r--) {
        if (n_threads <= 1) {
            ag16_top_stage_job_t j = {evals, row_len, r, 0, 1};
            ag16_top_stage_worker(&j);
        } else {
            pthread_t ths[64];
            ag16_top_stage_job_t jobs[64];
            int nt = n_threads > 64 ? 64 : n_threads;
            for (int t = 0; t < nt; t++) {
                jobs[t] = (ag16_top_stage_job_t){evals, row_len, r, t, nt};
            }
            for (int t = 1; t < nt; t++) pthread_create(&ths[t], NULL, ag16_top_stage_worker, &jobs[t]);
            ag16_top_stage_worker(&jobs[0]);
            for (int t = 1; t < nt; t++) pthread_join(ths[t], NULL);
        }
    }

    /* Fused lower x-stages + y-FFT per L2-resident chunk */
    if (n_threads <= 1) {
        ag16_fused_job_t j = {evals, row_len, dx_k, split_r, dy_bits, do_y_fft, 0, 1};
        ag16_fused_worker(&j);
    } else {
        pthread_t ths[64];
        ag16_fused_job_t jobs[64];
        int nt = n_threads > 64 ? 64 : n_threads;
        for (int t = 0; t < nt; t++) {
            jobs[t] = (ag16_fused_job_t){evals, row_len, dx_k, split_r, dy_bits, do_y_fft, t, nt};
        }
        for (int t = 1; t < nt; t++) pthread_create(&ths[t], NULL, ag16_fused_worker, &jobs[t]);
        ag16_fused_worker(&jobs[0]);
        for (int t = 1; t < nt; t++) pthread_join(ths[t], NULL);
    }
}

void ag16_fft_2d(const uint16_t *coeffs, uint16_t *evals, int dx_k, int dy_bits, int n_threads) {
    run_ag16_pipeline(coeffs, evals, dx_k, dy_bits, 1, n_threads);
}

void ag16_fft_3d_t28(const uint16_t *coeffs, uint16_t *evals, int dx_k, int n_threads) {
    run_ag16_pipeline(coeffs, evals, dx_k, 12, 2, n_threads);
}

void interleaved16_fft(const uint16_t *coeffs, uint16_t *evals, int dx_k, int row_bits, int n_threads) {
    run_ag16_pipeline(coeffs, evals, dx_k, row_bits, 0, n_threads);
}

/* ============================================================================
 * 1D GF(2^32) LCH FFT (Binius Round 0) - Cache-Blocked + Multi-Threaded!
 * ============================================================================ */
typedef struct {
    const lch_flag32_t *fl;
    uint32_t *evals;
    int       d;
    int       r;
    int       tid;
    int       n_threads;
} lch32_top_job_t;

static void *lch32_top_worker(void *arg) {
    lch32_top_job_t *j = (lch32_top_job_t *)arg;
    int r = j->r;
    size_t half = 1ULL << r;
    size_t step = half << 1;
    size_t n_blocks = (1ULL << j->d) >> (r + 1);
    size_t total_pairs = n_blocks * half;
    size_t start = (total_pairs * (size_t)j->tid) / (size_t)j->n_threads;
    size_t end   = (total_pairs * (size_t)(j->tid + 1)) / (size_t)j->n_threads;
    size_t cur = start;
    while (cur < end) {
        size_t b = cur / half;
        size_t off = cur % half;
        size_t take = half - off;
        if (cur + take > end) take = end - cur;
        uint32_t yb = 0;
        size_t bb = b;
        while (bb) {
            int bit = __builtin_ctzll(bb);
            yb ^= j->fl->beta[r][r + 1 + bit];
            bb &= bb - 1;
        }
        gf32_lch_butterfly_vec(j->evals + b * step + off,
                               j->evals + b * step + off + half, yb, take);
        cur += take;
    }
    return NULL;
}

typedef struct {
    const lch_flag32_t *fl;
    uint32_t *evals;
    int       d;
    int       split_r;
    int       tid;
    int       n_threads;
} lch32_sub_job_t;

static void *lch32_sub_worker(void *arg) {
    lch32_sub_job_t *j = (lch32_sub_job_t *)arg;
    size_t chunk = 1ULL << j->split_r;
    size_t n_chunks = (1ULL << j->d) >> j->split_r;
    for (size_t c = (size_t)j->tid; c < n_chunks; c += (size_t)j->n_threads) {
        size_t base = c * chunk;
        uint32_t *ptr = j->evals + base;
        for (int r = j->split_r - 1; r >= 0; r--) {
            size_t half = 1ULL << r;
            size_t step = half << 1;
            size_t lb_cnt = chunk >> (r + 1);
            size_t b_base = base >> (r + 1);
            uint32_t yb = 0;
            size_t bb = b_base;
            while (bb) {
                int bit = __builtin_ctzll(bb);
                yb ^= j->fl->beta[r][r + 1 + bit];
                bb &= bb - 1;
            }
            for (size_t lb = 0; lb < lb_cnt; lb++) {
                gf32_lch_butterfly_vec(ptr + lb * step, ptr + lb * step + half, yb, half);
                if (lb + 1 < lb_cnt) {
                    size_t gb = b_base + lb;
                    uint64_t diff = gb ^ (gb + 1);
                    while (diff) {
                        int bit = __builtin_ctzll(diff);
                        yb ^= j->fl->beta[r][r + 1 + bit];
                        diff &= diff - 1;
                    }
                }
            }
        }
    }
    return NULL;
}

void lch32_fft_1d(const lch_flag32_t *fl, const uint32_t *coeffs, uint32_t *evals,
                  int k, int d, int n_threads) {
    size_t M = 1ULL << k;
    size_t N = 1ULL << d;
    memcpy(evals, coeffs, M * sizeof(uint32_t));
    for (size_t off = M; off < N; off += M) {
        memcpy(evals + off, evals, M * sizeof(uint32_t));
    }
    int split_r = 15; /* 32768 * 4B = 128 KiB chunks in L2 cache */
    if (split_r > k) split_r = k;
    if (d - split_r < 6 && d >= 6) split_r = d - 6;
    if (split_r > k) split_r = k;

    for (int r = k - 1; r >= split_r; r--) {
        if (n_threads <= 1) {
            lch32_top_job_t j = {fl, evals, d, r, 0, 1};
            lch32_top_worker(&j);
        } else {
            pthread_t ths[64];
            lch32_top_job_t jobs[64];
            int nt = n_threads > 64 ? 64 : n_threads;
            for (int t = 0; t < nt; t++) jobs[t] = (lch32_top_job_t){fl, evals, d, r, t, nt};
            for (int t = 1; t < nt; t++) pthread_create(&ths[t], NULL, lch32_top_worker, &jobs[t]);
            lch32_top_worker(&jobs[0]);
            for (int t = 1; t < nt; t++) pthread_join(ths[t], NULL);
        }
    }
    if (n_threads <= 1) {
        lch32_sub_job_t j = {fl, evals, d, split_r, 0, 1};
        lch32_sub_worker(&j);
    } else {
        pthread_t ths[64];
        lch32_sub_job_t jobs[64];
        int nt = n_threads > 64 ? 64 : n_threads;
        for (int t = 0; t < nt; t++) jobs[t] = (lch32_sub_job_t){fl, evals, d, split_r, t, nt};
        for (int t = 1; t < nt; t++) pthread_create(&ths[t], NULL, lch32_sub_worker, &jobs[t]);
        lch32_sub_worker(&jobs[0]);
        for (int t = 1; t < nt; t++) pthread_join(ths[t], NULL);
    }
}

/* ============================================================================
 * GF(2^192) LCH FFT (Round 1+: P^1, C_6, C_3)
 * ============================================================================ */
static inline void gf192_lch_butterfly_vec(gf192_t *e, gf192_t *o, gf192_t y, size_t n) {
    for (size_t i = 0; i < n; i++) {
        gf192_t oi = o[i];
        gf192_t v0 = gf192_add(e[i], gf192_mul(y, oi));
        e[i] = v0;
        o[i] = gf192_add(v0, oi);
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
    int      tid;
    int      n_threads;
} lch192_top_job_t;

static void *lch192_top_worker(void *arg) {
    lch192_top_job_t *j = (lch192_top_job_t *)arg;
    int r = j->r;
    int fr = j->start_r + r;
    size_t half = 1ULL << r;
    size_t step = half << 1;
    size_t n_blocks = (1ULL << j->d) >> (r + 1);
    size_t total_pairs = n_blocks * half;
    size_t start = (total_pairs * (size_t)j->tid) / (size_t)j->n_threads;
    size_t end   = (total_pairs * (size_t)(j->tid + 1)) / (size_t)j->n_threads;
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
        gf192_lch_butterfly_vec(j->evals + (b * step + off) * j->row_len,
                                j->evals + (b * step + off + half) * j->row_len,
                                yb, take * j->row_len);
        cur += take;
    }
    return NULL;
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
    int      tid;
    int      n_threads;
} lch192_sub_job_t;

static void *lch192_sub_worker(void *arg) {
    lch192_sub_job_t *j = (lch192_sub_job_t *)arg;
    size_t chunk = 1ULL << j->split_r;
    size_t n_chunks = (1ULL << j->d) >> j->split_r;
    size_t row_len = j->row_len;
    gf192_t inv_ay = gf192_one();
    if (j->y_bits > 0) {
        inv_ay = gf192_from_gf16(gf16_inv(FLAG16_Y8.unnorm_a[j->y_start_r]));
    }

    for (size_t c = (size_t)j->tid; c < n_chunks; c += (size_t)j->n_threads) {
        size_t base = c * chunk;
        gf192_t *ptr = j->evals + base * row_len;
        for (int r = j->split_r - 1; r >= 0; r--) {
            int fr = j->start_r + r;
            size_t half = 1ULL << r;
            size_t step = half << 1;
            size_t lb_cnt = chunk >> (r + 1);
            size_t b_base = base >> (r + 1);
            gf192_t yb = j->hc[r];
            size_t bb = b_base;
            while (bb) {
                int bit = __builtin_ctzll(bb);
                yb = gf192_add(yb, j->fl->beta[fr][fr + 1 + bit]);
                bb &= bb - 1;
            }
            for (size_t lb = 0; lb < lb_cnt; lb++) {
                gf192_lch_butterfly_vec(ptr + (lb * step) * row_len,
                                        ptr + (lb * step + half) * row_len,
                                        yb, half * row_len);
                if (lb + 1 < lb_cnt) {
                    size_t gb = b_base + lb;
                    uint64_t diff = gb ^ (gb + 1);
                    while (diff) {
                        int bit = __builtin_ctzll(diff);
                        yb = gf192_add(yb, j->fl->beta[fr][fr + 1 + bit]);
                        diff &= diff - 1;
                    }
                }
            }
        }

        /* Optional Pass 2: Quotient curve y-FFT (C_6: y_start_r=6, y_bits=2; C_3: y_start_r=3, y_bits=5) */
        if (j->y_bits > 0) {
            /* Reconstruct initial x = x_coset_shift ^ sum bits of base * X_BASIS_24 */
            gf192_t x_cur = j->x_coset_shift;
            size_t xb = base;
            while (xb) {
                int bit = __builtin_ctzll(xb);
                gf192_t bv = {{X_BASIS_24[bit][0], X_BASIS_24[bit][1], X_BASIS_24[bit][2]}};
                x_cur = gf192_add(x_cur, bv);
                xb &= xb - 1;
            }
            for (size_t lx = 0; lx < chunk; lx++) {
                /* rhs = x^257 = x * x^256 (8 squarings + 1 mul!) */
                gf192_t rhs = gf192_mul(x_cur, gf192_frob(x_cur, 8));
                gf192_t y_unnorm = (j->y_start_r == 6) ? gf192_solve_LC6(rhs) : gf192_solve_LC3(rhs);
                gf192_t hat_y0 = gf192_mul(y_unnorm, inv_ay);
                gf192_t hy[8];
                lch192_tower_coords_from_hat(&FLAG192_Y8, hat_y0, j->y_start_r, j->y_bits, hy);

                gf192_t *slice = ptr + lx * row_len;
                for (int r = j->y_bits - 1; r >= 0; r--) {
                    int fr = j->y_start_r + r;
                    size_t half = 1ULL << r;
                    size_t step = half << 1;
                    size_t nb = row_len >> (r + 1);
                    gf192_t yb = hy[r];
                    for (size_t b = 0; b < nb; b++) {
                        gf192_lch_butterfly_vec(slice + b * step, slice + b * step + half, yb, half);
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
                if (lx + 1 < chunk) {
                    uint64_t diff = (base + lx) ^ (base + lx + 1);
                    while (diff) {
                        int bit = __builtin_ctzll(diff);
                        gf192_t bv = {{X_BASIS_24[bit][0], X_BASIS_24[bit][1], X_BASIS_24[bit][2]}};
                        x_cur = gf192_add(x_cur, bv);
                        diff &= diff - 1;
                    }
                }
            }
        }
    }
    return NULL;
}

static void run_lch192_pipeline(const lch_flag192_t *fl, int start_r, gf192_t hat_c0,
                                int y_start_r, int y_bits, gf192_t x_coset_shift,
                                const gf192_t *coeffs, gf192_t *evals,
                                int dx_k, int dx_d, int n_threads) {
    size_t row_len = 1ULL << y_bits;
    size_t Mx = 1ULL << dx_k;
    size_t Nx = 1ULL << dx_d;
    memcpy(evals, coeffs, Mx * row_len * sizeof(gf192_t));
    for (size_t off = Mx; off < Nx; off += Mx) {
        memcpy(evals + off * row_len, evals, Mx * row_len * sizeof(gf192_t));
    }

    gf192_t hc[32];
    if (dx_k > 0) lch192_tower_coords_from_hat(fl, hat_c0, start_r, dx_k, hc);

    int split_r = dx_k;
    if (dx_d >= 7) {
        split_r = dx_d - 6; /* 64 chunks */
        if (split_r > dx_k) split_r = dx_k;
    }

    for (int r = dx_k - 1; r >= split_r; r--) {
        if (n_threads <= 1 || Nx * row_len < 4096) {
            lch192_top_job_t j = {fl, start_r, {{0}}, evals, row_len, dx_d, r, 0, 1};
            memcpy(j.hc, hc, sizeof(hc));
            lch192_top_worker(&j);
        } else {
            pthread_t ths[64];
            lch192_top_job_t jobs[64];
            int nt = n_threads > 64 ? 64 : n_threads;
            for (int t = 0; t < nt; t++) {
                jobs[t] = (lch192_top_job_t){fl, start_r, {{0}}, evals, row_len, dx_d, r, t, nt};
                memcpy(jobs[t].hc, hc, sizeof(hc));
            }
            for (int t = 1; t < nt; t++) pthread_create(&ths[t], NULL, lch192_top_worker, &jobs[t]);
            lch192_top_worker(&jobs[0]);
            for (int t = 1; t < nt; t++) pthread_join(ths[t], NULL);
        }
    }

    if (n_threads <= 1 || Nx * row_len < 4096) {
        lch192_sub_job_t j = {fl, start_r, {{0}}, evals, row_len, dx_d, split_r,
                              y_start_r, y_bits, x_coset_shift, 0, 1};
        memcpy(j.hc, hc, sizeof(hc));
        lch192_sub_worker(&j);
    } else {
        pthread_t ths[64];
        lch192_sub_job_t jobs[64];
        int nt = n_threads > 64 ? 64 : n_threads;
        for (int t = 0; t < nt; t++) {
            jobs[t] = (lch192_sub_job_t){fl, start_r, {{0}}, evals, row_len, dx_d, split_r,
                                         y_start_r, y_bits, x_coset_shift, t, nt};
            memcpy(jobs[t].hc, hc, sizeof(hc));
        }
        for (int t = 1; t < nt; t++) pthread_create(&ths[t], NULL, lch192_sub_worker, &jobs[t]);
        lch192_sub_worker(&jobs[0]);
        for (int t = 1; t < nt; t++) pthread_join(ths[t], NULL);
    }
}

void lch192_fft_1d_tail(const lch_flag192_t *fl, int start_r, gf192_t hat_c0,
                        const gf192_t *coeffs, gf192_t *evals, int k, int d, int n_threads) {
    run_lch192_pipeline(fl, start_r, hat_c0, 0, 0, gf192_zero(), coeffs, evals, k, d, n_threads);
}

void ag192_fft_quotient(int y_start_r, int y_bits, gf192_t x_coset_shift,
                        const gf192_t *coeffs, gf192_t *evals,
                        int dx_k, int dx_d, int n_threads) {
    gf192_t hat_x0 = lch192_eval_hat_L(&FLAG192_X, x_coset_shift, 0);
    run_lch192_pipeline(&FLAG192_X, 0, hat_x0, y_start_r, y_bits, x_coset_shift,
                        coeffs, evals, dx_k, dx_d, n_threads);
}

/* ============================================================================
 * KoalaBear Radix-2 Multiplicative DIF NTT (Output in Exact Bit-Reversed Order!)
 *
 * Gentleman-Sande DIF NTT (standard natural input -> bit-reversed output):
 *   Stage s from logN-1 down to 0, m = 2^{s+1}, half = 2^s:
 *   For each block at k = 0, m, 2m, ..., N-m:
 *     For j = 0 .. half-1:
 *       u = A[k + j], v = A[k + j + half]
 *       A[k + j]        = u + v
 *       A[k + j + half] = (u - v) * w_m^j
 *   WAIT: Check what output A[idx] equals after DIF NTT!
 *   A[bitrev(r, logN)] == sum_{i=0}^{N-1} a[i] * omega^{i * r} == f(omega^r)!
 *   AND because the top stages (when k < logN) have v = 0 for A[M..N-1],
 *   wait: at stage s >= k, v = 0 identically for all indices >= M?
 *   Wait: at s = logN-1 (half = N/2 >= M): v = 0 -> u+v = u, (u-v)*w = u*w!
 *   Let's just run full Montgomery DIF NTT with precomputed bit-level twiddle table,
 *   vectorized with ARM64 NEON 4-wide Montgomery butterflies + pthreads!
 * ============================================================================ */

static uint32_t *g_kb_tw_mont[25] = {NULL}; /* g_kb_tw_mont[s] has 2^s Montgomery twiddles for stage s */

static void kb_ensure_twiddles(int max_logN) {
    for (int s = 0; s < max_logN; s++) {
        if (g_kb_tw_mont[s]) continue;
        size_t half = 1ULL << s;
        g_kb_tw_mont[s] = (uint32_t *)aligned_alloc(64, (half < 16 ? 16 : half) * sizeof(uint32_t));
        uint32_t w_m = kb_pow(KB_OMEGA24, 1ULL << (24 - (s + 1)));
        uint32_t w_m_mont = kb_to_mont(w_m);
        uint32_t cur = KB_R; /* 1 in Montgomery form */
        for (size_t j = 0; j < half; j++) {
            g_kb_tw_mont[s][j] = cur;
            cur = kb_mont_mul(cur, w_m_mont);
        }
    }
}

static inline void kb_dif_butterfly_vec_mont(uint32_t *u_ptr, uint32_t *v_ptr,
                                             const uint32_t *tw, size_t n) {
    size_t j = 0;
#if defined(__ARM_NEON) || defined(__aarch64__)
    uint32x4_t vp  = vdupq_n_u32(KB_P);
    uint32x4_t vmu = vdupq_n_u32(KB_MU);
    for (; j + 4 <= n; j += 4) {
        uint32x4_t u = vld1q_u32(u_ptr + j);
        uint32x4_t v = vld1q_u32(v_ptr + j);
        uint32x4_t w = vld1q_u32(tw + j);

        /* sum = (u + v) mod p */
        uint32x4_t s = vaddq_u32(u, v);
        uint32x4_t sc = vcgeq_u32(s, vp);
        s = vsubq_u32(s, vandq_u32(sc, vp));

        /* diff = (u - v) mod p */
        uint32x4_t d = vsubq_u32(u, v);
        uint32x4_t dc = vcltq_u32(u, v);
        d = vaddq_u32(d, vandq_u32(dc, vp));

        /* Montgomery multiply diff * w (4 lanes via 2x vmull_u32) */
        uint64x2_t t_lo = vmull_u32(vget_low_u32(d), vget_low_u32(w));
        uint64x2_t t_hi = vmull_high_u32(d, w);

        uint32x2_t m_lo = vmul_u32(vmovn_u64(t_lo), vget_low_u32(vmu));
        uint32x2_t m_hi = vmul_u32(vmovn_u64(t_hi), vget_low_u32(vmu));

        uint64x2_t r_lo = vmlal_u32(t_lo, m_lo, vget_low_u32(vp));
        uint64x2_t r_hi = vmlal_u32(t_hi, m_hi, vget_low_u32(vp));

        uint32x4_t prod = vcombine_u32(vshrn_n_u64(r_lo, 32), vshrn_n_u64(r_hi, 32));
        uint32x4_t pc = vcgeq_u32(prod, vp);
        prod = vsubq_u32(prod, vandq_u32(pc, vp));

        vst1q_u32(u_ptr + j, s);
        vst1q_u32(v_ptr + j, prod);
    }
#endif
    for (; j < n; j++) {
        uint32_t u = u_ptr[j];
        uint32_t v = v_ptr[j];
        u_ptr[j] = kb_add(u, v);
        v_ptr[j] = kb_mont_mul(kb_sub(u, v), tw[j]);
    }
}

typedef struct {
    uint32_t *evals;
    int       logN;
    int       s;
    int       tid;
    int       n_threads;
} kb_ntt_top_job_t;

static void *kb_ntt_top_worker(void *arg) {
    kb_ntt_top_job_t *j = (kb_ntt_top_job_t *)arg;
    int s = j->s;
    size_t half = 1ULL << s;
    size_t step = half << 1;
    size_t n_blocks = (1ULL << j->logN) >> (s + 1);
    size_t total_pairs = n_blocks * half;
    size_t start = (total_pairs * (size_t)j->tid) / (size_t)j->n_threads;
    size_t end   = (total_pairs * (size_t)(j->tid + 1)) / (size_t)j->n_threads;
    const uint32_t *tw = g_kb_tw_mont[s];
    size_t cur = start;
    while (cur < end) {
        size_t b = cur / half;
        size_t off = cur % half;
        size_t take = half - off;
        if (cur + take > end) take = end - cur;
        kb_dif_butterfly_vec_mont(j->evals + b * step + off,
                                  j->evals + b * step + off + half,
                                  tw + off, take);
        cur += take;
    }
    return NULL;
}

typedef struct {
    uint32_t *evals;
    int       logN;
    int       split_s;
    int       tid;
    int       n_threads;
} kb_ntt_sub_job_t;

static void *kb_ntt_sub_worker(void *arg) {
    kb_ntt_sub_job_t *j = (kb_ntt_sub_job_t *)arg;
    size_t chunk = 1ULL << j->split_s;
    size_t n_chunks = (1ULL << j->logN) >> j->split_s;
    for (size_t c = (size_t)j->tid; c < n_chunks; c += (size_t)j->n_threads) {
        uint32_t *ptr = j->evals + c * chunk;
        for (int s = j->split_s - 1; s >= 0; s--) {
            size_t half = 1ULL << s;
            size_t step = half << 1;
            const uint32_t *tw = g_kb_tw_mont[s];
            for (size_t k = 0; k < chunk; k += step) {
                kb_dif_butterfly_vec_mont(ptr + k, ptr + k + half, tw, half);
            }
        }
        /* Convert chunk out of Montgomery form back to canonical [0, KB_P) */
        for (size_t i = 0; i < chunk; i++) {
            ptr[i] = kb_from_mont(ptr[i]);
        }
    }
    return NULL;
}

void kb_ntt_base_bitrev(const uint32_t *coeffs, uint32_t *evals, int k, int logN, int n_threads) {
    kb_ensure_twiddles(logN);
    size_t M = 1ULL << k;
    size_t N = 1ULL << logN;
    /* Load coeffs in Montgomery form, zero-pad [M..N-1] */
    for (size_t i = 0; i < M; i++) evals[i] = kb_to_mont(coeffs[i]);
    if (N > M) memset(evals + M, 0, (N - M) * sizeof(uint32_t));

    int split_s = 15; /* 32768 * 4B = 128 KiB L2 chunk */
    if (logN < 6) split_s = logN;
    else if (logN - split_s < 6) split_s = logN - 6;

    for (int s = logN - 1; s >= split_s; s--) {
        if (n_threads <= 1 || N < 4096) {
            kb_ntt_top_job_t j = {evals, logN, s, 0, 1};
            kb_ntt_top_worker(&j);
        } else {
            pthread_t ths[64];
            kb_ntt_top_job_t jobs[64];
            int nt = n_threads > 64 ? 64 : n_threads;
            for (int t = 0; t < nt; t++) jobs[t] = (kb_ntt_top_job_t){evals, logN, s, t, nt};
            for (int t = 1; t < nt; t++) pthread_create(&ths[t], NULL, kb_ntt_top_worker, &jobs[t]);
            kb_ntt_top_worker(&jobs[0]);
            for (int t = 1; t < nt; t++) pthread_join(ths[t], NULL);
        }
    }

    if (n_threads <= 1 || N < 4096) {
        kb_ntt_sub_job_t j = {evals, logN, split_s, 0, 1};
        kb_ntt_sub_worker(&j);
    } else {
        pthread_t ths[64];
        kb_ntt_sub_job_t jobs[64];
        int nt = n_threads > 64 ? 64 : n_threads;
        for (int t = 0; t < nt; t++) jobs[t] = (kb_ntt_sub_job_t){evals, logN, split_s, t, nt};
        for (int t = 1; t < nt; t++) pthread_create(&ths[t], NULL, kb_ntt_sub_worker, &jobs[t]);
        kb_ntt_sub_worker(&jobs[0]);
        for (int t = 1; t < nt; t++) pthread_join(ths[t], NULL);
    }
}

/* KoalaBear Ext6 DIF NTT on coset coset_shift * H_{2^logN} (base-field twiddles!) */
typedef struct {
    kb6_t *evals;
    int    logN;
    int    split_s;
    int    tid;
    int    n_threads;
} kb6_ntt_sub_job_t;

static inline void kb6_dif_bf_mont(kb6_t *u_ptr, kb6_t *v_ptr, const uint32_t *tw, size_t n) {
    for (size_t j = 0; j < n; j++) {
        uint32_t w = tw[j];
        for (int c = 0; c < 6; c++) {
            uint32_t u = u_ptr[j].c[c];
            uint32_t v = v_ptr[j].c[c];
            u_ptr[j].c[c] = kb_add(u, v);
            v_ptr[j].c[c] = kb_mont_mul(kb_sub(u, v), w);
        }
    }
}

static void *kb6_ntt_sub_worker(void *arg) {
    kb6_ntt_sub_job_t *j = (kb6_ntt_sub_job_t *)arg;
    size_t chunk = 1ULL << j->split_s;
    size_t n_chunks = (1ULL << j->logN) >> j->split_s;
    for (size_t c = (size_t)j->tid; c < n_chunks; c += (size_t)j->n_threads) {
        kb6_t *ptr = j->evals + c * chunk;
        for (int s = j->split_s - 1; s >= 0; s--) {
            size_t half = 1ULL << s;
            size_t step = half << 1;
            const uint32_t *tw = g_kb_tw_mont[s];
            for (size_t k = 0; k < chunk; k += step) {
                kb6_dif_bf_mont(ptr + k, ptr + k + half, tw, half);
            }
        }
        for (size_t i = 0; i < chunk; i++) {
            for (int lane = 0; lane < 6; lane++) ptr[i].c[lane] = kb_from_mont(ptr[i].c[lane]);
        }
    }
    return NULL;
}

void kb6_ntt_coset_bitrev(const kb6_t *coeffs, kb6_t *evals, uint32_t coset_shift,
                          int k, int logN, int n_threads) {
    kb_ensure_twiddles(logN);
    size_t M = 1ULL << k;
    size_t N = 1ULL << logN;
    uint32_t sh_pow = 1;
    for (size_t i = 0; i < M; i++) {
        uint32_t sh_m = kb_to_mont(sh_pow);
        for (int lane = 0; lane < 6; lane++) {
            evals[i].c[lane] = kb_mont_mul(kb_to_mont(coeffs[i].c[lane]), sh_m);
        }
        sh_pow = kb_mul(sh_pow, coset_shift);
    }
    if (N > M) memset(evals + M, 0, (N - M) * sizeof(kb6_t));

    int split_s = (logN >= 7) ? (logN - 6) : logN;
    for (int s = logN - 1; s >= split_s; s--) {
        size_t half = 1ULL << s;
        size_t step = half << 1;
        const uint32_t *tw = g_kb_tw_mont[s];
        for (size_t kk = 0; kk < N; kk += step) {
            kb6_dif_bf_mont(evals + kk, evals + kk + half, tw, half);
        }
    }

    if (n_threads <= 1 || N < 4096) {
        kb6_ntt_sub_job_t j = {evals, logN, split_s, 0, 1};
        kb6_ntt_sub_worker(&j);
    } else {
        pthread_t ths[64];
        kb6_ntt_sub_job_t jobs[64];
        int nt = n_threads > 64 ? 64 : n_threads;
        for (int t = 0; t < nt; t++) jobs[t] = (kb6_ntt_sub_job_t){evals, logN, split_s, t, nt};
        for (int t = 1; t < nt; t++) pthread_create(&ths[t], NULL, kb6_ntt_sub_worker, &jobs[t]);
        kb6_ntt_sub_worker(&jobs[0]);
        for (int t = 1; t < nt; t++) pthread_join(ths[t], NULL);
    }
}

/* ============================================================================
 * FFT/NTT Self-Test (Bit-Exact Direct Evaluation Verification)
 * ============================================================================ */
static inline uint64_t fft_xorshift64(uint64_t *s) {
    uint64_t x = *s;
    x ^= x >> 12; x ^= x << 25; x ^= x >> 27;
    *s = x;
    return x * 0x2545F4914F6CDD1DULL;
}

int fft_self_test(void) {
    fft_init();
    uint64_t rng = 0x123456789ABCDEF0ULL;
    #define NEXT_U64() fft_xorshift64(&rng)

    /* 1. Verify FLAG192_X and FLAG16_X consistency on first 16 levels */
    for (int r = 0; r < 15; r++) {
        if (!gf192_eq(gf192_from_gf16(FLAG16_X.lambda[r]), FLAG192_X.lambda[r])) return 0;
        for (int u = r; u < 16; u++) {
            if (!gf192_eq(gf192_from_gf16(FLAG16_X.beta[r][u]), FLAG192_X.beta[r][u])) return 0;
        }
    }

    /* 2. Test 2D AG-FFT on C_20 (N = 2^20, dx_k = 13, dy_bits = 4) vs direct tensor evaluation! */
    size_t M20 = 1ULL << 17;
    size_t N20 = 1ULL << 20;
    uint16_t *c20 = (uint16_t *)malloc(M20 * sizeof(uint16_t));
    uint16_t *e20 = (uint16_t *)malloc(N20 * sizeof(uint16_t));
    for (size_t i = 0; i < M20; i++) c20[i] = (uint16_t)NEXT_U64();
    ag16_fft_2d(c20, e20, 13, 4, 4);

    for (int t = 0; t < 16; t++) {
        uint32_t x_idx = (uint32_t)(NEXT_U64() & 0xFFFFu);
        uint32_t y_idx = (uint32_t)(NEXT_U64() & 0xFu);
        uint16_t x_val = (uint16_t)x_idx;
        uint16_t y_val = C20_Y0[x_val];
        for (int b = 0; b < 4; b++) if ((y_idx >> b) & 1) y_val ^= F4_BASIS16[b];

        /* Direct tensor evaluation */
        uint16_t tx[13], ty[4];
        lch16_tower_coords(&FLAG16_X,  x_val, 0, 13, tx);
        lch16_tower_coords(&FLAG16_Y4, y_val, 0, 4,  ty);
        uint16_t vx[8192], vy[16];
        vx[0] = 1;
        for (int b = 0; b < 13; b++) {
            size_t st = 1ULL << b;
            for (size_t j = 0; j < st; j++) vx[j | st] = gf16_mul(vx[j], tx[b]);
        }
        vy[0] = 1;
        for (int b = 0; b < 4; b++) {
            size_t st = 1ULL << b;
            for (size_t j = 0; j < st; j++) vy[j | st] = gf16_mul(vy[j], ty[b]);
        }
        uint16_t acc = 0;
        for (size_t ix = 0; ix < 8192; ix++) {
            uint16_t sx = 0;
            for (size_t iy = 0; iy < 16; iy++) sx ^= gf16_mul(c20[ix * 16 + iy], vy[iy]);
            acc ^= gf16_mul(sx, vx[ix]);
        }
        if (acc != e20[x_idx * 16 + y_idx]) {
            free(c20); free(e20); return 0;
        }
    }
    free(c20); free(e20);

    /* 3. Test C_6 quotient-curve AG-FFT over GF(2^192) (dx_k=8, dx_d=10, y_start=6, y_bits=2) */
    size_t Mq = 1ULL << 10, Nq = 1ULL << 12;
    gf192_t *cq = (gf192_t *)malloc(Mq * sizeof(gf192_t));
    gf192_t *eq = (gf192_t *)malloc(Nq * sizeof(gf192_t));
    for (size_t i = 0; i < Mq; i++) cq[i] = (gf192_t){{NEXT_U64(), NEXT_U64(), NEXT_U64()}};
    gf192_t cshift = {{X_COSET_SHIFTS_6[0][0], X_COSET_SHIFTS_6[0][1], X_COSET_SHIFTS_6[0][2]}};
    ag192_fft_quotient(6, 2, cshift, cq, eq, 8, 10, 4);
    gf192_t inv_a6 = gf192_from_gf16(gf16_inv(FLAG16_Y8.unnorm_a[6]));
    for (int t = 0; t < 10; t++) {
        uint32_t x_idx = (uint32_t)(NEXT_U64() & 1023u);
        uint32_t y_idx = (uint32_t)(NEXT_U64() & 3u);
        gf192_t x_val = cshift;
        for (int b = 0; b < 10; b++) if ((x_idx >> b) & 1) {
            gf192_t bv = {{X_BASIS_24[b][0], X_BASIS_24[b][1], X_BASIS_24[b][2]}};
            x_val = gf192_add(x_val, bv);
        }
        gf192_t rhs = gf192_mul(x_val, gf192_frob(x_val, 8));
        gf192_t hat_y6 = gf192_mul(gf192_solve_LC6(rhs), inv_a6);
        for (int b = 0; b < 2; b++) if ((y_idx >> b) & 1) hat_y6 = gf192_add(hat_y6, FLAG192_Y8.beta[6][6 + b]);
        gf192_t tx[8], ty[2];
        lch192_tower_coords(&FLAG192_X, x_val, 0, 8, tx);
        lch192_tower_coords_from_hat(&FLAG192_Y8, hat_y6, 6, 2, ty);
        gf192_t vx[256], vy[4];
        vx[0] = gf192_one();
        for (int b = 0; b < 8; b++) {
            size_t st = 1ULL << b;
            for (size_t j = 0; j < st; j++) vx[j | st] = gf192_mul(vx[j], tx[b]);
        }
        vy[0] = gf192_one(); vy[1] = ty[0]; vy[2] = ty[1]; vy[3] = gf192_mul(ty[0], ty[1]);
        gf192_t acc = gf192_zero();
        for (size_t ix = 0; ix < 256; ix++) {
            gf192_t sx = gf192_zero();
            for (size_t iy = 0; iy < 4; iy++) sx = gf192_add(sx, gf192_mul(cq[ix * 4 + iy], vy[iy]));
            acc = gf192_add(acc, gf192_mul(sx, vx[ix]));
        }
        if (!gf192_eq(acc, eq[x_idx * 4 + y_idx])) {
            free(cq); free(eq); return 0;
        }
    }
    free(cq); free(eq);

    /* 4. Test KoalaBear base NTT and Ext6 coset NTT vs Horner evaluation */
    uint32_t kbc[128], kbe[1024];
    for (int i = 0; i < 128; i++) kbc[i] = (uint32_t)(NEXT_U64() % KB_P);
    kb_ntt_base_bitrev(kbc, kbe, 7, 10, 4);
    uint32_t w10 = kb_pow(KB_OMEGA24, 1ULL << (24 - 10));
    for (int t = 0; t < 16; t++) {
        uint32_t j = (uint32_t)(NEXT_U64() & 1023u);
        uint32_t x = kb_pow(w10, j);
        uint32_t acc = 0;
        for (int i = 127; i >= 0; i--) acc = kb_add(kb_mul(acc, x), kbc[i]);
        if (acc != kbe[bitrev_u32(j, 10)]) return 0;
    }

    kb6_t kb6c[64], kb6e[512];
    for (int i = 0; i < 64; i++)
        for (int l = 0; l < 6; l++) kb6c[i].c[l] = (uint32_t)(NEXT_U64() % KB_P);
    uint32_t coset = 7u;
    kb6_ntt_coset_bitrev(kb6c, kb6e, coset, 6, 9, 4);
    uint32_t w9 = kb_pow(KB_OMEGA24, 1ULL << (24 - 9));
    for (int t = 0; t < 10; t++) {
        uint32_t j = (uint32_t)(NEXT_U64() & 511u);
        uint32_t x = kb_mul(coset, kb_pow(w9, j));
        kb6_t acc = kb6_zero();
        for (int i = 63; i >= 0; i--) acc = kb6_add(kb6_scale_base(acc, x), kb6c[i]);
        if (!kb6_eq(acc, kb6e[bitrev_u32(j, 9)])) return 0;
    }

    #undef NEXT_U64
    return 1;
}
