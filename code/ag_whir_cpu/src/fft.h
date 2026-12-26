#ifndef FFT_H
#define FFT_H

#include <stddef.h>
#include <stdint.h>
#include "fields.h"

/* ============================================================================
 * Normalized LCH Subspace Flags (GF(2^16), GF(2^32), GF(2^192))
 *   hat_L_0(z) = inv_e0 * z
 *   hat_L_{r+1}(z) = lambda[r] * hat_L_r(z) * (hat_L_r(z) ^ 1)
 *   beta[r][u] = hat_L_r(e_u)  (with beta[r][r] == 1)
 * ============================================================================ */

typedef struct {
    int      dim;
    uint16_t inv_e0;
    uint16_t unnorm_a[16];     /* unnormalized a_r = L_r^unnorm(e_r) */
    uint16_t lambda[16];       /* lambda[r] for r < dim - 1 */
    uint16_t beta[16][16];     /* beta[r][u] for u >= r */
} lch_flag16_t;

typedef struct {
    int      dim;
    uint32_t inv_e0;
    uint32_t lambda[32];
    uint32_t beta[32][32];
} lch_flag32_t;

typedef struct {
    int     dim;
    gf192_t inv_e0;
    gf192_t lambda[32];
    gf192_t beta[32][32];
} lch_flag192_t;

/* Global certified flags initialized by fft_init() */
extern lch_flag16_t  FLAG16_X;       /* dim 16: canonical basis 1, t, ..., t^15 of GF(2^16) */
extern lch_flag16_t  FLAG16_Y8;      /* dim 8:  F_{2^8} kernel of y^256 + y */
extern lch_flag16_t  FLAG16_Y4;      /* dim 4:  F_{2^4} kernel of y^16 + y */
extern lch_flag32_t  FLAG32_X;       /* dim 32: canonical basis 1, t, ..., t^31 of GF(2^32) */
extern lch_flag192_t FLAG192_X;      /* dim 24: unified F_{2^96} flag extending FLAG16_X */
extern lch_flag192_t FLAG192_Y8;     /* dim 8:  embedded FLAG16_Y8 */
extern lch_flag192_t FLAG192_Y4;     /* dim 4:  embedded FLAG16_Y4 */
extern lch_flag192_t FLAG192_B32;    /* dim 32: embedded FLAG32_X for Binius GF(2^32) */

void fft_init(void);
void kb_init_twiddles(int max_logN);

/* Normalized tower coordinate helpers */
void lch16_tower_coords(const lch_flag16_t *fl, uint16_t z, int start_r, int count, uint16_t *out);
void lch192_tower_coords(const lch_flag192_t *fl, gf192_t z, int start_r, int count, gf192_t *out);
void lch192_tower_coords_from_hat(const lch_flag192_t *fl, gf192_t hat_z_start, int start_r, int count, gf192_t *out);

/* Evaluate hat_L_r(z) from raw z (for r >= 0) */
uint16_t lch16_eval_hat_L(const lch_flag16_t *fl, uint16_t z, int r);
gf192_t  lch192_eval_hat_L(const lch_flag192_t *fl, gf192_t z, int r);
gf192_t  lch192_step_hat_L(const lch_flag192_t *fl, gf192_t hat_z, int from_r, int to_r);

/* ============================================================================
 * LCH Additive FFT / AG-FFT Kernels (Single-Thread & Multi-Thread)
 * ============================================================================ */

/* 1D GF(2^16) LCH FFT of degree < 2^k on coset c0 + span(e_0..e_{d-1}) */
void lch16_fft_1d(const lch_flag16_t *fl, uint16_t c0, uint16_t *buf, int k, int d);

/* 2D Sub-Hermitian AG-FFT over GF(2^16):
 *   Curve C_20 (dy_bits=4, N=2^20) or H_256 (dy_bits=8, N=2^24).
 *   Input:  coeffs of size 2^{dx_k + dy_bits} laid out as coeffs[ix * (1<<dy_bits) + iy]
 *   Output: evals  of size 2^{16 + dy_bits}   laid out as evals[x_idx * (1<<dy_bits) + y_idx]
 *   Leaves of size s_0 are 100% CONTIGUOUS in evals with zero transpose!
 */
void ag16_fft_2d(const uint16_t *coeffs, uint16_t *evals, int dx_k, int dy_bits, int n_threads);

/* 3D Tower T_28 AG-FFT over GF(2^16):
 *   y1^256 + y1 = x^257, y2^16 + y2 = y1^257  (N = 2^28, dx_k = 13 -> M = 2^25).
 *   Input:  coeffs[ix * 4096 + iy1 * 16 + iy2]  (size 2^{dx_k + 12})
 *   Output: evals[x_idx * 4096 + y1_idx * 16 + y2_idx] (size 2^28)
 */
void ag16_fft_3d_t28(const uint16_t *coeffs, uint16_t *evals, int dx_k, int n_threads);

/* Interleaved GF(2^16) RS-WHIR Round-0 Encoding:
 *   n_rows (= 16 or 256) independent 1D LCH FFTs along x, stored interleaved as evals[x_idx * n_rows + row]!
 *   Leaves of size s_0 = n_rows * 2^kx are 100% CONTIGUOUS with zero transpose!
 */
void interleaved16_fft(const uint16_t *coeffs, uint16_t *evals, int dx_k, int row_bits, int n_threads);

/* 1D GF(2^32) Binius Round-0 LCH FFT (degree < 2^k on 2^d points in GF(2^32)) */
void lch32_fft_1d(const lch_flag32_t *fl, const uint32_t *coeffs, uint32_t *evals,
                  int k, int d, int n_threads);

/* 1D GF(2^192) LCH FFT starting at flag level start_r (domain coset shift hat_c0 at level start_r):
 *   degree < 2^k on 2^d points -> evals[j] = f(hat_c0 + sum_{u=0}^{d-1} j_u * beta[start_r][start_r+u])
 */
void lch192_fft_1d_tail(const lch_flag192_t *fl, int start_r, gf192_t hat_c0,
                        const gf192_t *coeffs, gf192_t *evals, int k, int d, int n_threads);

/* 2D GF(2^192) Quotient-Curve AG-FFT (C_6: y_start=6, y_bits=2; C_3: y_start=3, y_bits=5):
 *   x in c_shift + span(X_BASIS_24[0..dx_d-1]) inside F_{2^96}, y_{start} in F_{C_start}(x).
 *   Input:  coeffs[ix * (1<<y_bits) + iy] (size 2^{dx_k + y_bits})
 *   Output: evals[x_idx * (1<<y_bits) + y_idx] (size 2^{dx_d + y_bits})
 */
void ag192_fft_quotient(int y_start_r, int y_bits, gf192_t x_coset_shift,
                        const gf192_t *coeffs, gf192_t *evals,
                        int dx_k, int dx_d, int n_threads);

/* ============================================================================
 * KoalaBear Radix-2 Multiplicative NTT (F_p and F_{p^6})
 *   Output is in BIT-REVERSED evaluation order: evals[bitrev(j, logN)] = f(c * omega^j)!
 *   In bit-reversed order, every coset of mu_s (size s = 2^k) is 100% CONTIGUOUS!
 * ============================================================================ */
void kb_ntt_base_bitrev(const uint32_t *coeffs, uint32_t *evals, int k, int logN, int n_threads);
void kb6_ntt_coset_bitrev(const kb6_t *coeffs, kb6_t *evals, uint32_t coset_shift,
                          int k, int logN, int n_threads);

static inline uint32_t bitrev_u32(uint32_t x, int bits) {
    uint32_t r = 0;
    for (int i = 0; i < bits; i++) {
        r = (r << 1) | (x & 1u);
        x >>= 1;
    }
    return r;
}

/* Self-test EVERY FFT/NTT kernel against direct evaluation */
int fft_self_test(void);

#endif /* FFT_H */
