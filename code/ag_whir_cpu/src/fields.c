#include "fields.h"
#include "ag_constants.h"
#include <stdio.h>
#include <stdlib.h>

uint16_t gf16_exp[131072];
uint16_t gf16_log[65536];
uint16_t H256_Y0[65536];
uint16_t C20_Y0[65536];

gf192_t GF192_EMB16_LO[256];
gf192_t GF192_EMB16_HI[256];
gf192_t GF192_EMB32_B0[256];
gf192_t GF192_EMB32_B1[256];
gf192_t GF192_EMB32_B2[256];
gf192_t GF192_EMB32_B3[256];

/* 8-bit chunked lookup tables (24 tables of 256 gf192_t = 144 KiB each) for ~15ns curve root solving! */
static gf192_t SOLVE_L8_LUT[24][256];
static gf192_t SOLVE_LC3_LUT[24][256];
static gf192_t SOLVE_LC6_LUT[24][256];
static gf192_t SOLVE_L4_LUT[24][256];

static void build_byte_lut(const uint64_t mat[192][3], gf192_t lut[24][256]) {
    for (int byte_idx = 0; byte_idx < 24; byte_idx++) {
        lut[byte_idx][0] = gf192_zero();
        for (int b = 0; b < 8; b++) {
            gf192_t col = {{mat[byte_idx * 8 + b][0],
                            mat[byte_idx * 8 + b][1],
                            mat[byte_idx * 8 + b][2]}};
            int step = 1 << b;
            for (int v = 0; v < step; v++) {
                lut[byte_idx][v | step] = gf192_add(lut[byte_idx][v], col);
            }
        }
    }
}

static inline gf192_t apply_byte_lut(const gf192_t lut[24][256], gf192_t c) {
    uint64_t r0 = 0, r1 = 0, r2 = 0;
    for (int w = 0; w < 3; w++) {
        uint64_t x = c.w[w];
        for (int k = 0; k < 8; k++) {
            uint8_t bv = (uint8_t)(x >> (k * 8));
            const gf192_t *e = &lut[w * 8 + k][bv];
            r0 ^= e->w[0];
            r1 ^= e->w[1];
            r2 ^= e->w[2];
        }
    }
    gf192_t res = {{r0, r1, r2}};
    return res;
}

gf192_t gf192_solve_L8(gf192_t c)  { return apply_byte_lut(SOLVE_L8_LUT,  c); }
gf192_t gf192_solve_LC3(gf192_t c) { return apply_byte_lut(SOLVE_LC3_LUT, c); }
gf192_t gf192_solve_LC6(gf192_t c) { return apply_byte_lut(SOLVE_LC6_LUT, c); }
gf192_t gf192_solve_L4(gf192_t c)  { return apply_byte_lut(SOLVE_L4_LUT,  c); }

/* ============================================================================
 * GF(2^16) NEON 16-wide fused LCH butterfly
 * ============================================================================ */
void gf16_lch_butterfly_vec(uint16_t *e, uint16_t *o, uint16_t y, size_t n) {
    if (y == 0) {
        for (size_t i = 0; i < n; i++) o[i] ^= e[i];
        return;
    }
    if (y == 1) {
        for (size_t i = 0; i < n; i++) {
            uint16_t v0 = (uint16_t)(e[i] ^ o[i]);
            uint16_t v1 = e[i]; /* v0 ^ o = e */
            e[i] = v0;
            o[i] = v1;
        }
        return;
    }
#if defined(__ARM_NEON) || defined(__aarch64__)
    if (n >= 16) {
        uint8_t lo0[16], hi0[16], lo1[16], hi1[16], lo2[16], hi2[16], lo3[16], hi3[16];
        for (int k = 0; k < 16; k++) {
            uint16_t p0 = gf16_mul(y, (uint16_t)k);
            uint16_t p1 = gf16_mul(y, (uint16_t)(k << 4));
            uint16_t p2 = gf16_mul(y, (uint16_t)(k << 8));
            uint16_t p3 = gf16_mul(y, (uint16_t)(k << 12));
            lo0[k] = (uint8_t)p0; hi0[k] = (uint8_t)(p0 >> 8);
            lo1[k] = (uint8_t)p1; hi1[k] = (uint8_t)(p1 >> 8);
            lo2[k] = (uint8_t)p2; hi2[k] = (uint8_t)(p2 >> 8);
            lo3[k] = (uint8_t)p3; hi3[k] = (uint8_t)(p3 >> 8);
        }
        uint8x16_t t0l = vld1q_u8(lo0), t0h = vld1q_u8(hi0);
        uint8x16_t t1l = vld1q_u8(lo1), t1h = vld1q_u8(hi1);
        uint8x16_t t2l = vld1q_u8(lo2), t2h = vld1q_u8(hi2);
        uint8x16_t t3l = vld1q_u8(lo3), t3h = vld1q_u8(hi3);
        uint8x16_t mask0f = vdupq_n_u8(0x0Fu);

        size_t i = 0;
        for (; i + 16 <= n; i += 16) {
            uint8x16x2_t sv = vld2q_u8((const uint8_t *)(o + i));
            uint8x16x2_t ev = vld2q_u8((const uint8_t *)(e + i));
            uint8x16_t n0 = vandq_u8(sv.val[0], mask0f);
            uint8x16_t n1 = vshrq_n_u8(sv.val[0], 4);
            uint8x16_t n2 = vandq_u8(sv.val[1], mask0f);
            uint8x16_t n3 = vshrq_n_u8(sv.val[1], 4);

            uint8x16_t rl = veorq_u8(veorq_u8(vqtbl1q_u8(t0l, n0), vqtbl1q_u8(t1l, n1)),
                                     veorq_u8(vqtbl1q_u8(t2l, n2), vqtbl1q_u8(t3l, n3)));
            uint8x16_t rh = veorq_u8(veorq_u8(vqtbl1q_u8(t0h, n0), vqtbl1q_u8(t1h, n1)),
                                     veorq_u8(vqtbl1q_u8(t2h, n2), vqtbl1q_u8(t3h, n3)));

            ev.val[0] = veorq_u8(ev.val[0], rl);
            ev.val[1] = veorq_u8(ev.val[1], rh);
            sv.val[0] = veorq_u8(sv.val[0], ev.val[0]);
            sv.val[1] = veorq_u8(sv.val[1], ev.val[1]);

            vst2q_u8((uint8_t *)(e + i), ev);
            vst2q_u8((uint8_t *)(o + i), sv);
        }
        uint32_t ly = gf16_log[y];
        for (; i < n; i++) {
            uint16_t oi = o[i];
            uint16_t t = oi ? gf16_exp[ly + gf16_log[oi]] : 0;
            uint16_t v0 = (uint16_t)(e[i] ^ t);
            e[i] = v0;
            o[i] = (uint16_t)(v0 ^ oi);
        }
        return;
    }
#endif
    uint32_t ly = gf16_log[y];
    for (size_t i = 0; i < n; i++) {
        uint16_t oi = o[i];
        uint16_t t = oi ? gf16_exp[ly + gf16_log[oi]] : 0;
        uint16_t v0 = (uint16_t)(e[i] ^ t);
        e[i] = v0;
        o[i] = (uint16_t)(v0 ^ oi);
    }
}

/* ============================================================================
 * GF(2^32) helpers + vectorized fused LCH butterfly
 * ============================================================================ */
uint32_t gf32_pow(uint32_t a, uint64_t e) {
    uint32_t res = 1, base = a;
    while (e > 0) {
        if (e & 1ULL) res = gf32_mul(res, base);
        base = gf32_mul(base, base);
        e >>= 1;
    }
    return res;
}

uint32_t gf32_inv(uint32_t a) {
    return gf32_pow(a, 0xFFFFFFFEULL);
}

void gf32_lch_butterfly_vec(uint32_t *e, uint32_t *o, uint32_t y, size_t n) {
    if (y == 0) {
        for (size_t i = 0; i < n; i++) o[i] ^= e[i];
        return;
    }
    if (y == 1) {
        for (size_t i = 0; i < n; i++) {
            uint32_t v0 = e[i] ^ o[i];
            uint32_t v1 = e[i];
            e[i] = v0;
            o[i] = v1;
        }
        return;
    }
    size_t i = 0;
    for (; i + 4 <= n; i += 4) {
        uint32_t o0 = o[i], o1 = o[i+1], o2 = o[i+2], o3 = o[i+3];
        uint32_t v0 = e[i]   ^ gf32_mul(y, o0);
        uint32_t v1 = e[i+1] ^ gf32_mul(y, o1);
        uint32_t v2 = e[i+2] ^ gf32_mul(y, o2);
        uint32_t v3 = e[i+3] ^ gf32_mul(y, o3);
        e[i]   = v0; o[i]   = v0 ^ o0;
        e[i+1] = v1; o[i+1] = v1 ^ o1;
        e[i+2] = v2; o[i+2] = v2 ^ o2;
        e[i+3] = v3; o[i+3] = v3 ^ o3;
    }
    for (; i < n; i++) {
        uint32_t oi = o[i];
        uint32_t v0 = e[i] ^ gf32_mul(y, oi);
        e[i] = v0;
        o[i] = v0 ^ oi;
    }
}

/* ============================================================================
 * GF(2^192) inversion & powers
 * ============================================================================ */
gf192_t gf192_frob(gf192_t a, int steps) {
    for (int i = 0; i < steps; i++) a = gf192_sq(a);
    return a;
}

gf192_t gf192_pow_u64(gf192_t a, uint64_t e) {
    gf192_t res = gf192_one(), base = a;
    while (e > 0) {
        if (e & 1ULL) res = gf192_mul(res, base);
        base = gf192_sq(base);
        e >>= 1;
    }
    return res;
}

gf192_t gf192_inv(gf192_t a) {
    /* Itoh-Tsujii chain for a^(2^192 - 2) = (a^(2^191 - 1))^2 */
    gf192_t r1   = a;
    gf192_t r2   = gf192_mul(gf192_sq(r1), r1);                 /* 2^2 - 1 */
    gf192_t r3   = gf192_mul(gf192_sq(r2), r1);                 /* 2^3 - 1 */
    gf192_t r6   = gf192_mul(gf192_frob(r3, 3), r3);            /* 2^6 - 1 */
    gf192_t r12  = gf192_mul(gf192_frob(r6, 6), r6);            /* 2^12 - 1 */
    gf192_t r24  = gf192_mul(gf192_frob(r12, 12), r12);         /* 2^24 - 1 */
    gf192_t r48  = gf192_mul(gf192_frob(r24, 24), r24);         /* 2^48 - 1 */
    gf192_t r60  = gf192_mul(gf192_frob(r48, 12), r12);         /* 2^60 - 1 */
    gf192_t r63  = gf192_mul(gf192_frob(r60, 3), r3);           /* 2^63 - 1 */
    gf192_t r64  = gf192_mul(gf192_sq(r63), r1);                /* 2^64 - 1 */
    gf192_t r128 = gf192_mul(gf192_frob(r64, 64), r64);         /* 2^128 - 1 */
    gf192_t r191 = gf192_mul(gf192_frob(r128, 63), r63);        /* 2^191 - 1 */
    return gf192_sq(r191);                                      /* 2^192 - 2 */
}

/* ============================================================================
 * KoalaBear F_p and Ext6 F_{p^6} = F_p[w]/(w^6 + w + 6)
 * ============================================================================ */
uint32_t kb_pow(uint32_t a, uint64_t e) {
    uint32_t res = 1, base = a;
    while (e > 0) {
        if (e & 1ULL) res = kb_mul(res, base);
        base = kb_mul(base, base);
        e >>= 1;
    }
    return res;
}

uint32_t kb_inv(uint32_t a) {
    return kb_pow(a, KB_P - 2);
}

kb6_t kb6_mul(kb6_t a, kb6_t b) {
    /* Split into two halves (i = 0..2 and i = 3..5): each sum <= 3*(p-1)^2 < 1.37e19 < 2^64,
     * completely eliminating 128-bit __udivti3 calls while remaining 100% exact! */
    uint64_t t0[11] = {0}, t1[11] = {0};
    for (int i = 0; i < 3; i++) {
        uint64_t ai = a.c[i];
        for (int j = 0; j < 6; j++) t0[i + j] += ai * (uint64_t)b.c[j];
    }
    for (int i = 3; i < 6; i++) {
        uint64_t ai = a.c[i];
        for (int j = 0; j < 6; j++) t1[i + j] += ai * (uint64_t)b.c[j];
    }
    uint32_t u[11];
    for (int k = 0; k < 11; k++) {
        u[k] = kb_add((uint32_t)(t0[k] % KB_P), (uint32_t)(t1[k] % KB_P));
    }
    /* Reduce w^6 = -w - 6 => for k = 10..6: add -u[k] to coeff (k-5) and -6*u[k] to coeff (k-6) */
    for (int k = 10; k >= 6; k--) {
        uint32_t uk = u[k];
        if (!uk) continue;
        u[k - 5] = kb_sub(u[k - 5], uk);
        u[k - 6] = kb_sub(u[k - 6], (uint32_t)(((uint64_t)uk * 6ULL) % KB_P));
    }
    kb6_t r;
    for (int i = 0; i < 6; i++) r.c[i] = u[i];
    return r;
}

kb6_t kb6_sq(kb6_t a) { return kb6_mul(a, a); }

kb6_t kb6_pow_u64(kb6_t a, uint64_t e) {
    kb6_t res = kb6_one(), base = a;
    while (e > 0) {
        if (e & 1ULL) res = kb6_mul(res, base);
        base = kb6_sq(base);
        e >>= 1;
    }
    return res;
}

/* Extended Euclidean algorithm in F_p[w] modulo w^6 + w + 6 */
kb6_t kb6_inv(kb6_t a) {
    uint32_t r0[7] = {6, 1, 0, 0, 0, 0, 1}; /* w^6 + w + 6 */
    uint32_t r1[7] = {a.c[0], a.c[1], a.c[2], a.c[3], a.c[4], a.c[5], 0};
    uint32_t t0[7] = {0};
    uint32_t t1[7] = {1, 0, 0, 0, 0, 0, 0};

    int d0 = 6, d1 = 5;
    while (d1 >= 0 && r1[d1] == 0) d1--;
    while (d1 > 0) {
        /* Polynomial division r0 = q * r1 + rem */
        uint32_t rem[7];
        memcpy(rem, r0, sizeof(rem));
        uint32_t q[7] = {0};
        uint32_t inv_lead = kb_inv(r1[d1]);
        for (int k = d0; k >= d1; k--) {
            if (rem[k] == 0) continue;
            uint32_t fac = kb_mul(rem[k], inv_lead);
            int sh = k - d1;
            q[sh] = fac;
            for (int j = 0; j <= d1; j++) {
                rem[sh + j] = kb_sub(rem[sh + j], kb_mul(fac, r1[j]));
            }
        }
        /* t_new = t0 - q * t1 */
        uint32_t tn[7];
        memcpy(tn, t0, sizeof(tn));
        for (int i = 0; i <= d0 - d1; i++) {
            if (!q[i]) continue;
            for (int j = 0; j < 7; j++) {
                if (i + j < 7 && t1[j]) {
                    tn[i + j] = kb_sub(tn[i + j], kb_mul(q[i], t1[j]));
                }
            }
        }
        memcpy(r0, r1, sizeof(r0)); d0 = d1;
        memcpy(r1, rem, sizeof(r1));
        d1 = d0 - 1;
        while (d1 >= 0 && r1[d1] == 0) d1--;
        memcpy(t0, t1, sizeof(t0));
        memcpy(t1, tn, sizeof(t1));
    }
    uint32_t inv_c = kb_inv(r1[0]);
    kb6_t res;
    for (int i = 0; i < 6; i++) res.c[i] = kb_mul(t1[i], inv_c);
    return res;
}

/* ============================================================================
 * Initialization & Self-Test
 * ============================================================================ */
static int g_fields_inited = 0;

void fields_init(void) {
    if (g_fields_inited) return;
    g_fields_inited = 1;

    /* 1. GF(2^16) exp/log LUTs (gen = 2 mod 0x1002D) */
    uint32_t cur = 1;
    gf16_log[0] = 0;
    for (uint32_t i = 0; i < 65535u; i++) {
        gf16_exp[i] = (uint16_t)cur;
        gf16_exp[i + 65535u] = (uint16_t)cur;
        gf16_log[cur] = (uint16_t)i;
        cur <<= 1;
        if (cur & 0x10000u) cur ^= GF16_MOD;
    }
    gf16_exp[131070] = gf16_exp[0];
    gf16_exp[131071] = gf16_exp[1];

    /* 2. Precompute canonical curve fiber roots H256_Y0[x] and C20_Y0[x] in GF(2^16) */
    uint16_t inv_tr8[65536];
    uint16_t inv_tr4[65536];
    memset(inv_tr8, 0, sizeof(inv_tr8));
    memset(inv_tr4, 0, sizeof(inv_tr4));
    for (uint32_t y = 0; y < 65536u; y++) {
        uint16_t y16 = (uint16_t)y;
        uint16_t y2 = gf16_sq(y16);
        uint16_t y4 = gf16_sq(y2);
        uint16_t y8 = gf16_sq(y4);
        uint16_t y16p = gf16_sq(y8);
        uint16_t y256 = gf16_sq(gf16_sq(gf16_sq(gf16_sq(y16p))));
        inv_tr4[(uint16_t)(y16p ^ y16)] = y16;
        inv_tr8[(uint16_t)(y256 ^ y16)] = y16;
    }
    for (uint32_t x = 0; x < 65536u; x++) {
        uint16_t x257 = gf16_pow((uint16_t)x, 257u);
        H256_Y0[x] = inv_tr8[x257];
        C20_Y0[x]  = inv_tr4[x257];
    }

    /* 3. Build GF(2^16) -> GF(2^192) and GF(2^32) -> GF(2^192) embedding LUTs */
    gf192_t alpha16 = {{GF192_ALPHA16[0], GF192_ALPHA16[1], GF192_ALPHA16[2]}};
    gf192_t pow16[16];
    pow16[0] = gf192_one();
    for (int i = 1; i < 16; i++) pow16[i] = gf192_mul(pow16[i - 1], alpha16);
    for (int v = 0; v < 256; v++) {
        gf192_t lo = gf192_zero(), hi = gf192_zero();
        for (int b = 0; b < 8; b++) {
            if ((v >> b) & 1) {
                lo = gf192_add(lo, pow16[b]);
                hi = gf192_add(hi, pow16[b + 8]);
            }
        }
        GF192_EMB16_LO[v] = lo;
        GF192_EMB16_HI[v] = hi;
    }

    gf192_t beta32 = {{GF192_BETA32[0], GF192_BETA32[1], GF192_BETA32[2]}};
    gf192_t pow32[32];
    pow32[0] = gf192_one();
    for (int i = 1; i < 32; i++) pow32[i] = gf192_mul(pow32[i - 1], beta32);
    for (int v = 0; v < 256; v++) {
        gf192_t b0 = gf192_zero(), b1 = gf192_zero(), b2 = gf192_zero(), b3 = gf192_zero();
        for (int b = 0; b < 8; b++) {
            if ((v >> b) & 1) {
                b0 = gf192_add(b0, pow32[b]);
                b1 = gf192_add(b1, pow32[b + 8]);
                b2 = gf192_add(b2, pow32[b + 16]);
                b3 = gf192_add(b3, pow32[b + 24]);
            }
        }
        GF192_EMB32_B0[v] = b0;
        GF192_EMB32_B1[v] = b1;
        GF192_EMB32_B2[v] = b2;
        GF192_EMB32_B3[v] = b3;
    }

    /* 4. Build fast byte-chunked LUTs for 192x192 curve root solvers */
    build_byte_lut(SOLVER_L8,  SOLVE_L8_LUT);
    build_byte_lut(SOLVER_LC3, SOLVE_LC3_LUT);
    build_byte_lut(SOLVER_LC6, SOLVE_LC6_LUT);
    build_byte_lut(SOLVER_L4,  SOLVE_L4_LUT);
}

static inline uint64_t xorshift64(uint64_t *s) {
    uint64_t x = *s;
    x ^= x >> 12; x ^= x << 25; x ^= x >> 27;
    *s = x;
    return x * 0x2545F4914F6CDD1DULL;
}

int fields_self_test(void) {
    fields_init();
    uint64_t rng = 0x9E3779B97F4A7C15ULL;
    #define NEXT_U64() xorshift64(&rng)

    /* 1. GF(2^16) inverse + NEON butterfly vs scalar */
    for (int i = 1; i < 500; i++) {
        uint16_t a = (uint16_t)(NEXT_U64() | 1u);
        if (gf16_mul(a, gf16_inv(a)) != 1u) return 0;
    }
    uint16_t e1[64], o1[64], e2[64], o2[64];
    for (int i = 0; i < 64; i++) {
        e1[i] = e2[i] = (uint16_t)NEXT_U64();
        o1[i] = o2[i] = (uint16_t)NEXT_U64();
    }
    uint16_t y16 = 0x5A3Du;
    gf16_lch_butterfly_vec(e1, o1, y16, 64);
    for (int i = 0; i < 64; i++) {
        uint16_t v0 = (uint16_t)(e2[i] ^ gf16_mul(y16, o2[i]));
        uint16_t v1 = (uint16_t)(v0 ^ o2[i]);
        if (e1[i] != v0 || o1[i] != v1) return 0;
    }
    /* Verify H256_Y0 and C20_Y0 on all 65536 x */
    for (uint32_t x = 0; x < 65536u; x++) {
        uint16_t rhs = gf16_pow((uint16_t)x, 257u);
        uint16_t yh = H256_Y0[x];
        if ((uint16_t)(gf16_pow(yh, 256u) ^ yh) != rhs) return 0;
        uint16_t yc = C20_Y0[x];
        if ((uint16_t)(gf16_pow(yc, 16u) ^ yc) != rhs) return 0;
    }

    /* 2. GF(2^32) inverse + embedding */
    for (int i = 0; i < 100; i++) {
        uint32_t a = (uint32_t)(NEXT_U64() | 1u);
        uint32_t b = (uint32_t)(NEXT_U64() | 1u);
        if (gf32_mul(a, gf32_inv(a)) != 1u) return 0;
        if (!gf192_eq(gf192_from_gf32(gf32_mul(a, b)),
                      gf192_mul(gf192_from_gf32(a), gf192_from_gf32(b)))) return 0;
    }

    /* 3. GF(2^192) mul/sq/inv + GF(2^16) embedding + curve solvers */
    for (int i = 0; i < 100; i++) {
        gf192_t a = {{NEXT_U64(), NEXT_U64(), NEXT_U64()}};
        gf192_t b = {{NEXT_U64(), NEXT_U64(), NEXT_U64()}};
        if (gf192_is_zero(a)) a.w[0] = 1;
        if (!gf192_eq(gf192_sq(a), gf192_mul(a, a))) return 0;
        if (!gf192_eq(gf192_mul(a, gf192_inv(a)), gf192_one())) return 0;
        if (!gf192_eq(gf192_mul(a, b), gf192_mul(b, a))) return 0;

        uint16_t u = (uint16_t)NEXT_U64(), v = (uint16_t)NEXT_U64();
        if (!gf192_eq(gf192_from_gf16(gf16_mul(u, v)),
                      gf192_mul(gf192_from_gf16(u), gf192_from_gf16(v)))) return 0;
    }

    /* 4. KoalaBear Montgomery + Ext6 inverse */
    if (kb_mont_mul(kb_to_mont(123456789u), kb_to_mont(987654321u)) !=
        kb_to_mont(kb_mul(123456789u, 987654321u))) return 0;
    if (kb_pow(KB_OMEGA24, 1u << 23) != KB_P - 1u) return 0;
    if (kb_pow(KB_OMEGA24, 1u << 24) != 1u) return 0;
    for (int i = 0; i < 50; i++) {
        kb6_t a;
        for (int j = 0; j < 6; j++) a.c[j] = (uint32_t)(NEXT_U64() % KB_P);
        if (a.c[0] == 0) a.c[0] = 1;
        if (!kb6_eq(kb6_mul(a, kb6_inv(a)), kb6_one())) return 0;
    }

    #undef NEXT_U64
    return 1;
}
