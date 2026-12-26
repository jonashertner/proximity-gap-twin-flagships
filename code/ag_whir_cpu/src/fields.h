#ifndef FIELDS_H
#define FIELDS_H

#include <stddef.h>
#include <stdint.h>
#include <string.h>
#if defined(__ARM_NEON) || defined(__aarch64__)
#include <arm_neon.h>
#endif

/* ============================================================================
 * 1. GF(2^16) = F_2[t] / (t^16 + t^5 + t^3 + t^2 + 1)  [0x1002D, gen = 2]
 * ============================================================================ */
#define GF16_MOD 0x1002Du

extern uint16_t gf16_exp[131072];
extern uint16_t gf16_log[65536];

static inline uint16_t gf16_add(uint16_t a, uint16_t b) { return (uint16_t)(a ^ b); }

static inline uint16_t gf16_mul(uint16_t a, uint16_t b) {
    if (!a || !b) return 0;
    return gf16_exp[(uint32_t)gf16_log[a] + (uint32_t)gf16_log[b]];
}

static inline uint16_t gf16_sq(uint16_t a) {
    if (!a) return 0;
    return gf16_exp[(uint32_t)gf16_log[a] * 2u];
}

static inline uint16_t gf16_inv(uint16_t a) {
    return gf16_exp[65535u - (uint32_t)gf16_log[a]];
}

static inline uint16_t gf16_pow(uint16_t a, uint32_t e) {
    if (e == 0) return 1;
    if (!a) return 0;
    return gf16_exp[((uint64_t)gf16_log[a] * (uint64_t)e) % 65535ULL];
}

/* Fused ARM64 NEON 16-wide LCH butterfly:
 *   e[i] ^= y * o[i];  o[i] ^= e[i];  for i = 0..n-1
 */
void gf16_lch_butterfly_vec(uint16_t *e, uint16_t *o, uint16_t y, size_t n);

/* Precomputed GF(2^16) curve root tables:
 *   H256_Y0[x]: canonical root y of y^256 + y = x^257 in GF(2^16)
 *   C20_Y0[x]:  canonical root y of y^16  + y = x^257 in GF(2^16)
 */
extern uint16_t H256_Y0[65536];
extern uint16_t C20_Y0[65536];

/* ============================================================================
 * 2. GF(2^32) = F_2[t] / (t^32 + t^7 + t^3 + t^2 + 1)  [0x10000008D]
 * ============================================================================ */
#define GF32_MOD_LO 0x8Du

static inline uint32_t gf32_add(uint32_t a, uint32_t b) { return a ^ b; }

static inline uint32_t gf32_mul(uint32_t a, uint32_t b) {
#if defined(__ARM_FEATURE_CRYPTO) || defined(__ARM_FEATURE_AES)
    uint64_t prod = (uint64_t)vmull_p64((poly64_t)a, (poly64_t)b);
    uint64_t hi   = prod >> 32;
    uint64_t r1   = (uint64_t)vmull_p64((poly64_t)hi, (poly64_t)GF32_MOD_LO);
    uint64_t hi2  = r1 >> 32;
    uint64_t r2   = (uint64_t)vmull_p64((poly64_t)hi2, (poly64_t)GF32_MOD_LO);
    return (uint32_t)(prod ^ r1 ^ r2);
#else
    uint64_t prod = 0, aa = a;
    for (int i = 0; i < 32; i++) {
        if ((b >> i) & 1u) prod ^= (aa << i);
    }
    for (int i = 62; i >= 32; i--) {
        if ((prod >> i) & 1ULL) prod ^= ((1ULL << 32) | GF32_MOD_LO) << (i - 32);
    }
    return (uint32_t)prod;
#endif
}

static inline uint32_t gf32_sq(uint32_t a) { return gf32_mul(a, a); }
uint32_t gf32_pow(uint32_t a, uint64_t e);
uint32_t gf32_inv(uint32_t a);
void gf32_lch_butterfly_vec(uint32_t *e, uint32_t *o, uint32_t y, size_t n);

/* ============================================================================
 * 3. GF(2^192) = F_2[u] / (u^192 + u^7 + u^2 + u + 1)  [24 bytes]
 * ============================================================================ */
typedef struct {
    uint64_t w[3];
} gf192_t;

static inline gf192_t gf192_zero(void) { gf192_t r = {{0, 0, 0}}; return r; }
static inline gf192_t gf192_one(void)  { gf192_t r = {{1, 0, 0}}; return r; }

static inline int gf192_eq(gf192_t a, gf192_t b) {
    return ((a.w[0] ^ b.w[0]) | (a.w[1] ^ b.w[1]) | (a.w[2] ^ b.w[2])) == 0;
}

static inline int gf192_is_zero(gf192_t a) {
    return (a.w[0] | a.w[1] | a.w[2]) == 0;
}

static inline gf192_t gf192_add(gf192_t a, gf192_t b) {
    gf192_t r;
    r.w[0] = a.w[0] ^ b.w[0];
    r.w[1] = a.w[1] ^ b.w[1];
    r.w[2] = a.w[2] ^ b.w[2];
    return r;
}

static inline gf192_t gf192_mul(gf192_t a, gf192_t b) {
#if defined(__ARM_FEATURE_CRYPTO) || defined(__ARM_FEATURE_AES)
    /* 3x3 Karatsuba: 6 hardware PMULLs + 3 sparse reduction PMULLs (mod u^192 + 0x87) */
    poly128_t p0  = vmull_p64(a.w[0], b.w[0]);
    poly128_t p1  = vmull_p64(a.w[1], b.w[1]);
    poly128_t p2  = vmull_p64(a.w[2], b.w[2]);
    poly128_t p01 = vmull_p64(a.w[0] ^ a.w[1], b.w[0] ^ b.w[1]) ^ p0 ^ p1;
    poly128_t p12 = vmull_p64(a.w[1] ^ a.w[2], b.w[1] ^ b.w[2]) ^ p1 ^ p2;
    poly128_t p02 = vmull_p64(a.w[0] ^ a.w[2], b.w[0] ^ b.w[2]) ^ p0 ^ p2 ^ p1;

    uint64_t t0 = (uint64_t)p0;
    uint64_t t1 = (uint64_t)(p0 >> 64)  ^ (uint64_t)p01;
    uint64_t t2 = (uint64_t)(p01 >> 64) ^ (uint64_t)p02;
    uint64_t t3 = (uint64_t)(p02 >> 64) ^ (uint64_t)p12;
    uint64_t t4 = (uint64_t)(p12 >> 64) ^ (uint64_t)p2;
    uint64_t t5 = (uint64_t)(p2 >> 64);

    /* Reduce t5 -> (t2, t3), t4 -> (t1, t2), t3 -> (t0, t1) */
    poly128_t r5 = vmull_p64(t5, 0x87ULL);
    t2 ^= (uint64_t)r5;
    t3 ^= (uint64_t)(r5 >> 64);

    poly128_t r4 = vmull_p64(t4, 0x87ULL);
    t1 ^= (uint64_t)r4;
    t2 ^= (uint64_t)(r4 >> 64);

    poly128_t r3 = vmull_p64(t3, 0x87ULL);
    t0 ^= (uint64_t)r3;
    t1 ^= (uint64_t)(r3 >> 64);

    gf192_t res = {{t0, t1, t2}};
    return res;
#else
    gf192_t gf192_mul_portable(gf192_t x, gf192_t y);
    return gf192_mul_portable(a, b);
#endif
}

static inline gf192_t gf192_sq(gf192_t a) {
#if defined(__ARM_FEATURE_CRYPTO) || defined(__ARM_FEATURE_AES)
    poly128_t p0 = vmull_p64(a.w[0], a.w[0]);
    poly128_t p1 = vmull_p64(a.w[1], a.w[1]);
    poly128_t p2 = vmull_p64(a.w[2], a.w[2]);

    uint64_t t0 = (uint64_t)p0;
    uint64_t t1 = (uint64_t)(p0 >> 64);
    uint64_t t2 = (uint64_t)p1;
    uint64_t t3 = (uint64_t)(p1 >> 64);
    uint64_t t4 = (uint64_t)p2;
    uint64_t t5 = (uint64_t)(p2 >> 64);

    poly128_t r5 = vmull_p64(t5, 0x87ULL);
    t2 ^= (uint64_t)r5;
    t3 ^= (uint64_t)(r5 >> 64);

    poly128_t r4 = vmull_p64(t4, 0x87ULL);
    t1 ^= (uint64_t)r4;
    t2 ^= (uint64_t)(r4 >> 64);

    poly128_t r3 = vmull_p64(t3, 0x87ULL);
    t0 ^= (uint64_t)r3;
    t1 ^= (uint64_t)(r3 >> 64);

    gf192_t res = {{t0, t1, t2}};
    return res;
#else
    return gf192_mul(a, a);
#endif
}

gf192_t gf192_inv(gf192_t a);
gf192_t gf192_pow_u64(gf192_t a, uint64_t e);
gf192_t gf192_frob(gf192_t a, int steps);

/* Exact precomputed homomorphic embeddings:
 *   GF(2^16) -> GF(2^96) -> GF(2^192)
 *   GF(2^32) -> GF(2^192)
 */
extern gf192_t GF192_EMB16_LO[256];
extern gf192_t GF192_EMB16_HI[256];
extern gf192_t GF192_EMB32_B0[256];
extern gf192_t GF192_EMB32_B1[256];
extern gf192_t GF192_EMB32_B2[256];
extern gf192_t GF192_EMB32_B3[256];

static inline gf192_t gf192_from_gf16(uint16_t x) {
    return gf192_add(GF192_EMB16_LO[x & 0xFFu], GF192_EMB16_HI[x >> 8]);
}

static inline gf192_t gf192_from_gf32(uint32_t x) {
    gf192_t a = gf192_add(GF192_EMB32_B0[x & 0xFFu], GF192_EMB32_B1[(x >> 8) & 0xFFu]);
    gf192_t b = gf192_add(GF192_EMB32_B2[(x >> 16) & 0xFFu], GF192_EMB32_B3[x >> 24]);
    return gf192_add(a, b);
}

/* Exact 192x192 F_2 linear curve root solvers in GF(2^192):
 *   solve_L8(c):  y such that y^256 + y == c (for c in Im(L8))
 *   solve_LC3(c): y3 such that L_{C3}(y3) == c
 *   solve_LC6(c): y6 such that L_{C6}(y6) == c
 *   solve_L4(c):  y such that y^16 + y == c
 */
gf192_t gf192_solve_L8(gf192_t c);
gf192_t gf192_solve_LC3(gf192_t c);
gf192_t gf192_solve_LC6(gf192_t c);
gf192_t gf192_solve_L4(gf192_t c);

/* ============================================================================
 * 4. KoalaBear F_p (p = 2^31 - 2^24 + 1 = 2130706433) and Ext6 F_{p^6}
 *    Ext6 = F_p[w] / (w^6 + w + 6)  [24 bytes]
 * ============================================================================ */
#define KB_P        2130706433u    /* 0x7F000001 */
#define KB_MU       0x7EFFFFFFu    /* -p^{-1} mod 2^32 = p - 2 */
#define KB_R        0x01FFFFFEu    /* 2^32 mod p */
#define KB_R2       0x17F7EFE4u    /* 2^64 mod p (verified in fields_init) */
#define KB_OMEGA24  1791270792u    /* primitive 2^24-th root of unity in F_p */

static inline uint32_t kb_add(uint32_t a, uint32_t b) {
    uint32_t s = a + b;
    return s >= KB_P ? s - KB_P : s;
}

static inline uint32_t kb_sub(uint32_t a, uint32_t b) {
    return a >= b ? a - b : a + KB_P - b;
}

static inline uint32_t kb_neg(uint32_t a) {
    return a == 0 ? 0 : KB_P - a;
}

/* Fast Montgomery reduction: inputs a, b in [0, p), output (a*b*R^{-1}) mod p in [0, p) */
static inline uint32_t kb_mont_reduce(uint64_t t) {
    uint32_t m = (uint32_t)t * KB_MU;
    uint64_t u = (t + (uint64_t)m * (uint64_t)KB_P) >> 32;
    return u >= KB_P ? (uint32_t)(u - KB_P) : (uint32_t)u;
}

static inline uint32_t kb_mont_mul(uint32_t a, uint32_t b) {
    return kb_mont_reduce((uint64_t)a * (uint64_t)b);
}

static inline uint32_t kb_to_mont(uint32_t a) {
    return kb_mont_mul(a, KB_R2);
}

static inline uint32_t kb_from_mont(uint32_t a) {
    return kb_mont_reduce((uint64_t)a);
}

static inline uint32_t kb_mul(uint32_t a, uint32_t b) {
    return (uint32_t)(((uint64_t)a * (uint64_t)b) % KB_P);
}

uint32_t kb_pow(uint32_t a, uint64_t e);
uint32_t kb_inv(uint32_t a);

typedef struct {
    uint32_t c[6]; /* canonical [0, KB_P) */
} kb6_t;

static inline kb6_t kb6_zero(void) { kb6_t r = {{0,0,0,0,0,0}}; return r; }
static inline kb6_t kb6_one(void)  { kb6_t r = {{1,0,0,0,0,0}}; return r; }
static inline kb6_t kb6_from_base(uint32_t x) { kb6_t r = {{x,0,0,0,0,0}}; return r; }

static inline int kb6_eq(kb6_t a, kb6_t b) {
    for (int i = 0; i < 6; i++) if (a.c[i] != b.c[i]) return 0;
    return 1;
}

static inline kb6_t kb6_add(kb6_t a, kb6_t b) {
    kb6_t r;
    for (int i = 0; i < 6; i++) r.c[i] = kb_add(a.c[i], b.c[i]);
    return r;
}

static inline kb6_t kb6_sub(kb6_t a, kb6_t b) {
    kb6_t r;
    for (int i = 0; i < 6; i++) r.c[i] = kb_sub(a.c[i], b.c[i]);
    return r;
}

static inline kb6_t kb6_scale_base(kb6_t a, uint32_t s) {
    kb6_t r;
    for (int i = 0; i < 6; i++) r.c[i] = kb_mul(a.c[i], s);
    return r;
}

kb6_t kb6_mul(kb6_t a, kb6_t b);
kb6_t kb6_sq(kb6_t a);
kb6_t kb6_inv(kb6_t a);
kb6_t kb6_pow_u64(kb6_t a, uint64_t e);

/* Initialize all tables + self-test every field kernel */
void fields_init(void);
int  fields_self_test(void);

#endif /* FIELDS_H */
