#include "blake3.h"
#include <string.h>
#include <stdio.h>
#if defined(__ARM_NEON) || defined(__aarch64__)
#include <arm_neon.h>
#endif

static const uint32_t B3_IV[8] = {
    0x6A09E667u, 0xBB67AE85u, 0x3C6EF372u, 0xA54FF53Au,
    0x510E527Fu, 0x9B05688Cu, 0x1F83D9ABu, 0x5BE0CD19u
};

static const uint8_t MSG_SCHEDULE[7][16] = {
    { 0,  1,  2,  3,  4,  5,  6,  7,  8,  9, 10, 11, 12, 13, 14, 15},
    { 2,  6,  3, 10,  7,  0,  4, 13,  1, 11, 12,  5,  9, 14, 15,  8},
    { 3,  4, 10, 12, 13,  2,  7, 14,  6,  5,  9,  0, 11, 15,  8,  1},
    {10,  7, 12,  9, 14,  3, 13, 15,  4,  0, 11,  2,  5,  8,  1,  6},
    {12, 13,  9, 11, 15, 10, 14,  8,  7,  2,  5,  3,  0,  1,  6,  4},
    { 9, 14, 11,  5,  8, 12, 15,  1, 13,  3,  0, 10,  2,  6,  4,  7},
    {11, 15,  5,  0,  1,  9,  8,  6, 14, 10,  2, 12,  3,  4,  7, 13},
};

static inline uint32_t rotr32(uint32_t x, uint32_t n) {
    return (x >> n) | (x << (32u - n));
}

static inline uint32_t load32_le(const uint8_t *p) {
    uint32_t v;
    memcpy(&v, p, 4);
    return v;
}

static inline void store32_le(uint8_t *p, uint32_t v) {
    memcpy(p, &v, 4);
}

#define G_SCALAR(s, a, b, c, d, mx, my) do {         \
    (s)[a] = (s)[a] + (s)[b] + (mx);                 \
    (s)[d] = rotr32((s)[d] ^ (s)[a], 16u);           \
    (s)[c] = (s)[c] + (s)[d];                        \
    (s)[b] = rotr32((s)[b] ^ (s)[c], 12u);           \
    (s)[a] = (s)[a] + (s)[b] + (my);                 \
    (s)[d] = rotr32((s)[d] ^ (s)[a], 8u);            \
    (s)[c] = (s)[c] + (s)[d];                        \
    (s)[b] = rotr32((s)[b] ^ (s)[c], 7u);            \
} while (0)

static void b3_compress(const uint32_t cv[8], const uint8_t block[64],
                        uint8_t block_len, uint64_t counter, uint8_t flags,
                        uint32_t out[16]) {
    uint32_t m[16];
    for (int i = 0; i < 16; i++) m[i] = load32_le(block + 4 * i);

    uint32_t s[16] = {
        cv[0], cv[1], cv[2], cv[3],
        cv[4], cv[5], cv[6], cv[7],
        B3_IV[0], B3_IV[1], B3_IV[2], B3_IV[3],
        (uint32_t)counter, (uint32_t)(counter >> 32),
        (uint32_t)block_len, (uint32_t)flags
    };

    for (int r = 0; r < 7; r++) {
        const uint8_t *sc = MSG_SCHEDULE[r];
        G_SCALAR(s, 0, 4,  8, 12, m[sc[ 0]], m[sc[ 1]]);
        G_SCALAR(s, 1, 5,  9, 13, m[sc[ 2]], m[sc[ 3]]);
        G_SCALAR(s, 2, 6, 10, 14, m[sc[ 4]], m[sc[ 5]]);
        G_SCALAR(s, 3, 7, 11, 15, m[sc[ 6]], m[sc[ 7]]);
        G_SCALAR(s, 0, 5, 10, 15, m[sc[ 8]], m[sc[ 9]]);
        G_SCALAR(s, 1, 6, 11, 12, m[sc[10]], m[sc[11]]);
        G_SCALAR(s, 2, 7,  8, 13, m[sc[12]], m[sc[13]]);
        G_SCALAR(s, 3, 4,  9, 14, m[sc[14]], m[sc[15]]);
    }

    for (int i = 0; i < 8; i++) {
        out[i]     = s[i] ^ s[i + 8];
        out[i + 8] = s[i + 8] ^ cv[i];
    }
}

typedef struct {
    uint32_t input_cv[8];
    uint8_t  block[64];
    uint8_t  block_len;
    uint64_t counter;
    uint8_t  flags;
} b3_output_t;

static void b3_output_chaining_value(const b3_output_t *o, uint32_t cv[8]) {
    uint32_t out[16];
    b3_compress(o->input_cv, o->block, o->block_len, o->counter, o->flags, out);
    memcpy(cv, out, 32);
}

static void b3_output_root_bytes(const b3_output_t *o, uint8_t *out, size_t out_len) {
    uint64_t blk_ctr = 0;
    while (out_len > 0) {
        uint32_t words[16];
        b3_compress(o->input_cv, o->block, o->block_len, blk_ctr, o->flags | B3_ROOT, words);
        size_t take = out_len < 64 ? out_len : 64;
        for (size_t i = 0; i < take; i++) {
            out[i] = (uint8_t)(words[i / 4] >> (8u * (i % 4)));
        }
        out += take;
        out_len -= take;
        blk_ctr++;
    }
}

static void chunk_init(b3_chunk_state_t *c, uint64_t counter) {
    memcpy(c->cv, B3_IV, 32);
    c->chunk_counter = counter;
    memset(c->buf, 0, 64);
    c->buf_len = 0;
    c->blocks_compressed = 0;
}

static size_t chunk_len(const b3_chunk_state_t *c) {
    return (size_t)c->blocks_compressed * 64u + (size_t)c->buf_len;
}

static void chunk_update(b3_chunk_state_t *c, const uint8_t *input, size_t input_len) {
    while (input_len > 0) {
        if (c->buf_len == 64) {
            uint8_t flags = (c->blocks_compressed == 0) ? B3_CHUNK_START : 0;
            uint32_t out[16];
            b3_compress(c->cv, c->buf, 64, c->chunk_counter, flags, out);
            memcpy(c->cv, out, 32);
            c->blocks_compressed++;
            memset(c->buf, 0, 64);
            c->buf_len = 0;
        }
        size_t want = 64u - c->buf_len;
        size_t take = input_len < want ? input_len : want;
        memcpy(c->buf + c->buf_len, input, take);
        c->buf_len = (uint8_t)(c->buf_len + take);
        input += take;
        input_len -= take;
    }
}

static b3_output_t chunk_output(const b3_chunk_state_t *c) {
    b3_output_t o;
    memcpy(o.input_cv, c->cv, 32);
    memcpy(o.block, c->buf, 64);
    o.block_len = c->buf_len;
    o.counter = c->chunk_counter;
    o.flags = (uint8_t)(((c->blocks_compressed == 0) ? B3_CHUNK_START : 0) | B3_CHUNK_END);
    return o;
}

static b3_output_t parent_output(const uint32_t left_cv[8], const uint32_t right_cv[8]) {
    b3_output_t o;
    memcpy(o.input_cv, B3_IV, 32);
    for (int i = 0; i < 8; i++) store32_le(o.block + 4 * i, left_cv[i]);
    for (int i = 0; i < 8; i++) store32_le(o.block + 32 + 4 * i, right_cv[i]);
    o.block_len = 64;
    o.counter = 0;
    o.flags = B3_PARENT;
    return o;
}

static void hasher_add_chunk_cv(b3_hasher_t *self, uint32_t new_cv[8], uint64_t total_chunks) {
    while ((total_chunks & 1ULL) == 0) {
        self->cv_stack_len--;
        b3_output_t po = parent_output(self->cv_stack + (size_t)self->cv_stack_len * 8, new_cv);
        b3_output_chaining_value(&po, new_cv);
        total_chunks >>= 1;
    }
    memcpy(self->cv_stack + (size_t)self->cv_stack_len * 8, new_cv, 32);
    self->cv_stack_len++;
}

void b3_hasher_init(b3_hasher_t *self) {
    chunk_init(&self->chunk, 0);
    self->cv_stack_len = 0;
}

void b3_hasher_update(b3_hasher_t *self, const void *input_ptr, size_t input_len) {
    const uint8_t *input = (const uint8_t *)input_ptr;
    while (input_len > 0) {
        if (chunk_len(&self->chunk) == BLAKE3_CHUNK_LEN) {
            b3_output_t co = chunk_output(&self->chunk);
            uint32_t cv[8];
            b3_output_chaining_value(&co, cv);
            uint64_t total_chunks = self->chunk.chunk_counter + 1;
            hasher_add_chunk_cv(self, cv, total_chunks);
            chunk_init(&self->chunk, total_chunks);
        }
        size_t want = BLAKE3_CHUNK_LEN - chunk_len(&self->chunk);
        size_t take = input_len < want ? input_len : want;
        chunk_update(&self->chunk, input, take);
        input += take;
        input_len -= take;
    }
}

void b3_hasher_finalize_xof(const b3_hasher_t *self, uint8_t *out, size_t out_len) {
    b3_output_t o = chunk_output(&self->chunk);
    size_t remaining = self->cv_stack_len;
    while (remaining > 0) {
        remaining--;
        uint32_t right_cv[8];
        b3_output_chaining_value(&o, right_cv);
        o = parent_output(self->cv_stack + remaining * 8, right_cv);
    }
    b3_output_root_bytes(&o, out, out_len);
}

void b3_hasher_finalize(const b3_hasher_t *self, uint8_t out[BLAKE3_OUT_LEN]) {
    b3_hasher_finalize_xof(self, out, BLAKE3_OUT_LEN);
}

void b3_hash(const void *input, size_t input_len, uint8_t out[BLAKE3_OUT_LEN]) {
    b3_hasher_t h;
    b3_hasher_init(&h);
    b3_hasher_update(&h, input, input_len);
    b3_hasher_finalize(&h, out);
}

void b3_hash_parent(const uint8_t left[32], const uint8_t right[32], uint8_t out[32]) {
    uint8_t blk[64];
    memcpy(blk, left, 32);
    memcpy(blk + 32, right, 32);
    uint32_t words[16];
    b3_compress(B3_IV, blk, 64, 0, B3_PARENT | B3_ROOT, words);
    memcpy(out, words, 32);
}

void b3_hash_leaf(const uint8_t *leaf, size_t leaf_bytes, uint8_t out[32]) {
    if (leaf_bytes > BLAKE3_CHUNK_LEN) {
        b3_hash(leaf, leaf_bytes, out);
        return;
    }
    uint32_t cv[8];
    memcpy(cv, B3_IV, 32);
    size_t off = 0;
    uint32_t words[16];
    if (leaf_bytes == 0) {
        uint8_t blk[64] = {0};
        b3_compress(cv, blk, 0, 0, B3_CHUNK_START | B3_CHUNK_END | B3_ROOT, words);
        memcpy(out, words, 32);
        return;
    }
    while (leaf_bytes - off > 64) {
        uint8_t flags = (off == 0) ? B3_CHUNK_START : 0;
        b3_compress(cv, leaf + off, 64, 0, flags, words);
        memcpy(cv, words, 32);
        off += 64;
    }
    uint8_t rem = (uint8_t)(leaf_bytes - off);
    uint8_t blk[64];
    if (rem == 64) {
        memcpy(blk, leaf + off, 64);
    } else {
        memset(blk, 0, 64);
        memcpy(blk, leaf + off, rem);
    }
    uint8_t flags = (uint8_t)(((off == 0) ? B3_CHUNK_START : 0) | B3_CHUNK_END | B3_ROOT);
    b3_compress(cv, blk, rem, 0, flags, words);
    memcpy(out, words, 32);
}

/* ============================================================================
 * 4-way ARM64 NEON SIMD BLAKE3 Compression
 * ============================================================================ */
#if defined(__ARM_NEON) || defined(__aarch64__)

static inline uint32x4_t rotr16_u32x4(uint32x4_t x) {
    return vreinterpretq_u32_u16(vrev32q_u16(vreinterpretq_u16_u32(x)));
}

static inline uint32x4_t rotr12_u32x4(uint32x4_t x) {
    return vsliq_n_u32(vshrq_n_u32(x, 12), x, 20);
}

static inline uint32x4_t rotr8_u32x4(uint32x4_t x) {
    return vsliq_n_u32(vshrq_n_u32(x, 8), x, 24);
}

static inline uint32x4_t rotr7_u32x4(uint32x4_t x) {
    return vsliq_n_u32(vshrq_n_u32(x, 7), x, 25);
}

#define G_NEON(s, a, b, c, d, mx, my) do {             \
    (s)[a] = vaddq_u32(vaddq_u32((s)[a], (s)[b]), mx); \
    (s)[d] = rotr16_u32x4(veorq_u32((s)[d], (s)[a]));  \
    (s)[c] = vaddq_u32((s)[c], (s)[d]);                \
    (s)[b] = rotr12_u32x4(veorq_u32((s)[b], (s)[c]));  \
    (s)[a] = vaddq_u32(vaddq_u32((s)[a], (s)[b]), my); \
    (s)[d] = rotr8_u32x4(veorq_u32((s)[d], (s)[a]));   \
    (s)[c] = vaddq_u32((s)[c], (s)[d]);                \
    (s)[b] = rotr7_u32x4(veorq_u32((s)[b], (s)[c]));   \
} while (0)

static inline void transpose_4x4(uint32x4_t *r0, uint32x4_t *r1, uint32x4_t *r2, uint32x4_t *r3) {
    uint32x4x2_t t01 = vtrnq_u32(*r0, *r1);
    uint32x4x2_t t23 = vtrnq_u32(*r2, *r3);
    *r0 = vcombine_u32(vget_low_u32(t01.val[0]), vget_low_u32(t23.val[0]));
    *r1 = vcombine_u32(vget_low_u32(t01.val[1]), vget_low_u32(t23.val[1]));
    *r2 = vcombine_u32(vget_high_u32(t01.val[0]), vget_high_u32(t23.val[0]));
    *r3 = vcombine_u32(vget_high_u32(t01.val[1]), vget_high_u32(t23.val[1]));
}

static inline void b3_compress_4x_neon(uint32x4_t cv[8], const uint32x4_t m[16],
                                       uint32_t block_len, uint32_t flags) {
    uint32x4_t s[16];
    for (int i = 0; i < 8; i++) s[i] = cv[i];
    s[ 8] = vdupq_n_u32(B3_IV[0]);
    s[ 9] = vdupq_n_u32(B3_IV[1]);
    s[10] = vdupq_n_u32(B3_IV[2]);
    s[11] = vdupq_n_u32(B3_IV[3]);
    s[12] = vdupq_n_u32(0u);
    s[13] = vdupq_n_u32(0u);
    s[14] = vdupq_n_u32(block_len);
    s[15] = vdupq_n_u32(flags);

    for (int r = 0; r < 7; r++) {
        const uint8_t *sc = MSG_SCHEDULE[r];
        G_NEON(s, 0, 4,  8, 12, m[sc[ 0]], m[sc[ 1]]);
        G_NEON(s, 1, 5,  9, 13, m[sc[ 2]], m[sc[ 3]]);
        G_NEON(s, 2, 6, 10, 14, m[sc[ 4]], m[sc[ 5]]);
        G_NEON(s, 3, 7, 11, 15, m[sc[ 6]], m[sc[ 7]]);
        G_NEON(s, 0, 5, 10, 15, m[sc[ 8]], m[sc[ 9]]);
        G_NEON(s, 1, 6, 11, 12, m[sc[10]], m[sc[11]]);
        G_NEON(s, 2, 7,  8, 13, m[sc[12]], m[sc[13]]);
        G_NEON(s, 3, 4,  9, 14, m[sc[14]], m[sc[15]]);
    }

    for (int i = 0; i < 8; i++) {
        cv[i] = veorq_u32(s[i], s[i + 8]);
    }
}

static inline void load_4blocks_transposed(const uint8_t *b0, const uint8_t *b1,
                                           const uint8_t *b2, const uint8_t *b3,
                                           uint32x4_t m[16]) {
    for (int q = 0; q < 4; q++) {
        uint32x4_t r0 = vld1q_u32((const uint32_t *)(b0 + 16 * q));
        uint32x4_t r1 = vld1q_u32((const uint32_t *)(b1 + 16 * q));
        uint32x4_t r2 = vld1q_u32((const uint32_t *)(b2 + 16 * q));
        uint32x4_t r3 = vld1q_u32((const uint32_t *)(b3 + 16 * q));
        transpose_4x4(&r0, &r1, &r2, &r3);
        m[4 * q + 0] = r0;
        m[4 * q + 1] = r1;
        m[4 * q + 2] = r2;
        m[4 * q + 3] = r3;
    }
}

static inline void store_4cvs_transposed(uint32x4_t cv[8], uint8_t *out_4x32) {
    uint32x4_t a0 = cv[0], a1 = cv[1], a2 = cv[2], a3 = cv[3];
    uint32x4_t b0 = cv[4], b1 = cv[5], b2 = cv[6], b3 = cv[7];
    transpose_4x4(&a0, &a1, &a2, &a3);
    transpose_4x4(&b0, &b1, &b2, &b3);
    vst1q_u32((uint32_t *)(out_4x32 +   0), a0);
    vst1q_u32((uint32_t *)(out_4x32 +  16), b0);
    vst1q_u32((uint32_t *)(out_4x32 +  32), a1);
    vst1q_u32((uint32_t *)(out_4x32 +  48), b1);
    vst1q_u32((uint32_t *)(out_4x32 +  64), a2);
    vst1q_u32((uint32_t *)(out_4x32 +  80), b2);
    vst1q_u32((uint32_t *)(out_4x32 +  96), a3);
    vst1q_u32((uint32_t *)(out_4x32 + 112), b3);
}

void b3_hash_parents_4x(const uint8_t *children_8x32, uint8_t *out_4x32) {
    uint32x4_t cv[8], m[16];
    for (int i = 0; i < 8; i++) cv[i] = vdupq_n_u32(B3_IV[i]);
    load_4blocks_transposed(children_8x32 +   0, children_8x32 +  64,
                            children_8x32 + 128, children_8x32 + 192, m);
    b3_compress_4x_neon(cv, m, 64u, B3_PARENT | B3_ROOT);
    store_4cvs_transposed(cv, out_4x32);
}

void b3_hash_leaves_4x(const uint8_t *leaves_4x, size_t leaf_bytes, uint8_t *out_4x32) {
    if (leaf_bytes > BLAKE3_CHUNK_LEN || (leaf_bytes & 63u) != 0 || leaf_bytes == 0) {
        for (int i = 0; i < 4; i++) {
            b3_hash_leaf(leaves_4x + (size_t)i * leaf_bytes, leaf_bytes, out_4x32 + 32 * i);
        }
        return;
    }
    uint32x4_t cv[8], m[16];
    for (int i = 0; i < 8; i++) cv[i] = vdupq_n_u32(B3_IV[i]);
    const uint8_t *l0 = leaves_4x + 0 * leaf_bytes;
    const uint8_t *l1 = leaves_4x + 1 * leaf_bytes;
    const uint8_t *l2 = leaves_4x + 2 * leaf_bytes;
    const uint8_t *l3 = leaves_4x + 3 * leaf_bytes;
    size_t nblocks = leaf_bytes / 64u;
    for (size_t b = 0; b < nblocks; b++) {
        uint32_t flags = 0;
        if (b == 0) flags |= B3_CHUNK_START;
        if (b + 1 == nblocks) flags |= (B3_CHUNK_END | B3_ROOT);
        load_4blocks_transposed(l0 + 64 * b, l1 + 64 * b, l2 + 64 * b, l3 + 64 * b, m);
        b3_compress_4x_neon(cv, m, 64u, flags);
    }
    store_4cvs_transposed(cv, out_4x32);
}

#else

void b3_hash_parents_4x(const uint8_t *children_8x32, uint8_t *out_4x32) {
    for (int i = 0; i < 4; i++) {
        b3_hash_parent(children_8x32 + 64 * i, children_8x32 + 64 * i + 32, out_4x32 + 32 * i);
    }
}

void b3_hash_leaves_4x(const uint8_t *leaves_4x, size_t leaf_bytes, uint8_t *out_4x32) {
    for (int i = 0; i < 4; i++) {
        b3_hash_leaf(leaves_4x + (size_t)i * leaf_bytes, leaf_bytes, out_4x32 + 32 * i);
    }
}

#endif

static int hex_eq(const uint8_t h[32], const char *hex) {
    char buf[65];
    for (int i = 0; i < 32; i++) snprintf(buf + 2 * i, 3, "%02x", h[i]);
    return memcmp(buf, hex, 64) == 0;
}

int b3_self_test(void) {
    uint8_t out[32];
    /* Official vector 1: empty string */
    b3_hash("", 0, out);
    if (!hex_eq(out, "af1349b9f5f9a1a6a0404dea36dcc9499bcb25c9adc112b7cc9a93cae41f3262")) return 0;

    /* Official vector 2: "abc" */
    b3_hash("abc", 3, out);
    if (!hex_eq(out, "6437b3ac38465133ffb63b75273a8db548c558465d79db03fd359c6cd5bd9d85")) return 0;

    /* Official vector 3: 1025 bytes (i % 251), crosses 1024-byte chunk boundary into parent node */
    uint8_t msg1025[1025];
    for (int i = 0; i < 1025; i++) msg1025[i] = (uint8_t)(i % 251);
    b3_hash(msg1025, 1025, out);
    if (!hex_eq(out, "d00278ae47eb27b34faecf67b4fe263f82d5412916c1ffd97c8cb7fb814b8444")) return 0;

    /* Test 4x NEON leaf & parent equivalence against scalar across 64B, 128B, 192B, 256B, 512B */
    size_t sizes[5] = {64, 128, 192, 256, 512};
    uint8_t buf[4 * 512];
    for (size_t i = 0; i < sizeof(buf); i++) buf[i] = (uint8_t)((i * 131u + 17u) & 0xFFu);
    for (int s = 0; s < 5; s++) {
        size_t lb = sizes[s];
        uint8_t simd_out[4 * 32], scal_out[4 * 32];
        b3_hash_leaves_4x(buf, lb, simd_out);
        for (int j = 0; j < 4; j++) b3_hash(buf + j * lb, lb, scal_out + 32 * j);
        if (memcmp(simd_out, scal_out, 128) != 0) return 0;
    }
    uint8_t p_simd[128], p_scal[128];
    b3_hash_parents_4x(buf, p_simd);
    for (int j = 0; j < 4; j++) b3_hash_parent(buf + 64 * j, buf + 64 * j + 32, p_scal + 32 * j);
    if (memcmp(p_simd, p_scal, 128) != 0) return 0;

    return 1;
}
