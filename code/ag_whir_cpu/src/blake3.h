#ifndef BLAKE3_LOCAL_H
#define BLAKE3_LOCAL_H

#include <stddef.h>
#include <stdint.h>

#define BLAKE3_OUT_LEN   32
#define BLAKE3_BLOCK_LEN 64
#define BLAKE3_CHUNK_LEN 1024

/* Standard BLAKE3 domain flags */
#define B3_CHUNK_START  (1u << 0)
#define B3_CHUNK_END    (1u << 1)
#define B3_PARENT       (1u << 2)
#define B3_ROOT         (1u << 3)

typedef struct {
    uint32_t cv[8];
    uint64_t chunk_counter;
    uint8_t  buf[BLAKE3_BLOCK_LEN];
    uint8_t  buf_len;
    uint8_t  blocks_compressed;
} b3_chunk_state_t;

typedef struct {
    b3_chunk_state_t chunk;
    uint32_t cv_stack[54 * 8];
    uint8_t  cv_stack_len;
} b3_hasher_t;

/* Full standard BLAKE3 streaming API (matches official test_vectors.json bit-for-bit) */
void b3_hasher_init(b3_hasher_t *self);
void b3_hasher_update(b3_hasher_t *self, const void *input, size_t input_len);
void b3_hasher_finalize(const b3_hasher_t *self, uint8_t out[BLAKE3_OUT_LEN]);
void b3_hasher_finalize_xof(const b3_hasher_t *self, uint8_t *out, size_t out_len);
void b3_hash(const void *input, size_t input_len, uint8_t out[BLAKE3_OUT_LEN]);

/* Fast single-block Merkle parent hash: BLAKE3 compression with PARENT|ROOT */
void b3_hash_parent(const uint8_t left[32], const uint8_t right[32], uint8_t out[32]);

/* Fast single-chunk Merkle leaf hash (for leaf_bytes <= 1024, matches b3_hash bit-for-bit!) */
void b3_hash_leaf(const uint8_t *leaf, size_t leaf_bytes, uint8_t out[32]);

/* 4-way ARM64 NEON SIMD batched Merkle hashes (bit-identical to scalar!) */
void b3_hash_parents_4x(const uint8_t *children_8x32, uint8_t *out_4x32);
void b3_hash_leaves_4x(const uint8_t *leaves_4x, size_t leaf_bytes, uint8_t *out_4x32);

/* Self-test against official BLAKE3 test vectors + 4x NEON equivalence */
int b3_self_test(void);

#endif /* BLAKE3_LOCAL_H */
