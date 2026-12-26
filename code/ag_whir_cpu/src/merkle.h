#ifndef MERKLE_H
#define MERKLE_H

#include <stddef.h>
#include <stdint.h>
#include "blake3.h"

/* Complete binary Merkle tree stored in heap-indexed layout:
 *   nodes[1]                  = root
 *   nodes[n_leaves .. 2*n_leaves - 1] = leaf digests
 * Total allocation: 2 * n_leaves * 32 bytes.
 */
typedef struct {
    size_t   n_leaves;   /* power of 2 */
    int      height;     /* log2(n_leaves) */
    uint8_t *nodes;      /* 2 * n_leaves * 32 bytes */
} merkle_tree_t;

void merkle_build(merkle_tree_t *t, const uint8_t *leaf_data,
                  size_t n_leaves, size_t leaf_bytes, int n_threads);
void merkle_free(merkle_tree_t *t);
const uint8_t *merkle_root(const merkle_tree_t *t);

/* Worst-case deterministic deduplicated sibling count from Twin Flagship I Eq. / verify_crypto_flagship.py */
size_t merkle_dedup_worst_case(int height, size_t n_queries);

/* Exact deduplicated multi-opening serialization:
 *   Given raw query indices (possibly unsorted/with duplicates), deduplicates & sorts them internally,
 *   emits the minimal set of 32-byte sibling hashes into sibling_out (returns count of 32-byte hashes).
 */
size_t merkle_open_dedup(const merkle_tree_t *t,
                         const uint32_t *query_indices, size_t n_queries,
                         uint8_t *sibling_out, size_t max_siblings);

/* Standalone verifier for deduplicated multi-opening:
 *   leaf_payloads[k] corresponds to the k-th raw query_indices[k] (leaf_bytes each).
 *   Hashes leaves, checks duplicates have identical payloads, reconstructs root bottom-up consuming
 *   sibling_hashes (verifying exact consumption == n_siblings), and returns 1 iff root matches.
 */
int merkle_verify_dedup(const uint8_t expected_root[32],
                        size_t n_leaves, size_t leaf_bytes,
                        const uint32_t *query_indices, size_t n_queries,
                        const uint8_t *leaf_payloads,
                        const uint8_t *sibling_hashes, size_t n_siblings);

#endif /* MERKLE_H */
