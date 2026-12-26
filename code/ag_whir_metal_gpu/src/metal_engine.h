#ifndef METAL_ENGINE_H
#define METAL_ENGINE_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
    char     device_name[128];
    int      has_unified_memory;
    uint64_t recommended_max_working_set;
    uint64_t max_buffer_length;
    uint32_t max_threads_per_tg;
    uint32_t max_tg_mem_bytes;
    uint32_t simd_width;
    double   bw_copy_gbps;
    double   bw_read_gbps;
    double   bw_write_gbps;
    double   bw_copy_ms_512m;
} metal_hw_info_t;

/* Compact subtree-root Merkle tree:
 *   - GPU computes exact 32-byte roots for every contiguous block of `sub_leaves` leaves
 *     directly inside threadgroup SRAM and writes ONLY `n_sub = n_leaves / sub_leaves` roots!
 *   - Top tree (`top_nodes[1 .. 2*n_sub - 1]`) has ONLY `2 * n_sub * 32` bytes (e.g. 2 MiB at 2^28!).
 *   - Opening `q` queries recomputes ONLY the <= q active `sub_leaves`-leaf subtrees on the fly from `cw`
 *     in L1 cache, producing 100% BIT-FOR-BIT IDENTICAL sibling hashes to the CPU reference full tree!
 */
typedef struct {
    size_t   n_leaves;
    int      height;
    size_t   sub_leaves;    /* 1 (full tree) or 32/64/128 (compact subtree-root tree!) */
    int      sub_height;    /* log2(sub_leaves) */
    size_t   n_sub;         /* n_leaves / sub_leaves */
    int      top_height;    /* height - sub_height */
    uint8_t *top_nodes;     /* 2 * n_sub * 32 bytes (heap-indexed: [1] = root, [n_sub..2*n_sub-1] = subtree roots) */
} compact_merkle_t;

/* Zero-copy unified memory buffer wrapper (MTLResourceStorageModeShared) */
typedef struct metal_shared_buf metal_shared_buf_t;

int  metal_engine_init(const char *shader_path);
void metal_engine_destroy(void);
void metal_engine_probe_hw(metal_hw_info_t *info_out, int run_bw_bench);
size_t metal_engine_allocated_bytes(void);

/* Allocate / free zero-copy unified MTLBuffer (CPU + GPU share the exact same physical pages!) */
metal_shared_buf_t *metal_buf_alloc(size_t bytes);
void               *metal_buf_ptr(metal_shared_buf_t *b);
size_t              metal_buf_size(metal_shared_buf_t *b);
void                metal_buf_free(metal_shared_buf_t *b);

/* Fused Round-0 AG-WHIR Encoders + Fused BLAKE3 Merkle (SINGLE Metal Command Buffer!)
 *   - Writes complete Round-0 codeword into `cw_buf` AND builds compact Merkle tree `mt_out`!
 *   - `wit_buf` and `cw_buf` are zero-copy MTLResourceStorageModeShared buffers!
 *   - `top_buf` is a pre-allocated (or temporary if NULL) shared buffer for subtree roots (`>= 2*n_sub*32 B`).
 */
void metal_ag16_c20_encode_and_merkle(metal_shared_buf_t *wit_buf,
                                      metal_shared_buf_t *cw_buf,
                                      metal_shared_buf_t *top_buf,
                                      int dx_k,
                                      compact_merkle_t *mt_out);

void metal_ag16_h256_encode_and_merkle(metal_shared_buf_t *wit_buf,
                                       metal_shared_buf_t *cw_buf,
                                       metal_shared_buf_t *top_buf,
                                       compact_merkle_t *mt_out);

void metal_ag16_t28_encode_and_merkle(metal_shared_buf_t *wit_buf,
                                      metal_shared_buf_t *cw_buf,
                                      metal_shared_buf_t *top_buf,
                                      compact_merkle_t *mt_out);

/* Fair GF(2^32) Binius-WHIR Fused Round-0 Encoder + Fused BLAKE3 Merkle (2^20, 2^24, 2^28) */
void metal_binius32_encode_and_merkle(metal_shared_buf_t *wit_buf,
                                      metal_shared_buf_t *cw_buf,
                                      metal_shared_buf_t *top_buf,
                                      int logM0, int logN0, int log_s0,
                                      compact_merkle_t *mt_out);

/* Async split API for CPU/GPU concurrent overlap (e.g. CPU runs G_0 while GPU runs R0 FFT+Merkle!):
 *   - `*_submit` encodes and commits the GPU command buffer and returns an opaque handle immediately!
 *   - `metal_cmd_wait_and_finish_merkle` waits for GPU completion and finishes the tiny top Merkle tree!
 */
typedef struct metal_async_job metal_async_job_t;

metal_async_job_t *metal_r0_submit(int kind, int logM0, int logN0, int log_s0,
                                   metal_shared_buf_t *wit_buf,
                                   metal_shared_buf_t *cw_buf,
                                   metal_shared_buf_t *top_buf,
                                   compact_merkle_t *mt_out);
void metal_r0_wait_and_finish(metal_async_job_t *job, compact_merkle_t *mt_out);

/* Generic GPU BLAKE3 Merkle for Round >= 1 (192B/384B leaves directly over shared cw_buf!) */
void metal_merkle_build_shared(metal_shared_buf_t *cw_buf,
                               metal_shared_buf_t *top_buf,
                               size_t n_leaves, size_t leaf_bytes,
                               compact_merkle_t *mt_out);

/* Deterministic Minimum-Nonce GPU PoW Grinder (100% bit-exact to 1T CPU reference!) */
uint64_t metal_pow_grind_det(const uint8_t state[32], int pow_bits);

/* GPU Rank-1 GF(2^192) Projection & Fold (Stage 3: 0.57 ms at N=2^28 -> 8x faster than 18T CPU!) */
void metal_r0_proj_run(metal_shared_buf_t *wit_buf, int eb,
                       metal_shared_buf_t *lut0_buf, metal_shared_buf_t *lut1_buf,
                       metal_shared_buf_t *P0_buf,   metal_shared_buf_t *P1_buf,
                       uint32_t s0, uint32_t s0_shift, uint32_t n_blo, uint32_t n_bhi);

void metal_r0_fold_submit_and_run(metal_shared_buf_t *wit_buf, int eb,
                                  metal_shared_buf_t *lut_buf,
                                  metal_shared_buf_t *cur_f_buf,
                                  uint32_t s0, uint32_t n_hi,
                                  void (*cpu_cb)(void *), void *cpu_ctx);

/* Compact Merkle opener (100% bit-exact to CPU reference merkle_open_dedup!) */
size_t compact_merkle_open_dedup(const compact_merkle_t *t,
                                 const uint8_t *leaf_data, size_t leaf_bytes,
                                 const uint32_t *query_indices, size_t n_queries,
                                 uint8_t *sibling_out, size_t max_siblings,
                                 int n_threads);
const uint8_t *compact_merkle_root(const compact_merkle_t *t);

#ifdef __cplusplus
}
#endif

#endif /* METAL_ENGINE_H */
