#ifndef WHIR_GPU_H
#define WHIR_GPU_H

#include <stddef.h>
#include <stdint.h>
#include "whir_binary.h"
#include "metal_engine.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
    whir_bin_cfg_t      cfg;
    metal_shared_buf_t *cw_buf[2];    /* [0]: Round 0 codeword, [1]: max Round >= 1 codeword */
    metal_shared_buf_t *top_buf[2];   /* [0]: Round 0 compact Merkle top, [1]: Round >= 1 compact Merkle top */
    metal_shared_buf_t *f_shared;     /* shared GPU/CPU buffer for f_buf[0] (size M_1!) */
    metal_shared_buf_t *lut_buf[2];   /* shared LUT buffers for GPU Rank-1 projection & fold (<= 1.5 MiB each) */
    metal_shared_buf_t *proj_out[2];  /* shared partial output buffers for GPU Rank-1 projection (<= 3 MiB each) */
    gf192_t            *f_buf[2];     /* [0] aliases f_shared->ptr, [1] CPU buffer */
    gf192_t            *W_buf[2];     /* ping-pong weight buffers (size M_1!) */
    gf192_t            *v_hi_buf[3];  /* Round-0 rank-1 hi tensors (size M_1!) */
    size_t              M1;
} whir_gpu_workspace_t;

typedef struct {
    double r0_gpu_submit_wait_ms;   /* GPU R0 fused FFT + BLAKE3 Merkle wall-clock (after overlap) */
    double r0_sc_fold_ms;           /* Round-0 factored sumcheck + OOD + fold */
    double r0_overlap_saved_ms;     /* CPU G_0 time hidden inside GPU R0 execution */
    double later_fft_ms;
    double later_merkle_ms;
    double later_sc_fold_ms;
    double pow_ms;
    double open_ser_ms;
    double alloc_ms;                /* Cold buffer allocation time (0.0 in steady-state workspace mode) */
    double total_prove_ms;          /* Full end-to-end clock_gettime(CLOCK_MONOTONIC) wall-clock */
    double verify_ms;

    size_t proof_bytes_actual;
    size_t proof_bytes_payload_only;
    size_t proof_bytes_table12_wc;
    size_t actual_merkle_hashes;
    size_t wc_merkle_hashes;

    int    verify_ok;
    int    tamper_all_ok;
    uint8_t proof_sha256[32];
} whir_gpu_metrics_t;

whir_gpu_workspace_t *whir_gpu_workspace_create(const whir_bin_cfg_t *cfg);
void                  whir_gpu_workspace_destroy(whir_gpu_workspace_t *ws);

/* End-to-end Metal GPU + Zero-Copy ARM64 Hybrid Prover!
 *   - `wit_buf`: input witness in unified MTLResourceStorageModeShared memory.
 *   - `ws`: if non-NULL, uses pre-allocated steady-state unified workspace (alloc_ms = 0).
 *           if NULL, performs cold allocation & free inside the timed region!
 *   - `enable_overlap`: if 1, overlaps CPU G_0 projection with GPU R0 AG-FFT + BLAKE3 Merkle!
 *   - `use_gpu_pow`: if 1, uses Metal GPU deterministic min-nonce PoW; if 0, uses 18T NEON deterministic min-nonce PoW.
 */
/* Extended variant allowing explicit Stage-3 ablation of GPU vs CPU Round-0 sumcheck/fold:
 *   `r0_sc_mode`: -1 = auto (GPU for logN0 >= 24, CPU for logN0 == 20), 0 = force 18T CPU, 1 = force Metal GPU. */
void whir_gpu_prove_ex(const whir_bin_cfg_t *cfg,
                       metal_shared_buf_t *wit_buf,
                       const whir_bin_stmt_t *stmt,
                       whir_gpu_workspace_t *ws,
                       int n_threads,
                       int enable_overlap,
                       int use_gpu_pow,
                       int r0_sc_mode,
                       whir_proof_t *proof_out,
                       whir_gpu_metrics_t *m_out);

void whir_gpu_prove(const whir_bin_cfg_t *cfg,
                    metal_shared_buf_t *wit_buf,
                    const whir_bin_stmt_t *stmt,
                    whir_gpu_workspace_t *ws,
                    int n_threads,
                    int enable_overlap,
                    int use_gpu_pow,
                    whir_proof_t *proof_out,
                    whir_gpu_metrics_t *m_out);

/* Helper: SHA-256 digest of a byte buffer */
void compute_sha256(const uint8_t *data, size_t len, uint8_t out[32]);

#ifdef __cplusplus
}
#endif

#endif /* WHIR_GPU_H */
