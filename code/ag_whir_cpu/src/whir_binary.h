#ifndef WHIR_BINARY_H
#define WHIR_BINARY_H

#include <stddef.h>
#include <stdint.h>
#include "fields.h"
#include "fft.h"
#include "merkle.h"

#define WHIR_MAX_ROUNDS 8

typedef enum {
    BIN_PROTO_AG16          = 0,  /* Sub-Hermitian F_{2^16} AG-WHIR (C_20, H_256, T_28) */
    BIN_PROTO_INTERLEAVED16 = 1,  /* Interleaved F_{2^16} RS-WHIR */
    BIN_PROTO_BINIUS32      = 2   /* Fair Binary F_{2^32} Binius-WHIR */
} bin_proto_kind_t;

typedef struct {
    const char      *name;
    bin_proto_kind_t kind;
    int              logN0;          /* 20, 24, or 28 */
    int              logM0;          /* log2(M_0) = logN0 - log(1/R0) */
    int              pow_bits;       /* 16 (or 0 / 20) */
    int              n_rounds;
    int              log_s[WHIR_MAX_ROUNDS];  /* k_i = log2(s_i) */
    int              logN[WHIR_MAX_ROUNDS];   /* log2(N_i) */
    int              logM[WHIR_MAX_ROUNDS];   /* log2(M_i) */
    int              q[WHIR_MAX_ROUNDS];      /* query count per round */
    int              logM_fin;                /* log2(M_fin) */
    /* AG-specific / Interleaved-specific dimensions */
    int              ag_y1_bits;     /* C_20: 4, H_256: 8, T_28: 8 */
    int              ag_y2_bits;     /* C_20/H_256: 0, T_28: 4 */
    int              interl_row_bits;/* Interleaved RS: 4 (2^20) or 8 (2^24) */
} whir_bin_cfg_t;

typedef struct {
    gf192_t  z_init[32];    /* public evaluation point coordinates (length logM0) */
    gf192_t  y_init;        /* claimed evaluation <f_0, v(z_init)> */
} whir_bin_stmt_t;

typedef struct {
    double r0_fft_ms;
    double r0_merkle_ms;
    double r0_sc_fold_ms;
    double later_fft_ms;
    double later_merkle_ms;
    double later_sc_fold_ms;
    double pow_ms;
    double open_ser_ms;
    double total_prove_ms;
    double verify_ms;

    size_t proof_bytes_actual;        /* exact wire bytes (including PoW nonces) */
    size_t proof_bytes_payload_only;  /* excluding 8*R PoW nonce bytes (matches Table 12 convention) */
    size_t proof_bytes_table12_wc;    /* deterministic worst-case Table 12 byte formula */
    size_t leaf_bytes_total;
    size_t merkle_bytes_actual;
    size_t merkle_bytes_wc;
    size_t sc_ood_root_bytes;
    size_t fin_poly_bytes;
    size_t pow_nonce_bytes;
    size_t actual_merkle_hashes;
    size_t wc_merkle_hashes;

    int    verify_ok;
    int    tamper_leaf_rejected;
    int    tamper_sib_rejected;
    int    tamper_sc_rejected;
    int    tamper_ood_rejected;
    int    tamper_fin_rejected;
    int    tamper_pow_rejected;
} whir_metrics_t;

typedef struct {
    uint8_t *data;
    size_t   len;
    size_t   cap;
    /* Recorded byte offsets of key fields for deterministic 1-bit tamper testing */
    size_t   off_ood0;
    size_t   off_sc0;
    size_t   off_fin0;
    size_t   off_pow0;
    size_t   off_leaf0;
    size_t   off_sib0;
} whir_proof_t;

/* Preset builders matching Twin Flagship I Tables 11 & 12 bit-for-bit */
whir_bin_cfg_t whir_cfg_ag16_20_r16(int pow_bits);
whir_bin_cfg_t whir_cfg_ag16_20_r8(int pow_bits);
whir_bin_cfg_t whir_cfg_ag16_24_r8(int pow_bits);
whir_bin_cfg_t whir_cfg_ag16_28_r8(int pow_bits);

whir_bin_cfg_t whir_cfg_interl16_20_r16(int pow_bits);
whir_bin_cfg_t whir_cfg_interl16_20_r8(int pow_bits);
whir_bin_cfg_t whir_cfg_interl16_24_r8(int pow_bits);

whir_bin_cfg_t whir_cfg_binius32_20_r16(int pow_bits);
whir_bin_cfg_t whir_cfg_binius32_20_r8(int pow_bits);
whir_bin_cfg_t whir_cfg_binius32_24_r8(int pow_bits);
whir_bin_cfg_t whir_cfg_binius32_28_r8(int pow_bits);

/* End-to-end Prove -> Serialize -> Verify -> Tamper-Test */
void whir_bin_prove(const whir_bin_cfg_t *cfg,
                    const void *witness_base, /* uint16_t* or uint32_t* of length 2^logM0 */
                    const whir_bin_stmt_t *stmt,
                    int n_threads,
                    whir_proof_t *proof_out,
                    whir_metrics_t *metrics_out);

int whir_bin_verify(const whir_bin_cfg_t *cfg,
                    const whir_bin_stmt_t *stmt,
                    const uint8_t *proof_bytes, size_t proof_len,
                    double *verify_ms_out);

void whir_bin_run_tamper_suite(const whir_bin_cfg_t *cfg,
                               const whir_bin_stmt_t *stmt,
                               const whir_proof_t *proof,
                               whir_metrics_t *metrics_inout);

void whir_proof_free(whir_proof_t *p);

/* Helper: compute public statement y_init = <witness, v(z_init)> deterministically */
void whir_bin_make_stmt(const whir_bin_cfg_t *cfg, const void *witness_base,
                        uint64_t seed, int n_threads, whir_bin_stmt_t *stmt_out);

#endif /* WHIR_BINARY_H */
