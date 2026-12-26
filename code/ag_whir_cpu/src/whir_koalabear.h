#ifndef WHIR_KOALABEAR_H
#define WHIR_KOALABEAR_H

#include <stddef.h>
#include <stdint.h>
#include "fields.h"
#include "fft.h"
#include "merkle.h"
#include "whir_binary.h" /* reuse whir_metrics_t and whir_proof_t */

typedef struct {
    const char *name;
    int         logN0;
    int         logM0;
    int         pow_bits;
    int         n_rounds;
    int         log_s[WHIR_MAX_ROUNDS];
    int         logN[WHIR_MAX_ROUNDS];
    int         logM[WHIR_MAX_ROUNDS];
    int         q[WHIR_MAX_ROUNDS];
    int         logM_fin;
} whir_kb_cfg_t;

typedef struct {
    kb6_t z_init[32];
    kb6_t y_init;
} whir_kb_stmt_t;

whir_kb_cfg_t whir_cfg_kb_20_r16(int pow_bits);
whir_kb_cfg_t whir_cfg_kb_20_r8(int pow_bits);
whir_kb_cfg_t whir_cfg_kb_24_r8(int pow_bits);

void whir_kb_make_stmt(const whir_kb_cfg_t *cfg, const uint32_t *witness_base,
                       uint64_t seed, int n_threads, whir_kb_stmt_t *stmt_out);

void whir_kb_prove(const whir_kb_cfg_t *cfg,
                   const uint32_t *witness_base,
                   const whir_kb_stmt_t *stmt,
                   int n_threads,
                   whir_proof_t *proof_out,
                   whir_metrics_t *metrics_out);

int whir_kb_verify(const whir_kb_cfg_t *cfg,
                   const whir_kb_stmt_t *stmt,
                   const uint8_t *proof_bytes, size_t proof_len,
                   double *verify_ms_out);

void whir_kb_run_tamper_suite(const whir_kb_cfg_t *cfg,
                              const whir_kb_stmt_t *stmt,
                              const whir_proof_t *proof,
                              whir_metrics_t *metrics_inout);

#endif /* WHIR_KOALABEAR_H */
