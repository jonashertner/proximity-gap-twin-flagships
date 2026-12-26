#ifndef STAGE1A_MICRO_H
#define STAGE1A_MICRO_H

#ifdef __cplusplus
extern "C" {
#endif

/* Runs Stage 1A Metal GPU finite-field multiplication and standalone 512 MiB BLAKE3 benchmarks. */
void run_stage1a_metal_microbenchmarks(void);

#ifdef __cplusplus
}
#endif

#endif /* STAGE1A_MICRO_H */
