#ifndef THREADPOOL_H
#define THREADPOOL_H

#include <stddef.h>

typedef void (*tp_fn_t)(int tid, int n_threads, void *ctx);

/* Global persistent worker pool (eliminates per-stage pthread_create/join overhead). */
void tp_init(int n_threads);
void tp_run(tp_fn_t fn, void *ctx, int n_threads);
void tp_destroy(void);

#endif /* THREADPOOL_H */
