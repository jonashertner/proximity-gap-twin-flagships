#include "threadpool.h"
#include <pthread.h>
#include <stdatomic.h>
#include <stdlib.h>

#define TP_MAX_THREADS 64

typedef struct {
    int            n_workers; /* total threads including main = n_workers + 1 */
    pthread_t      threads[TP_MAX_THREADS];
    pthread_mutex_t mu;
    pthread_cond_t  cv;
    atomic_uint     gen;
    atomic_int      active_threads;
    atomic_int      done_count;
    atomic_int      shutdown;
    tp_fn_t         fn;
    void           *ctx;
} tp_state_t;

static tp_state_t g_tp;
static int g_tp_inited = 0;

static void *tp_worker_main(void *arg) {
    int tid = (int)(size_t)arg;
    unsigned int last_gen = 0;
    for (;;) {
        unsigned int cur_gen;
        /* Brief spin for ultra-low wakeup latency during bursty sumcheck/FFT phases */
        int spun = 0;
        for (;;) {
            cur_gen = atomic_load_explicit(&g_tp.gen, memory_order_acquire);
            if (cur_gen != last_gen) break;
            if (atomic_load_explicit(&g_tp.shutdown, memory_order_relaxed)) return NULL;
            if (++spun >= 4000) {
                pthread_mutex_lock(&g_tp.mu);
                while ((cur_gen = atomic_load_explicit(&g_tp.gen, memory_order_acquire)) == last_gen &&
                       !atomic_load_explicit(&g_tp.shutdown, memory_order_relaxed)) {
                    pthread_cond_wait(&g_tp.cv, &g_tp.mu);
                }
                pthread_mutex_unlock(&g_tp.mu);
                if (atomic_load_explicit(&g_tp.shutdown, memory_order_relaxed)) return NULL;
                break;
            }
#if defined(__aarch64__)
            __asm__ volatile("yield" ::: "memory");
#endif
        }
        last_gen = cur_gen;
        int nt = atomic_load_explicit(&g_tp.active_threads, memory_order_relaxed);
        if (tid < nt) {
            g_tp.fn(tid, nt, g_tp.ctx);
            atomic_fetch_add_explicit(&g_tp.done_count, 1, memory_order_release);
        }
    }
    return NULL;
}

void tp_init(int n_threads) {
    if (n_threads < 1) n_threads = 1;
    if (n_threads > TP_MAX_THREADS) n_threads = TP_MAX_THREADS;
    if (g_tp_inited) {
        if (g_tp.n_workers + 1 >= n_threads) return;
        tp_destroy();
    }
    pthread_mutex_init(&g_tp.mu, NULL);
    pthread_cond_init(&g_tp.cv, NULL);
    atomic_init(&g_tp.gen, 0u);
    atomic_init(&g_tp.active_threads, 1);
    atomic_init(&g_tp.done_count, 0);
    atomic_init(&g_tp.shutdown, 0);
    g_tp.fn = NULL;
    g_tp.ctx = NULL;
    g_tp.n_workers = n_threads - 1;
    for (int i = 1; i < n_threads; i++) {
        pthread_create(&g_tp.threads[i], NULL, tp_worker_main, (void *)(size_t)i);
    }
    g_tp_inited = 1;
}

void tp_run(tp_fn_t fn, void *ctx, int n_threads) {
    if (n_threads <= 1) {
        fn(0, 1, ctx);
        return;
    }
    if (!g_tp_inited || g_tp.n_workers + 1 < n_threads) {
        tp_init(n_threads);
    }
    if (n_threads > g_tp.n_workers + 1) n_threads = g_tp.n_workers + 1;

    g_tp.fn = fn;
    g_tp.ctx = ctx;
    atomic_store_explicit(&g_tp.active_threads, n_threads, memory_order_relaxed);
    atomic_store_explicit(&g_tp.done_count, 0, memory_order_relaxed);

    pthread_mutex_lock(&g_tp.mu);
    atomic_fetch_add_explicit(&g_tp.gen, 1u, memory_order_release);
    pthread_cond_broadcast(&g_tp.cv);
    pthread_mutex_unlock(&g_tp.mu);

    /* Main thread executes tid = 0 */
    fn(0, n_threads, ctx);

    int target = n_threads - 1;
    while (atomic_load_explicit(&g_tp.done_count, memory_order_acquire) < target) {
#if defined(__aarch64__)
        __asm__ volatile("yield" ::: "memory");
#endif
    }
}

void tp_destroy(void) {
    if (!g_tp_inited) return;
    pthread_mutex_lock(&g_tp.mu);
    atomic_store_explicit(&g_tp.shutdown, 1, memory_order_release);
    pthread_cond_broadcast(&g_tp.cv);
    pthread_mutex_unlock(&g_tp.mu);
    for (int i = 1; i <= g_tp.n_workers; i++) {
        pthread_join(g_tp.threads[i], NULL);
    }
    pthread_cond_destroy(&g_tp.cv);
    pthread_mutex_destroy(&g_tp.mu);
    g_tp_inited = 0;
}
