#include "merkle.h"
#include <pthread.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
    const uint8_t *leaf_data;
    uint8_t       *nodes;
    size_t         n_leaves;
    size_t         leaf_bytes;
    size_t         start_leaf;
    size_t         end_leaf;
} merkle_leaf_job_t;

static void hash_leaf_range(const uint8_t *leaf_data, uint8_t *dst_nodes,
                            size_t leaf_bytes, size_t count) {
    size_t i = 0;
    for (; i + 4 <= count; i += 4) {
        b3_hash_leaves_4x(leaf_data + i * leaf_bytes, leaf_bytes, dst_nodes + i * 32);
    }
    for (; i < count; i++) {
        b3_hash_leaf(leaf_data + i * leaf_bytes, leaf_bytes, dst_nodes + i * 32);
    }
}

static void hash_parent_range(const uint8_t *child_nodes, uint8_t *parent_nodes, size_t parent_count) {
    size_t i = 0;
    for (; i + 4 <= parent_count; i += 4) {
        b3_hash_parents_4x(child_nodes + i * 64, parent_nodes + i * 32);
    }
    for (; i < parent_count; i++) {
        b3_hash_parent(child_nodes + i * 64, child_nodes + i * 64 + 32, parent_nodes + i * 32);
    }
}

typedef struct {
    const uint8_t *leaf_data;
    uint8_t       *nodes;
    size_t         n_leaves;
    size_t         leaf_bytes;
    size_t         sub_leaves;
    int            n_sub;
    int            tid;
    int            n_threads;
} merkle_pool_arg_t;

static void *merkle_pool_worker(void *arg) {
    merkle_pool_arg_t *a = (merkle_pool_arg_t *)arg;
    for (int s = a->tid; s < a->n_sub; s += a->n_threads) {
        size_t base_leaf = (size_t)s * a->sub_leaves;
        hash_leaf_range(a->leaf_data + base_leaf * a->leaf_bytes,
                        a->nodes + (a->n_leaves + base_leaf) * 32,
                        a->leaf_bytes, a->sub_leaves);
        size_t level_base = a->n_leaves;
        size_t off = base_leaf;
        size_t cnt = a->sub_leaves;
        while (cnt > 1) {
            size_t p_level = level_base >> 1;
            size_t p_off = off >> 1;
            size_t p_cnt = cnt >> 1;
            hash_parent_range(a->nodes + (level_base + off) * 32,
                              a->nodes + (p_level + p_off) * 32, p_cnt);
            level_base = p_level;
            off = p_off;
            cnt = p_cnt;
        }
    }
    return NULL;
}

void merkle_build(merkle_tree_t *t, const uint8_t *leaf_data,
                  size_t n_leaves, size_t leaf_bytes, int n_threads) {
    t->n_leaves = n_leaves;
    int h = 0;
    while ((1ULL << h) < n_leaves) h++;
    t->height = h;
    size_t alloc_sz = 2 * n_leaves * 32;
    if (alloc_sz < 64) alloc_sz = 64;
    t->nodes = (uint8_t *)aligned_alloc(64, alloc_sz);

    if (n_threads <= 1 || n_leaves < 256) {
        hash_leaf_range(leaf_data, t->nodes + n_leaves * 32, leaf_bytes, n_leaves);
        for (size_t lvl = n_leaves >> 1; lvl >= 1; lvl >>= 1) {
            hash_parent_range(t->nodes + (lvl << 1) * 32, t->nodes + lvl * 32, lvl);
        }
        return;
    }

    int n_sub = 1;
    while (n_sub < n_threads * 4 && (size_t)(n_sub * 64) <= n_leaves) n_sub <<= 1;
    size_t sub_leaves = n_leaves / (size_t)n_sub;
    int actual_threads = n_threads < n_sub ? n_threads : n_sub;

    pthread_t *ths = (pthread_t *)malloc((size_t)actual_threads * sizeof(pthread_t));
    merkle_pool_arg_t *args = (merkle_pool_arg_t *)malloc((size_t)actual_threads * sizeof(merkle_pool_arg_t));
    for (int i = 0; i < actual_threads; i++) {
        args[i].leaf_data = leaf_data;
        args[i].nodes = t->nodes;
        args[i].n_leaves = n_leaves;
        args[i].leaf_bytes = leaf_bytes;
        args[i].sub_leaves = sub_leaves;
        args[i].n_sub = n_sub;
        args[i].tid = i;
        args[i].n_threads = actual_threads;
    }
    for (int i = 1; i < actual_threads; i++) {
        pthread_create(&ths[i], NULL, merkle_pool_worker, &args[i]);
    }
    merkle_pool_worker(&args[0]);
    for (int i = 1; i < actual_threads; i++) {
        pthread_join(ths[i], NULL);
    }
    free(ths);
    free(args);

    /* Finish top levels above the n_sub subtree roots (at level index = n_sub) */
    for (size_t lvl = (size_t)n_sub >> 1; lvl >= 1; lvl >>= 1) {
        hash_parent_range(t->nodes + (lvl << 1) * 32, t->nodes + lvl * 32, lvl);
    }
}

void merkle_free(merkle_tree_t *t) {
    free(t->nodes);
    t->nodes = NULL;
    t->n_leaves = 0;
    t->height = 0;
}

const uint8_t *merkle_root(const merkle_tree_t *t) {
    return t->nodes + 32; /* index 1 */
}

size_t merkle_dedup_worst_case(int height, size_t n_queries) {
    if (n_queries == 0 || height <= 0 || n_queries >= (1ULL << height)) return 0;
    int d0 = 0;
    size_t qm1 = n_queries - 1;
    while (qm1 > 0) { d0++; qm1 >>= 1; }
    if (d0 >= height) return (1ULL << height) - n_queries;
    return n_queries * (size_t)(height - d0) + ((1ULL << d0) - n_queries);
}

static int cmp_u32(const void *a, const void *b) {
    uint32_t x = *(const uint32_t *)a, y = *(const uint32_t *)b;
    return (x > y) - (x < y);
}

size_t merkle_open_dedup(const merkle_tree_t *t,
                         const uint32_t *query_indices, size_t n_queries,
                         uint8_t *sibling_out, size_t max_siblings) {
    if (n_queries == 0 || t->height == 0) return 0;
    uint32_t *cur = (uint32_t *)malloc(n_queries * sizeof(uint32_t));
    uint32_t *nxt = (uint32_t *)malloc(n_queries * sizeof(uint32_t));
    memcpy(cur, query_indices, n_queries * sizeof(uint32_t));
    qsort(cur, n_queries, sizeof(uint32_t), cmp_u32);
    /* Deduplicate */
    size_t m = 0;
    for (size_t i = 0; i < n_queries; i++) {
        if (i == 0 || cur[i] != cur[i - 1]) cur[m++] = cur[i];
    }

    size_t emitted = 0;
    size_t level_base = t->n_leaves;
    for (int lvl = t->height; lvl >= 1; lvl--) {
        size_t nm = 0;
        size_t i = 0;
        while (i < m) {
            uint32_t u = cur[i];
            uint32_t sib = u ^ 1u;
            if (i + 1 < m && cur[i + 1] == sib) {
                /* Both siblings are known! Emit nothing. */
                nxt[nm++] = u >> 1;
                i += 2;
            } else {
                /* Sibling not known: emit sibling digest */
                if (emitted < max_siblings) {
                    memcpy(sibling_out + emitted * 32,
                           t->nodes + (level_base + sib) * 32, 32);
                }
                emitted++;
                nxt[nm++] = u >> 1;
                i += 1;
            }
        }
        uint32_t *tmp = cur; cur = nxt; nxt = tmp;
        m = nm;
        level_base >>= 1;
    }
    free(cur);
    free(nxt);
    return emitted;
}

typedef struct {
    uint32_t idx;
    uint32_t qpos;
} idx_pos_t;

static int cmp_idx_pos(const void *a, const void *b) {
    uint32_t x = ((const idx_pos_t *)a)->idx;
    uint32_t y = ((const idx_pos_t *)b)->idx;
    return (x > y) - (x < y);
}

int merkle_verify_dedup(const uint8_t expected_root[32],
                        size_t n_leaves, size_t leaf_bytes,
                        const uint32_t *query_indices, size_t n_queries,
                        const uint8_t *leaf_payloads,
                        const uint8_t *sibling_hashes, size_t n_siblings) {
    if (n_queries == 0) return 0;
    int height = 0;
    while ((1ULL << height) < n_leaves) height++;
    if ((1ULL << height) != n_leaves) return 0;

    idx_pos_t *order = (idx_pos_t *)malloc(n_queries * sizeof(idx_pos_t));
    for (size_t i = 0; i < n_queries; i++) {
        if (query_indices[i] >= n_leaves) { free(order); return 0; }
        order[i].idx = query_indices[i];
        order[i].qpos = (uint32_t)i;
    }
    qsort(order, n_queries, sizeof(idx_pos_t), cmp_idx_pos);

    uint32_t *cur_idx = (uint32_t *)malloc(n_queries * sizeof(uint32_t));
    uint32_t *nxt_idx = (uint32_t *)malloc(n_queries * sizeof(uint32_t));
    uint8_t  *cur_h   = (uint8_t *)malloc(n_queries * 32);
    uint8_t  *nxt_h   = (uint8_t *)malloc(n_queries * 32);

    size_t m = 0;
    for (size_t i = 0; i < n_queries; i++) {
        const uint8_t *pay = leaf_payloads + (size_t)order[i].qpos * leaf_bytes;
        if (i > 0 && order[i].idx == order[i - 1].idx) {
            /* Duplicate query must carry identical leaf bytes! */
            const uint8_t *prev_pay = leaf_payloads + (size_t)order[i - 1].qpos * leaf_bytes;
            if (memcmp(pay, prev_pay, leaf_bytes) != 0) {
                free(order); free(cur_idx); free(nxt_idx); free(cur_h); free(nxt_h);
                return 0;
            }
            continue;
        }
        cur_idx[m] = order[i].idx;
        b3_hash_leaf(pay, leaf_bytes, cur_h + m * 32);
        m++;
    }
    free(order);

    size_t consumed = 0;
    for (int lvl = height; lvl >= 1; lvl--) {
        size_t nm = 0;
        size_t i = 0;
        while (i < m) {
            uint32_t u = cur_idx[i];
            uint32_t sib = u ^ 1u;
            if (i + 1 < m && cur_idx[i + 1] == sib) {
                /* u is even, sib = u+1 is odd (since sorted!) */
                b3_hash_parent(cur_h + i * 32, cur_h + (i + 1) * 32, nxt_h + nm * 32);
                nxt_idx[nm] = u >> 1;
                nm++;
                i += 2;
            } else {
                if (consumed >= n_siblings) {
                    free(cur_idx); free(nxt_idx); free(cur_h); free(nxt_h);
                    return 0;
                }
                const uint8_t *sh = sibling_hashes + consumed * 32;
                consumed++;
                if ((u & 1u) == 0) {
                    b3_hash_parent(cur_h + i * 32, sh, nxt_h + nm * 32);
                } else {
                    b3_hash_parent(sh, cur_h + i * 32, nxt_h + nm * 32);
                }
                nxt_idx[nm] = u >> 1;
                nm++;
                i += 1;
            }
        }
        uint32_t *ti = cur_idx; cur_idx = nxt_idx; nxt_idx = ti;
        uint8_t  *th = cur_h;   cur_h   = nxt_h;   nxt_h   = th;
        m = nm;
    }

    int ok = (m == 1 && consumed == n_siblings && memcmp(cur_h, expected_root, 32) == 0);
    free(cur_idx); free(nxt_idx); free(cur_h); free(nxt_h);
    return ok;
}
