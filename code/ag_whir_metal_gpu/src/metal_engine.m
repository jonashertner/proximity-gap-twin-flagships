#import <Foundation/Foundation.h>
#import <Metal/Metal.h>
#include "metal_engine.h"
#include "ag_constants.h"
#include "blake3.h"
#include "fields.h"
#include "fft.h"
#include "threadpool.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static double now_ms(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec * 1000.0 + (double)ts.tv_nsec * 1e-6;
}

struct metal_shared_buf {
    id<MTLBuffer> buf;
    void         *ptr;
    size_t        len;
};

struct metal_async_job {
    id<MTLCommandBuffer> cb;
    metal_shared_buf_t  *owned_top; /* non-NULL only if allocated transiently */
};

/* Global Metal state */
static id<MTLDevice>               g_dev = nil;
static id<MTLCommandQueue>         g_q   = nil;
static id<MTLLibrary>              g_lib = nil;

static id<MTLComputePipelineState> g_p_bw_copy  = nil;
static id<MTLComputePipelineState> g_p_bw_read  = nil;
static id<MTLComputePipelineState> g_p_bw_write = nil;

static id<MTLComputePipelineState> g_p_c20_p1   = nil;
static id<MTLComputePipelineState> g_p_c20_p2   = nil;
static id<MTLComputePipelineState> g_p_h256_p1  = nil;
static id<MTLComputePipelineState> g_p_h256_p2  = nil;
static id<MTLComputePipelineState> g_p_t28_p1   = nil;
static id<MTLComputePipelineState> g_p_t28_p2   = nil;
static id<MTLComputePipelineState> g_p_t28_p3   = nil;

static id<MTLComputePipelineState> g_p_b32_p1_reuse  = nil;
static id<MTLComputePipelineState> g_p_b32_p1_1coset = nil;
static id<MTLComputePipelineState> g_p_b32_p2_mid    = nil;
static id<MTLComputePipelineState> g_p_b32_pfinal    = nil;

static id<MTLComputePipelineState> g_p_b3_sub64   = nil;
static id<MTLComputePipelineState> g_p_pow_det    = nil;
static id<MTLComputePipelineState> g_p_proj16_1   = nil;
static id<MTLComputePipelineState> g_p_proj16_2   = nil;
static id<MTLComputePipelineState> g_p_proj32_1   = nil;
static id<MTLComputePipelineState> g_p_proj32_2   = nil;
static id<MTLComputePipelineState> g_p_fold16     = nil;
static id<MTLComputePipelineState> g_p_fold32     = nil;

/* Constant tables in unified memory (initialized once at engine startup!) */
static id<MTLBuffer> g_buf_beta_x   = nil; /* 16*16 uint16_t */
static id<MTLBuffer> g_buf_beta_y8  = nil; /* 16*16 uint16_t */
static id<MTLBuffer> g_buf_beta_y4  = nil; /* 16*16 uint16_t */
static id<MTLBuffer> g_buf_f8_basis = nil; /* 8 uint16_t */
static id<MTLBuffer> g_buf_beta32   = nil; /* 32*32 uint32_t */
static id<MTLBuffer> g_buf_h256_y0    = nil; /* 65536 uint16_t */
static id<MTLBuffer> g_buf_h256_hc8   = nil; /* 65536 * 8 uint16_t (1 MiB) */
static id<MTLBuffer> g_buf_c20_hc4    = nil; /* 65536 * 4 uint16_t (512 KiB) */
static id<MTLBuffer> g_buf_pow_out    = nil; /* 4 bytes atomic_uint */

static int g_metal_inited = 0;

static id<MTLComputePipelineState> make_pso(NSString *name) {
    NSError *err = nil;
    id<MTLFunction> fn = [g_lib newFunctionWithName:name];
    if (!fn) {
        fprintf(stderr, "Metal function not found: %s\n", name.UTF8String);
        return nil;
    }
    id<MTLComputePipelineState> pso = [g_dev newComputePipelineStateWithFunction:fn error:&err];
    if (!pso) {
        fprintf(stderr, "Metal PSO error (%s): %s\n", name.UTF8String, err.localizedDescription.UTF8String);
        return nil;
    }
    return pso;
}

int metal_engine_init(const char *shader_path) {
    if (g_metal_inited) return 1;
    fft_init();

    @autoreleasepool {
        g_dev = MTLCreateSystemDefaultDevice();
        if (!g_dev) {
            fprintf(stderr, "Error: No Metal GPU device found.\n");
            return 0;
        }
        g_q = [g_dev newCommandQueue];
        NSError *err = nil;
        NSString *path = [NSString stringWithUTF8String:shader_path];
        NSString *src = [NSString stringWithContentsOfFile:path encoding:NSUTF8StringEncoding error:&err];
        if (!src) {
            fprintf(stderr, "Error reading Metal shader %s: %s\n", shader_path, err.localizedDescription.UTF8String);
            return 0;
        }
        MTLCompileOptions *opts = [[MTLCompileOptions alloc] init];
        g_lib = [g_dev newLibraryWithSource:src options:opts error:&err];
        if (!g_lib) {
            fprintf(stderr, "Metal shader compile error:\n%s\n", err.localizedDescription.UTF8String);
            return 0;
        }

        g_p_bw_copy  = make_pso(@"bw_copy_uint4_4x");
        g_p_bw_read  = make_pso(@"bw_read_uint4_4x");
        g_p_bw_write = make_pso(@"bw_write_uint4_4x");

        g_p_c20_p1   = make_pso(@"ag16_c20_pass1");
        g_p_c20_p2   = make_pso(@"ag16_c20_pass2_fused");
        g_p_h256_p1  = make_pso(@"ag16_h256_pass1");
        g_p_h256_p2  = make_pso(@"ag16_h256_pass2_fused");
        g_p_t28_p1   = make_pso(@"ag16_t28_pass1");
        g_p_t28_p2   = make_pso(@"ag16_t28_pass2");
        g_p_t28_p3   = make_pso(@"ag16_t28_pass3_nob3");

        g_p_b32_p1_reuse  = make_pso(@"binius32_pass1_reuse");
        g_p_b32_p1_1coset = make_pso(@"binius32_pass1_1coset");
        g_p_b32_p2_mid    = make_pso(@"binius32_pass2_mid");
        g_p_b32_pfinal    = make_pso(@"binius32_pass_final_nob3");

        g_p_b3_sub64 = make_pso(@"blake3_merkle_leaves_sub64");
        g_p_pow_det  = make_pso(@"blake3_pow_grind_det");
        g_p_proj16_1 = make_pso(@"gpu_r0_proj16_1");
        g_p_proj16_2 = make_pso(@"gpu_r0_proj16_2");
        g_p_proj32_1 = make_pso(@"gpu_r0_proj32_1");
        g_p_proj32_2 = make_pso(@"gpu_r0_proj32_2");
        g_p_fold16   = make_pso(@"gpu_r0_fold16_byte");
        g_p_fold32   = make_pso(@"gpu_r0_fold32_nib");

        if (!g_p_c20_p1 || !g_p_c20_p2 || !g_p_h256_p1 || !g_p_h256_p2 ||
            !g_p_t28_p1 || !g_p_t28_p2 || !g_p_t28_p3 ||
            !g_p_b32_p1_reuse || !g_p_b32_p1_1coset || !g_p_b32_p2_mid || !g_p_b32_pfinal ||
            !g_p_b3_sub64 || !g_p_pow_det ||
            !g_p_proj16_1 || !g_p_proj16_2 || !g_p_proj32_1 || !g_p_proj32_2 || !g_p_fold16 || !g_p_fold32) {
            return 0;
        }

        /* Populate constant lookup tables in shared GPU buffers */
        g_buf_beta_x   = [g_dev newBufferWithLength:sizeof(FLAG16_X.beta) options:MTLResourceStorageModeShared];
        g_buf_beta_y8  = [g_dev newBufferWithLength:sizeof(FLAG16_Y8.beta) options:MTLResourceStorageModeShared];
        g_buf_beta_y4  = [g_dev newBufferWithLength:sizeof(FLAG16_Y4.beta) options:MTLResourceStorageModeShared];
        g_buf_f8_basis = [g_dev newBufferWithLength:sizeof(F8_BASIS16) options:MTLResourceStorageModeShared];
        g_buf_beta32   = [g_dev newBufferWithLength:sizeof(FLAG32_X.beta) options:MTLResourceStorageModeShared];
        g_buf_h256_y0    = [g_dev newBufferWithLength:65536 * sizeof(uint16_t) options:MTLResourceStorageModeShared];
        g_buf_h256_hc8   = [g_dev newBufferWithLength:65536 * 8 * sizeof(uint16_t) options:MTLResourceStorageModeShared];
        g_buf_c20_hc4    = [g_dev newBufferWithLength:65536 * 4 * sizeof(uint16_t) options:MTLResourceStorageModeShared];
        g_buf_pow_out    = [g_dev newBufferWithLength:64 options:MTLResourceStorageModeShared];

        memcpy(g_buf_beta_x.contents,   FLAG16_X.beta,  sizeof(FLAG16_X.beta));
        memcpy(g_buf_beta_y8.contents,  FLAG16_Y8.beta, sizeof(FLAG16_Y8.beta));
        memcpy(g_buf_beta_y4.contents,  FLAG16_Y4.beta, sizeof(FLAG16_Y4.beta));
        memcpy(g_buf_f8_basis.contents, F8_BASIS16,     sizeof(F8_BASIS16));
        memcpy(g_buf_beta32.contents,   FLAG32_X.beta,  sizeof(FLAG32_X.beta));
        memcpy(g_buf_h256_y0.contents,  H256_Y0,        65536 * sizeof(uint16_t));

        uint16_t *hc8 = (uint16_t *)g_buf_h256_hc8.contents;
        uint16_t *hc4 = (uint16_t *)g_buf_c20_hc4.contents;
        for (uint32_t x = 0; x < 65536u; x++) {
            lch16_tower_coords(&FLAG16_Y8, H256_Y0[x], 0, 8, hc8 + x * 8u);
            lch16_tower_coords(&FLAG16_Y4, C20_Y0[x],  0, 4, hc4 + x * 4u);
        }
    }
    g_metal_inited = 1;
    return 1;
}

void metal_engine_destroy(void) {
    if (!g_metal_inited) return;
    g_buf_beta_x = nil; g_buf_beta_y8 = nil; g_buf_beta_y4 = nil; g_buf_f8_basis = nil;
    g_buf_beta32 = nil; g_buf_h256_y0 = nil;
    g_buf_h256_hc8 = nil; g_buf_c20_hc4 = nil;
    g_buf_pow_out = nil;
    g_p_bw_copy = nil; g_p_bw_read = nil; g_p_bw_write = nil;
    g_p_c20_p1 = nil; g_p_c20_p2 = nil; g_p_h256_p1 = nil; g_p_h256_p2 = nil;
    g_p_t28_p1 = nil; g_p_t28_p2 = nil; g_p_t28_p3 = nil;
    g_p_b32_p1_reuse = nil; g_p_b32_p1_1coset = nil; g_p_b32_p2_mid = nil; g_p_b32_pfinal = nil;
    g_p_b3_sub64 = nil; g_p_pow_det = nil;
    g_p_proj16_1 = nil; g_p_proj16_2 = nil; g_p_proj32_1 = nil; g_p_proj32_2 = nil;
    g_p_fold16 = nil; g_p_fold32 = nil;
    g_lib = nil; g_q = nil; g_dev = nil;
    g_metal_inited = 0;
}

void metal_engine_probe_hw(metal_hw_info_t *info, int run_bw_bench) {
    memset(info, 0, sizeof(*info));
    if (!g_metal_inited) return;
    @autoreleasepool {
        strncpy(info->device_name, g_dev.name.UTF8String, sizeof(info->device_name) - 1);
        info->has_unified_memory = g_dev.hasUnifiedMemory ? 1 : 0;
        info->recommended_max_working_set = (uint64_t)g_dev.recommendedMaxWorkingSetSize;
        info->max_buffer_length = (uint64_t)g_dev.maxBufferLength;
        info->max_threads_per_tg = (uint32_t)g_dev.maxThreadsPerThreadgroup.width;
        info->max_tg_mem_bytes = (uint32_t)g_dev.maxThreadgroupMemoryLength;
        info->simd_width = (uint32_t)g_p_bw_copy.threadExecutionWidth;

        if (!run_bw_bench) return;

        const size_t N_BYTES = 512ULL * 1024ULL * 1024ULL;
        id<MTLBuffer> bufA = [g_dev newBufferWithLength:N_BYTES options:MTLResourceStorageModeShared];
        id<MTLBuffer> bufB = [g_dev newBufferWithLength:N_BYTES options:MTLResourceStorageModeShared];
        id<MTLBuffer> bufO = [g_dev newBufferWithLength:65536 options:MTLResourceStorageModeShared];
        memset(bufA.contents, 0x5A, N_BYTES);
        memset(bufB.contents, 0x00, N_BYTES);

        /* Warmup */
        for (int w = 0; w < 2; w++) {
            id<MTLCommandBuffer> cb = [g_q commandBuffer];
            id<MTLComputeCommandEncoder> enc = [cb computeCommandEncoder];
            [enc setComputePipelineState:g_p_bw_copy];
            [enc setBuffer:bufA offset:0 atIndex:0];
            [enc setBuffer:bufB offset:0 atIndex:1];
            [enc dispatchThreads:MTLSizeMake(N_BYTES / 64, 1, 1) threadsPerThreadgroup:MTLSizeMake(256, 1, 1)];
            [enc endEncoding];
            [cb commit];
            [cb waitUntilCompleted];
        }

        double best_copy = 1e9, best_read = 1e9, best_write = 1e9;
        for (int r = 0; r < 5; r++) {
            double t0 = now_ms();
            id<MTLCommandBuffer> cb = [g_q commandBuffer];
            id<MTLComputeCommandEncoder> enc = [cb computeCommandEncoder];
            [enc setComputePipelineState:g_p_bw_copy];
            [enc setBuffer:bufA offset:0 atIndex:0];
            [enc setBuffer:bufB offset:0 atIndex:1];
            [enc dispatchThreads:MTLSizeMake(N_BYTES / 64, 1, 1) threadsPerThreadgroup:MTLSizeMake(256, 1, 1)];
            [enc endEncoding];
            [cb commit];
            [cb waitUntilCompleted];
            double dt = now_ms() - t0;
            if (dt < best_copy) best_copy = dt;
        }
        for (int r = 0; r < 5; r++) {
            double t0 = now_ms();
            id<MTLCommandBuffer> cb = [g_q commandBuffer];
            id<MTLComputeCommandEncoder> enc = [cb computeCommandEncoder];
            [enc setComputePipelineState:g_p_bw_read];
            [enc setBuffer:bufA offset:0 atIndex:0];
            [enc setBuffer:bufO offset:0 atIndex:1];
            [enc dispatchThreads:MTLSizeMake(N_BYTES / 64, 1, 1) threadsPerThreadgroup:MTLSizeMake(256, 1, 1)];
            [enc endEncoding];
            [cb commit];
            [cb waitUntilCompleted];
            double dt = now_ms() - t0;
            if (dt < best_read) best_read = dt;
        }
        for (int r = 0; r < 5; r++) {
            double t0 = now_ms();
            id<MTLCommandBuffer> cb = [g_q commandBuffer];
            id<MTLComputeCommandEncoder> enc = [cb computeCommandEncoder];
            [enc setComputePipelineState:g_p_bw_write];
            [enc setBuffer:bufB offset:0 atIndex:0];
            [enc dispatchThreads:MTLSizeMake(N_BYTES / 64, 1, 1) threadsPerThreadgroup:MTLSizeMake(256, 1, 1)];
            [enc endEncoding];
            [cb commit];
            [cb waitUntilCompleted];
            double dt = now_ms() - t0;
            if (dt < best_write) best_write = dt;
        }
        info->bw_copy_ms_512m = best_copy;
        info->bw_copy_gbps  = (2.0 * (double)N_BYTES / 1e9) / (best_copy * 1e-3);
        info->bw_read_gbps  = ((double)N_BYTES / 1e9) / (best_read * 1e-3);
        info->bw_write_gbps = ((double)N_BYTES / 1e9) / (best_write * 1e-3);
    }
}

metal_shared_buf_t *metal_buf_alloc(size_t bytes) {
    if (bytes < 64) bytes = 64;
    metal_shared_buf_t *b = (metal_shared_buf_t *)calloc(1, sizeof(metal_shared_buf_t));
    @autoreleasepool {
        b->buf = [g_dev newBufferWithLength:bytes options:MTLResourceStorageModeShared];
        b->ptr = b->buf.contents;
        b->len = bytes;
    }
    return b;
}

void *metal_buf_ptr(metal_shared_buf_t *b)  { return b ? b->ptr : NULL; }
size_t metal_buf_size(metal_shared_buf_t *b) { return b ? b->len : 0; }

void metal_buf_free(metal_shared_buf_t *b) {
    if (!b) return;
    @autoreleasepool {
        b->buf = nil;
    }
    free(b);
}

size_t metal_engine_allocated_bytes(void) {
    if (!g_metal_inited || !g_dev) return 0;
    return (size_t)[g_dev currentAllocatedSize];
}

/* ============================================================================
 * Multi-Threaded 18T NEON Finish of Compact Top Merkle Tree!
 * ============================================================================ */
typedef struct {
    const uint8_t *ch;
    uint8_t       *pa;
    size_t         lvl;
} top_lvl_ctx_t;

static void top_lvl_worker(int tid, int nt, void *vctx) {
    top_lvl_ctx_t *c = (top_lvl_ctx_t *)vctx;
    size_t start = ((c->lvl * (size_t)tid) / (size_t)nt) & ~3ULL;
    size_t end   = (tid + 1 == nt) ? c->lvl : (((c->lvl * (size_t)(tid + 1)) / (size_t)nt) & ~3ULL);
    size_t i = start;
    for (; i + 4 <= end; i += 4) {
        b3_hash_parents_4x(c->ch + i * 64u, c->pa + i * 32u);
    }
    for (; i < end; i++) {
        b3_hash_parent(c->ch + i * 64u, c->ch + i * 64u + 32u, c->pa + i * 32u);
    }
}

static void finish_top_tree_cpu(compact_merkle_t *mt) {
    uint8_t *nodes = mt->top_nodes;
    for (size_t lvl = mt->n_sub >> 1; lvl >= 1; lvl >>= 1) {
        const uint8_t *ch = nodes + (lvl << 1) * 32u;
        uint8_t       *pa = nodes + lvl * 32u;
        if (lvl >= 1024) {
            top_lvl_ctx_t ctx = { ch, pa, lvl };
            tp_run(top_lvl_worker, &ctx, 18);
        } else {
            size_t i = 0;
            for (; i + 4 <= lvl; i += 4) b3_hash_parents_4x(ch + i * 64u, pa + i * 32u);
            for (; i < lvl; i++) b3_hash_parent(ch + i * 64u, ch + i * 64u + 32u, pa + i * 32u);
        }
    }
}

static void init_compact_mt(compact_merkle_t *mt, size_t n_leaves, size_t sub_leaves, uint8_t *top_nodes_ptr) {
    mt->n_leaves = n_leaves;
    int h = 0;
    while ((1ULL << h) < n_leaves) h++;
    mt->height = h;
    mt->sub_leaves = sub_leaves;
    int sh = 0;
    while ((1ULL << sh) < sub_leaves) sh++;
    mt->sub_height = sh;
    mt->n_sub = n_leaves >> sh;
    mt->top_height = h - sh;
    mt->top_nodes = top_nodes_ptr;
}

typedef struct {
    uint32_t dx_k;
    uint32_t n_cosets;
} ag16_c20_params_t;

typedef struct {
    uint32_t k_total;
    uint32_t d_total;
    uint32_t split_r;
    uint32_t k_stages;
    uint32_t col_shift;
    uint32_t n_col_tiles_shift;
    uint32_t leaf_u32;
} binius32_pass_params_t;

typedef struct {
    uint32_t leaf_blocks;
    uint32_t sub_leaves;
} merkle_sub_params_t;

typedef struct {
    uint32_t state[8];
    uint64_t base_nonce;
    uint32_t mask;
    uint32_t batch_size;
} pow_params_t;

/* ============================================================================
 * Async Round-0 Command Buffer Submission (Enables CPU/GPU Overlap!)
 *   kind: 0 = AG16, 2 = BINIUS32
 * ============================================================================ */
metal_async_job_t *metal_r0_submit(int kind, int logM0, int logN0, int log_s0,
                                   metal_shared_buf_t *wit_buf,
                                   metal_shared_buf_t *cw_buf,
                                   metal_shared_buf_t *top_buf,
                                   compact_merkle_t *mt_out) {
    metal_async_job_t *job = (metal_async_job_t *)calloc(1, sizeof(metal_async_job_t));
    size_t n_leaves = 1ULL << (logN0 - log_s0);

    size_t sub_leaves = 64;
    if (kind == 0) {
        if (logN0 == 20)      sub_leaves = 32;  /* C_20: 256 TGs x 32 leaves */
        else if (logN0 == 24) sub_leaves = 64;  /* H_256: 4096 TGs x 64 leaves */
        else                  sub_leaves = 64;  /* T_28: chained sub64 -> 32768 TGs x 64 leaves */
    } else {
        /* Binius-32: chained sub64 -> n_leaves / 64 TGs */
        sub_leaves = 64;
    }

    size_t n_sub = n_leaves / sub_leaves;
    size_t need_top = 2u * n_sub * 32u;
    metal_shared_buf_t *tbuf = top_buf;
    if (!tbuf) {
        tbuf = metal_buf_alloc(need_top);
        job->owned_top = tbuf;
    }
    init_compact_mt(mt_out, n_leaves, sub_leaves, (uint8_t *)tbuf->ptr);
    NSUInteger roots_off = (NSUInteger)(n_sub * 32u);

    @autoreleasepool {
        id<MTLCommandBuffer> cb = [g_q commandBuffer];
        id<MTLComputeCommandEncoder> enc = [cb computeCommandEncoder];

        if (kind == 0 && logN0 == 20) {
            /* C_20 */
            int dx_k = logM0 - 4;
            ag16_c20_params_t P = { (uint32_t)dx_k, (uint32_t)(1u << (16 - dx_k)) };
            [enc setComputePipelineState:g_p_c20_p1];
            [enc setBuffer:wit_buf->buf offset:0 atIndex:0];
            [enc setBuffer:cw_buf->buf  offset:0 atIndex:1];
            [enc setBuffer:g_buf_beta_x offset:0 atIndex:2];
            [enc setBytes:&P length:sizeof(P) atIndex:3];
            [enc dispatchThreadgroups:MTLSizeMake(P.n_cosets * 64u, 1, 1)
                threadsPerThreadgroup:MTLSizeMake(256, 1, 1)];

            [enc setComputePipelineState:g_p_c20_p2];
            [enc setBuffer:cw_buf->buf   offset:0 atIndex:0];
            [enc setBuffer:tbuf->buf     offset:roots_off atIndex:1];
            [enc setBuffer:g_buf_beta_x  offset:0 atIndex:2];
            [enc setBuffer:g_buf_beta_y4 offset:0 atIndex:3];
            [enc setBuffer:g_buf_c20_hc4 offset:0 atIndex:4];
            [enc dispatchThreadgroups:MTLSizeMake(256, 1, 1)
                threadsPerThreadgroup:MTLSizeMake(256, 1, 1)];
        } else if (kind == 0 && logN0 == 24) {
            /* H_256: Pass 1 (9 stages, 12 KiB SRAM) + Pass 2 (4 x + 8 y + FUSED BLAKE3 sub64, 0 extra DRAM read!) */
            [enc setComputePipelineState:g_p_h256_p1];
            [enc setBuffer:wit_buf->buf offset:0 atIndex:0];
            [enc setBuffer:cw_buf->buf  offset:0 atIndex:1];
            [enc setBuffer:g_buf_beta_x offset:0 atIndex:2];
            [enc dispatchThreadgroups:MTLSizeMake(4096, 1, 1)
                threadsPerThreadgroup:MTLSizeMake(256, 1, 1)];

            [enc setComputePipelineState:g_p_h256_p2];
            [enc setBuffer:cw_buf->buf    offset:0 atIndex:0];
            [enc setBuffer:tbuf->buf      offset:roots_off atIndex:1];
            [enc setBuffer:g_buf_beta_x   offset:0 atIndex:2];
            [enc setBuffer:g_buf_beta_y8  offset:0 atIndex:3];
            [enc setBuffer:g_buf_h256_hc8 offset:0 atIndex:4];
            [enc dispatchThreadgroups:MTLSizeMake(4096, 1, 1)
                threadsPerThreadgroup:MTLSizeMake(256, 1, 1)];
        } else if (kind == 0 && logN0 == 28) {
            /* T_28: 3-Pass 12 KiB SRAM Speed-of-Light */
            [enc setComputePipelineState:g_p_t28_p1];
            [enc setBuffer:wit_buf->buf offset:0 atIndex:0];
            [enc setBuffer:cw_buf->buf  offset:0 atIndex:1];
            [enc setBuffer:g_buf_beta_x offset:0 atIndex:2];
            [enc dispatchThreadgroups:MTLSizeMake(16384, 1, 1)
                threadsPerThreadgroup:MTLSizeMake(256, 1, 1)];

            [enc setComputePipelineState:g_p_t28_p2];
            [enc setBuffer:cw_buf->buf  offset:0 atIndex:0];
            [enc setBuffer:g_buf_beta_x offset:0 atIndex:1];
            [enc dispatchThreadgroups:MTLSizeMake(65536, 1, 1)
                threadsPerThreadgroup:MTLSizeMake(256, 1, 1)];

            [enc setComputePipelineState:g_p_t28_p3];
            [enc setBuffer:cw_buf->buf    offset:0 atIndex:0];
            [enc setBuffer:g_buf_beta_y8  offset:0 atIndex:1];
            [enc setBuffer:g_buf_beta_y4  offset:0 atIndex:2];
            [enc setBuffer:g_buf_f8_basis offset:0 atIndex:3];
            [enc setBuffer:g_buf_h256_y0  offset:0 atIndex:4];
            [enc setBuffer:g_buf_h256_hc8 offset:0 atIndex:5];
            [enc setBuffer:g_buf_c20_hc4  offset:0 atIndex:6];
            [enc dispatchThreadgroups:MTLSizeMake(65536, 1, 1)
                threadsPerThreadgroup:MTLSizeMake(256, 1, 1)];

            /* Chained 64-leaf BLAKE3 Merkle subtree in SAME command buffer (197 GB/s, zero CPU stall!) */
            merkle_sub_params_t MP = { 4u, 64u }; /* 256 B leaves = 4 blocks */
            [enc setComputePipelineState:g_p_b3_sub64];
            [enc setBuffer:cw_buf->buf offset:0 atIndex:0];
            [enc setBuffer:tbuf->buf   offset:roots_off atIndex:1];
            [enc setBytes:&MP length:sizeof(MP) atIndex:2];
            [enc dispatchThreadgroups:MTLSizeMake(n_sub, 1, 1)
                threadsPerThreadgroup:MTLSizeMake(64, 1, 1)];
        } else {
            /* Fair GF(2^32) Binius-WHIR (2^20, 2^24, 2^28) - 16 KiB SRAM + xtime32 nibble_tg! */
            uint32_t leaf_u32 = 1u << (uint32_t)log_s0;
            if (logN0 == 20) {
                /* 2-pass: Pass 1 (5 or 6 stages, cols=16 -> <= 1024 uint32) + Pass Final (11 stages + BLAKE3) */
                uint32_t k_top = (uint32_t)(logM0 - 11);
                uint32_t col_sh = 4u; /* cols = 16 */
                uint32_t n_ct_sh = 11u - col_sh; /* 7 -> 128 TGs */
                binius32_pass_params_t P1 = { (uint32_t)logM0, (uint32_t)logN0, 11u, k_top, col_sh, n_ct_sh, leaf_u32 };
                [enc setComputePipelineState:g_p_b32_p1_reuse];
                [enc setBuffer:wit_buf->buf offset:0 atIndex:0];
                [enc setBuffer:cw_buf->buf  offset:0 atIndex:1];
                [enc setBuffer:g_buf_beta32 offset:0 atIndex:2];
                [enc setBytes:&P1 length:sizeof(P1) atIndex:3];
                [enc dispatchThreadgroups:MTLSizeMake(1u << n_ct_sh, 1, 1)
                    threadsPerThreadgroup:MTLSizeMake(256, 1, 1)];

                [enc setComputePipelineState:g_p_b32_pfinal];
                [enc setBuffer:cw_buf->buf  offset:0 atIndex:0];
                [enc setBuffer:g_buf_beta32 offset:0 atIndex:1];
                [enc dispatchThreadgroups:MTLSizeMake(1u << (logN0 - 11), 1, 1)
                    threadsPerThreadgroup:MTLSizeMake(256, 1, 1)];

                merkle_sub_params_t MP = { (leaf_u32 * 4u) / 64u, 64u };
                [enc setComputePipelineState:g_p_b3_sub64];
                [enc setBuffer:cw_buf->buf offset:0 atIndex:0];
                [enc setBuffer:tbuf->buf   offset:roots_off atIndex:1];
                [enc setBytes:&MP length:sizeof(MP) atIndex:2];
                [enc dispatchThreadgroups:MTLSizeMake(n_sub, 1, 1)
                    threadsPerThreadgroup:MTLSizeMake(64, 1, 1)];
            } else if (logN0 == 24) {
                /* 3-pass 16 KiB SRAM (5 + 5 + 11 = 21 stages, 128B/256B coalesced + zero-mul xtime32!) */
                binius32_pass_params_t P1 = { 21u, 24u, 16u, 5u, 5u, 11u, leaf_u32 };
                [enc setComputePipelineState:g_p_b32_p1_reuse];
                [enc setBuffer:wit_buf->buf offset:0 atIndex:0];
                [enc setBuffer:cw_buf->buf  offset:0 atIndex:1];
                [enc setBuffer:g_buf_beta32 offset:0 atIndex:2];
                [enc setBytes:&P1 length:sizeof(P1) atIndex:3];
                [enc dispatchThreadgroups:MTLSizeMake(1u << 11, 1, 1)
                    threadsPerThreadgroup:MTLSizeMake(256, 1, 1)];

                binius32_pass_params_t P2 = { 21u, 24u, 11u, 5u, 6u, 5u, leaf_u32 };
                [enc setComputePipelineState:g_p_b32_p2_mid];
                [enc setBuffer:cw_buf->buf  offset:0 atIndex:0];
                [enc setBuffer:g_buf_beta32 offset:0 atIndex:1];
                [enc setBytes:&P2 length:sizeof(P2) atIndex:2];
                [enc dispatchThreadgroups:MTLSizeMake(1u << 13, 1, 1)
                    threadsPerThreadgroup:MTLSizeMake(256, 1, 1)];

                [enc setComputePipelineState:g_p_b32_pfinal];
                [enc setBuffer:cw_buf->buf  offset:0 atIndex:0];
                [enc setBuffer:g_buf_beta32 offset:0 atIndex:1];
                [enc dispatchThreadgroups:MTLSizeMake(1u << 13, 1, 1)
                    threadsPerThreadgroup:MTLSizeMake(256, 1, 1)];

                merkle_sub_params_t MP = { (leaf_u32 * 4u) / 64u, 64u };
                [enc setComputePipelineState:g_p_b3_sub64];
                [enc setBuffer:cw_buf->buf offset:0 atIndex:0];
                [enc setBuffer:tbuf->buf   offset:roots_off atIndex:1];
                [enc setBytes:&MP length:sizeof(MP) atIndex:2];
                [enc dispatchThreadgroups:MTLSizeMake(n_sub, 1, 1)
                    threadsPerThreadgroup:MTLSizeMake(64, 1, 1)];
            } else {
                /* bin28_r8: 3-Pass 16 KiB SRAM (7 + 7 + 11 = 25 stages) + Chained BLAKE3 sub64 */
                binius32_pass_params_t P1 = { 25u, 28u, 18u, 7u, 4u, 14u, leaf_u32 };
                [enc setComputePipelineState:g_p_b32_p1_1coset];
                [enc setBuffer:wit_buf->buf offset:0 atIndex:0];
                [enc setBuffer:cw_buf->buf  offset:0 atIndex:1];
                [enc setBuffer:g_buf_beta32 offset:0 atIndex:2];
                [enc setBytes:&P1 length:sizeof(P1) atIndex:3];
                [enc dispatchThreadgroups:MTLSizeMake(1u << 17, 1, 1)
                    threadsPerThreadgroup:MTLSizeMake(256, 1, 1)];

                binius32_pass_params_t P2 = { 25u, 28u, 11u, 7u, 4u, 7u, leaf_u32 };
                [enc setComputePipelineState:g_p_b32_p2_mid];
                [enc setBuffer:cw_buf->buf  offset:0 atIndex:0];
                [enc setBuffer:g_buf_beta32 offset:0 atIndex:1];
                [enc setBytes:&P2 length:sizeof(P2) atIndex:2];
                [enc dispatchThreadgroups:MTLSizeMake(1u << 17, 1, 1)
                    threadsPerThreadgroup:MTLSizeMake(256, 1, 1)];

                [enc setComputePipelineState:g_p_b32_pfinal];
                [enc setBuffer:cw_buf->buf  offset:0 atIndex:0];
                [enc setBuffer:g_buf_beta32 offset:0 atIndex:1];
                [enc dispatchThreadgroups:MTLSizeMake(1u << 17, 1, 1)
                    threadsPerThreadgroup:MTLSizeMake(256, 1, 1)];

                merkle_sub_params_t MP = { (leaf_u32 * 4u) / 64u, 64u };
                [enc setComputePipelineState:g_p_b3_sub64];
                [enc setBuffer:cw_buf->buf offset:0 atIndex:0];
                [enc setBuffer:tbuf->buf   offset:roots_off atIndex:1];
                [enc setBytes:&MP length:sizeof(MP) atIndex:2];
                [enc dispatchThreadgroups:MTLSizeMake(n_sub, 1, 1)
                    threadsPerThreadgroup:MTLSizeMake(64, 1, 1)];
            }
        }

        [enc endEncoding];
        [cb commit];
        job->cb = cb;
    }
    return job;
}

void metal_r0_wait_and_finish(metal_async_job_t *job, compact_merkle_t *mt_out) {
    if (!job) return;
    @autoreleasepool {
        [job->cb waitUntilCompleted];
        job->cb = nil;
    }
    finish_top_tree_cpu(mt_out);
    /* Note: caller owns mt_out->top_nodes if top_buf was passed; if owned_top was allocated,
       keep it alive or note that caller passes preallocated top_buf in steady state. */
    free(job);
}

void metal_ag16_c20_encode_and_merkle(metal_shared_buf_t *wit_buf,
                                      metal_shared_buf_t *cw_buf,
                                      metal_shared_buf_t *top_buf,
                                      int dx_k,
                                      compact_merkle_t *mt_out) {
    metal_async_job_t *j = metal_r0_submit(0, dx_k + 4, 20, 7, wit_buf, cw_buf, top_buf, mt_out);
    metal_r0_wait_and_finish(j, mt_out);
}

void metal_ag16_h256_encode_and_merkle(metal_shared_buf_t *wit_buf,
                                       metal_shared_buf_t *cw_buf,
                                       metal_shared_buf_t *top_buf,
                                       compact_merkle_t *mt_out) {
    metal_async_job_t *j = metal_r0_submit(0, 21, 24, 6, wit_buf, cw_buf, top_buf, mt_out);
    metal_r0_wait_and_finish(j, mt_out);
}

void metal_ag16_t28_encode_and_merkle(metal_shared_buf_t *wit_buf,
                                      metal_shared_buf_t *cw_buf,
                                      metal_shared_buf_t *top_buf,
                                      compact_merkle_t *mt_out) {
    metal_async_job_t *j = metal_r0_submit(0, 25, 28, 7, wit_buf, cw_buf, top_buf, mt_out);
    metal_r0_wait_and_finish(j, mt_out);
}

void metal_binius32_encode_and_merkle(metal_shared_buf_t *wit_buf,
                                      metal_shared_buf_t *cw_buf,
                                      metal_shared_buf_t *top_buf,
                                      int logM0, int logN0, int log_s0,
                                      compact_merkle_t *mt_out) {
    metal_async_job_t *j = metal_r0_submit(2, logM0, logN0, log_s0, wit_buf, cw_buf, top_buf, mt_out);
    metal_r0_wait_and_finish(j, mt_out);
}

/* ============================================================================
 * Generic GPU BLAKE3 Merkle Tree Builder for Round >= 1 (192B/384B leaves!)
 * ============================================================================ */
typedef struct {
    const uint8_t *src;
    uint8_t       *dst;
    size_t         n_leaves;
    size_t         leaf_bytes;
} cpu_leaf_hash_ctx_t;

static void cpu_leaf_hash_worker(int tid, int nt, void *vctx) {
    cpu_leaf_hash_ctx_t *c = (cpu_leaf_hash_ctx_t *)vctx;
    size_t start = ((c->n_leaves * (size_t)tid) / (size_t)nt) & ~3ULL;
    size_t end   = (tid + 1 == nt) ? c->n_leaves : (((c->n_leaves * (size_t)(tid + 1)) / (size_t)nt) & ~3ULL);
    size_t i = start;
    for (; i + 4 <= end; i += 4) {
        b3_hash_leaves_4x(c->src + i * c->leaf_bytes, c->leaf_bytes, c->dst + i * 32u);
    }
    for (; i < end; i++) {
        b3_hash_leaf(c->src + i * c->leaf_bytes, c->leaf_bytes, c->dst + i * 32u);
    }
}

void metal_merkle_build_shared(metal_shared_buf_t *cw_buf,
                               metal_shared_buf_t *top_buf,
                               size_t n_leaves, size_t leaf_bytes,
                               compact_merkle_t *mt_out) {
    /* Use GPU when total leaf payload >= 8 MiB and leaf_bytes is a multiple of 64 (<= 1024);
     * below 8 MiB (e.g. R2/R3/R4 small trees), persistent 18T NEON beats GPU launch latency! */
    if (n_leaves < 4096 || (n_leaves * leaf_bytes) < (8ULL * 1024ULL * 1024ULL) ||
        (leaf_bytes & 63u) != 0 || leaf_bytes > 1024) {
        init_compact_mt(mt_out, n_leaves, 1u, (uint8_t *)top_buf->ptr);
        uint8_t *dst = mt_out->top_nodes + n_leaves * 32u;
        const uint8_t *src = (const uint8_t *)cw_buf->ptr;
        if (n_leaves >= 512) {
            cpu_leaf_hash_ctx_t ctx = { src, dst, n_leaves, leaf_bytes };
            tp_run(cpu_leaf_hash_worker, &ctx, 18);
        } else {
            size_t i = 0;
            for (; i + 4 <= n_leaves; i += 4) b3_hash_leaves_4x(src + i * leaf_bytes, leaf_bytes, dst + i * 32u);
            for (; i < n_leaves; i++) b3_hash_leaf(src + i * leaf_bytes, leaf_bytes, dst + i * 32u);
        }
        finish_top_tree_cpu(mt_out);
        return;
    }

    size_t sub_leaves = 64u;
    size_t n_sub = n_leaves / sub_leaves;
    init_compact_mt(mt_out, n_leaves, sub_leaves, (uint8_t *)top_buf->ptr);
    merkle_sub_params_t P = { (uint32_t)(leaf_bytes / 64u), 64u };
    NSUInteger roots_off = (NSUInteger)(n_sub * 32u);

    @autoreleasepool {
        id<MTLCommandBuffer> cb = [g_q commandBuffer];
        id<MTLComputeCommandEncoder> enc = [cb computeCommandEncoder];
        [enc setComputePipelineState:g_p_b3_sub64];
        [enc setBuffer:cw_buf->buf  offset:0 atIndex:0];
        [enc setBuffer:top_buf->buf offset:roots_off atIndex:1];
        [enc setBytes:&P length:sizeof(P) atIndex:2];
        [enc dispatchThreadgroups:MTLSizeMake(n_sub, 1, 1)
            threadsPerThreadgroup:MTLSizeMake(64, 1, 1)];
        [enc endEncoding];
        [cb commit];
        [cb waitUntilCompleted];
    }
    finish_top_tree_cpu(mt_out);
}

/* ============================================================================
 * Deterministic Minimum-Nonce GPU PoW Grinder (Bit-Exact to 1T CPU Reference!)
 * ============================================================================ */
uint64_t metal_pow_grind_det(const uint8_t state[32], int pow_bits) {
    if (pow_bits <= 0) return 0;
    uint32_t mask = (pow_bits >= 32) ? 0xFFFFFFFFu : ((1u << (uint32_t)pow_bits) - 1u);
    /* Choose batch size = 4 * 2^pow_bits (min 65536, max 4194304): >98.2% chance of finding min nonce in 1 dispatch! */
    uint32_t batch = (pow_bits >= 20) ? (1u << 22) : ((pow_bits >= 14) ? (1u << (pow_bits + 2)) : 65536u);
    uint32_t *out_ptr = (uint32_t *)g_buf_pow_out.contents;

    pow_params_t P;
    memcpy(P.state, state, 32);
    P.mask = mask;
    P.batch_size = batch;

    for (uint64_t base = 0; ; base += (uint64_t)batch) {
        P.base_nonce = base;
        *out_ptr = 0xFFFFFFFFu;
        @autoreleasepool {
            id<MTLCommandBuffer> cb = [g_q commandBuffer];
            id<MTLComputeCommandEncoder> enc = [cb computeCommandEncoder];
            [enc setComputePipelineState:g_p_pow_det];
            [enc setBytes:&P length:sizeof(P) atIndex:0];
            [enc setBuffer:g_buf_pow_out offset:0 atIndex:1];
            [enc dispatchThreads:MTLSizeMake(batch, 1, 1)
           threadsPerThreadgroup:MTLSizeMake(256, 1, 1)];
            [enc endEncoding];
            [cb commit];
            [cb waitUntilCompleted];
        }
        uint32_t found = *out_ptr;
        if (found != 0xFFFFFFFFu) {
            return base + (uint64_t)found;
        }
    }
}

/* ============================================================================
 * GPU Rank-1 GF(2^192) Projection & Fold Dispatchers (Stage 3!)
 * ============================================================================ */
typedef struct {
    uint32_t s0;
    uint32_t s0_shift;
    uint32_t n_blo;
    uint32_t n_bhi;
} proj_gpu_params_t;

typedef struct {
    uint32_t s0;
    uint32_t n_hi;
} fold_gpu_params_t;

void metal_r0_proj_run(metal_shared_buf_t *wit_buf, int eb,
                       metal_shared_buf_t *lut0_buf, metal_shared_buf_t *lut1_buf,
                       metal_shared_buf_t *P0_buf,   metal_shared_buf_t *P1_buf,
                       uint32_t s0, uint32_t s0_shift, uint32_t n_blo, uint32_t n_bhi) {
    proj_gpu_params_t P = { s0, s0_shift, n_blo, n_bhi };
    size_t n_threads = (size_t)n_bhi * (size_t)s0;
    size_t n_tgs = (n_threads + 255u) / 256u;
    @autoreleasepool {
        id<MTLCommandBuffer> cb = [g_q commandBuffer];
        id<MTLComputeCommandEncoder> enc = [cb computeCommandEncoder];
        if (lut1_buf == NULL) {
            [enc setComputePipelineState:(eb == 2 ? g_p_proj16_1 : g_p_proj32_1)];
            [enc setBuffer:wit_buf->buf  offset:0 atIndex:0];
            [enc setBuffer:lut0_buf->buf offset:0 atIndex:1];
            [enc setBuffer:P0_buf->buf   offset:0 atIndex:2];
            [enc setBytes:&P length:sizeof(P) atIndex:3];
        } else {
            [enc setComputePipelineState:(eb == 2 ? g_p_proj16_2 : g_p_proj32_2)];
            [enc setBuffer:wit_buf->buf  offset:0 atIndex:0];
            [enc setBuffer:lut0_buf->buf offset:0 atIndex:1];
            [enc setBuffer:lut1_buf->buf offset:0 atIndex:2];
            [enc setBuffer:P0_buf->buf   offset:0 atIndex:3];
            [enc setBuffer:P1_buf->buf   offset:0 atIndex:4];
            [enc setBytes:&P length:sizeof(P) atIndex:5];
        }
        [enc dispatchThreadgroups:MTLSizeMake(n_tgs, 1, 1)
            threadsPerThreadgroup:MTLSizeMake(256, 1, 1)];
        [enc endEncoding];
        [cb commit];
        [cb waitUntilCompleted];
    }
}

void metal_r0_fold_submit_and_run(metal_shared_buf_t *wit_buf, int eb,
                                  metal_shared_buf_t *lut_buf,
                                  metal_shared_buf_t *cur_f_buf,
                                  uint32_t s0, uint32_t n_hi,
                                  void (*cpu_cb)(void *), void *cpu_ctx) {
    fold_gpu_params_t P = { s0, n_hi };
    @autoreleasepool {
        id<MTLCommandBuffer> cb = [g_q commandBuffer];
        id<MTLComputeCommandEncoder> enc = [cb computeCommandEncoder];
        [enc setComputePipelineState:(eb == 2 ? g_p_fold16 : g_p_fold32)];
        [enc setBuffer:wit_buf->buf   offset:0 atIndex:0];
        [enc setBuffer:lut_buf->buf   offset:0 atIndex:1];
        [enc setBuffer:cur_f_buf->buf offset:0 atIndex:2];
        [enc setBytes:&P length:sizeof(P) atIndex:3];
        [enc dispatchThreads:MTLSizeMake((size_t)n_hi * 32u, 1, 1)
       threadsPerThreadgroup:MTLSizeMake(256, 1, 1)];
        [enc endEncoding];
        [cb commit];
        if (cpu_cb) cpu_cb(cpu_ctx); /* Overlap CPU cur_W computation while GPU computes cur_f! */
        [cb waitUntilCompleted];
    }
}

/* ============================================================================
 * Bit-Exact Compact Merkle Tree Opener
 * ============================================================================ */
const uint8_t *compact_merkle_root(const compact_merkle_t *t) {
    return t->top_nodes + 32u; /* index 1 */
}

static int cmp_u32_cm(const void *a, const void *b) {
    uint32_t x = *(const uint32_t *)a, y = *(const uint32_t *)b;
    return (x > y) - (x < y);
}

typedef struct {
    const uint8_t  *leaf_data;
    size_t          leaf_bytes;
    size_t          sub_leaves;
    const uint32_t *active_blks;
    size_t          n_active;
    uint8_t        *sub_trees; /* n_active * (2 * sub_leaves * 32) */
} open_sub_ctx_t;

static void open_sub_worker(int tid, int nt, void *vctx) {
    open_sub_ctx_t *c = (open_sub_ctx_t *)vctx;
    size_t B = c->sub_leaves;
    size_t stride_bytes = 2u * B * 32u;
    for (size_t a = (size_t)tid; a < c->n_active; a += (size_t)nt) {
        uint32_t blk = c->active_blks[a];
        const uint8_t *src = c->leaf_data + (size_t)blk * B * c->leaf_bytes;
        uint8_t *nodes = c->sub_trees + a * stride_bytes;
        uint8_t *dst_leaves = nodes + B * 32u;
        size_t i = 0;
        for (; i + 4 <= B; i += 4) {
            b3_hash_leaves_4x(src + i * c->leaf_bytes, c->leaf_bytes, dst_leaves + i * 32u);
        }
        for (; i < B; i++) {
            b3_hash_leaf(src + i * c->leaf_bytes, c->leaf_bytes, dst_leaves + i * 32u);
        }
        for (size_t lvl = B >> 1; lvl >= 1; lvl >>= 1) {
            const uint8_t *ch = nodes + (lvl << 1) * 32u;
            uint8_t       *pa = nodes + lvl * 32u;
            size_t j = 0;
            for (; j + 4 <= lvl; j += 4) b3_hash_parents_4x(ch + j * 64u, pa + j * 32u);
            for (; j < lvl; j++) b3_hash_parent(ch + j * 64u, ch + j * 64u + 32u, pa + j * 32u);
        }
    }
}

size_t compact_merkle_open_dedup(const compact_merkle_t *t,
                                 const uint8_t *leaf_data, size_t leaf_bytes,
                                 const uint32_t *query_indices, size_t n_queries,
                                 uint8_t *sibling_out, size_t max_siblings,
                                 int n_threads) {
    if (n_queries == 0 || t->height == 0) return 0;
    uint32_t cur_arr[256], nxt_arr[256];
    uint32_t *cur = (n_queries <= 256) ? cur_arr : (uint32_t *)malloc(n_queries * sizeof(uint32_t));
    uint32_t *nxt = (n_queries <= 256) ? nxt_arr : (uint32_t *)malloc(n_queries * sizeof(uint32_t));

    memcpy(cur, query_indices, n_queries * sizeof(uint32_t));
    qsort(cur, n_queries, sizeof(uint32_t), cmp_u32_cm);
    size_t m = 0;
    for (size_t i = 0; i < n_queries; i++) {
        if (i == 0 || cur[i] != cur[i - 1]) cur[m++] = cur[i];
    }

    uint32_t active_blks[256];
    size_t   n_active = 0;
    uint8_t *sub_trees = NULL;
    size_t   sub_stride = 2u * t->sub_leaves * 32u;

    if (t->sub_height > 0) {
        for (size_t i = 0; i < m; i++) {
            uint32_t blk = cur[i] >> t->sub_height;
            if (n_active == 0 || active_blks[n_active - 1] != blk) {
                active_blks[n_active++] = blk;
            }
        }
        sub_trees = (uint8_t *)malloc(n_active * sub_stride);
        open_sub_ctx_t ctx = { leaf_data, leaf_bytes, t->sub_leaves, active_blks, n_active, sub_trees };
        int nt = (n_threads > 1 && n_active >= 4) ? n_threads : 1;
        tp_run(open_sub_worker, &ctx, nt);
    }

    size_t emitted = 0;
    for (int lvl = t->height; lvl >= 1; lvl--) {
        size_t nm = 0, i = 0;
        size_t act_cursor = 0;
        int in_sub = (lvl > t->top_height);
        int local_lvl = lvl - t->top_height;
        size_t local_base = in_sub ? (1ULL << local_lvl) : 0;
        uint32_t local_mask = in_sub ? ((1u << local_lvl) - 1u) : 0;
        size_t top_base = (!in_sub) ? (1ULL << lvl) : 0;

        while (i < m) {
            uint32_t u = cur[i];
            uint32_t sib = u ^ 1u;
            if (i + 1 < m && cur[i + 1] == sib) {
                nxt[nm++] = u >> 1;
                i += 2;
            } else {
                const uint8_t *sib_ptr = NULL;
                if (in_sub) {
                    uint32_t blk = u >> local_lvl;
                    while (act_cursor < n_active && active_blks[act_cursor] < blk) act_cursor++;
                    uint32_t lsib = sib & local_mask;
                    sib_ptr = sub_trees + act_cursor * sub_stride + (local_base + lsib) * 32u;
                } else {
                    sib_ptr = t->top_nodes + (top_base + sib) * 32u;
                }
                if (emitted < max_siblings) {
                    memcpy(sibling_out + emitted * 32u, sib_ptr, 32u);
                }
                emitted++;
                nxt[nm++] = u >> 1;
                i += 1;
            }
        }
        uint32_t *tmp = cur; cur = nxt; nxt = tmp;
        m = nm;
    }

    free(sub_trees);
    if (cur != cur_arr && cur != nxt_arr) free(cur);
    if (nxt != cur_arr && nxt != nxt_arr) free(nxt);
    return emitted;
}
