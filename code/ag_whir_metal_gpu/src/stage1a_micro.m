#import <Foundation/Foundation.h>
#import <Metal/Metal.h>
#include "stage1a_micro.h"
#include "metal_engine.h"
#include "fields.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static double micro_now_ms(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec * 1000.0 + (double)ts.tv_nsec * 1e-6;
}

static const char *STAGE1A_MSL_SRC =
"#include <metal_stdlib>\n"
"using namespace metal;\n"
"static inline ushort xtime16(ushort x) { return (ushort)((x << 1) ^ ((x & 0x8000u) ? 0x002Du : 0u)); }\n"
"static inline uint xtime32(uint x) { return (x << 1) ^ ((x & 0x80000000u) ? 0x0000008Du : 0u); }\n"
"static inline uint clmul16_imul(uint a, uint b) {\n"
"    uint a0 = a & 0x1111u, a1 = a & 0x2222u, a2 = a & 0x4444u, a3 = a & 0x8888u;\n"
"    uint b0 = b & 0x1111u, b1 = b & 0x2222u, b2 = b & 0x4444u, b3 = b & 0x8888u;\n"
"    uint r0 = ((a0 * b0) ^ (a1 * b3) ^ (a2 * b2) ^ (a3 * b1)) & 0x11111111u;\n"
"    uint r1 = ((a0 * b1) ^ (a1 * b0) ^ (a2 * b3) ^ (a3 * b2)) & 0x22222222u;\n"
"    uint r2 = ((a0 * b2) ^ (a1 * b1) ^ (a2 * b0) ^ (a3 * b3)) & 0x44444444u;\n"
"    uint r3 = ((a0 * b3) ^ (a1 * b2) ^ (a2 * b1) ^ (a3 * b0)) & 0x88888888u;\n"
"    return r0 | r1 | r2 | r3;\n"
"}\n"
"static inline ushort gf16_mul_imul(ushort a, ushort b) {\n"
"    uint p = clmul16_imul((uint)a, (uint)b);\n"
"    uint hi = p >> 16;\n"
"    uint r1 = (hi << 5) ^ (hi << 3) ^ (hi << 2) ^ hi;\n"
"    uint hi2 = r1 >> 16;\n"
"    uint r2 = (hi2 << 5) ^ (hi2 << 3) ^ (hi2 << 2) ^ hi2;\n"
"    return (ushort)((p ^ r1 ^ r2) & 0xFFFFu);\n"
"}\n"
"static inline ushort gf16_mul_bitslice(ushort a, ushort b) {\n"
"    uint res = 0u, aa = a, bb = b;\n"
"    #pragma unroll\n"
"    for (int i = 0; i < 16; i++) {\n"
"        res ^= (bb & 1u) ? aa : 0u;\n"
"        uint msb = aa & 0x8000u;\n"
"        aa = (aa << 1) ^ (msb ? 0x002Du : 0u);\n"
"        bb >>= 1;\n"
"    }\n"
"    return (ushort)(res & 0xFFFFu);\n"
"}\n"
"static inline uint gf32_mul_karat(uint a, uint b) {\n"
"    uint al = a & 0xFFFFu, ah = a >> 16, bl = b & 0xFFFFu, bh = b >> 16;\n"
"    uint p0 = clmul16_imul(al, bl), p2 = clmul16_imul(ah, bh);\n"
"    uint p1 = clmul16_imul(al ^ ah, bl ^ bh) ^ p0 ^ p2;\n"
"    uint lo = p0 ^ (p1 << 16), hi = p2 ^ (p1 >> 16);\n"
"    uint r1_lo = (hi << 7) ^ (hi << 3) ^ (hi << 2) ^ hi;\n"
"    uint r1_hi = (hi >> 25) ^ (hi >> 29) ^ (hi >> 30);\n"
"    uint r2_lo = (r1_hi << 7) ^ (r1_hi << 3) ^ (r1_hi << 2) ^ r1_hi;\n"
"    return lo ^ r1_lo ^ r2_lo;\n"
"}\n"
"kernel void m_gf16_byte_tg(device ushort *out [[buffer(0)]], constant ushort &y [[buffer(1)]],\n"
"                           uint tid [[thread_index_in_threadgroup]], uint gid [[thread_position_in_grid]]) {\n"
"    threadgroup ushort lo[256], hi[256];\n"
"    lo[tid] = gf16_mul_imul(y, (ushort)tid);\n"
"    hi[tid] = gf16_mul_imul(y, (ushort)(tid << 8));\n"
"    threadgroup_barrier(mem_flags::mem_threadgroup);\n"
"    ushort x = (ushort)(gid ^ 0x5A3Cu);\n"
"    for (int i = 0; i < 64; i++) { x = (ushort)(lo[x & 0xFFu] ^ hi[x >> 8] ^ 1u); }\n"
"    if (x == 0xDEADu) out[gid & 1023u] = x;\n"
"}\n"
"kernel void m_gf16_nib_tg(device ushort *out [[buffer(0)]], constant ushort &y [[buffer(1)]],\n"
"                          uint tid [[thread_index_in_threadgroup]], uint gid [[thread_position_in_grid]]) {\n"
"    threadgroup ushort nib[64];\n"
"    if (tid < 64u) nib[tid] = gf16_mul_imul(y, (ushort)((tid & 15u) << ((tid >> 4) * 4u)));\n"
"    threadgroup_barrier(mem_flags::mem_threadgroup);\n"
"    ushort x = (ushort)(gid ^ 0x5A3Cu);\n"
"    for (int i = 0; i < 64; i++) {\n"
"        x = (ushort)(nib[x & 15u] ^ nib[16u + ((x >> 4) & 15u)] ^ nib[32u + ((x >> 8) & 15u)] ^ nib[48u + (x >> 12)] ^ 1u);\n"
"    }\n"
"    if (x == 0xDEADu) out[gid & 1023u] = x;\n"
"}\n"
"kernel void m_gf16_imul(device ushort *out [[buffer(0)]], constant ushort &y [[buffer(1)]],\n"
"                        uint gid [[thread_position_in_grid]]) {\n"
"    ushort x = (ushort)(gid ^ 0x5A3Cu), yy = y;\n"
"    for (int i = 0; i < 64; i++) { x = (ushort)(gf16_mul_imul(x, yy) ^ 1u); }\n"
"    if (x == 0xDEADu) out[gid & 1023u] = x;\n"
"}\n"
"kernel void m_gf16_bitslice(device ushort *out [[buffer(0)]], constant ushort &y [[buffer(1)]],\n"
"                            uint gid [[thread_position_in_grid]]) {\n"
"    ushort x = (ushort)(gid ^ 0x5A3Cu), yy = y;\n"
"    for (int i = 0; i < 64; i++) { x = (ushort)(gf16_mul_bitslice(x, yy) ^ 1u); }\n"
"    if (x == 0xDEADu) out[gid & 1023u] = x;\n"
"}\n"
"kernel void m_gf16_logexp(device ushort *out [[buffer(0)]], constant ushort &y [[buffer(1)]],\n"
"                          device const ushort *lt [[buffer(2)]], device const ushort *et [[buffer(3)]],\n"
"                          uint gid [[thread_position_in_grid]]) {\n"
"    ushort x = (ushort)(gid ^ 0x5A3Cu), ly = lt[y];\n"
"    for (int i = 0; i < 64; i++) { x = (ushort)((x ? et[lt[x] + ly] : 0u) ^ 1u); }\n"
"    if (x == 0xDEADu) out[gid & 1023u] = x;\n"
"}\n"
"kernel void m_gf32_nib_tg(device uint *out [[buffer(0)]], constant uint &y [[buffer(1)]],\n"
"                          uint tid [[thread_index_in_threadgroup]], uint gid [[thread_position_in_grid]]) {\n"
"    threadgroup uint nib[128];\n"
"    if (tid < 128u) nib[tid] = gf32_mul_karat(y, (tid & 15u) << ((tid >> 4) * 4u));\n"
"    threadgroup_barrier(mem_flags::mem_threadgroup);\n"
"    uint x = gid ^ 0x5A3C1234u;\n"
"    for (int i = 0; i < 64; i++) {\n"
"        x = nib[x & 15u] ^ nib[16u + ((x >> 4) & 15u)] ^ nib[32u + ((x >> 8) & 15u)] ^ nib[48u + ((x >> 12) & 15u)]\n"
"          ^ nib[64u + ((x >> 16) & 15u)] ^ nib[80u + ((x >> 20) & 15u)] ^ nib[96u + ((x >> 24) & 15u)] ^ nib[112u + (x >> 28)] ^ 1u;\n"
"    }\n"
"    if (x == 0xDEADBEEFu) out[gid & 1023u] = x;\n"
"}\n"
"kernel void m_gf32_byte_tg(device uint *out [[buffer(0)]], constant uint &y [[buffer(1)]],\n"
"                           uint tid [[thread_index_in_threadgroup]], uint gid [[thread_position_in_grid]]) {\n"
"    threadgroup uint b0[256], b1[256], b2[256], b3[256];\n"
"    b0[tid] = gf32_mul_karat(y, tid); b1[tid] = gf32_mul_karat(y, tid << 8);\n"
"    b2[tid] = gf32_mul_karat(y, tid << 16); b3[tid] = gf32_mul_karat(y, tid << 24);\n"
"    threadgroup_barrier(mem_flags::mem_threadgroup);\n"
"    uint x = gid ^ 0x5A3C1234u;\n"
"    for (int i = 0; i < 64; i++) { x = b0[x & 0xFFu] ^ b1[(x >> 8) & 0xFFu] ^ b2[(x >> 16) & 0xFFu] ^ b3[x >> 24] ^ 1u; }\n"
"    if (x == 0xDEADBEEFu) out[gid & 1023u] = x;\n"
"}\n"
"kernel void m_gf32_karat(device uint *out [[buffer(0)]], constant uint &y [[buffer(1)]],\n"
"                         uint gid [[thread_position_in_grid]]) {\n"
"    uint x = gid ^ 0x5A3C1234u, yy = y;\n"
"    for (int i = 0; i < 64; i++) { x = gf32_mul_karat(x, yy) ^ 1u; }\n"
"    if (x == 0xDEADBEEFu) out[gid & 1023u] = x;\n"
"}\n";

static double bench_micro_pso(id<MTLCommandQueue> q, id<MTLComputePipelineState> pso,
                              id<MTLBuffer> out_buf, const void *y_ptr, size_t y_len,
                              id<MTLBuffer> b2, id<MTLBuffer> b3, uint32_t n_threads) {
    double best = 1e9;
    for (int r = 0; r < 6; r++) {
        double t0 = micro_now_ms();
        id<MTLCommandBuffer> cb = [q commandBuffer];
        id<MTLComputeCommandEncoder> enc = [cb computeCommandEncoder];
        [enc setComputePipelineState:pso];
        [enc setBuffer:out_buf offset:0 atIndex:0];
        [enc setBytes:y_ptr length:y_len atIndex:1];
        if (b2) [enc setBuffer:b2 offset:0 atIndex:2];
        if (b3) [enc setBuffer:b3 offset:0 atIndex:3];
        [enc dispatchThreads:MTLSizeMake(n_threads, 1, 1) threadsPerThreadgroup:MTLSizeMake(256, 1, 1)];
        [enc endEncoding];
        [cb commit];
        [cb waitUntilCompleted];
        double dt = micro_now_ms() - t0;
        if (r >= 2 && dt < best) best = dt;
    }
    return best;
}

void run_stage1a_metal_microbenchmarks(void) {
    fields_init();
    @autoreleasepool {
        id<MTLDevice> dev = MTLCreateSystemDefaultDevice();
        id<MTLCommandQueue> q = [dev newCommandQueue];
        NSError *err = nil;
        NSString *src = [NSString stringWithUTF8String:STAGE1A_MSL_SRC];
        id<MTLLibrary> lib = [dev newLibraryWithSource:src options:[[MTLCompileOptions alloc] init] error:&err];
        if (!lib) {
            fprintf(stderr, "Stage1A MSL error: %s\n", err.localizedDescription.UTF8String);
            return;
        }
        id<MTLBuffer> out_buf = [dev newBufferWithLength:4096 options:MTLResourceStorageModeShared];
        id<MTLBuffer> log_buf = [dev newBufferWithLength:65536 * 2 options:MTLResourceStorageModeShared];
        id<MTLBuffer> exp_buf = [dev newBufferWithLength:131072 * 2 options:MTLResourceStorageModeShared];
        uint16_t *lt = (uint16_t *)log_buf.contents;
        uint16_t *et = (uint16_t *)exp_buf.contents;
        memset(lt, 0, 65536 * 2);
        uint16_t v = 1;
        for (int i = 0; i < 65535; i++) {
            et[i] = v; et[i + 65535] = v; lt[v] = (uint16_t)i;
            v = gf16_mul(v, 3);
        }
        et[131070] = et[0]; et[131071] = et[1];

        const uint32_t N = 16u * 1024u * 1024u;
        const double total_gmuls = ((double)N * 64.0) / 1e9;
        uint16_t y16 = 0xB74Du;
        uint32_t y32 = 0xB74D9E31u;

        printf("\n=== STAGE 1A: METAL GPU FINITE-FIELD & BLAKE3 PRIMITIVE MICROBENCHMARKS ===\n");
        printf("Workload: 16,777,216 threads x 64 sequential muls = %.3f Gmul per dispatch (best of 4 warm runs)\n", total_gmuls);

        struct { const char *label; const char *fn; int is32; int need_le; const char *sram; } tests[] = {
            { "GF(2^16) byte_tg    (2x256 SRAM LUT)   ", "m_gf16_byte_tg",  0, 0, "1,024 B" },
            { "GF(2^16) nibble_tg  (4x16 SRAM LUT)    ", "m_gf16_nib_tg",   0, 0, "  128 B" },
            { "GF(2^16) imul       (4-bit spaced IMUL)", "m_gf16_imul",     0, 0, "    0 B" },
            { "GF(2^16) bitslice   (16-iter XOR/AND)  ", "m_gf16_bitslice", 0, 0, "    0 B" },
            { "GF(2^16) log/exp    (global 192 KiB)   ", "m_gf16_logexp",   0, 1, "    0 B" },
            { "GF(2^32) nibble_tg  (8x16 SRAM LUT)    ", "m_gf32_nib_tg",   1, 0, "  512 B" },
            { "GF(2^32) byte_tg    (4x256 SRAM LUT)   ", "m_gf32_byte_tg",  1, 0, "4,096 B" },
            { "GF(2^32) karat_imul (3x clmul16_imul)  ", "m_gf32_karat",    1, 0, "    0 B" },
        };
        for (size_t i = 0; i < sizeof(tests) / sizeof(tests[0]); i++) {
            id<MTLFunction> fn = [lib newFunctionWithName:[NSString stringWithUTF8String:tests[i].fn]];
            id<MTLComputePipelineState> pso = [dev newComputePipelineStateWithFunction:fn error:&err];
            double ms = bench_micro_pso(q, pso, out_buf,
                                        tests[i].is32 ? (const void *)&y32 : (const void *)&y16,
                                        tests[i].is32 ? 4 : 2,
                                        tests[i].need_le ? log_buf : nil,
                                        tests[i].need_le ? exp_buf : nil, N);
            printf("  %s | SRAM=%s | %6.3f ms | %7.2f Gmul/s\n",
                   tests[i].label, tests[i].sram, ms, total_gmuls / (ms * 1e-3));
        }

        /* Standalone 512 MiB Metal BLAKE3 64-leaf subtree Merkle throughput */
        const size_t N_LEAVES = 2097152u;
        const size_t LEAF_B   = 256u;
        const size_t TOT_B    = N_LEAVES * LEAF_B; /* 512 MiB */
        metal_shared_buf_t *cw = metal_buf_alloc(TOT_B);
        metal_shared_buf_t *top = metal_buf_alloc(2u * (N_LEAVES / 64u) * 32u);
        memset(metal_buf_ptr(cw), 0x3C, TOT_B);
        compact_merkle_t mt;
        double best_b3 = 1e9;
        for (int r = 0; r < 6; r++) {
            double t0 = micro_now_ms();
            metal_merkle_build_shared(cw, top, N_LEAVES, LEAF_B, &mt);
            double dt = micro_now_ms() - t0;
            if (r >= 2 && dt < best_b3) best_b3 = dt;
        }
        double b3_gbps = ((double)TOT_B / 1e9) / (best_b3 * 1e-3);
        printf("  Metal BLAKE3 Merkle (512 MiB = 2,097,152 x 256B + 64-leaf TG subtrees + CPU top): %.3f ms (%.2f GB/s)\n",
               best_b3, b3_gbps);
        metal_buf_free(top);
        metal_buf_free(cw);
    }
}
