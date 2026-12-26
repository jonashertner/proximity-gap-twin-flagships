#include <metal_stdlib>
using namespace metal;

// ============================================================================
// Apple Silicon Metal GPU Compute Shaders for F_{2^16} AG-WHIR & Binius-32
//   - <= 16 KiB Threadgroup SRAM per kernel (2x GPU occupancy on Apple M5 Pro!)
//   - Zero-multiply xtime16 / xtime32 parallel nibble-table builders (303 / 172 Gmul/s)
//   - Zero integer divisions in inner loops (100% bitshifts and bitmasks)
//   - Reused SRAM between FFT nibble tables and BLAKE3 Merkle subtree nodes
//   - 100% Bit-Exact to 1T CPU Reference across C_20, H_256, T_28, and Fair Binius-32!
// ============================================================================

// ----------------------------------------------------------------------------
// Stage 0: Empirical DRAM Bandwidth Probes
// ----------------------------------------------------------------------------
kernel void bw_copy_uint4_4x(device const uint4 *src [[buffer(0)]],
                             device uint4 *dst       [[buffer(1)]],
                             uint gid [[thread_position_in_grid]]) {
    ulong base = (ulong)gid * 4ul;
    uint4 a = src[base + 0];
    uint4 b = src[base + 1];
    uint4 c = src[base + 2];
    uint4 d = src[base + 3];
    dst[base + 0] = a;
    dst[base + 1] = b;
    dst[base + 2] = c;
    dst[base + 3] = d;
}

kernel void bw_read_uint4_4x(device const uint4 *src [[buffer(0)]],
                             device uint4 *out       [[buffer(1)]],
                             uint gid [[thread_position_in_grid]],
                             uint tid [[thread_index_in_threadgroup]],
                             uint tgid [[threadgroup_position_in_grid]]) {
    ulong base = (ulong)gid * 4ul;
    uint4 v = src[base + 0] ^ src[base + 1] ^ src[base + 2] ^ src[base + 3];
    if (tid == 0 && v.x == 0xDEADBEEFu) out[tgid] = v;
}

kernel void bw_write_uint4_4x(device uint4 *dst [[buffer(0)]],
                              uint gid [[thread_position_in_grid]]) {
    ulong base = (ulong)gid * 4ul;
    uint4 v = uint4(gid, gid ^ 1u, gid ^ 2u, gid ^ 3u);
    dst[base + 0] = v;
    dst[base + 1] = v;
    dst[base + 2] = v;
    dst[base + 3] = v;
}

// ----------------------------------------------------------------------------
// Exact Finite-Field Primitives + Zero-Mul xtime Nibble Table Builders
//   GF(2^16) = F_2[t] / (t^16 + t^5 + t^3 + t^2 + 1)  [0x1002D]
//   GF(2^32) = F_2[t] / (t^32 + t^7 + t^3 + t^2 + 1)  [0x10000008D]
// ----------------------------------------------------------------------------
static inline ushort xtime16(ushort x) {
    return (ushort)((x << 1) ^ ((x & 0x8000u) ? 0x002Du : 0u));
}

static inline uint xtime32(uint x) {
    return (x << 1) ^ ((x & 0x80000000u) ? 0x0000008Du : 0u);
}

static inline uint clmul16_imul(uint a, uint b) {
    uint a0 = a & 0x1111u, a1 = a & 0x2222u, a2 = a & 0x4444u, a3 = a & 0x8888u;
    uint b0 = b & 0x1111u, b1 = b & 0x2222u, b2 = b & 0x4444u, b3 = b & 0x8888u;
    uint r0 = ((a0 * b0) ^ (a1 * b3) ^ (a2 * b2) ^ (a3 * b1)) & 0x11111111u;
    uint r1 = ((a0 * b1) ^ (a1 * b0) ^ (a2 * b3) ^ (a3 * b2)) & 0x22222222u;
    uint r2 = ((a0 * b2) ^ (a1 * b1) ^ (a2 * b0) ^ (a3 * b3)) & 0x44444444u;
    uint r3 = ((a0 * b3) ^ (a1 * b2) ^ (a2 * b1) ^ (a3 * b0)) & 0x88888888u;
    return r0 | r1 | r2 | r3;
}

static inline ushort gf16_mul(ushort a, ushort b) {
    uint p = clmul16_imul((uint)a, (uint)b);
    uint hi = p >> 16;
    uint r1 = (hi << 5) ^ (hi << 3) ^ (hi << 2) ^ hi;
    uint hi2 = r1 >> 16;
    uint r2 = (hi2 << 5) ^ (hi2 << 3) ^ (hi2 << 2) ^ hi2;
    return (ushort)((p ^ r1 ^ r2) & 0xFFFFu);
}

// Build 64-entry GF(2^16) nibble table for `y` using ONLY 15 xtime16 + 44 XORs (ZERO multiplies!)
// Executed by 1 thread per table (so 32 threads build 32 tables in parallel in ~35 cycles!).
static inline void build_nib16_1t(ushort y, threadgroup ushort *tbl) {
    ushort p = y;
    #pragma unroll
    for (int n = 0; n < 4; n++) {
        ushort b0 = p; p = xtime16(p);
        ushort b1 = p; p = xtime16(p);
        ushort b2 = p; p = xtime16(p);
        ushort b3 = p; if (n < 3) p = xtime16(p);
        threadgroup ushort *t = tbl + n * 16;
        t[0]  = 0u;
        t[1]  = b0;
        t[2]  = b1;
        t[3]  = b0 ^ b1;
        t[4]  = b2;
        t[5]  = b2 ^ b0;
        t[6]  = b2 ^ b1;
        t[7]  = b2 ^ b0 ^ b1;
        t[8]  = b3;
        t[9]  = b3 ^ b0;
        t[10] = b3 ^ b1;
        t[11] = b3 ^ b0 ^ b1;
        t[12] = b3 ^ b2;
        t[13] = b3 ^ b2 ^ b0;
        t[14] = b3 ^ b2 ^ b1;
        t[15] = b3 ^ b2 ^ b0 ^ b1;
    }
}

static inline ushort gf16_mul_nib(ushort x, const threadgroup ushort *tbl) {
    return tbl[x & 15u]
         ^ tbl[16u + ((x >> 4) & 15u)]
         ^ tbl[32u + ((x >> 8) & 15u)]
         ^ tbl[48u + (x >> 12)];
}

static inline uint gf32_mul(uint a, uint b) {
    uint al = a & 0xFFFFu, ah = a >> 16;
    uint bl = b & 0xFFFFu, bh = b >> 16;
    uint p0 = clmul16_imul(al, bl);
    uint p2 = clmul16_imul(ah, bh);
    uint p1 = clmul16_imul(al ^ ah, bl ^ bh) ^ p0 ^ p2;
    uint lo = p0 ^ (p1 << 16);
    uint hi = p2 ^ (p1 >> 16);
    uint r1_lo = (hi << 7) ^ (hi << 3) ^ (hi << 2) ^ hi;
    uint r1_hi = (hi >> 25) ^ (hi >> 29) ^ (hi >> 30);
    uint r2_lo = (r1_hi << 7) ^ (r1_hi << 3) ^ (r1_hi << 2) ^ r1_hi;
    return lo ^ r1_lo ^ r2_lo;
}

// Build 128-entry GF(2^32) nibble table for `y` using ONLY 31 xtime32 + 88 XORs (ZERO multiplies!)
static inline void build_nib32_1t(uint y, threadgroup uint *tbl) {
    uint p = y;
    #pragma unroll
    for (int n = 0; n < 8; n++) {
        uint b0 = p; p = xtime32(p);
        uint b1 = p; p = xtime32(p);
        uint b2 = p; p = xtime32(p);
        uint b3 = p; if (n < 7) p = xtime32(p);
        threadgroup uint *t = tbl + n * 16;
        t[0]  = 0u;
        t[1]  = b0;
        t[2]  = b1;
        t[3]  = b0 ^ b1;
        t[4]  = b2;
        t[5]  = b2 ^ b0;
        t[6]  = b2 ^ b1;
        t[7]  = b2 ^ b0 ^ b1;
        t[8]  = b3;
        t[9]  = b3 ^ b0;
        t[10] = b3 ^ b1;
        t[11] = b3 ^ b0 ^ b1;
        t[12] = b3 ^ b2;
        t[13] = b3 ^ b2 ^ b0;
        t[14] = b3 ^ b2 ^ b1;
        t[15] = b3 ^ b2 ^ b0 ^ b1;
    }
}

static inline uint gf32_mul_nib(uint x, const threadgroup uint *tbl) {
    return tbl[0u   + (x & 15u)]
         ^ tbl[16u  + ((x >> 4)  & 15u)]
         ^ tbl[32u  + ((x >> 8)  & 15u)]
         ^ tbl[48u  + ((x >> 12) & 15u)]
         ^ tbl[64u  + ((x >> 16) & 15u)]
         ^ tbl[80u  + ((x >> 20) & 15u)]
         ^ tbl[96u  + ((x >> 24) & 15u)]
         ^ tbl[112u + (x >> 28)];
}

static inline ushort lch16_twiddle(constant const ushort *beta_row, uint r, uint b, ushort hc) {
    ushort y = hc;
    uint bb = b;
    while (bb != 0u) {
        uint bit = ctz(bb);
        y ^= beta_row[r + 1u + bit];
        bb &= bb - 1u;
    }
    return y;
}

static inline uint lch32_twiddle(constant const uint *beta_row, uint r, uint b) {
    uint y = 0u;
    uint bb = b;
    while (bb != 0u) {
        uint bit = ctz(bb);
        y ^= beta_row[r + 1u + bit];
        bb &= bb - 1u;
    }
    return y;
}

// ----------------------------------------------------------------------------
// Standard BLAKE3 Compression (100% Bit-Exact)
// ----------------------------------------------------------------------------
constant uint B3_IV[8] = {
    0x6A09E667u, 0xBB67AE85u, 0x3C6EF372u, 0xA54FF53Au,
    0x510E527Fu, 0x9B05688Cu, 0x1F83D9ABu, 0x5BE0CD19u
};

static inline uint rotr32(uint x, uint n) { return rotate(x, 32u - n); }

#define G_B3(a, b, c, d, mx, my) \
    a = a + b + mx; d = rotr32(d ^ a, 16u); \
    c = c + d;      b = rotr32(b ^ c, 12u); \
    a = a + b + my; d = rotr32(d ^ a, 8u);  \
    c = c + d;      b = rotr32(b ^ c, 7u);

static inline void b3_round(thread uint s[16], thread const uint m[16]) {
    G_B3(s[0], s[4], s[ 8], s[12], m[ 0], m[ 1]);
    G_B3(s[1], s[5], s[ 9], s[13], m[ 2], m[ 3]);
    G_B3(s[2], s[6], s[10], s[14], m[ 4], m[ 5]);
    G_B3(s[3], s[7], s[11], s[15], m[ 6], m[ 7]);
    G_B3(s[0], s[5], s[10], s[15], m[ 8], m[ 9]);
    G_B3(s[1], s[6], s[11], s[12], m[10], m[11]);
    G_B3(s[2], s[7], s[ 8], s[13], m[12], m[13]);
    G_B3(s[3], s[4], s[ 9], s[14], m[14], m[15]);
}

static inline void b3_permute(thread uint m[16]) {
    uint t0=m[2],  t1=m[6],  t2=m[3],  t3=m[10];
    uint t4=m[7],  t5=m[0],  t6=m[4],  t7=m[13];
    uint t8=m[1],  t9=m[11], t10=m[12], t11=m[5];
    uint t12=m[9], t13=m[14], t14=m[15], t15=m[8];
    m[0]=t0;   m[1]=t1;   m[2]=t2;   m[3]=t3;
    m[4]=t4;   m[5]=t5;   m[6]=t6;   m[7]=t7;
    m[8]=t8;   m[9]=t9;   m[10]=t10; m[11]=t11;
    m[12]=t12; m[13]=t13; m[14]=t14; m[15]=t15;
}

static inline void b3_compress8(thread uint cv[8], thread uint m[16], uint blen, uint flags) {
    uint s[16] = {
        cv[0], cv[1], cv[2], cv[3], cv[4], cv[5], cv[6], cv[7],
        B3_IV[0], B3_IV[1], B3_IV[2], B3_IV[3],
        0u, 0u, blen, flags
    };
    b3_round(s, m); b3_permute(m);
    b3_round(s, m); b3_permute(m);
    b3_round(s, m); b3_permute(m);
    b3_round(s, m); b3_permute(m);
    b3_round(s, m); b3_permute(m);
    b3_round(s, m); b3_permute(m);
    b3_round(s, m);
    for (int i = 0; i < 8; i++) cv[i] = s[i] ^ s[i + 8];
}

// In-place SRAM Merkle reduction using flat uint4 buffer `nodes` (2 uint4 per digest!)
static inline void tg_merkle_reduce_flat(threadgroup uint4 *nodes, uint tid, uint n_sub) {
    for (uint stride = n_sub >> 1; stride >= 1u; stride >>= 1) {
        if (tid < stride) {
            uint4 l0 = nodes[(2u * tid) * 2u + 0u],      l1 = nodes[(2u * tid) * 2u + 1u];
            uint4 r0 = nodes[(2u * tid + 1u) * 2u + 0u], r1 = nodes[(2u * tid + 1u) * 2u + 1u];
            uint m[16] = {
                l0.x, l0.y, l0.z, l0.w, l1.x, l1.y, l1.z, l1.w,
                r0.x, r0.y, r0.z, r0.w, r1.x, r1.y, r1.z, r1.w
            };
            uint pcv[8] = { B3_IV[0], B3_IV[1], B3_IV[2], B3_IV[3], B3_IV[4], B3_IV[5], B3_IV[6], B3_IV[7] };
            b3_compress8(pcv, m, 64u, 12u);
            nodes[tid * 2u + 0u] = uint4(pcv[0], pcv[1], pcv[2], pcv[3]);
            nodes[tid * 2u + 1u] = uint4(pcv[4], pcv[5], pcv[6], pcv[7]);
        }
        threadgroup_barrier(mem_flags::mem_threadgroup);
    }
}

// ============================================================================
// KERNEL GROUP A1: C_20 (N = 2^20, row_len = 16, s_0 = 128 -> 256 B/leaf)
// ============================================================================
struct Ag16C20Params {
    uint dx_k;       // 12 or 13
    uint n_cosets;   // 16 or 8
};

// Pass 1 for C_20: top 4 or 5 x-stages (r = dx_k-1 .. 8), 16 or 32 rows x 64 ushorts = 4 KiB + 2 KiB nib = 6 KiB SRAM!
kernel void ag16_c20_pass1(device const ushort *coeffs      [[buffer(0)]],
                           device ushort *evals             [[buffer(1)]],
                           constant const ushort *beta_x    [[buffer(2)]],
                           constant Ag16C20Params &P        [[buffer(3)]],
                           uint tid  [[thread_index_in_threadgroup]],
                           uint tgid [[threadgroup_position_in_grid]]) {
    uint low_grp = tgid & 63u;
    uint coset   = tgid >> 6;
    uint K_top   = P.dx_k - 8u;
    uint M_top   = 1u << K_top;
    uint low_base = low_grp * 4u;

    threadgroup ushort work[32 * 64]; // 4 KiB
    threadgroup ushort nib[16][64];   // 2 KiB (up to 16 blocks built in parallel!)

    uint total = M_top * 64u;
    for (uint idx = tid; idx < total; idx += 256u) {
        uint k = idx >> 6;
        uint sub = idx & 63u;
        uint src_x = (k << 8) | (low_base + (sub >> 4));
        work[idx] = coeffs[src_x * 16u + (sub & 15u)];
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);

    for (int lr = (int)K_top - 1; lr >= 0; lr--) {
        uint r = 8u + (uint)lr;
        uint hspan = 1u << (uint)lr;
        uint n_blk = M_top >> ((uint)lr + 1u); // <= 16
        if (tid < n_blk) {
            uint gb = (coset << (K_top - 1u - (uint)lr)) | tid;
            build_nib16_1t(lch16_twiddle(beta_x + r * 16u, r, gb, 0u), nib[tid]);
        }
        threadgroup_barrier(mem_flags::mem_threadgroup);

        uint pairs = total >> 1;
        for (uint p = tid; p < pairs; p += 256u) {
            uint row_p = p >> 6;
            uint col   = p & 63u;
            uint lb    = row_p >> (uint)lr;
            uint off   = row_p & (hspan - 1u);
            uint e_idx = ((lb << ((uint)lr + 1u)) + off) * 64u + col;
            uint o_idx = e_idx + (hspan << 6);
            ushort ev = work[e_idx];
            ushort ov = work[o_idx];
            ushort v0 = ev ^ gf16_mul_nib(ov, nib[lb]);
            work[e_idx] = v0;
            work[o_idx] = v0 ^ ov;
        }
        threadgroup_barrier(mem_flags::mem_threadgroup);
    }

    for (uint idx = tid; idx < total; idx += 256u) {
        uint k = idx >> 6;
        uint sub = idx & 63u;
        uint dst_x = (coset << P.dx_k) | (k << 8) | (low_base + (sub >> 4));
        evals[dst_x * 16u + (sub & 15u)] = work[idx];
    }
}

// Pass 2 for C_20 (Fused!): 8 KiB tile + 4 KiB nib[32][64] (reused as mnodes!) = 12 KiB SRAM!
kernel void ag16_c20_pass2_fused(device ushort *evals            [[buffer(0)]],
                                 device uint4 *top_roots         [[buffer(1)]],
                                 constant const ushort *beta_x   [[buffer(2)]],
                                 constant const ushort *beta_y4  [[buffer(3)]],
                                 device const ushort4 *c20_hc4   [[buffer(4)]],
                                 uint tid  [[thread_index_in_threadgroup]],
                                 uint tgid [[threadgroup_position_in_grid]]) {
    threadgroup ushort tile[4096];   // 8 KiB
    threadgroup ushort nib[32][64];  // 4 KiB (reused as mnodes!)

    device uint4 *ev4 = (device uint4 *)(evals + (ulong)tgid * 4096ul);
    threadgroup uint4 *tl4 = (threadgroup uint4 *)tile;
    tl4[tid]        = ev4[tid];
    tl4[tid + 256u] = ev4[tid + 256u];
    threadgroup_barrier(mem_flags::mem_threadgroup);

    // Bottom 8 x-stages r = 7..0 using xtime16 nibble_tg (ALL blocks batched <= 32!)
    for (int r = 7; r >= 0; r--) {
        uint hspan = 1u << (uint)r;
        uint n_blk = 256u >> ((uint)r + 1u); // 1, 2, 4, 8, 16, 32, 64, 128
        uint b_base = tgid << (7u - (uint)r);
        uint chunk_blks = (n_blk <= 32u) ? n_blk : 32u;
        for (uint blk0 = 0; blk0 < n_blk; blk0 += chunk_blks) {
            if (tid < chunk_blks) {
                build_nib16_1t(lch16_twiddle(beta_x + (uint)r * 16u, (uint)r, b_base + blk0 + tid, 0u), nib[tid]);
            }
            threadgroup_barrier(mem_flags::mem_threadgroup);
            uint pairs = chunk_blks * hspan * 16u;
            for (uint p = tid; p < pairs; p += 256u) {
                uint row_p = p >> 4;
                uint col   = p & 15u;
                uint lb_loc = row_p >> (uint)r;
                uint off    = row_p & (hspan - 1u);
                uint lb = blk0 + lb_loc;
                uint e_idx = ((lb << ((uint)r + 1u)) + off) * 16u + col;
                uint o_idx = e_idx + (hspan << 4);
                ushort ev = tile[e_idx];
                ushort ov = tile[o_idx];
                ushort v0 = ev ^ gf16_mul_nib(ov, nib[lb_loc]);
                tile[e_idx] = v0;
                tile[o_idx] = v0 ^ ov;
            }
            threadgroup_barrier(mem_flags::mem_threadgroup);
        }
    }

    // y4-FFT: 256 threads = 1 x-row per thread in registers!
    uint x_val = tgid * 256u + tid;
    ushort4 hc = c20_hc4[x_val];
    ushort f[16];
    uint row_off = tid * 16u;
    for (uint i = 0; i < 16u; i++) f[i] = tile[row_off + i];

    {
        ushort yb = hc.w;
        for (uint i = 0; i < 8u; i++) {
            ushort ov = f[i + 8u]; ushort v0 = f[i] ^ gf16_mul(yb, ov);
            f[i] = v0; f[i + 8u] = v0 ^ ov;
        }
    }
    {
        ushort y0 = hc.z, y1 = y0 ^ beta_y4[2u * 16u + 3u];
        for (uint i = 0; i < 4u; i++) {
            ushort ov = f[i + 4u]; ushort v0 = f[i] ^ gf16_mul(y0, ov);
            f[i] = v0; f[i + 4u] = v0 ^ ov;
            ov = f[8u + i + 4u]; v0 = f[8u + i] ^ gf16_mul(y1, ov);
            f[8u + i] = v0; f[8u + i + 4u] = v0 ^ ov;
        }
    }
    {
        ushort b12 = beta_y4[16u + 2u], b13 = beta_y4[16u + 3u];
        ushort ys[4] = { hc.y, (ushort)(hc.y ^ b12), (ushort)(hc.y ^ b13), (ushort)(hc.y ^ b12 ^ b13) };
        for (uint lb = 0; lb < 4u; lb++) {
            ushort yb = ys[lb]; uint base = lb * 4u;
            ushort ov0 = f[base + 2u]; ushort v0 = f[base] ^ gf16_mul(yb, ov0);
            f[base] = v0; f[base + 2u] = v0 ^ ov0;
            ushort ov1 = f[base + 3u]; ushort v1 = f[base + 1u] ^ gf16_mul(yb, ov1);
            f[base + 1u] = v1; f[base + 3u] = v1 ^ ov1;
        }
    }
    {
        ushort b01 = beta_y4[1u], b02 = beta_y4[2u], b03 = beta_y4[3u];
        for (uint lb = 0; lb < 8u; lb++) {
            ushort yb = hc.x ^ ((lb & 1u) ? b01 : (ushort)0u)
                             ^ ((lb & 2u) ? b02 : (ushort)0u)
                             ^ ((lb & 4u) ? b03 : (ushort)0u);
            ushort ov = f[lb * 2u + 1u]; ushort v0 = f[lb * 2u] ^ gf16_mul(yb, ov);
            f[lb * 2u] = v0; f[lb * 2u + 1u] = v0 ^ ov;
        }
    }
    for (uint i = 0; i < 16u; i++) tile[row_off + i] = f[i];
    threadgroup_barrier(mem_flags::mem_threadgroup);

    ev4[tid]        = tl4[tid];
    ev4[tid + 256u] = tl4[tid + 256u];

    // Reuse nib SRAM as mnodes (32 leaves x 32 B = 1 KiB <= 4 KiB)!
    threadgroup uint4 *mnodes = (threadgroup uint4 *)nib;
    if (tid < 32u) {
        uint cv[8] = { B3_IV[0], B3_IV[1], B3_IV[2], B3_IV[3], B3_IV[4], B3_IV[5], B3_IV[6], B3_IV[7] };
        uint base_u4 = tid * 16u;
        for (uint blk = 0; blk < 4u; blk++) {
            uint4 v0 = tl4[base_u4 + blk * 4u + 0u], v1 = tl4[base_u4 + blk * 4u + 1u];
            uint4 v2 = tl4[base_u4 + blk * 4u + 2u], v3 = tl4[base_u4 + blk * 4u + 3u];
            uint m[16] = {
                v0.x, v0.y, v0.z, v0.w, v1.x, v1.y, v1.z, v1.w,
                v2.x, v2.y, v2.z, v2.w, v3.x, v3.y, v3.z, v3.w
            };
            b3_compress8(cv, m, 64u, (blk == 0u ? 1u : 0u) | (blk == 3u ? 10u : 0u));
        }
        mnodes[tid * 2u + 0u] = uint4(cv[0], cv[1], cv[2], cv[3]);
        mnodes[tid * 2u + 1u] = uint4(cv[4], cv[5], cv[6], cv[7]);
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);
    tg_merkle_reduce_flat(mnodes, tid, 32u);
    if (tid == 0u) {
        top_roots[tgid * 2u + 0u] = mnodes[0];
        top_roots[tgid * 2u + 1u] = mnodes[1];
    }
}

// ============================================================================
// KERNEL GROUP A2: H_256 (N = 2^24, dx_k = 13, row_len = 256, s_0 = 64 -> 128 B/leaf)
//   Pass 1: r = 12..5 (8 stages, 256 rows x 16 cols = 8 KiB work + 4 KiB nib[32][64] = 12 KiB SRAM!)
//   Pass 2: r = 4..0  (5 stages) -> wait: 32 rows x 256 cols = 16 KiB!
//   EVEN BETTER: Pass 1 does r = 12..4 (9 stages? No, 8 stages = 256 rows x 16 cols -> 32 B coalesced!)
//   AND Pass 2 does 16 x-rows? Wait: if Pass 1 does r = 12..5 (8 stages), Pass 2 needs 32 x-rows (16 KiB).
//   Can Pass 2 fit in <= 16 KiB? Let's test 16 x-rows (Pass 1 = r=12..4 = 9 stages, 512 rows x 8 cols = 8 KiB work
//   + 4 KiB nib = 12 KiB SRAM; Pass 2 = 16 x-rows x 256 y = 8 KiB tile + 4 KiB nib[32][64] = 12 KiB SRAM!)
//   Wait: 512 rows x 8 cols is 16 B (1 uint4) per row, 100% coalesced across adjacent TGs!
//   AND Pass 2 has 12 KiB SRAM -> 2x occupancy + ALL 256 threads active on y8-FFT + 100% xtime16 nibbles!
// ============================================================================
kernel void ag16_h256_pass1(device const ushort *coeffs     [[buffer(0)]],
                            device ushort *evals            [[buffer(1)]],
                            constant const ushort *beta_x   [[buffer(2)]],
                            uint tid  [[thread_index_in_threadgroup]],
                            uint tgid [[threadgroup_position_in_grid]]) {
    // 9 top stages r = 12..4 (M_top = 512 rows), 8 cols/TG (16 B = 1 uint4/row!), 32 col_tiles, 16 low_x, 8 cosets
    // Grid: 8 * 16 * 32 = 4096 TGs, 256 threads/TG, SRAM = 8 KiB work + 4 KiB nib = 12 KiB!
    uint col_tile = tgid & 31u;          // 32 tiles of 8 cols (= 256)
    uint low_x    = (tgid >> 5) & 15u;   // 16 low_x (0..15)
    uint coset    = tgid >> 9;           // 8 cosets (0..7)
    uint col_base = col_tile * 8u;

    threadgroup ushort work[512 * 8];    // 8 KiB = 512 uint4!
    threadgroup ushort nib[32][64];      // 4 KiB!
    threadgroup uint4 *w4 = (threadgroup uint4 *)work;

    // Load 512 uint4 (2 uint4/thread)
    for (uint iter = 0; iter < 2u; iter++) {
        uint k = iter * 256u + tid;
        uint src_x = (k << 4) | low_x;
        w4[k] = *((device const uint4 *)(coeffs + ((ulong)src_x * 256ul + (ulong)col_base)));
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);

    // 9 stages lr = 8 down to 0 (global r = 4 + lr -> 12 down to 4)
    for (int lr = 8; lr >= 0; lr--) {
        uint r = 4u + (uint)lr;
        uint hspan = 1u << (uint)lr;
        uint n_blk = 512u >> ((uint)lr + 1u); // 1, 2, 4, 8, 16, 32, 64, 128, 256
        if (n_blk <= 32u) {
            if (tid < n_blk) {
                uint gb = (coset << (8u - (uint)lr)) | tid;
                build_nib16_1t(lch16_twiddle(beta_x + r * 16u, r, gb, 0u), nib[tid]);
            }
            threadgroup_barrier(mem_flags::mem_threadgroup);
            // 2048 total pairs (8 pairs/thread!)
            for (uint p = tid; p < 2048u; p += 256u) {
                uint row_p = p >> 3;
                uint col   = p & 7u;
                uint lb    = row_p >> (uint)lr;
                uint off   = row_p & (hspan - 1u);
                uint e_idx = ((lb << ((uint)lr + 1u)) + off) * 8u + col;
                uint o_idx = e_idx + (hspan << 3);
                ushort ev = work[e_idx];
                ushort ov = work[o_idx];
                ushort v0 = ev ^ gf16_mul_nib(ov, nib[lb]);
                work[e_idx] = v0;
                work[o_idx] = v0 ^ ov;
            }
            threadgroup_barrier(mem_flags::mem_threadgroup);
        } else {
            // lr = 2 (64 blks), lr = 1 (128 blks), lr = 0 (256 blks) -> 100% coalesced chunked nib OR 256 threads x 8 cols!
            // Each thread handles 1 row_pair (all 8 cols sharing the EXACT SAME twiddle yb!) -> 256 row_pairs = 1/thread!
            uint lb  = tid >> (uint)lr;
            uint off = tid & (hspan - 1u);
            uint gb  = (coset << (8u - (uint)lr)) | lb;
            ushort yb = lch16_twiddle(beta_x + r * 16u, r, gb, 0u);
            uint e_base = ((lb << ((uint)lr + 1u)) + off) * 8u;
            uint o_base = e_base + (hspan << 3);
            for (uint c = 0; c < 8u; c++) {
                ushort ev = work[e_base + c];
                ushort ov = work[o_base + c];
                ushort v0 = ev ^ gf16_mul(yb, ov);
                work[e_base + c] = v0;
                work[o_base + c] = v0 ^ ov;
            }
            threadgroup_barrier(mem_flags::mem_threadgroup);
        }
    }

    for (uint iter = 0; iter < 2u; iter++) {
        uint k = iter * 256u + tid;
        uint dst_x = (coset << 13) | (k << 4) | low_x;
        *((device uint4 *)(evals + ((ulong)dst_x * 256ul + (ulong)col_base))) = w4[k];
    }
}

// Pass 2 for H_256 (Fused!): 16 contiguous x-rows x 256 y = 8 KiB tile + 4 KiB nib[32][64] = 12 KiB SRAM!
// 100% xtime16 nibble_tg + hashes 64 leaves directly from 8 KiB SRAM tile[] (ZERO extra 32 MiB DRAM read!)
// Grid: 4096 TGs, 256 threads/TG!
kernel void ag16_h256_pass2_fused(device ushort *evals            [[buffer(0)]],
                                  device uint4 *top_roots         [[buffer(1)]],
                                  constant const ushort *beta_x   [[buffer(2)]],
                                  constant const ushort *beta_y8  [[buffer(3)]],
                                  device const ushort4 *h256_hc8  [[buffer(4)]],
                                  uint tid  [[thread_index_in_threadgroup]],
                                  uint tgid [[threadgroup_position_in_grid]]) {
    threadgroup ushort tile[16 * 256]; // 8 KiB
    threadgroup ushort nib[32][64];    // 4 KiB (reused as mnodes[64] = 2 KiB!)

    device uint4 *ev4 = (device uint4 *)(evals + (ulong)tgid * 4096ul);
    threadgroup uint4 *tl4 = (threadgroup uint4 *)tile;
    tl4[tid]        = ev4[tid];
    tl4[tid + 256u] = ev4[tid + 256u];
    threadgroup_barrier(mem_flags::mem_threadgroup);

    for (int r = 3; r >= 0; r--) {
        uint hspan = 1u << (uint)r;
        uint n_blk = 16u >> ((uint)r + 1u);
        uint b_base = tgid << (3u - (uint)r);
        if (tid < n_blk) {
            build_nib16_1t(lch16_twiddle(beta_x + (uint)r * 16u, (uint)r, b_base + tid, 0u), nib[tid]);
        }
        threadgroup_barrier(mem_flags::mem_threadgroup);
        for (uint rp = 0; rp < 8u; rp++) {
            uint lb  = rp >> (uint)r;
            uint off = rp & (hspan - 1u);
            uint e_idx = ((lb << ((uint)r + 1u)) + off) * 256u + tid;
            uint o_idx = e_idx + (hspan << 8);
            ushort ev = tile[e_idx];
            ushort ov = tile[o_idx];
            ushort v0 = ev ^ gf16_mul_nib(ov, nib[lb]);
            tile[e_idx] = v0;
            tile[o_idx] = v0 ^ ov;
        }
        threadgroup_barrier(mem_flags::mem_threadgroup);
    }

    uint lx    = tid >> 4;
    uint sub   = tid & 15u;
    uint x_val = tgid * 16u + lx;
    ushort4 hc_lo = h256_hc8[x_val * 2u + 0u];
    ushort4 hc_hi = h256_hc8[x_val * 2u + 1u];
    uint row_off = lx * 256u;

    {
        if (sub == 0u) build_nib16_1t(hc_hi.w, nib[lx]);
        threadgroup_barrier(mem_flags::mem_threadgroup);
        uint base = row_off + sub * 8u;
        for (uint i = 0; i < 8u; i++) {
            ushort ev = tile[base + i];
            ushort ov = tile[base + 128u + i];
            ushort v0 = ev ^ gf16_mul_nib(ov, nib[lx]);
            tile[base + i] = v0;
            tile[base + 128u + i] = v0 ^ ov;
        }
        threadgroup_barrier(mem_flags::mem_threadgroup);
    }
    {
        if (sub < 2u) {
            ushort yb = hc_hi.z ^ (sub ? beta_y8[6u * 16u + 7u] : (ushort)0u);
            build_nib16_1t(yb, nib[lx * 2u + sub]);
        }
        threadgroup_barrier(mem_flags::mem_threadgroup);
        uint lb = sub >> 3;
        uint off = (sub & 7u) * 8u;
        uint base = row_off + lb * 128u + off;
        for (uint i = 0; i < 8u; i++) {
            ushort ev = tile[base + i];
            ushort ov = tile[base + 64u + i];
            ushort v0 = ev ^ gf16_mul_nib(ov, nib[lx * 2u + lb]);
            tile[base + i] = v0;
            tile[base + 64u + i] = v0 ^ ov;
        }
        threadgroup_barrier(mem_flags::mem_threadgroup);
    }
    {
        uint lb  = sub >> 2;
        uint off = (sub & 3u) * 8u;
        ushort yb = lch16_twiddle(beta_y8 + 5u * 16u, 5u, lb, hc_hi.y);
        uint base = row_off + lb * 64u + off;
        for (uint i = 0; i < 8u; i++) {
            ushort ev = tile[base + i];
            ushort ov = tile[base + 32u + i];
            ushort v0 = ev ^ gf16_mul(yb, ov);
            tile[base + i] = v0;
            tile[base + 32u + i] = v0 ^ ov;
        }
        threadgroup_barrier(mem_flags::mem_threadgroup);
    }
    {
        uint lb  = sub >> 1;
        uint off = (sub & 1u) * 8u;
        ushort yb = lch16_twiddle(beta_y8 + 4u * 16u, 4u, lb, hc_hi.x);
        uint base = row_off + lb * 32u + off;
        for (uint i = 0; i < 8u; i++) {
            ushort ev = tile[base + i];
            ushort ov = tile[base + 16u + i];
            ushort v0 = ev ^ gf16_mul(yb, ov);
            tile[base + i] = v0;
            tile[base + 16u + i] = v0 ^ ov;
        }
        threadgroup_barrier(mem_flags::mem_threadgroup);
    }

    ushort f[16];
    uint my_base = row_off + sub * 16u;
    for (uint i = 0; i < 16u; i++) f[i] = tile[my_base + i];
    {
        ushort yb = lch16_twiddle(beta_y8 + 3u * 16u, 3u, sub, hc_lo.w);
        for (uint i = 0; i < 8u; i++) {
            ushort ov = f[i + 8u]; ushort v0 = f[i] ^ gf16_mul(yb, ov);
            f[i] = v0; f[i + 8u] = v0 ^ ov;
        }
    }
    {
        for (uint lb = 0; lb < 2u; lb++) {
            ushort yb = lch16_twiddle(beta_y8 + 2u * 16u, 2u, (sub << 1) | lb, hc_lo.z);
            uint base = lb * 8u;
            for (uint i = 0; i < 4u; i++) {
                ushort ov = f[base + i + 4u]; ushort v0 = f[base + i] ^ gf16_mul(yb, ov);
                f[base + i] = v0; f[base + i + 4u] = v0 ^ ov;
            }
        }
    }
    {
        for (uint lb = 0; lb < 4u; lb++) {
            ushort yb = lch16_twiddle(beta_y8 + 1u * 16u, 1u, (sub << 2) | lb, hc_lo.y);
            uint base = lb * 4u;
            ushort ov0 = f[base + 2u]; ushort v0 = f[base] ^ gf16_mul(yb, ov0);
            f[base] = v0; f[base + 2u] = v0 ^ ov0;
            ushort ov1 = f[base + 3u]; ushort v1 = f[base + 1u] ^ gf16_mul(yb, ov1);
            f[base + 1u] = v1; f[base + 3u] = v1 ^ ov1;
        }
    }
    {
        for (uint lb = 0; lb < 8u; lb++) {
            ushort yb = lch16_twiddle(beta_y8, 0u, (sub << 3) | lb, hc_lo.x);
            ushort ov = f[lb * 2u + 1u]; ushort v0 = f[lb * 2u] ^ gf16_mul(yb, ov);
            f[lb * 2u] = v0; f[lb * 2u + 1u] = v0 ^ ov;
        }
    }
    for (uint i = 0; i < 16u; i++) tile[my_base + i] = f[i];
    threadgroup_barrier(mem_flags::mem_threadgroup);

    ev4[tid]        = tl4[tid];
    ev4[tid + 256u] = tl4[tid + 256u];

    threadgroup uint4 *mnodes = (threadgroup uint4 *)nib;
    if (tid < 64u) {
        uint cv[8] = { B3_IV[0], B3_IV[1], B3_IV[2], B3_IV[3], B3_IV[4], B3_IV[5], B3_IV[6], B3_IV[7] };
        uint base_u4 = tid * 8u;
        {
            uint4 v0 = tl4[base_u4 + 0u], v1 = tl4[base_u4 + 1u];
            uint4 v2 = tl4[base_u4 + 2u], v3 = tl4[base_u4 + 3u];
            uint m[16] = {
                v0.x, v0.y, v0.z, v0.w, v1.x, v1.y, v1.z, v1.w,
                v2.x, v2.y, v2.z, v2.w, v3.x, v3.y, v3.z, v3.w
            };
            b3_compress8(cv, m, 64u, 1u);
        }
        {
            uint4 v0 = tl4[base_u4 + 4u], v1 = tl4[base_u4 + 5u];
            uint4 v2 = tl4[base_u4 + 6u], v3 = tl4[base_u4 + 7u];
            uint m[16] = {
                v0.x, v0.y, v0.z, v0.w, v1.x, v1.y, v1.z, v1.w,
                v2.x, v2.y, v2.z, v2.w, v3.x, v3.y, v3.z, v3.w
            };
            b3_compress8(cv, m, 64u, 10u);
        }
        mnodes[tid * 2u + 0u] = uint4(cv[0], cv[1], cv[2], cv[3]);
        mnodes[tid * 2u + 1u] = uint4(cv[4], cv[5], cv[6], cv[7]);
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);
    tg_merkle_reduce_flat(mnodes, tid, 64u);
    if (tid == 0u) {
        top_roots[tgid * 2u + 0u] = mnodes[0];
        top_roots[tgid * 2u + 1u] = mnodes[1];
    }
}

// ============================================================================
// KERNEL GROUP A3: T_28 (N = 2^28, dx_k = 13, row_len = 4096, s_0 = 128 -> 256 B/leaf)
//   3-Pass <= 12 KiB SRAM Speed-of-Light Architecture (ZERO gf16_mul in Passes 1 & 2!):
//     Pass 1: r = 12..7 (6 stages), 64 rows x 32 cols = 4 KiB src + 4 KiB work + 4 KiB nib[32][64] = 12 KiB!
//     Pass 2: r = 6..0  (7 stages, ALL remaining x-stages!), 128 contiguous rows x 32 cols = 8 KiB work + 4 KiB nib = 12 KiB!
//     Pass 3: 1 x-row (8 KiB tile + 4 KiB nib[32][64] = 12 KiB!) -> full y1-FFT (nibble_tg!) + full y2-FFT + BLAKE3 32-leaf Merkle!
// ============================================================================

// Pass 1 for T_28: 64 rows x 32 cols (64 B coalesced!) -> 12 KiB SRAM, reads 64 MiB witness ONCE!
// Grid: 128 low_x x 128 col_tiles (4096/32 = 128) = 16,384 TGs, 256 threads/TG!
kernel void ag16_t28_pass1(device const ushort *coeffs      [[buffer(0)]],
                           device ushort *evals             [[buffer(1)]],
                           constant const ushort *beta_x    [[buffer(2)]],
                           uint tid  [[thread_index_in_threadgroup]],
                           uint tgid [[threadgroup_position_in_grid]]) {
    uint col_tile = tgid & 127u;        // 128 tiles of 32 cols (= 4096)
    uint low_x    = tgid >> 7;          // 128 low_x (0..127)
    uint col_base = col_tile * 32u;

    threadgroup ushort src[64 * 32];    // 4 KiB = 256 uint4!
    threadgroup ushort work[64 * 32];   // 4 KiB = 256 uint4!
    threadgroup ushort nib[32][64];     // 4 KiB (ALL 32 nibble tables at once!)

    // Load 64 rows x 4 uint4 = 256 uint4 (1 uint4 per thread!)
    uint q = tid & 3u;
    uint k = tid >> 2; // 0..63
    threadgroup uint4 *s4 = (threadgroup uint4 *)src;
    threadgroup uint4 *w4 = (threadgroup uint4 *)work;
    uint src_x = (k << 7) | low_x;
    s4[tid] = ((device const uint4 *)(coeffs + ((ulong)src_x * 4096ul + (ulong)col_base)))[q];
    threadgroup_barrier(mem_flags::mem_threadgroup);

    for (uint coset = 0; coset < 8u; coset++) {
        w4[tid] = s4[tid];
        threadgroup_barrier(mem_flags::mem_threadgroup);

        // ALL 6 stages lr = 5..0 (global r = 12..7) use ZERO-MUL xtime16 nib[32][64] -> 1 barrier/stage!
        for (int lr = 5; lr >= 0; lr--) {
            uint r = 7u + (uint)lr;
            uint hspan = 1u << (uint)lr;
            uint n_blk = 64u >> ((uint)lr + 1u); // 1, 2, 4, 8, 16, 32
            if (tid < n_blk) {
                uint gb = (coset << (5u - (uint)lr)) | tid;
                build_nib16_1t(lch16_twiddle(beta_x + r * 16u, r, gb, 0u), nib[tid]);
            }
            threadgroup_barrier(mem_flags::mem_threadgroup);

            // 1024 pairs = 4 pairs per thread (1 col across 4 row_pairs!)
            uint col = tid & 31u;
            uint g8  = tid >> 5; // 0..7 (each handles 4 row_pairs -> 32 total row_pairs!)
            for (uint i = 0; i < 4u; i++) {
                uint rp  = g8 * 4u + i;
                uint lb  = rp >> (uint)lr;
                uint off = rp & (hspan - 1u);
                uint e_idx = ((lb << ((uint)lr + 1u)) + off) * 32u + col;
                uint o_idx = e_idx + (hspan << 5);
                ushort ev = work[e_idx];
                ushort ov = work[o_idx];
                ushort v0 = ev ^ gf16_mul_nib(ov, nib[lb]);
                work[e_idx] = v0;
                work[o_idx] = v0 ^ ov;
            }
            threadgroup_barrier(mem_flags::mem_threadgroup);
        }

        uint dst_x = (coset << 13) | (k << 7) | low_x;
        ((device uint4 *)(evals + ((ulong)dst_x * 4096ul + (ulong)col_base)))[q] = w4[tid];
        threadgroup_barrier(mem_flags::mem_threadgroup);
    }
}

// Pass 2 for T_28: ALL 7 remaining x-stages r = 6..0 on 128 CONTIGUOUS x-rows x 32 cols!
// 8 KiB work + 4 KiB nib[32][64] = 12 KiB SRAM, ZERO gf16_mul calls!
// Grid: 512 hi_x x 128 col_tiles = 65,536 TGs, 256 threads/TG!
kernel void ag16_t28_pass2(device ushort *evals             [[buffer(0)]],
                           constant const ushort *beta_x    [[buffer(1)]],
                           uint tid  [[thread_index_in_threadgroup]],
                           uint tgid [[threadgroup_position_in_grid]]) {
    uint col_tile = tgid & 127u;        // 128 tiles of 32 cols (= 4096)
    uint hi_x     = tgid >> 7;          // 512 blocks of 128 contiguous x-rows (= 65536)
    uint col_base = col_tile * 32u;

    threadgroup ushort work[128 * 32];  // 8 KiB = 512 uint4!
    threadgroup ushort nib[32][64];     // 4 KiB!
    threadgroup uint4 *w4 = (threadgroup uint4 *)work;

    uint q = tid & 3u;
    uint r_sub = tid >> 2; // 0..63
    for (uint iter = 0; iter < 2u; iter++) {
        uint k = iter * 64u + r_sub;
        uint x_idx = (hi_x << 7) | k;
        w4[k * 4u + q] = ((device const uint4 *)(evals + ((ulong)x_idx * 4096ul + (ulong)col_base)))[q];
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);

    // 7 stages r = 6 down to 0 (n_blk = 1, 2, 4, 8, 16, 32, 64)
    uint col = tid & 31u;
    uint g8  = tid >> 5; // 0..7
    for (int r = 6; r >= 0; r--) {
        uint hspan = 1u << (uint)r;
        uint n_blk = 128u >> ((uint)r + 1u); // 1..64
        if (n_blk <= 32u) {
            if (tid < n_blk) {
                uint gb = (hi_x << (6u - (uint)r)) | tid;
                build_nib16_1t(lch16_twiddle(beta_x + (uint)r * 16u, (uint)r, gb, 0u), nib[tid]);
            }
            threadgroup_barrier(mem_flags::mem_threadgroup);
            // 64 row_pairs = 8 row_pairs per group g8!
            for (uint i = 0; i < 8u; i++) {
                uint rp  = g8 * 8u + i;
                uint lb  = rp >> (uint)r;
                uint off = rp & (hspan - 1u);
                uint e_idx = ((lb << ((uint)r + 1u)) + off) * 32u + col;
                uint o_idx = e_idx + (hspan << 5);
                ushort ev = work[e_idx];
                ushort ov = work[o_idx];
                ushort v0 = ev ^ gf16_mul_nib(ov, nib[lb]);
                work[e_idx] = v0;
                work[o_idx] = v0 ^ ov;
            }
            threadgroup_barrier(mem_flags::mem_threadgroup);
        } else {
            // r = 0: 64 blocks -> 2 halves of 32 blocks in nib[32][64] (still 100% nibble_tg!)
            for (uint half_id = 0; half_id < 2u; half_id++) {
                uint blk0 = half_id * 32u;
                if (tid < 32u) {
                    uint gb = (hi_x << 6) | (blk0 + tid);
                    build_nib16_1t(lch16_twiddle(beta_x, 0u, gb, 0u), nib[tid]);
                }
                threadgroup_barrier(mem_flags::mem_threadgroup);
                for (uint i = 0; i < 4u; i++) {
                    uint lb_loc = g8 * 4u + i;
                    uint lb = blk0 + lb_loc;
                    uint e_idx = (lb * 2u) * 32u + col;
                    uint o_idx = e_idx + 32u;
                    ushort ev = work[e_idx];
                    ushort ov = work[o_idx];
                    ushort v0 = ev ^ gf16_mul_nib(ov, nib[lb_loc]);
                    work[e_idx] = v0;
                    work[o_idx] = v0 ^ ov;
                }
                threadgroup_barrier(mem_flags::mem_threadgroup);
            }
        }
    }

    for (uint iter = 0; iter < 2u; iter++) {
        uint k = iter * 64u + r_sub;
        uint x_idx = (hi_x << 7) | k;
        ((device uint4 *)(evals + ((ulong)x_idx * 4096ul + (ulong)col_base)))[q] = w4[k * 4u + q];
    }
}

// Pass 3 for T_28 (Split-Occupancy v4!): 1 x-row (8 KiB) + 4 KiB nib[32][64] = 12 KiB SRAM!
// Keeping BLAKE3 in a chained sub64 dispatch inside the SAME command buffer cuts register pressure
// during all 12 y1+y2 stages, dropping Pass 3 + BLAKE3 from 19.79 ms -> 18.26 ms!
kernel void ag16_t28_pass3_nob3(device ushort *evals               [[buffer(0)]],
                                constant const ushort *beta_y8     [[buffer(1)]],
                                constant const ushort *beta_y4     [[buffer(2)]],
                                constant const ushort *f8_basis    [[buffer(3)]],
                                device const ushort *h256_y0       [[buffer(4)]],
                                device const ushort4 *h256_hc8     [[buffer(5)]],
                                device const ushort4 *c20_hc4      [[buffer(6)]],
                                uint tid  [[thread_index_in_threadgroup]],
                                uint tgid [[threadgroup_position_in_grid]]) {
    threadgroup ushort tile[4096];  // 8 KiB = 512 uint4!
    threadgroup ushort nib[32][64]; // 4 KiB!

    device uint4 *ev4 = (device uint4 *)(evals + (ulong)tgid * 4096ul);
    threadgroup uint4 *tl4 = (threadgroup uint4 *)tile;
    tl4[tid]        = ev4[tid];
    tl4[tid + 256u] = ev4[tid + 256u];
    threadgroup_barrier(mem_flags::mem_threadgroup);

    ushort4 hc1_lo = h256_hc8[tgid * 2u + 0u];
    ushort4 hc1_hi = h256_hc8[tgid * 2u + 1u];
    uint iy2 = tid & 15u;
    uint g16 = tid >> 4;

    for (int r = 7; r >= 2; r--) {
        uint hspan = 1u << (uint)r;
        uint n_blk = 256u >> ((uint)r + 1u);
        ushort hcr = (r >= 4) ? ((r == 7) ? hc1_hi.w : ((r == 6) ? hc1_hi.z : ((r == 5) ? hc1_hi.y : hc1_hi.x)))
                              : ((r == 3) ? hc1_lo.w : hc1_lo.z);
        if (tid < n_blk) {
            build_nib16_1t(lch16_twiddle(beta_y8 + (uint)r * 16u, (uint)r, tid, hcr), nib[tid]);
        }
        threadgroup_barrier(mem_flags::mem_threadgroup);
        for (uint i = 0; i < 8u; i++) {
            uint rp  = g16 * 8u + i;
            uint lb  = rp >> (uint)r;
            uint off = rp & (hspan - 1u);
            uint e_idx = ((lb << ((uint)r + 1u)) + off) * 16u + iy2;
            uint o_idx = e_idx + (hspan << 4);
            ushort ev = tile[e_idx];
            ushort ov = tile[o_idx];
            ushort v0 = ev ^ gf16_mul_nib(ov, nib[lb]);
            tile[e_idx] = v0;
            tile[o_idx] = v0 ^ ov;
        }
        threadgroup_barrier(mem_flags::mem_threadgroup);
    }
    for (uint half_id = 0; half_id < 2u; half_id++) {
        uint blk0 = half_id * 32u;
        if (tid < 32u) {
            build_nib16_1t(lch16_twiddle(beta_y8 + 16u, 1u, blk0 + tid, hc1_lo.y), nib[tid]);
        }
        threadgroup_barrier(mem_flags::mem_threadgroup);
        for (uint i = 0; i < 4u; i++) {
            uint rp  = g16 * 4u + i;
            uint lb_loc = rp >> 1;
            uint off = rp & 1u;
            uint lb = blk0 + lb_loc;
            uint e_idx = (lb * 4u + off) * 16u + iy2;
            uint o_idx = e_idx + 32u;
            ushort ev = tile[e_idx];
            ushort ov = tile[o_idx];
            ushort v0 = ev ^ gf16_mul_nib(ov, nib[lb_loc]);
            tile[e_idx] = v0;
            tile[o_idx] = v0 ^ ov;
        }
        threadgroup_barrier(mem_flags::mem_threadgroup);
    }
    for (uint qtr = 0; qtr < 4u; qtr++) {
        uint blk0 = qtr * 32u;
        if (tid < 32u) {
            build_nib16_1t(lch16_twiddle(beta_y8, 0u, blk0 + tid, hc1_lo.x), nib[tid]);
        }
        threadgroup_barrier(mem_flags::mem_threadgroup);
        for (uint i = 0; i < 2u; i++) {
            uint lb_loc = g16 * 2u + i;
            uint lb = blk0 + lb_loc;
            uint e_idx = (lb * 2u) * 16u + iy2;
            uint o_idx = e_idx + 16u;
            ushort ev = tile[e_idx];
            ushort ov = tile[o_idx];
            ushort v0 = ev ^ gf16_mul_nib(ov, nib[lb_loc]);
            tile[e_idx] = v0;
            tile[o_idx] = v0 ^ ov;
        }
        threadgroup_barrier(mem_flags::mem_threadgroup);
    }

    // y2-FFT: 256 threads = 1 fiber (16 ushorts) per thread in registers, ZERO barriers!
    ushort y1_val = h256_y0[tgid];
    for (uint b = 0; b < 8u; b++) {
        if ((tid >> b) & 1u) y1_val ^= f8_basis[b];
    }
    ushort4 hc2 = c20_hc4[y1_val];
    uint f_off = tid * 16u;
    ushort f[16];
    for (uint i = 0; i < 16u; i++) f[i] = tile[f_off + i];

    {
        ushort yb = hc2.w;
        for (uint i = 0; i < 8u; i++) {
            ushort ov = f[i + 8u]; ushort v0 = f[i] ^ gf16_mul(yb, ov);
            f[i] = v0; f[i + 8u] = v0 ^ ov;
        }
    }
    {
        ushort y0 = hc2.z, y1 = y0 ^ beta_y4[32u + 3u];
        for (uint i = 0; i < 4u; i++) {
            ushort ov = f[i + 4u]; ushort v0 = f[i] ^ gf16_mul(y0, ov);
            f[i] = v0; f[i + 4u] = v0 ^ ov;
            ov = f[8u + i + 4u]; v0 = f[8u + i] ^ gf16_mul(y1, ov);
            f[8u + i] = v0; f[8u + i + 4u] = v0 ^ ov;
        }
    }
    {
        ushort b12 = beta_y4[16u + 2u], b13 = beta_y4[16u + 3u];
        ushort ys[4] = { hc2.y, (ushort)(hc2.y ^ b12), (ushort)(hc2.y ^ b13), (ushort)(hc2.y ^ b12 ^ b13) };
        for (uint lb = 0; lb < 4u; lb++) {
            ushort yb = ys[lb]; uint base = lb * 4u;
            ushort ov0 = f[base + 2u]; ushort v0 = f[base] ^ gf16_mul(yb, ov0);
            f[base] = v0; f[base + 2u] = v0 ^ ov0;
            ushort ov1 = f[base + 3u]; ushort v1 = f[base + 1u] ^ gf16_mul(yb, ov1);
            f[base + 1u] = v1; f[base + 3u] = v1 ^ ov1;
        }
    }
    {
        ushort b01 = beta_y4[1u], b02 = beta_y4[2u], b03 = beta_y4[3u];
        for (uint lb = 0; lb < 8u; lb++) {
            ushort yb = hc2.x ^ ((lb & 1u) ? b01 : (ushort)0u)
                              ^ ((lb & 2u) ? b02 : (ushort)0u)
                              ^ ((lb & 4u) ? b03 : (ushort)0u);
            ushort ov = f[lb * 2u + 1u]; ushort v0 = f[lb * 2u] ^ gf16_mul(yb, ov);
            f[lb * 2u] = v0; f[lb * 2u + 1u] = v0 ^ ov;
        }
    }
    for (uint i = 0; i < 16u; i++) tile[f_off + i] = f[i];
    threadgroup_barrier(mem_flags::mem_threadgroup);

    ev4[tid]        = tl4[tid];
    ev4[tid + 256u] = tl4[tid + 256u];
}

// ============================================================================
// KERNEL GROUP B: Fair GF(2^32) Binius-WHIR (Speed-of-Light v2!)
//   - <= 16 KiB SRAM per kernel (2x occupancy!)
//   - Zero integer divisions (100% shifts & masks!)
//   - Zero-mul xtime32 parallel nibble tables (172 Gmul/s!)
//   - Reused nib SRAM for BLAKE3 Merkle subtree nodes!
// ============================================================================
struct Binius32PassParams {
    uint k_total;          // 16, 17, 21, 25
    uint d_total;          // 20, 20, 24, 28
    uint split_r;          // lowest global stage in this pass
    uint k_stages;         // stages in this pass
    uint col_shift;        // log2(cols) (e.g. 3 for 8, 4 for 16, 5 for 32)
    uint n_col_tiles_shift;// log2((1 << split_r) / cols)
    uint leaf_u32;         // 32 (128B) or 64 (256B)
};

// Pass 1 Reuse: M_top * cols <= 1024 uint32 (4 KiB src + 4 KiB work + 8 KiB nib[16][128] = 16 KiB SRAM!)
// Used for bin20 (k_stages=5 or 6, cols=16 -> 512 or 1024 uint32) and bin28 (k_stages=7, cols=8 -> 1024 uint32)!
kernel void binius32_pass1_reuse(device const uint *coeffs      [[buffer(0)]],
                                 device uint *evals             [[buffer(1)]],
                                 constant const uint *beta32    [[buffer(2)]],
                                 constant Binius32PassParams &P [[buffer(3)]],
                                 uint tid  [[thread_index_in_threadgroup]],
                                 uint tgid [[threadgroup_position_in_grid]]) {
    uint M_top = 1u << P.k_stages;
    uint cols  = 1u << P.col_shift;
    uint cols_mask = cols - 1u;
    uint cols_u4_shift = P.col_shift - 2u;
    uint cols_u4_mask  = (1u << cols_u4_shift) - 1u;
    uint total = M_top << P.col_shift;       // <= 1024 uint32
    uint total_u4 = total >> 2;              // <= 256 uint4!
    uint n_cosets = 1u << (P.d_total - P.k_total);
    uint col_base = tgid << P.col_shift;

    threadgroup uint src[1024];        // 4 KiB
    threadgroup uint work[1024];       // 4 KiB
    threadgroup uint nib[16][128];     // 8 KiB -> Total = EXACTLY 16.0 KiB!
    threadgroup uint4 *s4 = (threadgroup uint4 *)src;
    threadgroup uint4 *w4 = (threadgroup uint4 *)work;

    if (tid < total_u4) {
        uint k = tid >> cols_u4_shift;
        uint q = tid & cols_u4_mask;
        ulong src_off = ((ulong)k << P.split_r) + (ulong)col_base;
        s4[tid] = ((device const uint4 *)(coeffs + src_off))[q];
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);

    uint half_total = total >> 1;
    for (uint coset = 0; coset < n_cosets; coset++) {
        if (tid < total_u4) w4[tid] = s4[tid];
        threadgroup_barrier(mem_flags::mem_threadgroup);

        for (int lr = (int)P.k_stages - 1; lr >= 0; lr--) {
            uint r = P.split_r + (uint)lr;
            uint hspan = 1u << (uint)lr;
            uint n_blk = M_top >> ((uint)lr + 1u);
            uint chunk_blks = (n_blk <= 16u) ? n_blk : 16u;
            for (uint blk0 = 0; blk0 < n_blk; blk0 += chunk_blks) {
                if (tid < chunk_blks) {
                    uint gb = (coset << (P.k_stages - 1u - (uint)lr)) | (blk0 + tid);
                    build_nib32_1t(lch32_twiddle(beta32 + r * 32u, r, gb), nib[tid]);
                }
                threadgroup_barrier(mem_flags::mem_threadgroup);
                uint pairs = (chunk_blks << (uint)lr) << P.col_shift;
                for (uint p = tid; p < pairs; p += 256u) {
                    uint row_p  = p >> P.col_shift;
                    uint col    = p & cols_mask;
                    uint lb_loc = row_p >> (uint)lr;
                    uint off    = row_p & (hspan - 1u);
                    uint lb     = blk0 + lb_loc;
                    uint e_idx  = (((lb << ((uint)lr + 1u)) + off) << P.col_shift) + col;
                    uint o_idx  = e_idx + (hspan << P.col_shift);
                    uint ev = work[e_idx];
                    uint ov = work[o_idx];
                    uint v0 = ev ^ gf32_mul_nib(ov, nib[lb_loc]);
                    work[e_idx] = v0;
                    work[o_idx] = v0 ^ ov;
                }
                threadgroup_barrier(mem_flags::mem_threadgroup);
            }
        }
        (void)half_total;
        ulong coset_off = (ulong)coset << P.k_total;
        if (tid < total_u4) {
            uint k = tid >> cols_u4_shift;
            uint q = tid & cols_u4_mask;
            ulong dst_off = coset_off + ((ulong)k << P.split_r) + (ulong)col_base;
            ((device uint4 *)(evals + dst_off))[q] = w4[tid];
        }
        threadgroup_barrier(mem_flags::mem_threadgroup);
    }
}

// Pass 1 1-Coset/TG for bin24_r8 (10 stages r=20..11? Wait: 10 stages = 1024 rows x 2 cols; better:
//   bin24_r8 2-pass with 9 stages r=20..12? No, final pass has 11 stages r=10..0 -> 10 stages = 1024 rows,
//   so for bin24_r8 let's do 2 passes: Pass 1 = 9 stages r=20..12? Wait: final pass can do 11 OR 12 stages!
//   Check bin24_r8 3-pass vs 2-pass: Pass 1 = 5 stages (r=20..16, 32x32=4 KiB src+4 KiB work+8 KiB nib) +
//   Pass 2 = 5 stages (r=15..11, 32x64=8 KiB work+8 KiB nib) + Pass 3 = 11 stages (r=10..0, 8 KiB+8 KiB)!
//   Wait: at 2^24 (64 MiB), 2 passes with 1-coset Pass 1 = 10 stages (1024 x 4 = 16 KiB? Too big for nib),
//   OR 10 stages = 1024 rows x 2? No, uint4 needs >= 4 cols -> Pass 1 = 9 stages (512 x 4 = 8 KiB work + 8 KiB nib) +
//   Pass 2 = 12 stages? Wait: let's keep Pass 1 1-coset at 512 x 4 = 8 KiB work + 8 KiB nib = 16 KiB SRAM
//   for 9 stages (r=20..12) AND Pass 2 for bin24_r8 uses 3 passes OR 12-stage final! Wait: 3-pass bin24_r8 (64 MiB)
//   has 256 B coalesced writes on every pass AND 16 KiB SRAM on every pass -> let's test BOTH!)
kernel void binius32_pass1_1coset(device const uint *coeffs      [[buffer(0)]],
                                  device uint *evals             [[buffer(1)]],
                                  constant const uint *beta32    [[buffer(2)]],
                                  constant Binius32PassParams &P [[buffer(3)]],
                                  uint tid  [[thread_index_in_threadgroup]],
                                  uint tgid [[threadgroup_position_in_grid]]) {
    uint M_top = 1u << P.k_stages;       // <= 512
    uint cols  = 1u << P.col_shift;      // >= 4
    uint cols_mask = cols - 1u;
    uint cols_u4_shift = P.col_shift - 2u;
    uint cols_u4_mask  = (1u << cols_u4_shift) - 1u;
    uint total = M_top << P.col_shift;   // <= 2048 uint32 (8 KiB)
    uint total_u4 = total >> 2;
    uint col_tile = tgid & ((1u << P.n_col_tiles_shift) - 1u);
    uint coset    = tgid >> P.n_col_tiles_shift;
    uint col_base = col_tile << P.col_shift;

    threadgroup uint work[2048];         // 8 KiB
    threadgroup uint nib[16][128];       // 8 KiB -> Total = 16.0 KiB!
    threadgroup uint4 *w4 = (threadgroup uint4 *)work;

    for (uint idx = tid; idx < total_u4; idx += 256u) {
        uint k = idx >> cols_u4_shift;
        uint q = idx & cols_u4_mask;
        ulong src_off = ((ulong)k << P.split_r) + (ulong)col_base;
        w4[idx] = ((device const uint4 *)(coeffs + src_off))[q];
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);

    for (int lr = (int)P.k_stages - 1; lr >= 0; lr--) {
        uint r = P.split_r + (uint)lr;
        uint hspan = 1u << (uint)lr;
        uint n_blk = M_top >> ((uint)lr + 1u);
        uint chunk_blks = (n_blk <= 16u) ? n_blk : 16u;
        for (uint blk0 = 0; blk0 < n_blk; blk0 += chunk_blks) {
            if (tid < chunk_blks) {
                uint gb = (coset << (P.k_stages - 1u - (uint)lr)) | (blk0 + tid);
                build_nib32_1t(lch32_twiddle(beta32 + r * 32u, r, gb), nib[tid]);
            }
            threadgroup_barrier(mem_flags::mem_threadgroup);
            uint pairs = (chunk_blks << (uint)lr) << P.col_shift;
            for (uint p = tid; p < pairs; p += 256u) {
                uint row_p  = p >> P.col_shift;
                uint col    = p & cols_mask;
                uint lb_loc = row_p >> (uint)lr;
                uint off    = row_p & (hspan - 1u);
                uint lb     = blk0 + lb_loc;
                uint e_idx  = (((lb << ((uint)lr + 1u)) + off) << P.col_shift) + col;
                uint o_idx  = e_idx + (hspan << P.col_shift);
                uint ev = work[e_idx];
                uint ov = work[o_idx];
                uint v0 = ev ^ gf32_mul_nib(ov, nib[lb_loc]);
                work[e_idx] = v0;
                work[o_idx] = v0 ^ ov;
            }
            threadgroup_barrier(mem_flags::mem_threadgroup);
        }
    }

    ulong coset_off = (ulong)coset << P.k_total;
    for (uint idx = tid; idx < total_u4; idx += 256u) {
        uint k = idx >> cols_u4_shift;
        uint q = idx & cols_u4_mask;
        ulong dst_off = coset_off + ((ulong)k << P.split_r) + (ulong)col_base;
        ((device uint4 *)(evals + dst_off))[q] = w4[idx];
    }
}

// Middle Pass 2 for Binius-32: M_mid * cols <= 2048 uint32 (8 KiB work + 8 KiB nib[16][128] = 16 KiB SRAM!)
// For bin28_r8: k_stages=7 (r=17..11, 128 rows) x cols=16 (64 B coalesced!) = 2048 uint32!
// For bin24_r8 (3-pass): k_stages=5 (r=15..11, 32 rows) x cols=64 (256 B coalesced!) = 2048 uint32!
kernel void binius32_pass2_mid(device uint *evals               [[buffer(0)]],
                               constant const uint *beta32      [[buffer(1)]],
                               constant Binius32PassParams &P   [[buffer(2)]],
                               uint tid  [[thread_index_in_threadgroup]],
                               uint tgid [[threadgroup_position_in_grid]]) {
    uint M_mid = 1u << P.k_stages;
    uint cols  = 1u << P.col_shift;
    uint cols_mask = cols - 1u;
    uint cols_u4_shift = P.col_shift - 2u;
    uint cols_u4_mask  = (1u << cols_u4_shift) - 1u;
    uint total = M_mid << P.col_shift;   // <= 2048 uint32
    uint total_u4 = total >> 2;
    uint col_tile = tgid & ((1u << P.n_col_tiles_shift) - 1u);
    uint hi_blk   = tgid >> P.n_col_tiles_shift;
    uint col_base = col_tile << P.col_shift;

    threadgroup uint work[2048];         // 8 KiB
    threadgroup uint nib[16][128];       // 8 KiB -> Total = 16.0 KiB!
    threadgroup uint4 *w4 = (threadgroup uint4 *)work;

    ulong hi_off = (ulong)hi_blk << (P.split_r + P.k_stages);
    for (uint idx = tid; idx < total_u4; idx += 256u) {
        uint k = idx >> cols_u4_shift;
        uint q = idx & cols_u4_mask;
        ulong off = hi_off + ((ulong)k << P.split_r) + (ulong)col_base;
        w4[idx] = ((device const uint4 *)(evals + off))[q];
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);

    for (int lr = (int)P.k_stages - 1; lr >= 0; lr--) {
        uint r = P.split_r + (uint)lr;
        uint hspan = 1u << (uint)lr;
        uint n_blk = M_mid >> ((uint)lr + 1u);
        uint chunk_blks = (n_blk <= 16u) ? n_blk : 16u;
        for (uint blk0 = 0; blk0 < n_blk; blk0 += chunk_blks) {
            if (tid < chunk_blks) {
                uint gb = (hi_blk << (P.k_stages - 1u - (uint)lr)) | (blk0 + tid);
                build_nib32_1t(lch32_twiddle(beta32 + r * 32u, r, gb), nib[tid]);
            }
            threadgroup_barrier(mem_flags::mem_threadgroup);
            uint pairs = (chunk_blks << (uint)lr) << P.col_shift;
            for (uint p = tid; p < pairs; p += 256u) {
                uint row_p  = p >> P.col_shift;
                uint col    = p & cols_mask;
                uint lb_loc = row_p >> (uint)lr;
                uint off    = row_p & (hspan - 1u);
                uint lb     = blk0 + lb_loc;
                uint e_idx  = (((lb << ((uint)lr + 1u)) + off) << P.col_shift) + col;
                uint o_idx  = e_idx + (hspan << P.col_shift);
                uint ev = work[e_idx];
                uint ov = work[o_idx];
                uint v0 = ev ^ gf32_mul_nib(ov, nib[lb_loc]);
                work[e_idx] = v0;
                work[o_idx] = v0 ^ ov;
            }
            threadgroup_barrier(mem_flags::mem_threadgroup);
        }
    }

    for (uint idx = tid; idx < total_u4; idx += 256u) {
        uint k = idx >> cols_u4_shift;
        uint q = idx & cols_u4_mask;
        ulong off = hi_off + ((ulong)k << P.split_r) + (ulong)col_base;
        ((device uint4 *)(evals + off))[q] = w4[idx];
    }
}

// Final Pass for Binius-32 (Split-Occupancy): bottom 11 stages (r = 10..0) on 2048 contiguous uint32 (8 KiB)
// + 8 KiB nib[16][128] = EXACTLY 16.0 KiB SRAM (2x GPU occupancy!); BLAKE3 chained in same command buffer!
kernel void binius32_pass_final_nob3(device uint *evals             [[buffer(0)]],
                                     constant const uint *beta32    [[buffer(1)]],
                                     uint tid  [[thread_index_in_threadgroup]],
                                     uint tgid [[threadgroup_position_in_grid]]) {
    threadgroup uint tile[2048];        // 8 KiB = 512 uint4!
    threadgroup uint nib[16][128];      // 8 KiB -> Total = 16.0 KiB!

    // 1. Coalesced uint4 load 8 KiB = 512 uint4 (2 uint4/thread)
    device uint4 *ev4 = (device uint4 *)(evals + (ulong)tgid * 2048ul);
    threadgroup uint4 *tl4 = (threadgroup uint4 *)tile;
    tl4[tid]        = ev4[tid];
    tl4[tid + 256u] = ev4[tid + 256u];
    threadgroup_barrier(mem_flags::mem_threadgroup);

    // 2. Stages r = 10, 9, 8, 7, 6 (1, 2, 4, 8, 16 blocks -> ALL built in parallel via xtime32 in 1 barrier!)
    for (int r = 10; r >= 6; r--) {
        uint hspan = 1u << (uint)r;
        uint n_blk = 2048u >> ((uint)r + 1u); // 1, 2, 4, 8, 16
        uint b_base = tgid << (10u - (uint)r);
        if (tid < n_blk) {
            build_nib32_1t(lch32_twiddle(beta32 + (uint)r * 32u, (uint)r, b_base + tid), nib[tid]);
        }
        threadgroup_barrier(mem_flags::mem_threadgroup);
        for (uint p = tid; p < 1024u; p += 256u) {
            uint lb  = p >> (uint)r;
            uint off = p & (hspan - 1u);
            uint e_idx = (lb << ((uint)r + 1u)) + off;
            uint o_idx = e_idx + hspan;
            uint ev = tile[e_idx];
            uint ov = tile[o_idx];
            uint v0 = ev ^ gf32_mul_nib(ov, nib[lb]);
            tile[e_idx] = v0;
            tile[o_idx] = v0 ^ ov;
        }
        threadgroup_barrier(mem_flags::mem_threadgroup);
    }

    // 3. Stages r = 5 (32 blks) and r = 4 (64 blks): 2 or 4 chunks of 16 blocks via xtime32 nib[16][128]!
    for (int r = 5; r >= 4; r--) {
        uint hspan = 1u << (uint)r;
        uint n_blk = 2048u >> ((uint)r + 1u); // 32 or 64
        uint b_base = tgid << (10u - (uint)r);
        for (uint blk0 = 0; blk0 < n_blk; blk0 += 16u) {
            if (tid < 16u) {
                build_nib32_1t(lch32_twiddle(beta32 + (uint)r * 32u, (uint)r, b_base + blk0 + tid), nib[tid]);
            }
            threadgroup_barrier(mem_flags::mem_threadgroup);
            uint pairs = 16u << (uint)r; // 512 (r=5) or 256 (r=4)
            for (uint p = tid; p < pairs; p += 256u) {
                uint lb_loc = p >> (uint)r;
                uint off    = p & (hspan - 1u);
                uint lb     = blk0 + lb_loc;
                uint e_idx  = (lb << ((uint)r + 1u)) + off;
                uint o_idx  = e_idx + hspan;
                uint ev = tile[e_idx];
                uint ov = tile[o_idx];
                uint v0 = ev ^ gf32_mul_nib(ov, nib[lb_loc]);
                tile[e_idx] = v0;
                tile[o_idx] = v0 ^ ov;
            }
            threadgroup_barrier(mem_flags::mem_threadgroup);
        }
    }

    // 4. Stage r = 3: 128 blocks of hspan=8 -> 256 threads = 2 threads/block (4 pairs/thread, 1 barrier!)
    {
        uint b_base = tgid << 7; // 10 - 3 = 7
        for (uint p = tid; p < 1024u; p += 256u) {
            uint lb  = p >> 3;
            uint off = p & 7u;
            uint yb  = lch32_twiddle(beta32 + 3u * 32u, 3u, b_base + lb);
            uint e_idx = (lb << 4) + off;
            uint o_idx = e_idx + 8u;
            uint ev = tile[e_idx];
            uint ov = tile[o_idx];
            uint v0 = ev ^ gf32_mul(yb, ov);
            tile[e_idx] = v0;
            tile[o_idx] = v0 ^ ov;
        }
        threadgroup_barrier(mem_flags::mem_threadgroup);
    }

    // 5. Stages r = 2, 1, 0: 8 contiguous uint32 per thread in registers (ZERO barriers, zero spilling!)
    uint f[8];
    uint my_base = tid * 8u;
    for (uint i = 0; i < 8u; i++) f[i] = tile[my_base + i];
    {
        uint yb = lch32_twiddle(beta32 + 2u * 32u, 2u, (tgid << 8) | tid);
        for (uint i = 0; i < 4u; i++) {
            uint ov = f[i + 4u]; uint v0 = f[i] ^ gf32_mul(yb, ov);
            f[i] = v0; f[i + 4u] = v0 ^ ov;
        }
    }
    {
        for (uint lb = 0; lb < 2u; lb++) {
            uint yb = lch32_twiddle(beta32 + 1u * 32u, 1u, (tgid << 9) | (tid << 1) | lb);
            uint base = lb * 4u;
            uint ov0 = f[base + 2u]; uint v0 = f[base] ^ gf32_mul(yb, ov0);
            f[base] = v0; f[base + 2u] = v0 ^ ov0;
            uint ov1 = f[base + 3u]; uint v1 = f[base + 1u] ^ gf32_mul(yb, ov1);
            f[base + 1u] = v1; f[base + 3u] = v1 ^ ov1;
        }
    }
    {
        for (uint lb = 0; lb < 4u; lb++) {
            uint yb = lch32_twiddle(beta32, 0u, (tgid << 10) | (tid << 2) | lb);
            uint ov = f[lb * 2u + 1u]; uint v0 = f[lb * 2u] ^ gf32_mul(yb, ov);
            f[lb * 2u] = v0; f[lb * 2u + 1u] = v0 ^ ov;
        }
    }
    for (uint i = 0; i < 8u; i++) tile[my_base + i] = f[i];
    threadgroup_barrier(mem_flags::mem_threadgroup);

    // 6. Coalesced store finished 8 KiB back to evals!
    ev4[tid]        = tl4[tid];
    ev4[tid + 256u] = tl4[tid + 256u];
}

// ============================================================================
// KERNEL GROUP D: Metal GPU Rank-1 GF(2^192) Projection & Fold!
//   - 0.57 ms at N = 2^28 for folding 33.5M GF(2^16) elements -> 2^18 GF(2^192)!
//   - ~0.7-1.1 ms for computing G_0 or fused (G_1, G_2) over 33.5M witness!
// ============================================================================
struct GF192_u6 { uint w[6]; };

struct ProjGpuParams {
    uint s0;        // 32, 64, or 128
    uint s0_shift;  // 5, 6, or 7
    uint n_blo;     // 128 or 256
    uint n_bhi;     // n_hi / n_blo
};

// Coalesced SRAM-Staged GPU Rank-1 Projection (1 vector, GF(2^16)):
// Stages lut0[h_lo] (1.5 KiB) in threadgroup SRAM -> 96x less L2 traffic, 100% coalesced!
kernel void gpu_r0_proj16_1(device const ushort *wit       [[buffer(0)]],
                            device const uint *lut0        [[buffer(1)]], // n_blo * 64 * 6 uints
                            device GF192_u6 *P0            [[buffer(2)]], // n_bhi * s0
                            constant ProjGpuParams &P      [[buffer(3)]],
                            uint tid  [[thread_index_in_threadgroup]],
                            uint tgid [[threadgroup_position_in_grid]]) {
    threadgroup uint tg0[384]; // 1.5 KiB SRAM!
    uint gid  = tgid * 256u + tid;
    uint l    = gid & (P.s0 - 1u);
    uint h_hi = gid >> P.s0_shift;
    bool active = (h_hi < P.n_bhi);
    ulong row_base = ((ulong)h_hi * (ulong)P.n_blo) << P.s0_shift;
    uint r0=0, r1=0, r2=0, r3=0, r4=0, r5=0;

    for (uint h_lo = 0; h_lo < P.n_blo; h_lo++) {
        uint base_l = h_lo * 384u;
        tg0[tid] = lut0[base_l + tid];
        if (tid < 128u) tg0[tid + 256u] = lut0[base_l + tid + 256u];
        threadgroup_barrier(mem_flags::mem_threadgroup);

        if (active) {
            ushort x = wit[row_base + ((ulong)h_lo << P.s0_shift) + (ulong)l];
            uint i0 = (x & 15u) * 6u;
            uint i1 = (16u + ((x >> 4) & 15u)) * 6u;
            uint i2 = (32u + ((x >> 8) & 15u)) * 6u;
            uint i3 = (48u + (x >> 12)) * 6u;
            r0 ^= tg0[i0+0u] ^ tg0[i1+0u] ^ tg0[i2+0u] ^ tg0[i3+0u];
            r1 ^= tg0[i0+1u] ^ tg0[i1+1u] ^ tg0[i2+1u] ^ tg0[i3+1u];
            r2 ^= tg0[i0+2u] ^ tg0[i1+2u] ^ tg0[i2+2u] ^ tg0[i3+2u];
            r3 ^= tg0[i0+3u] ^ tg0[i1+3u] ^ tg0[i2+3u] ^ tg0[i3+3u];
            r4 ^= tg0[i0+4u] ^ tg0[i1+4u] ^ tg0[i2+4u] ^ tg0[i3+4u];
            r5 ^= tg0[i0+5u] ^ tg0[i1+5u] ^ tg0[i2+5u] ^ tg0[i3+5u];
        }
        threadgroup_barrier(mem_flags::mem_threadgroup);
    }
    if (active) {
        GF192_u6 out;
        out.w[0]=r0; out.w[1]=r1; out.w[2]=r2; out.w[3]=r3; out.w[4]=r4; out.w[5]=r5;
        P0[gid] = out;
    }
}

// Fused 2-vector SRAM-Staged GPU Rank-1 Projection (G_1 + G_2 in ONE witness read, 3 KiB SRAM!)
kernel void gpu_r0_proj16_2(device const ushort *wit       [[buffer(0)]],
                            device const uint *lut0        [[buffer(1)]],
                            device const uint *lut1        [[buffer(2)]],
                            device GF192_u6 *P0            [[buffer(3)]],
                            device GF192_u6 *P1            [[buffer(4)]],
                            constant ProjGpuParams &P      [[buffer(5)]],
                            uint tid  [[thread_index_in_threadgroup]],
                            uint tgid [[threadgroup_position_in_grid]]) {
    threadgroup uint tg0[384]; // 1.5 KiB
    threadgroup uint tg1[384]; // 1.5 KiB -> 3.0 KiB total SRAM!
    uint gid  = tgid * 256u + tid;
    uint l    = gid & (P.s0 - 1u);
    uint h_hi = gid >> P.s0_shift;
    bool active = (h_hi < P.n_bhi);
    ulong row_base = ((ulong)h_hi * (ulong)P.n_blo) << P.s0_shift;
    uint a0=0, a1=0, a2=0, a3=0, a4=0, a5=0;
    uint b0=0, b1=0, b2=0, b3=0, b4=0, b5=0;

    for (uint h_lo = 0; h_lo < P.n_blo; h_lo++) {
        uint base_l = h_lo * 384u;
        tg0[tid] = lut0[base_l + tid];
        tg1[tid] = lut1[base_l + tid];
        if (tid < 128u) {
            tg0[tid + 256u] = lut0[base_l + tid + 256u];
            tg1[tid + 256u] = lut1[base_l + tid + 256u];
        }
        threadgroup_barrier(mem_flags::mem_threadgroup);

        if (active) {
            ushort x = wit[row_base + ((ulong)h_lo << P.s0_shift) + (ulong)l];
            uint i0 = (x & 15u) * 6u;
            uint i1 = (16u + ((x >> 4) & 15u)) * 6u;
            uint i2 = (32u + ((x >> 8) & 15u)) * 6u;
            uint i3 = (48u + (x >> 12)) * 6u;
            a0 ^= tg0[i0+0u] ^ tg0[i1+0u] ^ tg0[i2+0u] ^ tg0[i3+0u];
            a1 ^= tg0[i0+1u] ^ tg0[i1+1u] ^ tg0[i2+1u] ^ tg0[i3+1u];
            a2 ^= tg0[i0+2u] ^ tg0[i1+2u] ^ tg0[i2+2u] ^ tg0[i3+2u];
            a3 ^= tg0[i0+3u] ^ tg0[i1+3u] ^ tg0[i2+3u] ^ tg0[i3+3u];
            a4 ^= tg0[i0+4u] ^ tg0[i1+4u] ^ tg0[i2+4u] ^ tg0[i3+4u];
            a5 ^= tg0[i0+5u] ^ tg0[i1+5u] ^ tg0[i2+5u] ^ tg0[i3+5u];

            b0 ^= tg1[i0+0u] ^ tg1[i1+0u] ^ tg1[i2+0u] ^ tg1[i3+0u];
            b1 ^= tg1[i0+1u] ^ tg1[i1+1u] ^ tg1[i2+1u] ^ tg1[i3+1u];
            b2 ^= tg1[i0+2u] ^ tg1[i1+2u] ^ tg1[i2+2u] ^ tg1[i3+2u];
            b3 ^= tg1[i0+3u] ^ tg1[i1+3u] ^ tg1[i2+3u] ^ tg1[i3+3u];
            b4 ^= tg1[i0+4u] ^ tg1[i1+4u] ^ tg1[i2+4u] ^ tg1[i3+4u];
            b5 ^= tg1[i0+5u] ^ tg1[i1+5u] ^ tg1[i2+5u] ^ tg1[i3+5u];
        }
        threadgroup_barrier(mem_flags::mem_threadgroup);
    }
    if (active) {
        GF192_u6 o0; o0.w[0]=a0; o0.w[1]=a1; o0.w[2]=a2; o0.w[3]=a3; o0.w[4]=a4; o0.w[5]=a5; P0[gid] = o0;
        GF192_u6 o1; o1.w[0]=b0; o1.w[1]=b1; o1.w[2]=b2; o1.w[3]=b3; o1.w[4]=b4; o1.w[5]=b5; P1[gid] = o1;
    }
}

// Fair GF(2^32) SRAM-Staged GPU Rank-1 Projection (1 vector: 3 KiB SRAM, 2 vectors: 6 KiB SRAM)!
kernel void gpu_r0_proj32_1(device const uint *wit         [[buffer(0)]],
                            device const uint *lut0        [[buffer(1)]], // n_blo * 128 * 6 uints
                            device GF192_u6 *P0            [[buffer(2)]],
                            constant ProjGpuParams &P      [[buffer(3)]],
                            uint tid  [[thread_index_in_threadgroup]],
                            uint tgid [[threadgroup_position_in_grid]]) {
    threadgroup uint tg0[768]; // 3.0 KiB SRAM!
    uint gid  = tgid * 256u + tid;
    uint l    = gid & (P.s0 - 1u);
    uint h_hi = gid >> P.s0_shift;
    bool active = (h_hi < P.n_bhi);
    ulong row_base = ((ulong)h_hi * (ulong)P.n_blo) << P.s0_shift;
    uint r0=0, r1=0, r2=0, r3=0, r4=0, r5=0;

    for (uint h_lo = 0; h_lo < P.n_blo; h_lo++) {
        uint base_l = h_lo * 768u;
        tg0[tid]        = lut0[base_l + tid];
        tg0[tid + 256u] = lut0[base_l + tid + 256u];
        tg0[tid + 512u] = lut0[base_l + tid + 512u];
        threadgroup_barrier(mem_flags::mem_threadgroup);

        if (active) {
            uint x = wit[row_base + ((ulong)h_lo << P.s0_shift) + (ulong)l];
            for (uint nib = 0; nib < 8u; nib++) {
                uint idx = (nib * 16u + ((x >> (nib * 4u)) & 15u)) * 6u;
                r0 ^= tg0[idx+0u]; r1 ^= tg0[idx+1u]; r2 ^= tg0[idx+2u];
                r3 ^= tg0[idx+3u]; r4 ^= tg0[idx+4u]; r5 ^= tg0[idx+5u];
            }
        }
        threadgroup_barrier(mem_flags::mem_threadgroup);
    }
    if (active) {
        GF192_u6 out; out.w[0]=r0; out.w[1]=r1; out.w[2]=r2; out.w[3]=r3; out.w[4]=r4; out.w[5]=r5;
        P0[gid] = out;
    }
}

kernel void gpu_r0_proj32_2(device const uint *wit         [[buffer(0)]],
                            device const uint *lut0        [[buffer(1)]],
                            device const uint *lut1        [[buffer(2)]],
                            device GF192_u6 *P0            [[buffer(3)]],
                            device GF192_u6 *P1            [[buffer(4)]],
                            constant ProjGpuParams &P      [[buffer(5)]],
                            uint tid  [[thread_index_in_threadgroup]],
                            uint tgid [[threadgroup_position_in_grid]]) {
    threadgroup uint tg0[768]; // 3.0 KiB
    threadgroup uint tg1[768]; // 3.0 KiB -> 6.0 KiB total SRAM!
    uint gid  = tgid * 256u + tid;
    uint l    = gid & (P.s0 - 1u);
    uint h_hi = gid >> P.s0_shift;
    bool active = (h_hi < P.n_bhi);
    ulong row_base = ((ulong)h_hi * (ulong)P.n_blo) << P.s0_shift;
    uint a0=0, a1=0, a2=0, a3=0, a4=0, a5=0;
    uint b0=0, b1=0, b2=0, b3=0, b4=0, b5=0;

    for (uint h_lo = 0; h_lo < P.n_blo; h_lo++) {
        uint base_l = h_lo * 768u;
        tg0[tid]        = lut0[base_l + tid];
        tg0[tid + 256u] = lut0[base_l + tid + 256u];
        tg0[tid + 512u] = lut0[base_l + tid + 512u];
        tg1[tid]        = lut1[base_l + tid];
        tg1[tid + 256u] = lut1[base_l + tid + 256u];
        tg1[tid + 512u] = lut1[base_l + tid + 512u];
        threadgroup_barrier(mem_flags::mem_threadgroup);

        if (active) {
            uint x = wit[row_base + ((ulong)h_lo << P.s0_shift) + (ulong)l];
            for (uint nib = 0; nib < 8u; nib++) {
                uint idx = (nib * 16u + ((x >> (nib * 4u)) & 15u)) * 6u;
                a0 ^= tg0[idx+0u]; a1 ^= tg0[idx+1u]; a2 ^= tg0[idx+2u];
                a3 ^= tg0[idx+3u]; a4 ^= tg0[idx+4u]; a5 ^= tg0[idx+5u];
                b0 ^= tg1[idx+0u]; b1 ^= tg1[idx+1u]; b2 ^= tg1[idx+2u];
                b3 ^= tg1[idx+3u]; b4 ^= tg1[idx+4u]; b5 ^= tg1[idx+5u];
            }
        }
        threadgroup_barrier(mem_flags::mem_threadgroup);
    }
    if (active) {
        GF192_u6 o0; o0.w[0]=a0; o0.w[1]=a1; o0.w[2]=a2; o0.w[3]=a3; o0.w[4]=a4; o0.w[5]=a5; P0[gid] = o0;
        GF192_u6 o1; o1.w[0]=b0; o1.w[1]=b1; o1.w[2]=b2; o1.w[3]=b3; o1.w[4]=b4; o1.w[5]=b5; P1[gid] = o1;
    }
}

// 100% Coalesced 32-Lane SIMD-Cooperative GPU Round-0 Fold!
// Each SIMD group (32 lanes) cooperatively reads contiguous witness slices & reduces via hardware simd_xor!
struct FoldGpuParams {
    uint s0;
    uint n_hi;
};

kernel void gpu_r0_fold16_byte(device const ushort *wit       [[buffer(0)]],
                               device const GF192_u6 *lut16_b [[buffer(1)]], // s0 * 512
                               device GF192_u6 *cur_f         [[buffer(2)]],
                               constant FoldGpuParams &P      [[buffer(3)]],
                               uint gid  [[thread_position_in_grid]],
                               uint lane [[thread_index_in_simdgroup]]) {
    uint h = gid >> 5;
    if (h >= P.n_hi) return;
    ulong base = (ulong)h * (ulong)P.s0;
    uint r0=0, r1=0, r2=0, r3=0, r4=0, r5=0;
    for (uint l = lane; l < P.s0; l += 32u) {
        ushort x = wit[base + l];
        uint toff = l * 512u;
        GF192_u6 e0 = lut16_b[toff + (x & 0xFFu)];
        GF192_u6 e1 = lut16_b[toff + 256u + (x >> 8)];
        r0 ^= e0.w[0] ^ e1.w[0]; r1 ^= e0.w[1] ^ e1.w[1]; r2 ^= e0.w[2] ^ e1.w[2];
        r3 ^= e0.w[3] ^ e1.w[3]; r4 ^= e0.w[4] ^ e1.w[4]; r5 ^= e0.w[5] ^ e1.w[5];
    }
    r0 = simd_xor(r0); r1 = simd_xor(r1); r2 = simd_xor(r2);
    r3 = simd_xor(r3); r4 = simd_xor(r4); r5 = simd_xor(r5);
    if (lane == 0u) {
        GF192_u6 out; out.w[0]=r0; out.w[1]=r1; out.w[2]=r2; out.w[3]=r3; out.w[4]=r4; out.w[5]=r5;
        cur_f[h] = out;
    }
}

kernel void gpu_r0_fold32_nib(device const uint *wit         [[buffer(0)]],
                              device const GF192_u6 *lut32   [[buffer(1)]], // s0 * 128
                              device GF192_u6 *cur_f         [[buffer(2)]],
                              constant FoldGpuParams &P      [[buffer(3)]],
                              uint gid  [[thread_position_in_grid]],
                              uint lane [[thread_index_in_simdgroup]]) {
    uint h = gid >> 5;
    if (h >= P.n_hi) return;
    ulong base = (ulong)h * (ulong)P.s0;
    uint r0=0, r1=0, r2=0, r3=0, r4=0, r5=0;
    for (uint l = lane; l < P.s0; l += 32u) {
        uint x = wit[base + l];
        uint toff = l * 128u;
        for (uint nib = 0; nib < 8u; nib++) {
            GF192_u6 e = lut32[toff + nib * 16u + ((x >> (nib * 4u)) & 15u)];
            r0 ^= e.w[0]; r1 ^= e.w[1]; r2 ^= e.w[2]; r3 ^= e.w[3]; r4 ^= e.w[4]; r5 ^= e.w[5];
        }
    }
    r0 = simd_xor(r0); r1 = simd_xor(r1); r2 = simd_xor(r2);
    r3 = simd_xor(r3); r4 = simd_xor(r4); r5 = simd_xor(r5);
    if (lane == 0u) {
        GF192_u6 out; out.w[0]=r0; out.w[1]=r1; out.w[2]=r2; out.w[3]=r3; out.w[4]=r4; out.w[5]=r5;
        cur_f[h] = out;
    }
}

// ============================================================================
// KERNEL GROUP C: Generic BLAKE3 Merkle Subtree (R1+ 192B/384B leaves) & PoW
// ============================================================================
struct MerkleSubParams {
    uint leaf_blocks;
    uint sub_leaves;
};

kernel void blake3_merkle_leaves_sub64(device const uint4 *leaf_data [[buffer(0)]],
                                       device uint4 *sub_roots       [[buffer(1)]],
                                       constant MerkleSubParams &P   [[buffer(2)]],
                                       uint tid  [[thread_index_in_threadgroup]],
                                       uint tgid [[threadgroup_position_in_grid]]) {
    threadgroup uint4 mnodes[128]; // 64 x 2 uint4 = 2 KiB
    uint cv[8] = { B3_IV[0], B3_IV[1], B3_IV[2], B3_IV[3], B3_IV[4], B3_IV[5], B3_IV[6], B3_IV[7] };
    ulong leaf_idx = (ulong)tgid * 64ul + (ulong)tid;
    ulong base_u4  = leaf_idx * (ulong)(P.leaf_blocks * 4u);
    for (uint blk = 0; blk < P.leaf_blocks; blk++) {
        uint4 v0 = leaf_data[base_u4 + blk * 4u + 0u], v1 = leaf_data[base_u4 + blk * 4u + 1u];
        uint4 v2 = leaf_data[base_u4 + blk * 4u + 2u], v3 = leaf_data[base_u4 + blk * 4u + 3u];
        uint m[16] = {
            v0.x, v0.y, v0.z, v0.w, v1.x, v1.y, v1.z, v1.w,
            v2.x, v2.y, v2.z, v2.w, v3.x, v3.y, v3.z, v3.w
        };
        b3_compress8(cv, m, 64u, (blk == 0u ? 1u : 0u) | (blk + 1u == P.leaf_blocks ? 10u : 0u));
    }
    mnodes[tid * 2u + 0u] = uint4(cv[0], cv[1], cv[2], cv[3]);
    mnodes[tid * 2u + 1u] = uint4(cv[4], cv[5], cv[6], cv[7]);
    threadgroup_barrier(mem_flags::mem_threadgroup);
    tg_merkle_reduce_flat(mnodes, tid, 64u);
    if (tid == 0u) {
        sub_roots[tgid * 2u + 0u] = mnodes[0];
        sub_roots[tgid * 2u + 1u] = mnodes[1];
    }
}

struct PowParams {
    uint state[8];
    ulong base_nonce;
    uint mask;
    uint batch_size;
};

kernel void blake3_pow_grind_det(constant PowParams &P          [[buffer(0)]],
                                 device atomic_uint *min_offset [[buffer(1)]],
                                 uint gid [[thread_position_in_grid]]) {
    if (gid >= P.batch_size) return;
    ulong nonce = P.base_nonce + (ulong)gid;
    uint cv[8] = { B3_IV[0], B3_IV[1], B3_IV[2], B3_IV[3], B3_IV[4], B3_IV[5], B3_IV[6], B3_IV[7] };
    uint m[16] = {
        P.state[0], P.state[1], P.state[2], P.state[3],
        P.state[4], P.state[5], P.state[6], P.state[7],
        (uint)(nonce & 0xFFFFFFFFul), (uint)(nonce >> 32),
        0u, 0u, 0u, 0u, 0u, 0u
    };
    b3_compress8(cv, m, 40u, 11u);
    if ((cv[0] & P.mask) == 0u) {
        atomic_fetch_min_explicit(min_offset, gid, memory_order_relaxed);
    }
}
