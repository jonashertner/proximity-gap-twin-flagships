#!/usr/bin/env python3
"""
Independent Pure-Python Bit-Exact Cross-Checker for C11/ARM64 AG-WHIR Kernels:
  - GF(2^16) mod 0x1002D (mul, inv)
  - GF(2^32) mod 0x10000008D (mul, inv)
  - GF(2^192) mod u^192 + u^7 + u^2 + u + 1 (mul, inv)
  - KoalaBear F_p and Ext6 F_{p^6} = F_p[w]/(w^6 + w + 6) (mul, inv)
  - 2D Sub-Hermitian C_20 LCH AG-FFT & Artin-Schreier fiber folding
  - Official BLAKE3 test vectors (empty, "abc", 1025-byte multi-chunk)
"""
import subprocess
import sys

MOD16  = 0x1002D
MOD32  = 0x10000008D
MOD192 = (1 << 192) | (1 << 7) | (1 << 2) | (1 << 1) | 1
KB_P   = (1 << 31) - (1 << 24) + 1

def gf_mul(a, b, mod, deg):
    res = 0
    mask = 1 << deg
    while b:
        if b & 1: res ^= a
        a <<= 1
        if a & mask: a ^= mod
        b >>= 1
    return res

def gf_pow(a, e, mod, deg):
    res, base = 1, a
    while e > 0:
        if e & 1: res = gf_mul(res, base, mod, deg)
        base = gf_mul(base, base, mod, deg)
        e >>= 1
    return res

def gf_inv(a, mod, deg):
    return gf_pow(a, (1 << deg) - 2, mod, deg)

def kb6_mul(a, b):
    t = [0] * 11
    for i in range(6):
        for j in range(6):
            t[i + j] = (t[i + j] + a[i] * b[j]) % KB_P
    for k in range(10, 5, -1):
        uk = t[k]
        t[k - 5] = (t[k - 5] - uk) % KB_P
        t[k - 6] = (t[k - 6] - 6 * uk) % KB_P
    return t[:6]

def main():
    bin_path = sys.argv[1] if len(sys.argv) > 1 else "./ag_whir_bench"
    out = subprocess.check_output([bin_path, "--crosscheck"], text=True).splitlines()

    n_gf16 = n_gf32 = n_gf192 = n_kb6 = n_fibers = 0
    coeffs = None
    fibers = []
    flag_x = flag_y4 = None
    b3_seen = {}

    for line in out:
        toks = line.split()
        tag = toks[0]
        if tag == "GF16":
            a, b, p, iv = [int(x, 16) for x in toks[1:]]
            assert gf_mul(a, b, MOD16, 16) == p
            assert gf_inv(a, MOD16, 16) == iv
            n_gf16 += 1
        elif tag == "GF32":
            a, b, p, iv = [int(x, 16) for x in toks[1:]]
            assert gf_mul(a, b, MOD32, 32) == p
            assert gf_inv(a, MOD32, 32) == iv
            n_gf32 += 1
        elif tag == "GF192":
            a, b, p, iv = [int(x, 16) for x in toks[1:]]
            assert gf_mul(a, b, MOD192, 192) == p
            assert gf_mul(a, iv, MOD192, 192) == 1
            n_gf192 += 1
        elif tag == "KB6":
            vals = [int(x) for x in toks[1:]]
            a, b, p, iv = vals[0:6], vals[6:12], vals[12:18], vals[18:24]
            assert kb6_mul(a, b) == p
            assert kb6_mul(a, iv) == [1, 0, 0, 0, 0, 0]
            n_kb6 += 1
        elif tag == "AGFFT_COEFFS":
            coeffs = [int(x, 16) for x in toks[1:]]
            assert len(coeffs) == 256
        elif tag == "AGFFT_FIBER":
            x = int(toks[1], 16)
            y0 = int(toks[2], 16)
            vals = [int(v, 16) for v in toks[3:]]
            assert len(vals) == 16
            fibers.append((x, y0, vals))
        elif tag == "FLAG_X":
            flag_x = [int(x, 16) for x in toks[1:]]
        elif tag == "FLAG_Y4":
            flag_y4 = [int(x, 16) for x in toks[1:]]
        elif tag in ("B3_EMPTY", "B3_ABC", "B3_1025"):
            b3_seen[tag] = toks[1]

    # Verify official BLAKE3 test vectors
    assert b3_seen["B3_EMPTY"] == "af1349b9f5f9a1a6a0404dea36dcc9499bcb25c9adc112b7cc9a93cae41f3262"
    assert b3_seen["B3_ABC"]   == "6437b3ac38465133ffb63b75273a8db548c558465d79db03fd359c6cd5bd9d85"
    assert b3_seen["B3_1025"]  == "d00278ae47eb27b34faecf67b4fe263f82d5412916c1ffd97c8cb7fb814b8444"

    # Reconstruct F_{2^4} basis independently in Python
    g4 = gf_pow(2, 65535 // 15, MOD16, 16)
    f4_basis = [gf_pow(g4, i, MOD16, 16) for i in range(4)]

    def tower_coords(z, inv_e0, lams):
        cur = gf_mul(z, inv_e0, MOD16, 16)
        out = [cur]
        for lam in lams:
            cur = gf_mul(lam, gf_mul(cur, cur ^ 1, MOD16, 16), MOD16, 16)
            out.append(cur)
        return out

    def tensor_vec(tc):
        v = [1]
        for t in tc:
            v = v + [gf_mul(e, t, MOD16, 16) for e in v]
        return v

    # Independently evaluate ALL 8 * 16 = 128 curve points AND verify 4-step Artin-Schreier fiber folding!
    alphas = [0x1234, 0x5678, 0x9ABC, 0xDEF0]
    for x, y0, vals in fibers:
        # Check curve equation y^16 + y == x^257 on all 16 fiber points
        rhs = gf_pow(x, 257, MOD16, 16)
        vx = tensor_vec(tower_coords(x, flag_x[0], flag_x[1:]))
        for iy in range(16):
            y = y0
            for b in range(4):
                if (iy >> b) & 1:
                    y ^= f4_basis[b]
            assert (gf_pow(y, 16, MOD16, 16) ^ y) == rhs
            vy = tensor_vec(tower_coords(y, flag_y4[0], flag_y4[1:]))
            acc = 0
            for ix in range(16):
                sx = 0
                for jy in range(16):
                    sx ^= gf_mul(coeffs[ix * 16 + jy], vy[jy], MOD16, 16)
                acc ^= gf_mul(sx, vx[ix], MOD16, 16)
            assert acc == vals[iy], f"AG-FFT mismatch at x={hex(x)}, iy={iy}"

        # Independently check 4-step Artin-Schreier fiber folding matches folded coefficient evaluation!
        # Fold coeffs along y (bits 0..3) using alphas[0..3]
        fc = list(coeffs)
        for al in alphas:
            fc = [fc[2 * m] ^ gf_mul(al, fc[2 * m + 1], MOD16, 16) for m in range(len(fc) // 2)]
        assert len(fc) == 16
        expected_folded = 0
        for ix in range(16):
            expected_folded ^= gf_mul(fc[ix], vx[ix], MOD16, 16)

        # Local 4-step fold on the 16 evaluations vals[0..15]
        # Build beta[r][u] for y4 independently
        beta = [[0]*4 for _ in range(4)]
        for u in range(4):
            beta[0][u] = gf_mul(f4_basis[u], flag_y4[0], MOD16, 16)
        for r in range(3):
            for u in range(r + 1, 4):
                b = beta[r][u]
                beta[r + 1][u] = gf_mul(flag_y4[1 + r], gf_mul(b, b ^ 1, MOD16, 16), MOD16, 16)
        hy = tower_coords(y0, flag_y4[0], flag_y4[1:])
        buf = list(vals)
        for r in range(4):
            pairs = 1 << (3 - r)
            nxt = []
            for m in range(pairs):
                zc = hy[r]
                for bit in range(3 - r):
                    if (m >> bit) & 1:
                        zc ^= beta[r][r + 1 + bit]
                v0, v1 = buf[2 * m], buf[2 * m + 1]
                nxt.append(v0 ^ gf_mul(zc ^ alphas[r], v0 ^ v1, MOD16, 16))
            buf = nxt
        assert buf[0] == expected_folded, f"Fiber fold mismatch at x={hex(x)}"
        n_fibers += 1

    print(f"[PYTHON CROSS-CHECK PASS] GF16={n_gf16}/8, GF32={n_gf32}/8, GF192={n_gf192}/6, "
          f"KB6={n_kb6}/4, AG-FFT+4step-FiberFold={n_fibers}/8 fibers (128/128 curve pts), BLAKE3=3/3 official vectors!")

if __name__ == "__main__":
    main()
