#!/usr/bin/env python3
"""
Generate and mathematically certify all exact finite-field embeddings,
subspace flags, Artin-Schreier quotient-curve solvers, and BLAKE3 test vectors
for Apple-Silicon Sub-Hermitian F_{2^16} AG-WHIR Benchmark Suite.
"""
import os
import struct
import random

# ============================================================================
# 1. Exact GF(2^m) polynomial arithmetic
# ============================================================================
MOD16  = 0x1002D                                         # t^16 + t^5 + t^3 + t^2 + 1
MOD32  = 0x10000008D                                     # t^32 + t^7 + t^3 + t^2 + 1
MOD192 = (1 << 192) | (1 << 7) | (1 << 2) | (1 << 1) | 1 # u^192 + u^7 + u^2 + u + 1

def gf_mul(a, b, mod, deg):
    res = 0
    mask = (1 << deg)
    while b:
        if b & 1:
            res ^= a
        a <<= 1
        if a & mask:
            a ^= mod
        b >>= 1
    return res

def gf_sq(a, mod, deg):
    return gf_mul(a, a, mod, deg)

def gf_pow(a, e, mod, deg):
    res = 1
    base = a
    while e > 0:
        if e & 1:
            res = gf_mul(res, base, mod, deg)
        base = gf_mul(base, base, mod, deg)
        e >>= 1
    return res

def gf_inv(a, mod, deg):
    assert a != 0
    return gf_pow(a, (1 << deg) - 2, mod, deg)

def gf_frob(a, steps, mod, deg):
    for _ in range(steps):
        a = gf_sq(a, mod, deg)
    return a

# Fast bit-vector GF(2) linear algebra (192-bit integers as columns/rows)
def gf2_kernel_basis(cols, nbits):
    """
    Given linear map M: F_2^nbits -> F_2^nbits specified by images cols[j] = M(e_j),
    return a basis of ker(M) as a list of nbits-bit integers.
    """
    # Represent each basis vector j paired with image cols[j]
    # Perform Gaussian elimination on images
    pivots = {}  # bit_pos -> (img, vec)
    ker = []
    for j in range(nbits):
        img = cols[j]
        vec = 1 << j
        while img:
            b = img.bit_length() - 1
            if b in pivots:
                pimg, pvec = pivots[b]
                img ^= pimg
                vec ^= pvec
            else:
                pivots[b] = (img, vec)
                break
        else:
            ker.append(vec)
    return ker

def gf2_right_inverse_rows(cols, nbits):
    """
    Given linear map M: F_2^nbits -> F_2^nbits specified by cols[j] = M(e_j),
    return a matrix R (as nbits column images R_cols[k] = R(e_k)) such that
    for EVERY y in Im(M), M(R(y)) == y.
    """
    # Build pivot table mapping pivot output bit b -> (reduced_img, input_vec)
    # Then back-substitute so reduced_img has ONLY bit b among pivot bits!
    pivots = {}  # bit_pos -> (img, vec)
    for j in range(nbits):
        img = cols[j]
        vec = 1 << j
        while img:
            b = img.bit_length() - 1
            if b in pivots:
                pimg, pvec = pivots[b]
                img ^= pimg
                vec ^= pvec
            else:
                pivots[b] = (img, vec)
                break
    # Sort pivot bits ascending and back-substitute so each pivot's img has NO other pivot bits
    pbits = sorted(pivots.keys())
    for i, b in enumerate(pbits):
        img, vec = pivots[b]
        for b_lo in pbits[:i]:
            if (img >> b_lo) & 1:
                lo_img, lo_vec = pivots[b_lo]
                img ^= lo_img
                vec ^= lo_vec
        pivots[b] = (img, vec)
    # Now for any y = sum y_k e_k in Im(M), its unique pivot combination is
    # sum_{b in pbits} y_b * pivots[b].vec !
    # Proof: y' = y ^ sum_{b in pbits} y_b * pivots[b].img has 0 in all pivot bits.
    # Since y in Im(M) = span(pivots[b].img), y' must be 0!
    R_cols = [0] * nbits
    for b, (img, vec) in pivots.items():
        R_cols[b] = vec
    return R_cols, len(pbits)

def apply_mat_cols(R_cols, y):
    res = 0
    while y:
        lsb = y & -y
        idx = lsb.bit_length() - 1
        res ^= R_cols[idx]
        y ^= lsb
    return res

def find_root_in_gf192(poly_int, poly_deg):
    """
    Find an exact root r in GF(2^192) of irreducible binary polynomial poly_int of degree poly_deg | 192.
    Using Berlekamp/Cantor-Zassenhaus trace splitting inside the subfield F_{2^poly_deg} = ker(Frob^{poly_deg} + I)!
    """
    # Step 1: compute basis of F_{2^poly_deg} inside GF(2^192)
    cols = [gf_frob(1 << j, poly_deg, MOD192, 192) ^ (1 << j) for j in range(192)]
    sub_basis = gf2_kernel_basis(cols, 192)
    assert len(sub_basis) == poly_deg, f"Expected subfield dim {poly_deg}, got {len(sub_basis)}"

    # Polynomial arithmetic over GF(2^192)[X]
    def p_trim(p):
        while len(p) > 1 and p[-1] == 0:
            p.pop()
        return p
    def p_add(a, b):
        n = max(len(a), len(b))
        return p_trim([(a[i] if i < len(a) else 0) ^ (b[i] if i < len(b) else 0) for i in range(n)])
    def p_mul(a, b):
        res = [0] * (len(a) + len(b) - 1)
        for i, x in enumerate(a):
            if x:
                for j, y in enumerate(b):
                    if y:
                        res[i + j] ^= gf_mul(x, y, MOD192, 192)
        return p_trim(res)
    def p_mod(a, m):
        a = list(a)
        dm = len(m) - 1
        inv_l = gf_inv(m[-1], MOD192, 192)
        while len(a) - 1 >= dm and not (len(a) == 1 and a[0] == 0):
            c = gf_mul(a[-1], inv_l, MOD192, 192)
            sh = len(a) - 1 - dm
            for i in range(dm + 1):
                if m[i]:
                    a[sh + i] ^= gf_mul(c, m[i], MOD192, 192)
            a = p_trim(a)
        return a
    def p_gcd(a, b):
        while not (len(b) == 1 and b[0] == 0):
            a, b = b, p_mod(a, b)
        inv_l = gf_inv(a[-1], MOD192, 192)
        return [gf_mul(x, inv_l, MOD192, 192) for x in a]
    def p_pow2(a, k, m):
        # Compute a^(2^k) mod m
        res = p_mod(a, m)
        for _ in range(k):
            res = p_mod(p_mul(res, res), m)
        return res
    def trace_poly(a, m):
        # Compute sum_{i=0}^{191} a^{2^i} mod m -> splits over F_2!
        # Wait: even simpler, sum_{i=0}^{poly_deg-1} a^{2^i} mod m splits over F_{2^poly_deg} into linear factors!
        # Because roots of m live in F_{2^poly_deg}, Tr_{F_{2^poly_deg}/F_2}(a(r)) is in {0, 1}!
        acc = [0]
        cur = p_mod(a, m)
        for _ in range(poly_deg):
            acc = p_add(acc, cur)
            cur = p_mod(p_mul(cur, cur), m)
        return acc

    f = [1 if ((poly_int >> i) & 1) else 0 for i in range(poly_deg + 1)]
    rng = random.Random(3333 + poly_deg)
    cur = f
    while len(cur) - 1 > 1:
        # Random linear polynomial c0 + c1*X with c0, c1 in F_{2^poly_deg}
        c0 = 0
        c1 = 0
        for b in sub_basis:
            if rng.randrange(2): c0 ^= b
            if rng.randrange(2): c1 ^= b
        if c1 == 0:
            continue
        tr = trace_poly([c0, c1], cur)
        g = p_gcd(cur, tr)
        if 1 <= len(g) - 1 < len(cur) - 1:
            cur = g if len(g) <= len(cur) // 2 + 1 else p_gcd(cur, p_add(tr, [1]))
    # cur = [r, 1] -> root is r
    root = cur[0]
    # Verify root satisfies poly_int(root) == 0!
    val = 0
    pw = 1
    for i in range(poly_deg + 1):
        if (poly_int >> i) & 1:
            val ^= pw
        pw = gf_mul(pw, root, MOD192, 192)
    assert val == 0, "Root verification failed!"
    assert root != 0 and root != 1
    return root

def embed_from_root(val, root, deg):
    res = 0
    pw = 1
    for i in range(deg):
        if (val >> i) & 1:
            res ^= pw
        pw = gf_mul(pw, root, MOD192, 192)
    return res

def to_u64x3_str(x):
    w0 = x & ((1 << 64) - 1)
    w1 = (x >> 64) & ((1 << 64) - 1)
    w2 = (x >> 128) & ((1 << 64) - 1)
    return f"{{{w0:#018x}ULL, {w1:#018x}ULL, {w2:#018x}ULL}}"

def main():
    print("Finding exact root alpha of GF(2^16) (0x1002D) inside GF(2^192)...")
    alpha16 = find_root_in_gf192(MOD16, 16)
    # Verify homomorphism on 200 random pairs + verify alpha16 in GF(2^96)!
    assert gf_frob(alpha16, 96, MOD192, 192) == alpha16, "alpha16 must lie in F_{2^96}!"
    rng = random.Random(42)
    for _ in range(200):
        a = rng.randrange(1 << 16)
        b = rng.randrange(1 << 16)
        assert embed_from_root(gf_mul(a, b, MOD16, 16), alpha16, 16) == gf_mul(
            embed_from_root(a, alpha16, 16), embed_from_root(b, alpha16, 16), MOD192, 192
        )
    print("  [OK] GF(2^16) -> GF(2^96) -> GF(2^192) embedding verified (200/200 pairs)!")

    print("Finding exact root beta of GF(2^32) (0x10000008D) inside GF(2^192)...")
    beta32 = find_root_in_gf192(MOD32, 32)
    for _ in range(200):
        a = rng.randrange(1 << 32)
        b = rng.randrange(1 << 32)
        assert embed_from_root(gf_mul(a, b, MOD32, 32), beta32, 32) == gf_mul(
            embed_from_root(a, beta32, 32), embed_from_root(b, beta32, 32), MOD192, 192
        )
    print("  [OK] GF(2^32) -> GF(2^192) embedding verified (200/200 pairs)!")

    # Compute exact F_2-basis of F_{2^96} extending iota(F_{2^16}) = span(1, alpha16, ..., alpha16^15)
    print("Computing exact F_2-basis of F_{2^96} extending iota(F_{2^16})...")
    cols96 = [gf_frob(1 << j, 96, MOD192, 192) ^ (1 << j) for j in range(192)]
    f96_raw = gf2_kernel_basis(cols96, 192)
    assert len(f96_raw) == 96

    # Start basis with powers 1, alpha16, ..., alpha16^15
    x_basis = []
    pw = 1
    for i in range(16):
        x_basis.append(pw)
        pw = gf_mul(pw, alpha16, MOD192, 192)

    # Extend with linearly independent vectors from f96_raw (need 8 more basis vectors + 6 coset shifts = 30 total)
    piv = {}
    def try_add(v):
        cur = v
        while cur:
            b = cur.bit_length() - 1
            if b in piv:
                cur ^= piv[b]
            else:
                piv[b] = cur
                return True
        return False

    for v in x_basis:
        assert try_add(v)
    ext_f96 = []
    for v in f96_raw:
        if try_add(v):
            ext_f96.append(v)
            if len(ext_f96) == 14: # 8 subspace vectors (e16..e23) + 6 disjoint coset shifts (c1..c6)
                break
    assert len(ext_f96) == 14
    x_basis_24 = x_basis + ext_f96[:8]
    x_shifts_6 = ext_f96[8:14]

    # Verify EVERY x_basis_24 and x_shifts_6 lies in F_{2^96} and has Tr_{F_{2^192}/F_{2^8}}(x^257) == 0!
    for v in x_basis_24 + x_shifts_6:
        assert gf_frob(v, 96, MOD192, 192) == v
        c = gf_pow(v, 257, MOD192, 192)
        tr = 0
        cur = c
        for _ in range(192 // 8): # 24 Frobenius^8 steps
            tr ^= cur
            cur = gf_frob(cur, 8, MOD192, 192)
        assert tr == 0
    print("  [OK] 24-dim F_{2^96} flag basis + 6 disjoint coset shifts certified (Tr_{F_{2^192}/F_{2^8}}(x^257) == 0)!")

    # Compute GF(2^8) and GF(2^4) subspace bases inside GF(2^16) (exact kernels of y^256+y and y^16+y)
    # Note: g8 = 2^(65535/255) = 2^257 generates F_{2^8}^*, g4 = 2^(65535/15) = 2^4369 generates F_{2^4}^*
    g8 = gf_pow(2, 65535 // 255, MOD16, 16)
    g4 = gf_pow(2, 65535 // 15, MOD16, 16)
    assert gf_pow(g8, 255, MOD16, 16) == 1 and gf_pow(g8, 15, MOD16, 16) != 1
    assert gf_pow(g4, 15, MOD16, 16) == 1 and gf_pow(g4, 3, MOD16, 16) != 1 and gf_pow(g4, 5, MOD16, 16) != 1

    # Basis of F_{2^4} inside GF(2^16): 1, g4, g4^2, g4^3
    f4_basis16 = [gf_pow(g4, i, MOD16, 16) for i in range(4)]
    # Basis of F_{2^8} inside GF(2^16): 1, g8, ..., g8^7 (verify all satisfy y^256 + y == 0)
    f8_basis16 = [gf_pow(g8, i, MOD16, 16) for i in range(8)]
    for v in f4_basis16:
        assert (gf_frob(v, 4, MOD16, 16) ^ v) == 0
    for v in f8_basis16:
        assert (gf_frob(v, 8, MOD16, 16) ^ v) == 0

    # Build subspace-flag shifts a_r for y in H_256 (8 levels) and C_20 / y_2 in T_28 (4 levels)
    def build_flag_from_basis16(basis):
        d = len(basis)
        cur_b = list(basis)
        shifts = []
        for r in range(d):
            a = cur_b[r]
            assert a != 0
            shifts.append(a)
            cur_b = [gf_mul(v, v ^ a, MOD16, 16) for v in cur_b]
        assert all(v == 0 for v in cur_b)
        return shifts

    sh_y8_16 = build_flag_from_basis16(f8_basis16)
    sh_y4_16 = build_flag_from_basis16(f4_basis16)
    print(f"  [OK] F_{{2^8}} flag shifts (H_256 y): {[hex(x) for x in sh_y8_16]}")
    print(f"  [OK] F_{{2^4}} flag shifts (C_20 / T_28 y2): {[hex(x) for x in sh_y4_16]}")

    # Embed shifts into GF(2^192)
    sh_y8_192 = [embed_from_root(a, alpha16, 16) for a in sh_y8_16]
    sh_y4_192 = [embed_from_root(a, alpha16, 16) for a in sh_y4_16]

    # Helper: evaluate partial subspace polynomial L_{start..end-1}(z) in GF(2^192)
    def eval_tail_L(z, shifts_192, start_r):
        cur = z
        for a in shifts_192[start_r:]:
            cur = gf_mul(cur, cur ^ a, MOD192, 192)
        return cur

    # Verify L_{0..7}(y) == y^256 + y in GF(2^192)!
    for _ in range(20):
        z = rng.randrange(1 << 192)
        assert eval_tail_L(z, sh_y8_192, 0) == (gf_frob(z, 8, MOD192, 192) ^ z)
        assert eval_tail_L(z, sh_y4_192, 0) == (gf_frob(z, 4, MOD192, 192) ^ z)
    print("  [OK] Verified L_{0..7}(z) == z^256 + z and L_{0..3}(z) == z^16 + z identically in GF(2^192)!")

    # Build 192x192 F_2 right-inverse matrices for:
    #   L8  (start=0 of sh_y8_192): y^256 + y = c (rank 184)
    #   LC3 (start=3 of sh_y8_192): degree 32 quotient curve C_3 for T_28 R1 (rank 187)
    #   LC6 (start=6 of sh_y8_192): degree 4  quotient curve C_6 for H_256 R1 / T_28 R2 (rank 190)
    #   L4  (start=0 of sh_y4_192): y^16 + y = c (rank 188)
    print("Building 192x192 F_2 right-inverse matrices for L8, LC3, LC6, L4...")
    def build_solver(shifts_192, start_r, exp_rank):
        cols = [eval_tail_L(1 << j, shifts_192, start_r) for j in range(192)]
        R_cols, rk = gf2_right_inverse_rows(cols, 192)
        assert rk == exp_rank, f"Expected rank {exp_rank}, got {rk}"
        # Test on 50 random x in c1 + span(x_basis_24[:17])
        for _ in range(50):
            x = x_shifts_6[0]
            for b in x_basis_24[:17]:
                if rng.randrange(2): x ^= b
            rhs = gf_pow(x, 257, MOD192, 192)
            sol = apply_mat_cols(R_cols, rhs)
            assert eval_tail_L(sol, shifts_192, start_r) == rhs
        # Also get kernel basis (images of remaining basis vectors!)
        ker = gf2_kernel_basis(cols, 192)
        assert len(ker) == 192 - exp_rank
        return R_cols, ker

    R_L8,  ker_L8  = build_solver(sh_y8_192, 0, 184)
    R_LC3, ker_LC3 = build_solver(sh_y8_192, 3, 187)
    R_LC6, ker_LC6 = build_solver(sh_y8_192, 6, 190)
    R_L4,  ker_L4  = build_solver(sh_y4_192, 0, 188)
    print("  [OK] All 4 exact curve root solvers certified (50/50 random x in c1 + V_17 exact!)!")

    # Compute exact kernel bases for C_3 (5 vectors matching sh_y8_192[3..7]) and C_6 (2 vectors matching sh_y8_192[6..7])
    # Specifically, the image of f8_basis16[r] under L_{0..start-1} is a canonical basis of ker(L_{start..7})
    # whose flag shifts are EXACTLY sh_y8_192[start..7]!
    def quotient_ker_basis(basis16, shifts16, start_r):
        cur = list(basis16)
        for r in range(start_r):
            a = shifts16[r]
            cur = [gf_mul(v, v ^ a, MOD16, 16) for v in cur]
        return cur[start_r:]

    c3_ker_basis16 = quotient_ker_basis(f8_basis16, sh_y8_16, 3)
    c6_ker_basis16 = quotient_ker_basis(f8_basis16, sh_y8_16, 6)
    assert len(c3_ker_basis16) == 5 and len(c6_ker_basis16) == 2
    assert build_flag_from_basis16(c3_ker_basis16) == sh_y8_16[3:]
    assert build_flag_from_basis16(c6_ker_basis16) == sh_y8_16[6:]
    print("  [OK] Exact quotient-curve kernel bases certified (flag shifts match tail identically!)!")

    # Also compute 6 disjoint coset shifts outside iota(GF(2^32)) for Binius GF(2^32) Round 1+
    b32_piv = {}
    def try_add_b32(v):
        cur = v
        while cur:
            b = cur.bit_length() - 1
            if b in b32_piv:
                cur ^= b32_piv[b]
            else:
                b32_piv[b] = cur
                return True
        return False
    pw32 = 1
    for _ in range(32):
        assert try_add_b32(pw32)
        pw32 = gf_mul(pw32, beta32, MOD192, 192)
    b32_shifts_6 = []
    for j in range(192):
        cand = 1 << j
        if try_add_b32(cand):
            b32_shifts_6.append(cand)
            if len(b32_shifts_6) == 6:
                break
    assert len(b32_shifts_6) == 6

    # Write C header src/ag_constants.h
    out_dir = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "src")
    os.makedirs(out_dir, exist_ok=True)
    hdr_path = os.path.join(out_dir, "ag_constants.h")
    with open(hdr_path, "w") as fp:
        fp.write("#ifndef AG_CONSTANTS_H\n#define AG_CONSTANTS_H\n\n")
        fp.write("#include <stdint.h>\n\n")
        fp.write("/* Exact verified algebraic constants generated by scripts/gen_and_verify_constants.py */\n")
        fp.write("/* GF(2^16):  t^16 + t^5 + t^3 + t^2 + 1  (0x1002D) */\n")
        fp.write("/* GF(2^32):  t^32 + t^7 + t^3 + t^2 + 1  (0x10000008D) */\n")
        fp.write("/* GF(2^192): u^192 + u^7 + u^2 + u + 1 */\n\n")
        fp.write(f"static const uint64_t GF192_ALPHA16[3] = {to_u64x3_str(alpha16)};\n")
        fp.write(f"static const uint64_t GF192_BETA32[3]  = {to_u64x3_str(beta32)};\n\n")

        fp.write("static const uint16_t F8_BASIS16[8] = {" + ", ".join(f"{v:#06x}" for v in f8_basis16) + "};\n")
        fp.write("static const uint16_t F4_BASIS16[4] = {" + ", ".join(f"{v:#06x}" for v in f4_basis16) + "};\n")
        fp.write("static const uint16_t C3_KER_BASIS16[5] = {" + ", ".join(f"{v:#06x}" for v in c3_ker_basis16) + "};\n")
        fp.write("static const uint16_t C6_KER_BASIS16[2] = {" + ", ".join(f"{v:#06x}" for v in c6_ker_basis16) + "};\n\n")

        fp.write("static const uint64_t X_BASIS_24[24][3] = {\n")
        for v in x_basis_24:
            fp.write(f"    {to_u64x3_str(v)},\n")
        fp.write("};\n\n")

        fp.write("static const uint64_t X_COSET_SHIFTS_6[6][3] = {\n")
        for v in x_shifts_6:
            fp.write(f"    {to_u64x3_str(v)},\n")
        fp.write("};\n\n")

        fp.write("static const uint64_t B32_COSET_SHIFTS_6[6][3] = {\n")
        for v in b32_shifts_6:
            fp.write(f"    {to_u64x3_str(v)},\n")
        fp.write("};\n\n")

        for name, mat in [("SOLVER_L8", R_L8), ("SOLVER_LC3", R_LC3), ("SOLVER_LC6", R_LC6), ("SOLVER_L4", R_L4)]:
            fp.write(f"static const uint64_t {name}[192][3] = {{\n")
            for v in mat:
                fp.write(f"    {to_u64x3_str(v)},\n")
            fp.write("};\n\n")

        fp.write("#endif /* AG_CONSTANTS_H */\n")
    print(f"Wrote {hdr_path} successfully!")

if __name__ == "__main__":
    main()
