#!/usr/bin/env python3
"""
Independent pure-Python bit-exact oracle for the C11/NEON Q-128 Lattice PCS benchmark.
Verifies 64-pt negacyclic NTT multiplication mod q1=134217089, q2=134215681,
and 54-bit centered CRT reconstruction against ./ajtai_bench --dump-crosscheck.
"""
import json
import os
import subprocess
import sys


def negacyclic_mul(a, b, q):
    d = len(a)
    tmp = [0] * (2 * d)
    for i in range(d):
        for j in range(d):
            tmp[i + j] += a[i] * b[j]
    return [(tmp[i] - tmp[i + d]) % q for i in range(d)]


def negacyclic_mul_Z(a, b):
    d = len(a)
    tmp = [0] * (2 * d)
    for i in range(d):
        for j in range(d):
            tmp[i + j] += a[i] * b[j]
    return [tmp[i] - tmp[i + d] for i in range(d)]


def main():
    default_bin = os.path.join(os.path.dirname(os.path.abspath(__file__)), "ajtai_bench")
    bin_path = sys.argv[1] if len(sys.argv) > 1 else default_bin
    out = subprocess.check_output([bin_path, "--dump-crosscheck"], text=True)
    vec = json.loads(out)
    q1, q2 = vec["q1"], vec["q2"]
    a, b = vec["a"], vec["b"]
    ref_q1 = negacyclic_mul(a, b, q1)
    ref_q2 = negacyclic_mul(a, b, q2)
    ref_Z = negacyclic_mul_Z(a, b)

    assert vec["c_q1"] == ref_q1, "MISMATCH on Q1 negacyclic NTT!"
    assert vec["c_q2"] == ref_q2, "MISMATCH on Q2 negacyclic NTT!"
    assert vec["c_crt"] == ref_Z, "MISMATCH on 54-bit CRT signed reconstruction!"
    print(
        "PYTHON_CROSSCHECK: PASS (64/64 Q1, 64/64 Q2, 64/64 exact 54-bit CRT "
        "signed match vs schoolbook Z[X]/(X^64+1))"
    )


if __name__ == "__main__":
    main()
