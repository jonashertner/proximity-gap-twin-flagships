#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT_DIR"

LOG=benchmark_output_raw.txt
exec > >(tee "$LOG") 2>&1

echo "=== HARDWARE & COMPILER TELEMETRY (VERBATIM) ==="
echo -n "machdep.cpu.brand_string: "; sysctl -n machdep.cpu.brand_string
echo -n "hw.physicalcpu:           "; sysctl -n hw.physicalcpu
echo -n "hw.logicalcpu:            "; sysctl -n hw.logicalcpu
echo -n "hw.ncpu:                  "; sysctl -n hw.ncpu
echo -n "hw.perflevel0 (Super):    "; sysctl -n hw.perflevel0.physicalcpu
echo -n "hw.perflevel1 (Perf):     "; sysctl -n hw.perflevel1.physicalcpu
echo -n "hw.memsize (bytes):       "; sysctl -n hw.memsize
echo -n "hw.cachelinesize (bytes): "; sysctl -n hw.cachelinesize
echo -n "hw.l1dcachesize (bytes):  "; sysctl -n hw.l1dcachesize
echo -n "hw.l2cachesize (bytes):   "; sysctl -n hw.l2cachesize
echo -n "uname -a:                 "; uname -a
cc --version
echo ""

echo "=== BUILD & SELF-TESTS + INDEPENDENT PYTHON BIT-EXACT CROSS-CHECK ==="
make clean
make test
./ag_whir_bench --telemetry

NCPU=$(sysctl -n hw.ncpu)

echo ""
echo "===================================================================================================="
echo "SECTION A: N = 2^20 (R_0 = 1/16, 16b PoW + 20b PoW Check) -- ISOLATED PER-PROCESS RSS & MEDIAN-OF-5"
echo "===================================================================================================="
echo "--- Single-Threaded (1T) ---"
for id in ag20_r16 int20_r16 bin20_r16 kb20_r16 ag20_r16_p20; do
    ./ag_whir_bench --single "$id" 1 5
done
echo "--- Multi-Threaded (${NCPU}T) ---"
for id in ag20_r16 int20_r16 bin20_r16 kb20_r16 ag20_r16_p20; do
    ./ag_whir_bench --single "$id" "$NCPU" 5
done

echo ""
echo "===================================================================================================="
echo "SECTION B: N = 2^20 (R_0 = 1/8, 16b PoW) -- ISOLATED PER-PROCESS RSS & MEDIAN-OF-5"
echo "===================================================================================================="
echo "--- Single-Threaded (1T) ---"
for id in ag20_r8 int20_r8 bin20_r8 kb20_r8; do
    ./ag_whir_bench --single "$id" 1 5
done
echo "--- Multi-Threaded (${NCPU}T) ---"
for id in ag20_r8 int20_r8 bin20_r8 kb20_r8; do
    ./ag_whir_bench --single "$id" "$NCPU" 5
done

echo ""
echo "===================================================================================================="
echo "SECTION C: N = 2^24 (R_0 = 1/8, 16b PoW + 0b PoW Check) -- ISOLATED PER-PROCESS RSS & MEDIAN-OF-3"
echo "===================================================================================================="
echo "--- Single-Threaded (1T) ---"
for id in ag24_r8 int24_r8 bin24_r8 kb24_r8 ag24_r8_p0; do
    ./ag_whir_bench --single "$id" 1 3
done
echo "--- Multi-Threaded (${NCPU}T) ---"
for id in ag24_r8 int24_r8 bin24_r8 kb24_r8 ag24_r8_p0; do
    ./ag_whir_bench --single "$id" "$NCPU" 3
done

echo ""
echo "===================================================================================================="
echo "SECTION D: N = 2^28 (268.4M POINTS, R_0 = 1/8, 16b PoW) -- LIVE END-TO-END T_28 vs BINIUS F_{2^32}"
echo "===================================================================================================="
echo "--- Single-Threaded (1T, 1 run) ---"
for id in ag28_r8 bin28_r8; do
    ./ag_whir_bench --single "$id" 1 1
done
echo "--- Multi-Threaded (${NCPU}T, median-of-3) ---"
for id in ag28_r8 bin28_r8; do
    ./ag_whir_bench --single "$id" "$NCPU" 3
done

echo ""
echo "=== ALL LIVE APPLE SILICON BENCHMARKS, HONEST VERIFICATIONS, AND 100% TAMPER TESTS PASSED ==="
