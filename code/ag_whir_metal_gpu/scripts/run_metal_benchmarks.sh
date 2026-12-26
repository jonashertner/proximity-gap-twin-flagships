#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT_DIR"

OUT="$ROOT_DIR/benchmark_output_raw.txt"

{
    echo "================================================================================"
    echo "Apple Silicon Metal GPU + Streaming Zero-Copy F_{2^16} AG-WHIR"
    echo "Timestamp (UTC): $(date -u +"%Y-%m-%dT%H:%M:%SZ")"
    echo "================================================================================"
    echo ""
    echo "=== SYSTEM PROFILER GPU TELEMETRY ==="
    system_profiler SPDisplaysDataType | grep -E "Chipset Model|Total Number of Cores|Metal Support|Vendor" || true
    echo ""

    ./ag_whir_metal_bench --telemetry
    ./ag_whir_metal_bench --primitives

    echo ""
    echo "================================================================================"
    echo "ISOLATED PER-PROCESS BENCHMARKS (EXACT STEADY-STATE, COLD-ALLOC & PEAK MEMORY)"
    echo "================================================================================"
    ./ag_whir_metal_bench --single ag20_r16   5 3
    ./ag_whir_metal_bench --single ag20_r8    5 3
    ./ag_whir_metal_bench --single bin20_r16  5 3
    ./ag_whir_metal_bench --single bin20_r8   5 3
    ./ag_whir_metal_bench --single ag24_r8    5 3
    ./ag_whir_metal_bench --single ag24_r8_p0 5 3
    ./ag_whir_metal_bench --single bin24_r8   5 3
    ./ag_whir_metal_bench --single ag28_r8    3 2
    ./ag_whir_metal_bench --single bin28_r8   3 2

    ./ag_whir_metal_bench --ablation-stage3
    ./ag_whir_metal_bench --parity

    echo ""
    echo "================================================================================"
    echo "METAL GPU AG-WHIR FULL BENCHMARK SUITE COMPLETED SUCCESSFULLY"
    echo "================================================================================"
} | tee "$OUT"
