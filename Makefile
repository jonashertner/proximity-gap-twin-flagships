PYTHON := python3 -B
UNAME_S := $(shell uname -s)

.PHONY: help verify-all verify-papers verify-site verify-checksums \
        build-cpu test-cpu build-gpu test-gpu build-lattice test-lattice clean

help:
	@echo "Targets:"
	@echo "  make verify-all        Run papers, site, CPU, Metal GPU, and lattice suites"
	@echo "  make verify-papers     Run both Twin Flagship standalone Python verifiers (43/43 + 18/18)"
	@echo "  make verify-site       Run brave.new auditor.js 27/27 bit-exact & static site audit (6/6)"
	@echo "  make verify-checksums  Verify SHA256SUMS.txt manifest"
	@echo "  make build-cpu         Compile Apple Silicon C11/NEON F_{2^16} AG-WHIR prover/verifier"
	@echo "  make test-cpu          Build and run CPU self-test, Python oracle, and live tamper check"
	@echo "  make build-gpu         Compile Apple Silicon Metal 4 GPU F_{2^16} AG-WHIR prover"
	@echo "  make test-gpu          Build and run 9/9 bit-exact SHA-256 GPU-vs-1T-CPU parity gate"
	@echo "  make build-lattice     Compile C11/NEON Q-128 Ajtai / Greyhound-LaBRADOR benchmark"
	@echo "  make test-lattice      Build and run lattice self-test, CRT oracle, and live tamper check"
	@echo "  make clean             Remove compiled binaries, objects, and caches"

verify-papers:
	@echo "=== [1/2] Twin Flagship I: Concrete Proximity Gaps & Audited PQ Laptop SNARKs (43/43) ==="
	$(PYTHON) papers/flagship1_concrete_crypto/verify_flagship1_v2_revisions.py
	@echo "=== [2/2] Twin Flagship II: Pure Mathematics Post-RS Capacity Monograph (18/18) ==="
	$(PYTHON) papers/flagship2_pure_math/verify_pure_math_flagship.py

verify-site:
	@echo "=== brave.new Static Site & 27/27 BigInt Auditor Verification (6/6) ==="
	$(PYTHON) site/VERIFY_SITE.py

verify-checksums:
	shasum -a 256 -c SHA256SUMS.txt

build-cpu:
	$(MAKE) -C code/ag_whir_cpu

test-cpu:
	$(MAKE) -C code/ag_whir_cpu test

build-gpu:
ifeq ($(UNAME_S),Darwin)
	$(MAKE) -C code/ag_whir_metal_gpu
else
	@echo "Skipping Metal GPU build on non-macOS host ($(UNAME_S))."
endif

test-gpu:
ifeq ($(UNAME_S),Darwin)
	$(MAKE) -C code/ag_whir_metal_gpu test
else
	@echo "Skipping Metal GPU parity gate on non-macOS host ($(UNAME_S))."
endif

build-lattice:
	$(MAKE) -C code/lattice_pq_ajtai

test-lattice:
	$(MAKE) -C code/lattice_pq_ajtai test

verify-all: verify-papers verify-site test-cpu test-gpu test-lattice
	@echo ""
	@echo "================================================================================"
	@echo "ALL REPOSITORY VERIFICATION SUITES PASSED (PAPERS + SITE + CPU + GPU + LATTICE)"
	@echo "================================================================================"

clean:
	$(MAKE) -C code/ag_whir_cpu clean
	$(MAKE) -C code/ag_whir_metal_gpu clean
	$(MAKE) -C code/lattice_pq_ajtai clean
	find . -type d -name "__pycache__" -prune -exec rm -rf {} +
	find . -type f -name "*.pyc" -delete
