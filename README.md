# Concrete Proximity Gaps, Post-Quantum Laptop SNARKs, and Post-RS Capacity Coding Theory

**Author:** Jonas Hertner (Independent Researcher, ORCID `0009-0009-4575-8521`)  
**Portal:** [brave.new](https://brave.new) (Brave New Cryptography, zero trackers, zero proprietary dependencies)  
**Release Date:** December 2026

This self-contained, one-command reproducible open-source release bundles **both Twin Flagship monographs**, their zero-dependency finite-field and algebraic verification suites (`39/39` + `18/18` check groups), the compiled **Apple Silicon C11/NEON and Metal 4 GPU** $\mathbb{F}_{2^{16}}$ Sub-Hermitian AG-WHIR prover/verifier engines, the audited **Quantum-128 Lattice PCS** (`Greyhound + LaBRADOR`) benchmark and impossibility suite, and the synced static **`brave.new`** interactive client-side ZK proximity security auditor.

---

## One-Command Reproducibility

Requires Python 3.9+, Node.js (for the client-side `auditor.js` bit-exact BigInt parity check), and a C11 compiler (`clang`/`cc`; macOS with Apple Silicon Metal for the GPU target):

```bash
make verify-all
```

Targeted verification and build commands:

```bash
make verify-papers     # Twin Flagship I (39/39 checks) + Twin Flagship II (18/18 checks)
make verify-site       # brave.new auditor.js 27/27 BigInt parity + HTML/hygiene/HTTP audit (6/6)
make test-cpu          # Build & verify C11/NEON AG-WHIR prover, Python oracle, and 6/6 tamper suite
make test-gpu          # Build & verify Metal 4 GPU AG-WHIR 9/9 bit-exact SHA-256 parity vs 1T CPU
make test-lattice      # Build & verify C11/NEON Q-128 Ajtai/Greyhound-LaBRADOR & 54-bit CRT oracle
make verify-checksums  # Verify SHA256SUMS.txt across all release PDFs, TeX, verifiers, and site files
make clean             # Remove compiled binaries, object files, and caches
```

---

## Repository Layout

```text
.
├── README.md                                 # Overview, SHA-256 manifest, and reproduction commands
├── Makefile                                  # Top-level verify-all, verify-papers, verify-site, build/test
├── SHA256SUMS.txt                            # Cryptographic SHA-256 manifest of release artifacts
├── LICENSE-MIT                               # Code dual-license (MIT)
├── LICENSE-APACHE                            # Code dual-license (Apache-2.0)
├── LICENSE-CC-BY-4.0                         # Manuscripts, figures, and datasets license (CC-BY-4.0)
├── papers/
│   ├── flagship1_concrete_crypto/            # Twin Flagship I (50 pp.): PDF, main.tex, verifier (39/39), README
│   └── flagship2_pure_math/                  # Twin Flagship II (40 pp.): PDF, main.tex, verifier (18/18), README
├── code/
│   ├── ag_whir_cpu/                          # Portable C11/ARM64 NEON F_{2^16} AG-WHIR, Binius-32 & KoalaBear
│   ├── ag_whir_metal_gpu/                    # Apple Silicon Metal 4 GPU streaming AG-WHIR + 9/9 SHA-256 parity
│   └── lattice_pq_ajtai/                     # C11/NEON Q-128 Ajtai/Greyhound-LaBRADOR + Python CRT & optimizer
└── site/                                     # Synced brave.new static portal (index, ledger, auditor.js, styles, VERIFY_SITE.py)
```

---

## Authoritative Release Manifest (SHA-256)

Every shipped PDF is linearized (`Optimized: yes`) with clickable bookmarks preserved and all document metadata stripped blank. Verify every tracked release file with `shasum -a 256 -c SHA256SUMS.txt`.

| Artifact | Bytes | SHA-256 |
| :--- | ---: | :--- |
| `papers/flagship1_concrete_crypto/Hertner_2026_Concrete_Proximity_Gaps_Laptop_PQ_SNARKs.pdf` (50 pp.) | `586,440` | `561158bf3c6f0fd40423303ba85b0f4659b2a97704356e302447bb423970a6a7` |
| `papers/flagship1_concrete_crypto/main.tex` | `250,511` | `42c5c722b55f396247a1f564c5c31cb678a3fb042002c610ada4f0d8e601735d` |
| `papers/flagship1_concrete_crypto/verify_crypto_flagship_v2.py` (`39/39` checks) | `171,652` | `a4f17494e01f3506f3e9d6c6b57e347273e7f77ed533e9e3dad6b3847fd2efb6` |
| `papers/flagship2_pure_math/Hertner_2026_Beyond_Line_And_Exponent_Post_RS_Capacity.pdf` (40 pp.) | `479,528` | `8320d45b3554bad0691c186848183b381bb005431e5eb8ae1a78af1d35067a16` |
| `papers/flagship2_pure_math/main.tex` | `193,381` | `622ff34cf860b9c657c476700cb9b8991ccb56f0a991a9fdc2f218c71be762b6` |
| `papers/flagship2_pure_math/verify_pure_math_flagship.py` (`18/18` checks) | `100,815` | `71a72e8909433539b94cea20f5afbdab49dfec7f5006579bddcf2edbf1b02726` |
| `site/index.html` (synced `brave.new` portal) | `28,803` | `3d482dcc34d4ae39f10749878842b26997cfe3d7783505f715eba520d72a29a3` |
| `site/ledger.html` (Public Falsification & Errata Ledger) | `28,869` | `574b38d500f4616390ba5c37534cd78a9a0aec4213d2faa4ea4b3e45a3fff70b` |
| `site/auditor.js` (client-side BigInt auditor, `27/27` exact) | `85,910` | `c960469f1e2abb283a052e10ea908e7dd7e69920dfb3323759df955b82d2fa2f` |
| `site/styles.css` | `13,579` | `448a75ed6d583f709a137b975129b851dfe573d1326935e516433a1b98b38da9` |

---

## Headline Verified Results

### 1. Twin Flagship I (`papers/flagship1_concrete_crypto/`, 50 pp., `39/39` PASS)
*When Asymptotics Give Zero Bits: Concrete Proximity Gaps, Metal-GPU Sub-Hermitian AG-WHIR, and the Post-Quantum Laptop Proof-Size Frontier*

- **Tightened Concrete RS Proximity Certificates (`S1` to `S5`):** Reclaims `140.32` bits ($1.74 \times 10^{42}\times$) over naive asymptotic hidden-derivative bounds, certifying `27/27` production rows across KoalaBear (`53.9b` E4, `84.9b` E5, `115.8b` E6 at $R = 1/8, \alpha = 0.35$; `69.19b` 128-query `koalaIRS12` / `73.3b` E6 MCA at $R = 1/2, \alpha = 0.6875$), BabyBear (`53.5b / 84.5b / 115.4b`), Goldilocks (`51.9b` E2, `115.9b` E3), BN254 (`177.5b`), and BLS12-381 (`178.8b`).
- **Extension-Field Kambire Lift & Elliptic $D_{\mathrm{Ell,irr}}$ Scope:** Saturates $\mathbb{F}_{17^2}$ (`289/289`) and $\mathbb{F}_{37^2}$ (`1,368/1,369`), driving `KB-E4/E5/E6` to `0` bits near capacity, while proving zero-exception $\frac{3}{2}\sqrt{p}$ shifted-coset immunity for $D_{\mathrm{Ell,irr}}$ ($r \ge 5$) with explicit small-$r$ ($r \in \{2, 3\}$) and sublinear defining-cubic $\psi(X) = X^3 + AX + B$ boundaries.
- **Consecutive-Power $s$-Folded FRI & Sub-Hermitian $\mathbb{F}_{2^{16}}$ AG-WHIR:** `135.63b` (`-33.6%` queries) on `KB-E5` and `172.68b` on `GL-E3`; unconditional 128-bit pure-hash polylog frontier at `107.23` KiB ($2^{24}$, $\mathcal{H}_{256}$) and `155.94` KiB ($2^{28}$, $\mathcal{T}_{28}$) worst-case deduplicated (`16`-bit PoW), with genus-0 Interleaved $\mathbb{F}_{2^{16}}$ RS winning at $2^{20}$ (`44.69` KiB at $R_0 = 1/16$, 20b PoW).
- **Strict-$O(N)$ Floors & Repaired Q-128 Lattice Pareto:** Proves an $\Omega(N \log N)$ addition wall for canonical layered butterflies, `90.10 / 135.38 / 181.07` KiB strict-$O(N)$ polylog physical floors, deterministic MDS `RS-ListLigero` at `37.73 / 55.18` KiB ($N_{\mathrm{code}} = 2^{20}$), transparent Q-128 Module-SIS ($\beta \ge 484$) frontier at `44.28` to `53.83` KiB (`2D Greyhound-Trunc`) and `45.92` to `57.51` KiB (`3D Norm-Reset Cube`), non-lattice impossibility bounds, and designated-verifier `LUNA+` (`~5.42` KiB, `6.27` GiB CRS, STOC 2024 Q-OLWE caveat).

### 2. Twin Flagship II (`papers/flagship2_pure_math/`, 40 pp., `18/18` PASS)
*Beyond the Line and the Exponent: Linear-Field Capacity Proximity, Constant-Alphabet Explicit AG Codes, and the Exact Boundaries of Beyond-Johnson Decoding*

- **Direct Bihomogeneous-Bezout RS Capacity MCA & Sharp $r = 2^{\Theta(1/\varepsilon)}$ Dichotomy:** Eight-line Base-$(B + \ell)$ multilinear closing (`3,068.3x` to `12,065.4x` exponent collapse) matched by an unconditional $\mathbb{Z}^s$ grid edge-isoperimetric lower bound $r = 2^{\Omega(R(1-R)/\varepsilon)}$; self-contained 128-bit beyond-Johnson capacity RS MCA in `166.58` to `239.94` bits ($n = 2^{20}$) and `170.58` to `243.76` bits ($n = 2^{24}$); minimal homogeneous degree-2 Koszul syzygy ($n = 8, k = 6, d = 133$) disproving zero-slack subspace GM-MDS in every characteristic.
- **Explicit Constant-Alphabet Capacity AG Codes & Prime-Field Curves:** Deterministic $O(N^3)$-time constant-alphabet plain $F$-linear AG codes via two-field decoupling over Kummer-over-Garcia-Stichtenoth towers; deterministic $\mathrm{poly}(N)$-time Serre prime-field curves breaking $q \ge N$ down to $q = p = (R + o(1))N$ via Hochschild Frobenius lifts and $p$-adic Khuri-Makdisi torsion snapping.
- **Strict-$O(N)$ AEL, Full-Degree Reed-Muller, Exact Tensor Closure, and Complete Characteristic-2 Classification:** `146.8`-bit unbalanced Bernstein sharpening, rescued full-degree $\mathrm{RM}_{\mathbb{F}_q}(\mathbb{F}_p^m, d)$ curve MCA, exact tensor subspace-design closure, deterministic $\mathrm{poly}(N)$ beyond-Johnson char-2 $V_d$ decoders for $\rho < 1/4$, and the universal $|\det(M_{\le W})| = 1$ single-stage Frobenius-Hasse decoupling wall.

### 3. Live Apple Silicon CPU, Metal 4 GPU, and Lattice Codebases (`code/`)
- **`code/ag_whir_cpu/`:** Zero-dependency C11 + ARM64 NEON/PMULL implementation of $\mathbb{F}_{2^{16}}$ Sub-Hermitian AG-WHIR ($\mathcal{C}_{20}, \mathcal{H}_{256}, \mathcal{T}_{28}$), Interleaved $\mathbb{F}_{2^{16}}$ RS, Fair $\mathbb{F}_{2^{32}}$ Binius-WHIR, and KoalaBear $\mathbb{F}_{p^6}$ WHIR, with pure-Python finite-field/AG-FFT/BLAKE3 cross-checks and 6-attack 1-bit tamper rejection.
- **`code/ag_whir_metal_gpu/`:** Streaming zero-copy Metal 4 GPU compute shaders (`shaders/ag_whir_kernels.metal`) sharing `../ag_whir_cpu/src`. Measured live on Apple M5 Pro (`20` GPU cores, `18` CPU cores, `64` GiB unified RAM): `10.04` ms at $2^{24}$ ($\mathcal{H}_{256}$) and `71.14` ms at $2^{28}$ ($\mathcal{T}_{28}$, `0.77` GiB unified RAM, `2.81x` faster than GPU Binius-32, `0.585` ms verify), passing `9/9` bit-exact SHA-256 parity against the deterministic 1T CPU prover.
- **`code/lattice_pq_ajtai/`:** C11 + ARM64 NEON 2-prime 54-bit CRT negacyclic NTT engine for Q-128 `Greyhound + LaBRADOR` over $\mathbb{Z}_q[X]/(X^{64} + 1)$ (`194.07` ms / `53.72` KiB on 64 MiB `T28-msg`) plus SWIFFT-128 Merkle benchmark, pure-Python 54-bit CRT oracle, and Module-SIS/LWE wire-size optimizer (`lattice_pcs_optimizer.py`).

### 4. Synced `brave.new` Static Portal (`site/`)
Zero-tracker, zero-CDN, zero-cookie static site (`index.html`, `ledger.html`, `auditor.js`, `styles.css`, `VERIFY_SITE.py`). Preview locally on loopback:

```bash
python3 -m http.server 8080 --bind 127.0.0.1 --directory site
```

---

## Licensing

- **Code, build scripts, shaders, verifiers, and web assets** (`code/`, `site/`, `Makefile`, `papers/*/*.py`): dual-licensed under **MIT** ([LICENSE-MIT](LICENSE-MIT)) or **Apache-2.0** ([LICENSE-APACHE](LICENSE-APACHE)), at your option.
- **Monographs, TeX sources, figures, and datasets** (`papers/*/*.pdf`, `papers/*/*.tex`, `papers/*/README.md`): licensed under **CC-BY-4.0** ([LICENSE-CC-BY-4.0](LICENSE-CC-BY-4.0)).
