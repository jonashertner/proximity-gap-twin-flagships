# Concrete Proximity Gaps, Post-Quantum Laptop SNARKs, and Post-RS Capacity Coding Theory

**Author:** Jonas Hertner (Independent Researcher, ORCID `0009-0009-4575-8521`)  
**Portal:** [brave.new](https://brave.new) (Brave New Cryptography, zero trackers, zero proprietary dependencies)  
**Release:** `v1.1.0` (December 2026; synchronized with HexagonMath `2612.08316v2` and `2612.08317v2`)

This self-contained, one-command reproducible open-source release bundles **both revised v2 Twin Flagship monographs**, their zero-dependency finite-field and algebraic verification suites (`43/43` + `18/18` check groups), the compiled **Apple Silicon C11/NEON and Metal 4 GPU** $\mathbb{F}_{2^{16}}$ Sub-Hermitian AG-WHIR prover/verifier engines, the audited **Quantum-128 Lattice PCS** (`Greyhound + LaBRADOR`) benchmark and impossibility suite, and the synced static **`brave.new`** interactive client-side ZK proximity security auditor.

---

## One-Command Reproducibility

Requires Python 3.9+, Node.js (for the client-side `auditor.js` bit-exact BigInt parity check), and a C11 compiler (`clang`/`cc`; macOS with Apple Silicon Metal for the GPU target):

```bash
make verify-all
```

Targeted verification and build commands:

```bash
make verify-papers     # Twin Flagship I (43/43 checks) + Twin Flagship II (18/18 checks)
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
│   ├── flagship1_concrete_crypto/            # Twin Flagship I v2 (57 pp.): PDF, main.tex, verifier (43/43), changelog, README
│   └── flagship2_pure_math/                  # Twin Flagship II v2 (50 pp.): PDF, main.tex, verifier (18/18), changelog, README
├── code/
│   ├── ag_whir_cpu/                          # Portable C11/ARM64 NEON F_{2^16} AG-WHIR, Binius-32 & KoalaBear
│   ├── ag_whir_metal_gpu/                    # Apple Silicon Metal 4 GPU streaming AG-WHIR + 9/9 SHA-256 parity
│   └── lattice_pq_ajtai/                     # C11/NEON Q-128 Ajtai/Greyhound-LaBRADOR + Python CRT & optimizer
└── site/                                     # Synced brave.new static portal (index, ledger, auditor.js, styles, VERIFY_SITE.py)
```

---

## Authoritative Release Manifest (`v1.1.0`, SHA-256)

Every shipped PDF is linearized (`Optimized: yes`) with clickable bookmarks preserved and all document metadata stripped blank. Verify every tracked release file with `shasum -a 256 -c SHA256SUMS.txt`.

| Artifact | Bytes | SHA-256 |
| :--- | ---: | :--- |
| `papers/flagship1_concrete_crypto/Hertner_2026_Concrete_Proximity_Gaps_Laptop_PQ_SNARKs.pdf` (`v2`, 57 pp.) | `625,907` | `937ec0f43f4a71f2221c05b7699035b0bf62af109a1b4637aa87e299bf8c6991` |
| `papers/flagship1_concrete_crypto/main.tex` | `281,486` | `bc38243661667be3f39eb8fba287543ff17e9a71103321b27281c5531b6f42a2` |
| `papers/flagship1_concrete_crypto/verify_flagship1_v2_revisions.py` (`43/43` checks) | `193,570` | `a167e27cb73157377a04e37a1b7a2c2778262f5190b61586bed9a1d5acbe403b` |
| `papers/flagship1_concrete_crypto/HEXAGON_RESPONSE_AND_CHANGELOG.md` | `16,821` | `b5e2824a21ed9e6ec417ee2ca3ffaad3914a750a5661e99b12bba3d7a6025410` |
| `papers/flagship2_pure_math/Hertner_2026_Beyond_Line_And_Exponent_Post_RS_Capacity.pdf` (`v2`, 50 pp.) | `625,531` | `67086f7cab4602dcf3bcf5805cd8dff367753a721ce9a210c539d15554d23840` |
| `papers/flagship2_pure_math/main.tex` | `234,423` | `5554036ee21c8f7e1b885919340d0c7a2b542eba72dd7df5966a42c73bf6b2e2` |
| `papers/flagship2_pure_math/verify_pure_math_flagship.py` (`18/18` checks) | `117,950` | `a24024964d17bb2a8d8eb58d7141d6ce8ec0a4a6f40f72fe0fa6730de92e2684` |
| `papers/flagship2_pure_math/HEXAGON_RESPONSE_AND_CHANGELOG.md` | `20,613` | `e53ef1715c369022990edb556ae9d574d0bf10c0c97e6077cd52f07db0753968` |
| `site/index.html` (synced `brave.new` portal) | `29,338` | `091f75f9a6e3ef2e681863ce085686cc4d8fd88cfe6db1c5cccafe56ddf0eff3` |
| `site/ledger.html` (Public Falsification & Errata Ledger) | `28,869` | `574b38d500f4616390ba5c37534cd78a9a0aec4213d2faa4ea4b3e45a3fff70b` |
| `site/auditor.js` (client-side BigInt auditor, `27/27` exact) | `85,910` | `c960469f1e2abb283a052e10ea908e7dd7e69920dfb3323759df955b82d2fa2f` |
| `site/styles.css` | `13,579` | `448a75ed6d583f709a137b975129b851dfe573d1326935e516433a1b98b38da9` |

---

## Headline Verified Results (`v1.1.0`)

### 1. Twin Flagship I (`papers/flagship1_concrete_crypto/`, `2612.08316v2`, 57 pp., `43/43` PASS)
*When Asymptotics Give Zero Bits: Concrete Proximity Gaps, Metal-GPU Sub-Hermitian AG-WHIR, and Audited Hash- vs. Lattice-Based Laptop Proof Sizes* ([changelog](papers/flagship1_concrete_crypto/HEXAGON_RESPONSE_AND_CHANGELOG.md))

- **Tightened Concrete RS Proximity Certificates (`S1` to `S5`):** Reclaims `140.32` bits ($1.74 \times 10^{42}\times$) over naive asymptotic hidden-derivative bounds, certifying `27/27` production rows across KoalaBear (`53.9b` E4, `84.9b` E5, `115.8b` E6 at $R = 1/8, \alpha = 0.35$; `69.19b` 128-query `koalaIRS12` / `73.3b` E6 MCA at $R = 1/2, \alpha = 0.6875$), BabyBear (`53.5b / 84.5b / 115.4b`), Goldilocks (`51.9b` E2, `115.9b` E3), BN254 (`177.5b`), and BLS12-381 (`178.8b`), explicitly distinguished from concurrent concrete works (`DKT26`, `JXYZZ26`).
- **Extension-Field Kambire Lift & Elliptic $D_{\mathrm{Ell,irr}}$ Scope:** Saturates $\mathbb{F}_{17^2}$ (`289/289`) and $\mathbb{F}_{37^2}$ (`1,368/1,369`), driving `KB-E4/E5/E6` to `0` bits near capacity, while proving zero-exception $\frac{3}{2}\sqrt{p}$ shifted-coset immunity for $D_{\mathrm{Ell,irr}}$ ($r \ge 5$) with explicit small-$r$ ($r \in \{2, 3\}$) and sublinear defining-cubic $\psi(X) = X^3 + AX + B$ boundaries.
- **Consecutive-Power $s$-Folded FRI (Commit vs. Overall Soundness) & Sub-Hermitian $\mathbb{F}_{2^{16}}$ AG-WHIR:** Table 11 explicitly separates commit-phase soundness (`135.63b` uniform / `137.32b` geometric on `KB-E5` at $R = 1/4, \varepsilon = 0.10$; `130.33b` geometric on `KB-E4` with 24b PoW; `172.68b` uniform on `GL-E3`) from overall combined FRI soundness (`128.23b` to `129.12b`). Sub-Hermitian AG-WHIR achieves unconditional 128-bit pure-hash proofs across strictly equal message sizes $K \in \{2^{16}, 2^{21}, 2^{24}, 2^{25}, 2^{28}\}$: `43.82` KiB expected (`46.62` WC) at $K = 2^{16}$, `101.53` (`107.23` WC) on $\mathcal{H}_{256}$ ($K = 2^{21}$), `121.82` (`127.36` WC) on $\mathcal{T}_{28}$ at $R_0 = 1/16$ (`139.06` on $\mathcal{T}_{27}$ at $R_0 = 1/8$, $K = 2^{24}$), `149.23` (`155.94` WC) on $\mathcal{T}_{28}$ ($K = 2^{25}$), and `187.45` (`194.94` WC) via $8\times$-interleaved $\mathcal{T}_{28}$ ($K = 2^{28}$).
- **Scoped Strict-$O(N)$ Three-Tier Floors & Audited Q-128 Lattice Comparison:** Proves an $\Omega(N \log N)$ addition wall for canonical layered butterflies, explicit three-tier architectural floors in Proposition 3 across $K \in \{2^{16}, 2^{21}, 2^{24}, 2^{25}, 2^{28}\}$ (`20.43` to `39.93` KiB Round-0 any-Merkle-IOPP; `37.16` to `109.10` KiB full-capacity Level-1 WHIR; `54.88` to `181.07` KiB at $R_0 = 1/16$ and `57.89` to `189.73` KiB at rate-matched $R_0 = 1/8$), deterministic MDS `RS-ListLigero` (`37.73 / 55.18` KiB at $K = 2^{16}, 2^{17}$), transparent Q-128 Module-SIS ($\beta \ge 484$) proofs at `44.28` to `53.83` KiB (`2D Greyhound-Trunc`) and `45.92` to `57.51` KiB (`3D Norm-Reset Cube`), complete non-asymptotic Rank/Hamming linear-syndrome impossibility proofs (Theorem 19), and designated-verifier `LUNA+` (`~5.42` KiB, `6.27` GiB CRS, STOC 2024 Q-OLWE caveat).

### 2. Twin Flagship II (`papers/flagship2_pure_math/`, `2612.08317v2`, 50 pp., `18/18` PASS)
*Beyond the Line and the Exponent: Linear-Field Capacity Proximity, Constant-Alphabet Explicit AG Codes, and the Exact Boundaries of Beyond-Johnson Decoding* ([changelog](papers/flagship2_pure_math/HEXAGON_RESPONSE_AND_CHANGELOG.md))

- **Direct Bihomogeneous-Bezout RS Capacity MCA, $r = 2^{\Theta(1/\varepsilon)}$ Dichotomy, & Strictly Semistable Koszul Disproof ($U_{35}$):** Eight-line Base-$(B + \ell)$ multilinear closing (`3,068.3x` to `12,065.4x` exponent collapse) matched by an unconditional $\mathbb{Z}^s$ grid edge-isoperimetric lower bound $r = 2^{\Omega(R(1-R)/\varepsilon)}$; self-contained 128-bit beyond-Johnson capacity RS MCA in `166.58` to `239.94` bits ($n = 2^{20}$) and `170.58` to `243.76` bits ($n = 2^{24}$); and the strictly semistable $35$-dimensional $S_7$-module $U_{35} = \ker(D) \cap W_{\mathrm{ml}}(2, 7)$ ($n = 7, k = 5, \dim K_i = 26, \tau = 26/35 > 5/7$, unimodular over $\mathbb{Z}$ with complete all-characteristic submodule lattices for $p = 0, 2, 3, p \ge 5$) refuting zero-slack subspace GM-MDS in every characteristic (Theorem 2.4).
- **Explicit Constant-Alphabet Capacity AG Subspace-Design Codes & Prime-Field Curves:** Self-contained Two-Field Decoupling (Lemma 4.1 & Theorem 4.1) over explicit Kummer-over-GS2 towers with corrected divisibility $L \mid (q - 1)$, degree-weighted genus, and Shum subcode dimension yields deterministic $O_{r,\varepsilon}(N_n^3)$-time constant-alphabet plain $F$-linear AG subspace-design codes along geometric lengths $N_n \to \infty$ (Theorem 4.2, explicitly contrasted with `XYZ26` and `YZ26`), alongside deterministic $\mathrm{poly}(N)$-time Serre prime-field curves breaking $q \ge N$ down to $q = p = (R + o(1))N$.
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
