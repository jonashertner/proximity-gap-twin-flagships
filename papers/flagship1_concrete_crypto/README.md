# When Asymptotics Give Zero Bits: Concrete Proximity Gaps, Metal-GPU Sub-Hermitian AG-WHIR, and the Post-Quantum Laptop Proof-Size Frontier

**Author:** Jonas Hertner (Independent Researcher, ORCID `0009-0009-4575-8521`)  
**Date:** December 2026

This release bundle contains the publication-ready 50-page monograph (`Hertner_2026_Concrete_Proximity_Gaps_Laptop_PQ_SNARKs.pdf`), complete LaTeX source (`main.tex`), and standalone zero-dependency verification suite (`verify_crypto_flagship_v2.py`).

## Companion Pure-Mathematics Monograph

This cryptographic and hardware-engineering monograph forms Twin Flagship I alongside its companion pure-mathematics monograph (Twin Flagship II):

- **Author:** Jonas Hertner (ORCID `0009-0009-4575-8521`)
- **Title:** *Beyond the Line and the Exponent: Linear-Field Capacity Proximity, Constant-Alphabet Explicit AG Codes, and the Exact Boundaries of Beyond-Johnson Decoding*
- **Cross-Referenced Results:** Theorem 2.2 (unconditional grid-isoperimetric lower bound $r = 2^{\Omega(R(1-R)/\varepsilon)}$), Theorem 2.3 (direct bihomogeneous-Bezout capacity RS curve MCA in `166.58b / 170.90b / 239.94b / 217.44b` fields at $n = 2^{20}$ and `170.58b / 174.90b / 243.76b` at $n = 2^{24}$), Theorem 3.3 (prime-field chord moments and $D_{\mathrm{Ell,irr}}$ analysis), and Theorem 6.4 (canonical layered butterfly $\Omega(N \log N)$ wall and evaluation-constrained Universal Johnson MCA). Its companion verifier (`verify_pure_math_flagship.py`) runs `18/18` check groups in under 10 seconds.

## Scope of Results (Five Parts)

The monograph establishes an audited, zero-$O(\cdot)$ map of concrete proximity gaps, live Apple-silicon algebraic-geometry proving, strict linear-time prover walls, and 128-bit post-quantum laptop proof sizes:

1. **Part I (Tightened Prime-Field RS Proximity Gaps, Kambire Collapse, and $D_{\mathrm{Ell,irr}}$):** Five exact algebraic tightenings (`S1` to `S5`) reclaim `140.32` bits ($1.74 \times 10^{42}\times$), lower $p_{\min}$ to `32,768`, and certify unconditional beyond-Johnson exact-support line-MCA at $R = 1/8, \alpha = 0.35$ across KoalaBear (`53.9b` E4, `84.9b` E5, `115.8b` E6; `46.8b` E6 at $\alpha = 0.3000$; `73.3b` E6 at $R = 1/2, \alpha = 0.6875$), BabyBear (`53.5b` E4, `84.5b` E5, `115.4b` E6), Goldilocks (`51.9b` E2, `115.9b` E3 at $N = 2^{20}$), BN254 (`177.5b`), and BLS12-381 (`178.8b`). Near capacity, the Extension-Field Kambire Lift saturates $\mathbb{F}_{17^2}$ (`289/289`) and $\mathbb{F}_{37^2}$ (`1,368/1,369`), driving `KB-E4/E5/E6` to `0` bits by $\alpha = 0.12695$ ($R = 1/8$) and $0.50391$ ($R = 1/2$). The elliptic domain $D_{\mathrm{Ell,irr}}$ eliminates shifted-coset attacks for $r \ge 5$ via a zero-exception $\frac{3}{2}\sqrt{p}$ Weil bound (`1,013,048` cosets), subject to explicit small-$r$ ($r \in \{2, 3\}$) and sublinear $O(\log p)$ defining-cubic $\psi(X) = X^3 + A X + B$ caveats (`48,776/50,000` bad $\lambda \in \mathbb{F}_{1009^2}$).
2. **Part II (Subspace-Design FRI, Consecutive-Power Folded FRI, and Existential Laptop-Field Bridge):** Exact Shifted Minkowski-Trace witnesses show single-subgroup failure; multiplicative and additive coset unions restore $O(n \log n)$ FFTs and all-round FRI invariance; Punctured-MDS and Galois-movement walls bar unfolded designs from small extensions ($\log_2 m \ge 1,328.77$). Consecutive-Power $s$-Folded FRI delivers `135.63b` (`-33.6%` queries) and `135.08b` (`-42.2%`) on `KB-E5`, `128.64b` on `KB-E4` (24b PoW), and `172.68b` on `GL-E3`. Direct $\mathbb{F}_q$ bihomogeneous Bezout splitting bridges to an existential random-domain capacity RS MCA theorem (matching Twin Flagship II Theorem 2.3) clearing 128 bits over `166.58b` to `239.94b` fields at $n = 2^{20}$ (`170.58b` to `243.76b` at $2^{24}$; `217.44b` for quadratic curves).
3. **Part III (Sub-Hermitian $\mathbb{F}_{2^{16}}$ AG-WHIR and Live Apple-Silicon Metal GPU Proving):** Rectangular Artin-Schreier tensor subcodes, zero-quotienting rank-1 OOD checks, five-line Subcode-MCA transfer, $\mathbb{F}_{2^{192}}$ quotient splitting, and tower $\mathcal{T}_{28}$ ($N = 2^{28}$, $g = 1,017,600$) set the 128-bit unconditional pure-hash polylog frontier at `107.23` KiB ($2^{24}$) and `155.94` KiB ($2^{28}$) at 16-bit PoW (worst-case deduplicated), while genus-0 Interleaved $\mathbb{F}_{2^{16}}$ RS wins at $2^{20}$ (`44.69` KiB at $R_0 = 1/16$, 20b PoW; `66.64` KiB at $R_0 = 1/8$, 16b PoW). Measured live on an Apple M5 Pro (`18` CPU cores, `20` Metal 4 GPU cores, `64` GiB unified RAM), streaming GPU $\mathcal{T}_{28}$ proves $2^{28}$ (`268.4M` points) in **`71.14` ms** (`14.06` proofs/s, `2.81x` faster than GPU Binius-32) using **`0.77` GiB** unified RAM (`3.82x` less than CPU), `0.585` ms verification, and `9/9` bit-exact SHA-256 GPU-to-CPU parity.
4. **Part IV (Strict-$O(N)$ Prover Limits and Evaluation-Constrained Universal Johnson MCA):** Canonical layered rate-preserving butterfly circuits obey an exact $\Omega(N \log N)$ addition lower bound; evaluation-constrained Universal Johnson MCA breaks the KTZ26 `PG(3,2)` barrier (`131.4b` to `136.2b` over 20-byte $\mathbb{F}_{2^{160}}$ at $2^{28}$); strict-$O(N)$ polylog schemes hit an impossible-capacity physical floor of `90.10 / 135.38 / 181.07` KiB at `2^20 / 2^24 / 2^28` (16b PoW); fair `ListBlaze` lands at `140.4 / 194.8 / 253.1` KiB (with random `D-RAA` explicitly tagged asymptotic, uncertified at finite $N$); and deterministic MDS `RS-ListLigero` reaches **`37.73 / 55.18` KiB** ($O(\sqrt{N})$ verify $\approx 0.05$ ms) at $N_{\mathrm{code}} = 2^{20}$.
5. **Part V (Post-Quantum Lattices, Non-Lattice Impossibility, and Designated-Verifier Trade-Offs):** Under standard Quantum-128 Module-SIS ($\beta \ge 484$), enforcing strict $\ell_2$-LaBRADOR rules (single-limb `Power2Round` remainder $r_0$, exact mod-$q$ Gram polynomials $g_{ij}$, exact 2-transcript $t_L$ multipliers, and exact Fincke-Pohst octic invertibility for $q = 268,435,313$) establishes the repaired transparent frontier at **`44.28` to `53.83` KiB** (`2D Greyhound-Trunc`) and **`45.92` to `57.51` KiB** (`3D Norm-Reset Cube`, `0.9` to `2.5` ms verify), alongside live Apple M5 Pro C11/NEON measurements (`194.07` ms / `53.72` KiB on `64` MiB `T28-msg`). Rank-metric ($r m \ge 2 w \max(m, n)$), Hamming/LPN, `VOLEitH` (`32` MiB), and Rate-1 RGSW FHE (`256` MiB/ct) hit hard structural walls, while sub-10 KiB designated-verifier `LUNA+` (`~5.42` KiB) requires `761,052` Poseidon2 R1CS, a `6.27` GiB CRS, and carries the mandatory STOC 2024 Q-OLWE caveat.

## Release Bundle Structure and Checksums

```text
release_bundle/
├── Hertner_2026_Concrete_Proximity_Gaps_Laptop_PQ_SNARKs.pdf   # 50-page monograph (linearized, metadata-free)
├── main.tex                                                    # Complete self-contained LaTeX source
├── verify_crypto_flagship_v2.py                                # Zero-dependency Python 3 verifier (39/39 checks)
└── README.md                                                   # Bundle overview, companion links, and checksums
```

| File | Bytes | SHA-256 |
| :--- | ---: | :--- |
| `Hertner_2026_Concrete_Proximity_Gaps_Laptop_PQ_SNARKs.pdf` | `586,440` | `561158bf3c6f0fd40423303ba85b0f4659b2a97704356e302447bb423970a6a7` |
| `main.tex` | `250,511` | `42c5c722b55f396247a1f564c5c31cb678a3fb042002c610ada4f0d8e601735d` |
| `verify_crypto_flagship_v2.py` | `171,652` | `a4f17494e01f3506f3e9d6c6b57e347273e7f77ed533e9e3dad6b3847fd2efb6` |
| `README.md` | (this file) | see release manifest |

The shipped PDF is 50 pages (US Letter), linearized (`Optimized: yes`), with clickable section bookmarks preserved and all document metadata stripped blank (zero Title, Author, Creator, Producer, Date, XMP, TeX, OS, or path traces).

## Reproducing All Quantitative Verifications

Requires Python 3.9 or newer using only the Python standard library (zero external packages):

```sh
python3 verify_crypto_flagship_v2.py
```

Expected result: all **`39 / 39`** independent check groups pass with exit status `0` (measured runtime: ~`69` seconds on Apple M5 Pro), covering every numerical table, finite-field test, counterexample witness, byte schedule, exact rational LLL / Fincke-Pohst sphere proof, and post-quantum lattice optimizer bound in the manuscript.

## Rebuilding the PDF from Source

```sh
tectonic main.tex
```

`main.tex` compiles cleanly with zero LaTeX errors, zero undefined references or citations, and zero overfull or underfull box warnings.
