# When Asymptotics Give Zero Bits: Concrete Proximity Gaps, Metal-GPU Sub-Hermitian AG-WHIR, and Audited Hash- vs. Lattice-Based Laptop Proof Sizes

**Author:** Jonas Hertner (Independent Researcher, ORCID `0009-0009-4575-8521`)  
**Version:** v2 (December 2026; revised for HexagonMath `2612.08316v2`)

This release bundle contains the publication-ready 57-page revised monograph (`Hertner_2026_Concrete_Proximity_Gaps_Laptop_PQ_SNARKs.pdf`), complete self-contained LaTeX source (`main.tex`), standalone zero-dependency verification suite (`verify_flagship1_v2_revisions.py`), and revision changelog (`HEXAGON_RESPONSE_AND_CHANGELOG.md`).

## Companion Pure-Mathematics Monograph

This cryptographic and hardware-engineering monograph forms Twin Flagship I alongside its companion pure-mathematics monograph (Twin Flagship II):

- **Author:** Jonas Hertner (ORCID `0009-0009-4575-8521`)
- **Title:** *Beyond the Line and the Exponent: Linear-Field Capacity Proximity, Constant-Alphabet Explicit AG Codes, and the Exact Boundaries of Beyond-Johnson Decoding*
- **Cross-Referenced Results:** Theorem 2.2 (unconditional grid-isoperimetric lower bound $r = 2^{\Omega(R(1-R)/\varepsilon)}$), Theorem 2.3 (direct bihomogeneous-Bezout capacity RS curve MCA in `166.58b / 170.90b / 239.94b / 217.44b` fields at $n = 2^{20}$ and `170.58b / 174.90b / 243.76b` at $n = 2^{24}$), Theorem 3.3 (prime-field chord moments and $D_{\mathrm{Ell,irr}}$ analysis), and Theorem 6.4 (canonical layered butterfly $\Omega(N \log N)$ wall and evaluation-constrained Universal Johnson MCA). Its companion verifier (`verify_pure_math_flagship.py`) runs `18/18` check groups in under 10 seconds.

## Scope of Results (Five Audited Parts)

The monograph establishes an audited, zero-$O(\cdot)$ map of concrete proximity gaps, live Apple-silicon algebraic-geometry proving, scoped strict-$O(N)$ architectural bounds, and 128-bit post-quantum laptop proof sizes across five explicitly scoped families, distinguishing concurrent quantitative works by Dao, Kominers, and Thaler (`ePrint 2026/2056`) and Jia, Xing, Yuan, Zhang, and Zhu (`ePrint 2026/3544`):

1. **Part I (Tightened Prime-Field RS Proximity Gaps, Kambire Collapse, and $D_{\mathrm{Ell,irr}}$):** Five exact algebraic tightenings (`S1` to `S5`) reclaim `140.32` bits ($1.74 \times 10^{42}\times$), lower $p_{\min}$ to `32,768`, and certify unconditional beyond-Johnson exact-support line-MCA at $R = 1/8, \alpha = 0.35$ across KoalaBear (`53.9b` E4, `84.9b` E5, `115.8b` E6; `46.8b` E6 at $\alpha = 0.3000$; `73.3b` E6 at $R = 1/2, \alpha = 0.6875$), BabyBear (`53.5b` E4, `84.5b` E5, `115.4b` E6), Goldilocks (`51.9b` E2, `115.9b` E3 at $N = 2^{20}$), BN254 (`177.5b`), and BLS12-381 (`178.8b`). Near capacity, the Extension-Field Kambire Lift saturates $\mathbb{F}_{17^2}$ (`289/289`) and $\mathbb{F}_{37^2}$ (`1,368/1,369`), collapsing `KB-E4/E5/E6` to `0` bits by $\alpha = 0.12695$ ($R = 1/8$) and $0.50391$ ($R = 1/2$). The elliptic domain $D_{\mathrm{Ell,irr}}$ eliminates shifted-coset attacks for $r \ge 5$ via a zero-exception $\frac{3}{2}\sqrt{p}$ Weil bound (`1,013,048` cosets), subject to explicit small-$r$ ($r \in \{2, 3\}$) and sublinear $O(\log p)$ defining-cubic $\psi(X) = X^3 + A X + B$ caveats (`48,776/50,000` bad $\lambda \in \mathbb{F}_{1009^2}$).
2. **Part II (Subspace-Design FRI, Consecutive-Power Folded FRI, and Existential Laptop-Field Bridge):** Exact Shifted Minkowski-Trace witnesses show single-subgroup failure; multiplicative and additive coset unions restore $O(n \log n)$ FFTs and all-round FRI invariance; Punctured-MDS and Galois-movement walls bar unfolded designs from small extensions ($\log_2 m \ge 1,328.77$). Table 11 explicitly separates commit-phase soundness from query-phase and overall combined FRI soundness: Consecutive-Power $s$-Folded FRI delivers `135.63b` (`137.32b` geometric) and `135.08b` (`135.89b` geometric) commit-phase soundness on `KB-E5` (`-33.6%` and `-42.2%` queries; **`128.73b`** and **`128.53b`** overall combined soundness), `130.33b` geometric-sum (`128.64b` uniform) commit-phase soundness on `KB-E4` with 24b PoW (**`128.33b`** overall), and `172.68b` commit-phase (**`128.74b`** overall) on `GL-E3`. Direct $\mathbb{F}_q$ bihomogeneous Bezout splitting bridges to an existential random-domain capacity RS MCA theorem clearing 128 bits over `166.58b` to `239.94b` fields at $n = 2^{20}$ (`170.58b` to `243.76b` at $2^{24}$; `217.44b` for quadratic curves).
3. **Part III (Sub-Hermitian $\mathbb{F}_{2^{16}}$ AG-WHIR and Live Apple-Silicon Metal GPU Proving):** Rectangular Artin-Schreier tensor subcodes, zero-quotienting rank-1 OOD checks, five-line Subcode-MCA transfer, $\mathbb{F}_{2^{192}}$ quotient splitting, and tower $\mathcal{T}_{28}$ ($N = 2^{28}$ evaluations, $K = 2^{25}$ message symbols [64 MiB], $g = 1,017,600$) achieve 128-bit unconditional pure-hash proofs of `107.23` KiB worst-case (`101.53` KiB expected / `102.08` KiB serialized) on $\mathcal{H}_{256}$ ($K = 2^{21}$) and `155.94` KiB worst-case (`149.23` KiB expected / `149.51` KiB serialized) on $\mathcal{T}_{28}$ ($K = 2^{25}$) at 16-bit PoW, scaling cleanly to `121.82` KiB expected (`127.36` KiB WC) on $\mathcal{T}_{28}$ at $R_0 = 1/16, K = 2^{24}$ (`139.06` KiB expected on $\mathcal{T}_{27}$ at $R_0 = 1/8$) and `187.45` KiB expected (`194.94` KiB WC) via $8\times$-interleaved $\mathcal{T}_{28}$ at $K = 2^{28}$. Measured live on an Apple M5 Pro (`18` CPU cores, `20` Metal 4 GPU cores, `64` GiB unified RAM), streaming GPU $\mathcal{T}_{28}$ proves $2^{28}$ (`268.4M` points) in **`71.14` ms** (`14.06` proofs/s, `2.81x` faster than GPU Binius-32) using **`0.77` GiB** unified RAM (`3.82x` less than CPU), `0.585` ms verification, and `9/9` bit-exact SHA-256 GPU-to-CPU parity.
4. **Part IV (Scoped Strict-$O(N)$ Architectural Floors and Equal-Message Comparisons):** Canonical layered rate-preserving butterfly circuits obey an exact $\Omega(N \log N)$ addition lower bound; evaluation-constrained Universal Johnson MCA breaks the KTZ26 (`ECCC TR26-235`) `PG(3,2)` barrier (`131.4b` to `136.2b` over 20-byte $\mathbb{F}_{2^{160}}$ at $2^{28}$). Within the two-level Merkle-committed interleaved strict-$O(N)$ PCS model, Proposition 3 proves a three-tier architectural floor over all $m \in [1, K/64]$ across all five equal message sizes $K \in \{2^{16}, 2^{21}, 2^{24}, 2^{25}, 2^{28}\}$ (`16b` PoW, expected Merkle): `20.43` to `39.93` KiB (any Merkle-IOPP Level-1, rounds $\ge 1$ free), `37.16` to `109.10` KiB (full-capacity Level-1 WHIR oracle), and `54.88 / 104.59 / 135.38 / 146.03 / 181.07` KiB ($R_0 = 1/16$ oracle) or `57.89 / 110.86 / 144.30 / 152.91 / 189.73` KiB (rate-matched $R_0 = 1/8$ oracle). Concrete repaired fair `ListBlaze` ($R_0 = 1/8$) lands at `93.69 / 154.12 / 194.78 / 211.40 / 253.07` KiB (uncertified `D-RAA`), strictly exceeded in efficiency by equal-message AG-WHIR at every matched scale, while deterministic MDS `RS-ListLigero` reaches **`37.73 / 55.18` KiB** at $K = 2^{16}, 2^{17}$ ($N_{\mathrm{code}} = 2^{20}$) before scaling as $\Omega(\sqrt{K})$.
5. **Part V (Audited Post-Quantum Lattices, Linear-Syndrome Impossibility, and Designated-Verifier Trade-Offs):** Scoped strictly to the families audited in Section 13 under Quantum-128 Module-SIS ($\beta \ge 484$), enforcing exact $\ell_2$-LaBRADOR rules (single-limb `Power2Round` remainder $r_0$, exact mod-$q$ Gram polynomials $g_{ij}$, exact 2-transcript $t_L$ multipliers, exact Fincke-Pohst octic invertibility for $q = 268,435,313$, and verified $\mathrm{ord}_{243}(2) = 162$ for `LaBinius` $\Phi_{243}$) places repaired transparent Greyhound/LaBRADOR proofs at **`44.28` to `53.83` KiB** (`2D Greyhound-Trunc`) and **`45.92` to `57.51` KiB** (`3D Norm-Reset Cube`, `0.9` to `2.5` ms verify) across equal message sizes $K = 2^{16}$ to $2^{28}$, backed by live Apple M5 Pro C11/NEON measurements (`194.07` ms / `53.72` KiB at $K = 2^{25}$). Linear syndrome commitments in the rank metric ($k \ge 2 w \max(m, n)$) and Hamming/LPN metric cannot compress (Theorem 19), audited direct `VOLEitH` (`32` MiB), $k$-SIS (`~17` MiB), and Rate-1 RGSW FHE (`256` MiB/ct) stay multi-megabyte, and sub-10 KiB designated-verifier `LUNA+` (`ePrint 2026/1639`, `~5.42` KiB) requires `761,052` Poseidon2 R1CS, a `6.27` GiB CRS, and carries the mandatory STOC 2024 Q-OLWE caveat (`ePrint 2025/2099` standard-MSIS DV remains `~42` to `45` KiB).

## Release Bundle Structure and Checksums

```text
papers/flagship1_concrete_crypto/
├── Hertner_2026_Concrete_Proximity_Gaps_Laptop_PQ_SNARKs.pdf   # 57-page v2 monograph (linearized, metadata-free)
├── main.tex                                                    # Complete self-contained LaTeX source
├── verify_flagship1_v2_revisions.py                            # Zero-dependency Python 3 verifier (43/43 checks)
├── HEXAGON_RESPONSE_AND_CHANGELOG.md                           # Point-by-point v1 to v2 changelog
└── README.md                                                   # Bundle overview, companion links, and checksums
```

| File | Bytes | SHA-256 |
| :--- | ---: | :--- |
| `Hertner_2026_Concrete_Proximity_Gaps_Laptop_PQ_SNARKs.pdf` | `625,907` | `937ec0f43f4a71f2221c05b7699035b0bf62af109a1b4637aa87e299bf8c6991` |
| `main.tex` | `281,486` | `bc38243661667be3f39eb8fba287543ff17e9a71103321b27281c5531b6f42a2` |
| `verify_flagship1_v2_revisions.py` | `193,570` | `a167e27cb73157377a04e37a1b7a2c2778262f5190b61586bed9a1d5acbe403b` |
| `README.md` | (this file) | see root `SHA256SUMS.txt` |

The shipped PDF is 57 pages (US Letter), linearized (`Optimized: yes`), with clickable section bookmarks preserved and all document metadata stripped blank (zero Title, Author, Creator, Producer, Date, XMP, TeX, OS, or path traces).

## Reproducing All Quantitative Verifications

Requires Python 3.9 or newer using only the Python standard library (zero external packages):

```sh
python3 verify_flagship1_v2_revisions.py
```

Expected result: all **`43 / 43`** independent check groups pass with exit status `0` (measured runtime: ~`122` seconds on Apple M5 Pro), covering every numerical table, finite-field test, counterexample witness, Table 11 commit-vs-overall soundness check, Proposition 3 three-tier architectural floor check, strictly equal-message-size Tables 16 and 17, Theorem 19 exact rank/Hamming proofs, exact rational LLL / Fincke-Pohst sphere proof, and post-quantum lattice optimizer bound in the manuscript.

## Rebuilding the PDF from Source

```sh
tectonic main.tex
```

`main.tex` compiles cleanly with zero LaTeX errors, zero undefined references or citations, and zero overfull or underfull box warnings.
