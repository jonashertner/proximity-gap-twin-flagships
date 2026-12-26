# HexagonMath Revision Response and Changelog (`hexagon:2612.08316v1` -> `v2`)

**Paper:** *When Asymptotics Give Zero Bits: Concrete Proximity Gaps, Metal-GPU Sub-Hermitian AG-WHIR, and Audited Hash- vs. Lattice-Based Laptop Proof Sizes*  
**Author:** Jonas Hertner (ORCID `0009-0009-4575-8521`)  
**Revision Date:** December 26, 2026

---

## 1. Point-by-Point Response to the HexagonMath Moderator Note

We thank the HexagonMath moderator for the sharp, concrete, and constructive review of `2612.08316v1`. Every single point raised in the note has been resolved in full, mathematically strengthened where provable without overclaiming, and independently re-verified by our standalone zero-dependency verification script (`verify_flagship1_v2_revisions.py`, `43/43` check groups passing).

### Moderator Point 1: Title/Abstract Scope, Proposition 3 Architectural Axioms, Part V Scope, and Table 11 Commit-Phase vs. Overall Soundness

1. **Title and Abstract tightened to exact established scope:**
   - **Title revised** from *"When Asymptotics Give Zero Bits: Concrete Proximity Gaps, Metal-GPU Sub-Hermitian AG-WHIR, and the Post-Quantum Laptop Proof-Size Frontier"* to *"When Asymptotics Give Zero Bits: Concrete Proximity Gaps, Metal-GPU Sub-Hermitian AG-WHIR, and Audited Hash- vs. Lattice-Based Laptop Proof Sizes"*, accurately reflecting our five audited protocol families rather than claiming a universal frontier over all conceivable post-quantum proof systems.
   - **Abstract revised** to state exact architectural axioms for Proposition 3, explicitly distinguish commit-phase from overall combined FRI soundness in Part II, disclose strictly equal-message sizes in Parts III to V, acknowledge concurrent works (`DKT26`, `JXYZZ26`), and scope Part V conclusions strictly to the audited families.
2. **Proposition 3 strengthened with explicit architectural axioms and a complete three-tier proof (no universal lower-bound claim):**
   - Rather than presenting a single rate-$1/16$ number as a universal proof-size lower bound, Proposition 3 now explicitly fixes the two-level Merkle-committed interleaved strict-$O(N)$ PCS architecture ($\mathbb{F}_{2^{16}}$ base leaves, $\mathbb{F}_{2^{192}}$ challenges, $32$-byte hashes, Level-1 witness $S_{\mathrm{enc}} \ge 8k$) and supplies a complete `\begin{proof}...\end{proof}` establishing **three nested, unrestricted-$m$ ($m \in [1, K/64]$) architectural floors** at $16$-bit PoW (expected Merkle KiB across $K \in \{2^{16}, 2^{21}, 2^{24}, 2^{25}, 2^{28}\}$):
     - **Tier 2(a) (Any Merkle-IOPP Level-1, rounds $\ge 1$ free):** `20.43`, `28.55`, `33.43`, `35.05`, `39.93` KiB (proving the exact Merkle expectation identity and Level-0/Level-1 opening trade-off without assuming WHIR).
     - **Tier 2(b) (Full-capacity Level-1 WHIR oracle):** `37.16`, `66.22`, `84.46`, `89.44`, `109.10` KiB (showing the exact headroom if Level-1 achieved unproved capacity proximity gaps).
     - **Tier 2(c) (Johnson-sound Level-1 WHIR):** `54.88`, `104.59`, `135.38`, `146.03`, `181.07` KiB at $R_0 = 1/16$, and **`57.89`, `110.86`, `144.30`, `152.91`, `189.73` KiB** at rate-matched $R_0 = 1/8$.
   - Proposition 3(1) also proves the exact AM-GM $\Omega(\sqrt{K})$ bound for direct single-level matrix PCSs (`RS-ListLigero`) and Proposition 3(3) proves the exact finite-$N$ `D-RAA` weight-1 pair-cancellation obstruction.
   - All scope boundaries (non-Merkle/lattice commitments, non-interleaved linear-time codes, alternative inner proofs) are stated verbatim in the Proposition and Abstract.
3. **Part V conclusions strictly scoped and fully proved:**
   - Section 13, Theorems 18 and 19, Figure 5, Table 17, and Section 14 now scope all Part V conclusions strictly to the four audited families under uniform Quantum-128 security (BKZ-484, $\delta_0(484) = 1.00348364$): (i) transparent Greyhound/LaBRADOR Module-SIS protocols, (ii) linear syndrome commitments in the rank and Hamming/LPN metrics, (iii) audited direct `VOLEitH`, $k$-SIS, and Rate-1 Ring-GSW FHE BARGs, and (iv) designated-verifier `LUNA+` vs. standard-MSIS DV (`Ahm25`). Untested paradigms (such as non-LaBRADOR $\ell_\infty$ lattice foldings or prime-field beyond-Johnson PCSs like `Sift`) are explicitly excluded.
   - Both Theorem 18 and Theorem 19 now carry complete self-contained proofs (`\begin{proof}...\end{proof}`), including:
     - Exact non-asymptotic Rank-Metric surjection proof $\#\{X \in \mathbb{F}_q^{m \times n} : \mathrm{rank}(X) \le w\} \le q^{w(m+n)} - (q^{wn} - 1) < q^{2w\max(m,n)} \le q^k$ for all $(q,m,n,w)$.
     - Exact non-asymptotic Hamming Chernoff bound $\sum_{j=0}^w \binom{n}{j}(q-1)^j < (e n (q-1)/w)^w < q^{2w} \le q^r$ for all $q \ge e n / w$.
     - Exact correction of a minor v1 slip on `LaBinius` $\Phi_{243}$: $\mathbb{Z}[\zeta_{243}]/(2) \cong \mathbb{F}_{2^{162}}$ since $\mathrm{ord}_{243}(2) = 162$ and $16 \nmid 162$ (verified in Check 43).
4. **Table 11 commit-phase vs. query-phase vs. overall combined FRI soundness (plus `0.07`b v1 typo repair):**
   - Table 11 (and Abstract, Table 1, Figure 1, Section 7, and Section 14) now explicitly separates three columns: **Commit (U/G)** (uniform bound / exact geometric sum $\sum_{j=1}^{\log_2 n}((n/2^j)L + a_0)/|\mathbb{F}|$), **Qry ($q$, vs. J)** ($-q_{\mathrm{qry}}\log_2(1-\delta)$), and **Overall** ($-\log_2(\varepsilon_{\mathrm{commit}} + \varepsilon_{\mathrm{query}})$).
   - Across all 9 rows, commit-phase soundness spans `135.67`b to `172.68`b uniform (`135.02`b to `174.38`b geometric), whereas **overall combined FRI soundness** spans **`128.23`b to `129.12`b**.
   - Re-computing every entry in Check 40 also caught and fixed a `0.07`b v1 arithmetic slip: exact geometric-sum commit soundness on `KB-E5` ($R=1/4, s=256$) is **`137.32`b** (not `137.40`b) and on `KB-E4` (+24b PoW) is **`130.33`b** (not `130.40`b). Table 11's footnote explicitly notes that `KB-E4` achieves `128.33`b overall with exact geometric commit + $q = 85$, while the looser uniform commit bound gives `127.69`b unless $q = 86$ (`128.14`b overall).

### Moderator Point 2: Strictly Equal-Message-Size Comparison in Section 12.3, Table 16, Figure 5, and Table 17

- We eliminated the v1 apples-to-oranges comparison (where AG-WHIR at $N \in \{2^{24}, 2^{28}\}$ evaluation points, encoding $K \in \{2^{21}, 2^{25}\}$ message symbols, was listed alongside competing schemes at $K \in \{2^{24}, 2^{28}\}$ message symbols).
- Section 12.3, Table 16, Figure 5, and Table 17 now evaluate **every single protocol at all five strictly equal message sizes** $K = N_{\mathrm{msg}} \in \{2^{16}, 2^{21}, 2^{24}, 2^{25}, 2^{28}\}$ in $2$-byte $\mathbb{F}_{2^{16}}$ symbols (`128 KiB`, `4 MiB`, `32 MiB`, `64 MiB`, `512 MiB`), verifying both the exact matched-$2^{21}/2^{25}$ points AND scaling AG-WHIR cleanly up to full $K = 2^{24}$ (`32 MiB`) and $K = 2^{28}$ (`512 MiB`) message payloads:
  - **AG-WHIR at $K = 2^{24}$:** $\mathcal{T}_{27}$ (exact 1-step $y_2$-quotient of $\mathcal{T}_{28}$, $N = 2^{27}, R_0 = 1/8, g(1) = 492{,}288$) gives `139.06` KiB expected (`145.77` KiB WC), while $\mathcal{T}_{28}$ at $R_0 = 1/16$ ($N = 2^{28}$) reaches **`121.82` KiB expected (`127.36` KiB WC)**.
  - **AG-WHIR at $K = 2^{28}$:** $8\times$-interleaved $\mathcal{T}_{28}$ ($N = 2^{31}, R_0 = 1/8$) gives **`187.45` KiB expected (`194.94` KiB WC)**.
  - **Equal-Byte Packed Binius-32 ($\mathbb{F}_{2^{32}}$):** Added explicitly to Table 17 at every equal byte payload (`43.38`, `101.06`, `136.99`, `146.92`, `184.76` KiB Exp at $R_0=1/8$ [$1/16$ at $2^{16}$]; and `119.54` / `160.63` KiB at $R_0=1/16$ for $2^{24}$ / $2^{28}$), reconciling the cross-table wire-framing delta (`+0.28` to `+0.55` KiB between Table 16 analytical expected Merkle and Table 17 live M5 Pro serialized wire sizes) in Table 17's footnote.
  - **Exact equal-message headline (`16b` PoW, Expected [WC] KiB):**

| Scheme (`16b` PoW, Exp / [WC]) | `C20` ($2^{16}$, 128K) | `H256` ($2^{21}$, 4M) | `R-24` ($2^{24}$, 32M) | `T28` ($2^{25}$, 64M) | `R-28` ($2^{28}$, 512M) |
| :--- | ---: | ---: | ---: | ---: | ---: |
| Prop. 3(2a): Any Merkle-IOPP L1 (R0 only) | 20.43 | 28.55 | 33.43 | 35.05 | 39.93 |
| Prop. 3(2b): Full-Capacity L1 WHIR Oracle | 37.16 | 66.22 | 84.46 | 89.44 | 109.10 |
| Prop. 3(2c): Scoped Floor ($R_0 = 1/16$) | 54.88 (58.43) | 104.59 (109.09) | 135.38 (140.74) | 146.03 (152.17) | 181.07 (187.89) |
| Prop. 3(2c): Rate-Matched Floor ($R_0 = 1/8$) | 57.89 (61.68) | 110.86 (116.45) | 144.30 (150.67) | 152.91 (159.27) | 189.73 (196.77) |
| **AG-WHIR ($R_0 = 1/8$; $1/16$ @ $2^{16}$)** | **43.82 (46.62)** | **101.53 (107.23)** | **139.06 (145.77)** | **149.23 (155.94)** | **187.45 (194.94)** |
| **AG-WHIR $\mathcal{T}_{28}$ ($R_0 = 1/16$)** | N/A | N/A | **121.82 (127.36)** | N/A | N/A |
| Equal-Byte Packed Binius-32 ($R_0=1/8$; $1/16$@$2^{16}$) | 43.38 (46.14) | 101.06 (106.75) | 136.99 (143.59) | 146.92 (153.52) | 184.76 (192.14) |
| Fair `ListBlaze` ($R_0 = 1/8$, uncert. `D-RAA`) | 93.69 (100.19) | 154.12 (161.45) | 194.78 (202.89) | 211.40 (218.73) | 253.07 (261.18) |
| UD `Blaze-RAA` ($R_0 = 1/8, \theta = 0.26$) | 126.18 | 218.91 | 273.12 | 292.59 | 348.36 |
| `RS-ListLigero` ($R_0 = 1/16, O(\sqrt{K})$) | **37.73** | 157.53 | 414.34 | 576.17 | 1,595.13 |
| Repaired `2D Greyhound-Trunc` (Q-128) | **44.28** | **48.21** | **50.94** | **51.39** | **53.83** |
| Repaired `3D Norm-Reset Cube` (Q-128) | **45.92** | **52.76** | **54.37** | **55.24** | **57.51** |

- Crucially, at **strictly equal message size AND equal rate** ($R_0 = 1/8$), certified deterministic AG-WHIR beats both the impossible-capacity $R_0 = 1/8$ Blaze-WHIR floor and concrete repaired fair `ListBlaze` (`35%` to `52%` larger) across every single scale $K \in \{2^{21}, 2^{24}, 2^{25}, 2^{28}\}$, and at $R_0 = 1/16$ beats the $R_0 = 1/16$ floor by `11` to `14` KiB at $2^{16}$ and $2^{24}$. We also explicitly note the cross-rate nuance where the $R_0 = 1/16$ oracle floor (`146.03` / `181.07` KiB) sits `3.2` to `6.4` KiB below rate-$1/8$ AG-WHIR at $2^{25}$ and $2^{28}$.

### Moderator Point 3: Concurrent Works (`DKT26`, `JXYZZ26`) and Full 41-Entry Live-Verified Bibliography Audit

1. **Acknowledged and clearly distinguished overlapping concurrent works:**
   - **Dao, Kominers, and Thaler (`DKT26`, IACR ePrint 2026/2056, November 2026):** *Reed-Solomon codes beyond Johnson: Efficient decoding and smaller cryptographic proofs*. Cited and carefully distinguished in Abstract, Section 1 ("Relation to concurrent concrete beyond-Johnson works"), Remark 1 (Section 2.3), Part III, Part V, and Section 14. We acknowledge their independent concrete hidden-derivative bounds, efficient beyond-Johnson decoding, and concrete RS proof-size reductions, while distinguishing our orthogonal contributions: exact-support line-MCA ablation (`S1` to `S5`), the Extension-Field Kambire Lift and $D_{\mathrm{Ell,irr}}$ analysis, Consecutive-Power $s$-Folded FRI, Metal-GPU Sub-Hermitian $\mathbb{F}_{2^{16}}$ AG-WHIR, scoped strict-$O(N)$ floors, and Q-128 Greyhound/LaBRADOR lattice audits.
   - **Jia, Xing, Yuan, Zhang, and Zhu (`JXYZZ26`, IACR ePrint 2026/3544, December 2026):** *Reed-Solomon list size bounds beyond the Johnson radius and shorter proofs for multilinear polynomial commitments*. Cited and carefully distinguished in Abstract, Section 1, Remark 1 (Section 2.3), Part III, Part V, and Section 14, acknowledging their sharper beyond-Johnson RS list-size bounds and prime-field multilinear PCS `Sift` while explicitly scoping our Part III/V comparisons to the families audited here.
2. **Corrected all four moderator-flagged entries AND four additional hidden v1 bibliographic errors caught during our 100% live verification of all 41 entries:**

| Bibkey | v1 Issue Caught | Corrected Verified v2 Entry |
| :--- | :--- | :--- |
| `Ahm25` | Wrong co-author list | M. S. Ahmadi, T. Eghlidos, B. Abdolmaleki, and N. K. Nguyen, *A lattice-based designated verifier zkSNARK from standard assumptions*, IACR ePrint 2025/2099, 2025 (rev. 2026). |
| `KTZ26` | Wrong co-author list | S. D. Kominers, J. Thaler, and K. Z. Zheng, *The one-and-a-half Johnson bound is tight for proximity gaps of general linear codes*, ECCC Report TR26-235, October 2026. |
| `LUNAplus26` | Wrong co-author list / venue | Y. Kume, R. Steinfeld, A. Sakzad, and M. Yassi, *LUNA+: More succinct post-quantum ZK-SNARKs from computational privacy*, Proc. ACM CCS 2026 (IACR ePrint 2026/1639), 2026. |
| `NS24` | Wrong ePrint number (`2024/118`) | N. K. Nguyen and G. Seiler, *Greyhound: Fast polynomial commitments from lattices*, Proc. CRYPTO 2024, LNCS 14929, pp. 243 to 275, 2024 (ePrint 2024/1293). |
| `DKT26` | Missing concurrent work | **Added:** Q. Dao, S. D. Kominers, and J. Thaler, *Reed-Solomon codes beyond Johnson: Efficient decoding and smaller cryptographic proofs*, IACR ePrint 2026/2056, November 2026. |
| `JXYZZ26` | Missing concurrent work | **Added:** Y. Jia, C. Xing, C. Yuan, J. Zhang, and R. Zhu, *Reed-Solomon list size bounds beyond the Johnson radius and shorter proofs for multilinear polynomial commitments*, IACR ePrint 2026/3544, December 2026. |
| `LXYZ26` | Author initial (`Y. Zhu`) and title drift | **Fixed:** S. Li, C. Xing, C. Yuan, and **R. Zhu**, *On proximity gaps for one-point algebraic geometric codes*, arXiv:2610.39256, October 2026. |
| `Hab22` | Wrong ePrint ID (`Hab24` / `2024/1571`, which is BaseFold) | **Fixed:** U. Habock, *A summary on the FRI low degree test*, IACR ePrint **2022/1216**, 2022 (rev. 2025). |
| `DFS24` | Wrong STOC 2024 page range (`1829 to 1838`) | **Fixed:** T. Debris-Alazard, P. Fallahpour, and D. Stehle, Proc. STOC 2024, **pp. 423 to 434**, 2024. |
| `GG25` | Imprecise title / missing ECCC ID | **Fixed:** R. Goyal and V. Guruswami, *Optimal proximity gaps for subspace-design codes and (random) Reed-Solomon codes*, **ECCC Report TR25-166**, November 2025 (rev. 2026; STOC 2026). |
| `ACFY24`, `ACFY25`, `CZ25`, `DP24`, `GZ23` | Outdated preprint citations / missing LNCS or page numbers | **Upgraded:** `ACFY24` (LNCS 14929), `ACFY25` (EUROCRYPT 2025, LNCS 15604, pp. 214 to 243), `CZ25` (pp. 1 to 12), `DP24` (EUROCRYPT 2025), `GZ23` ("polynomial-size"). |
| Citation coverage | 7 uncited entries in v1 (`ACFY24`, `BBHR18`, `BCHKS25`, `BGM23`, `DP24`, `GZ23`, `NS24`) | **Fixed:** **41/41** bibitems actively cited in text; **0** uncited; **0** missing. |

---

## 2. Verification, Build, Hygiene, and Visual QA Scorecard

| Verification Gate | Method / Command | Result |
| :--- | :--- | :--- |
| Standalone math & table verifier | `python3 verify_flagship1_v2_revisions.py` | **43 / 43 PASS** (exit `0`, `121.94`s on Apple M5 Pro; Check 40 Table 11, Check 41 Prop. 3 3-tier floors, Check 42 Equal-Message Tables 16/17, Check 43 Thm. 19 Rank/Hamming & `LaBinius` $\Phi_{243}$) |
| LaTeX compilation (workspace) | `tectonic --keep-logs main.tex` | **0 errors, 0 warnings, 0 overfull hboxes, 0 underfull hboxes, 0 undefined refs/cites** (`57` pages) |
| Empty-directory zip build test | Unzip `flagship1_v2_hexagon_source.zip` into an empty temporary directory and run `tectonic --keep-logs main.tex` | **PASS** (`0` errors, `0` warnings, `0` bad boxes, `57` pages; `py_compile` clean) |
| PDF metadata & linearization | `qpdf --update-from-json` + `--linearize`, verified via `qpdf --check` and `pdfinfo` | **PASS** (`Optimized: yes`, `Custom Metadata: no`, `Metadata Stream: no`, zero Title/Author/Creator/Producer/XMP/path traces) |
| Text & citation hygiene | Regex scan over `main.tex` | `0` Unicode em dashes, `0` Unicode en dashes, `0` TeX `---`, `0` local paths, `0` internal wave tags, `0` AI tool mentions; `41/41` bibitems cited |
| 150-DPI visual QA | `pdftoppm -png -r 150` + direct image inspection of 22 pages (`1` to `5`, `10`, `29`, `43` to `57`) | **PASS** (spotted & fixed 4 subtle spacing/overlap issues on Fig. 1, Table 11, Table 16, Fig. 5, and Table 17; re-verified all 6 re-rendered pages at 150 DPI with zero overlaps) |
| Git repository isolation | `git status` on source repo | **100% untouched / clean** (all work performed exclusively in isolated revision workspace) |

---

## 3. Deliverable Paths and Exact SHA-256 Checksums

All v2 deliverables are synchronized in `papers/flagship1_concrete_crypto/` (with the linearized v2 PDF stored at the canonical path `Hertner_2026_Concrete_Proximity_Gaps_Laptop_PQ_SNARKs.pdf`):

| Deliverable File | Bytes | SHA-256 Checksum |
| :--- | ---: | :--- |
| `Hertner_2026_Concrete_Proximity_Gaps_Laptop_PQ_SNARKs.pdf` (`v2`) | `625,907` | `937ec0f43f4a71f2221c05b7699035b0bf62af109a1b4637aa87e299bf8c6991` |
| `main.tex` | `281,486` | `bc38243661667be3f39eb8fba287543ff17e9a71103321b27281c5531b6f42a2` |
| `verify_flagship1_v2_revisions.py` | `193,570` | `a167e27cb73157377a04e37a1b7a2c2778262f5190b61586bed9a1d5acbe403b` |
