# Beyond the Line and the Exponent: Linear-Field Capacity Proximity, Constant-Alphabet Explicit AG Codes, and the Exact Boundaries of Beyond-Johnson Decoding

**Author:** Jonas Hertner (ORCID `0009-0009-4575-8521`)  
**Affiliation:** Independent Researcher, Brave New Cryptography (`https://brave.new/proximity`)  
**Date:** December 2026  
**Companion Monograph:** Jonas Hertner, *When Asymptotics Give Zero Bits: Concrete Proximity Gaps, Metal-GPU Sub-Hermitian AG-WHIR, and Audited Hash- vs. Lattice-Based Laptop Proof Sizes* (ORCID `0009-0009-4575-8521`, December 2026).

## Release Bundle Contents

| File | Bytes | SHA-256 |
|---|---:|---|
| `Hertner_2026_Beyond_Line_And_Exponent_Post_RS_Capacity.pdf` (`v2`, 50 pp.) | 625,531 | `67086f7cab4602dcf3bcf5805cd8dff367753a721ce9a210c539d15554d23840` |
| `main.tex` | 234,423 | `5554036ee21c8f7e1b885919340d0c7a2b542eba72dd7df5966a42c73bf6b2e2` |
| `verify_pure_math_flagship.py` | 117,950 | `a24024964d17bb2a8d8eb58d7141d6ce8ec0a4a6f40f72fe0fa6730de92e2684` |
| `README.md` | (this file) | Verification index and reproduction guide |

The compiled v2 PDF is 50 pages, linearized (`Optimized: yes`), syntax-verified with `qpdf`, and built with blank PDF document metadata and zero LaTeX warnings.

## Quick Verification (Under 20 Seconds, Zero Dependencies)

Requires Python 3.8 or later (standard library only; typical runtime is roughly 19 seconds):

```bash
python3 verify_pure_math_flagship.py
```

Expected final line:

```text
ALL PURE MATHEMATICS FLAGSHIP CHECKS PASSED (18/18 check groups passed in ~19s)!
```

## 18-Check Verification Index

Every theorem, table entry, finite-field witness, and algebraic identity in Sections 2 to 8 maps directly to one of the 18 check groups in `verify_pure_math_flagship.py`:

| Check | Section & Theorem | Certified Claims and Live Witnesses |
|---|---|---|
| `01` | Sec. 2, Thm. 2.1 | Base-$(B + \ell)$ multilinear filtration over $\mathbb{F}_{2^{61}}$, general $(\ell, B)$ $(s, D)$, and $3{,}068.3\times$ (`54.75b`) / $12{,}065.4\times$ (`108.74b`) exponent collapse |
| `02` | Sec. 2, Thm. 2.2 | `65/65` $\mathbb{Z}^s$ grid edge-isoperimetric checks ($\max = 0.500000$), $\log_2(r_{\mathrm{LB}}) = 36.87\text{b}$ at $(0.50, 0.01)$, and $\mathbb{F}_{2^{16}}$ Schur-complement $N_{\mathbf{K}}$ full rank |
| `03` | Sec. 2, Thm. 2.3 | Exhaustive `63/63` $\mathbb{F}_5^3$ semistability plus all Table 2 laptop widths (`166.58b` to `243.76b`, $\ell = 1, 2$, $n = 2^{20}, 2^{24}$, $\sigma = 101$) |
| `04` | Sec. 2, Thm. 2.4 | Strictly semistable $S_7$-module $U_{35} = \ker(D) \cap W_{\mathrm{ml}}(2, 7)$ ($n = 7, k = 5, d = 35, \tau = 26/35 > 5/7$) certified unimodular over $\mathbb{Z}$, $\langle \chi, \chi \rangle = 1$ ($S^{(4,2,1)}$), exact $\mathbb{F}_2/\mathbb{F}_3/\mathbb{F}_5$ lattices, `182/182` rows (`rk=172`) in $\mathbb{F}_{2^{16}}$ and $\mathbb{F}_{101}$, plus explicit Hall violation on $W_{\mathrm{hom}2}$ (`120 < 126`) |
| `05` | Sec. 3, Thm. 3.1 | Tilted $q_0$-binomial counts and exact distinctness integral for linear-field binary RS subspace designs (`10.05b`, `41.36b`, `185.71b`, `258.72b`) |
| `06` | Sec. 3, Thms. 3.2 & 3.3 | Pullback barrier ($s' = 7$), exact $\mathbb{F}_{101}$ chord invariance, zero-exception $D_{\mathrm{Ell,irr}}$ Weil check at $p = 409$ (`28.88 <= 29.81`), and $R \in (1/3, 1/2)$ degree blowup |
| `07` | Sec. 3, Thm. 3.4 | Dedekind $S_5$ monodromy for $X^5 - X - t \bmod 11$ (attaining `(5,)` and `(1,1,1,2)`), $7$-cycle mod 29, and exact Velu pole gap $= 2$ |
| `08` | Sec. 4, Thms. 4.1, 4.2 & Cor. 4.1 | Distinct odd-prime $\varphi(d_j)/d_j \ge 2/3$, $L \mid (q - 1)$ zero-remainder Kummer-GS2 splitting (contrasted with $|S_3 \cap \Omega| = 0$ at $q = 4, L = 15$), exact degree-weighted genus ($g = 3{,}480$), Shum subcode dimension, live $\mathbb{F}_{2^{120}}$ two-field audit ($N = 5{,}120$), and all 5 Table 3 cascade rows (`447.5x` to `10,014.4x`) |
| `09` | Sec. 5, Thm. 5.1 | Wild Hasse-Schmidt jump on $\mathcal{H}_5$ (pole `125 > 101` at $j = 5$), live $E/\mathbb{F}_{83}$ (`101` affine points `> 83`), and proportional $W$ beating $\sqrt{R}$ |
| `10` | Sec. 5, Thm. 5.2 | `200/200` Frattini $+(3g + 1)$ buffer, live Hochschild Frobenius lift and Gauss-Manin connection mod $7^4$, and zero-cheat $p$-adic Khuri-Makdisi $p^5 X_0$ + colon extraction mod $101^6$ |
| `11` | Sec. 6, Thms. 6.1 & 6.2 | $\mathrm{PG}(2, 2)$ $\tau_{\mathrm{AEL}}(3) = 1/3$, Grassmann non-Ramanujan check for $t \ge 3$, and decoupled $\gamma_{\mathrm{target}}$ polynomial $a_0$ |
| `12` | Sec. 6, Thm. 6.3 | Balanced sampler wall (`177.2b`) and all Table 4 repaired unbalanced Bernstein rows (`146.8b` drop from $2^{190.2}$ to $2^{43.4}$, Folded-RS floor $|K| > 2^{143.2}$) |
| `13` | Sec. 6, Thm. 6.4 | Canonical butterfly exact equality (`0.50586 == 0.50586`), KTZ26 threshold $\delta^* = 3 - \sqrt{5} \approx 0.763932$, and $\mathbb{F}_{2^{160}}$ Universal Johnson RBR soundness (`132.0b`) |
| `14` | Sec. 7, Thms. 7.1 & 7.2 | Exact $\mathbb{F}_7^2$ line-restriction collapse to $\mathrm{RM}(\mathbb{F}_7^2, 4)$ (`dim 15/15`) and constant-factor hyperplane induction budget |
| `15` | Sec. 7, Thm. 7.3 | Exhaustive `32,385`-pair tensor closure on $\mathrm{RS}_{\mathbb{F}_4}(4, 2)^{\otimes 2}$ ($\tau_{\otimes}(2) = 17/32 \le 39/64$, exact $r = 1$ equality $7/16$) and sharp FFT $2$-tensor $\frac{5}{4}\rho$ |
| `16` | Sec. 8, Thm. 8.2 | Infinite odd-period $d = 2^k + 1$ family ($M = 7, 21, 73, 273, 1{,}057$), Trace-Collapse Gap (`0/400` odd-$M$ violations vs. even-$M$ counterexamples), $Q_4 \equiv P_2^2$, and `12/12` non-square $W = 4..12$ Hensel checks |
| `17` | Sec. 8, Thm. 8.3 | `103/103` exact Bareiss $|\det(M_{\le W})| = 1$ (signed and unsigned), $q < q_0^2$ witness, and live odd-$K$ $D_{10} \subset V_5$ ($K = 7, A = 10$) sharpness witness |
| `18` | Sec. 8, Thm. 8.4 | `20/20` $\mathbb{F}_{2^8}$ + `81/81` Bi-Graded Shifted-Pascal ranks, universal $J = 2$ surplus beating $\sqrt{\rho}$, and exact `1,008/1,008` Zhu $\mathbb{F}_{64}$ algebraic-differential curve certification |

## Summary of Results

1. **Sharp $r = 2^{\Theta(1/\varepsilon)}$ Dichotomy, Laptop-Field Capacity RS MCA, and Koszul Disproof (Section 2):**
   - An eight-line Base-$(B + \ell)$ Multilinear Closing Lemma (Theorem 2.1) slashes the subspace-design order for capacity curve MCA from $2^{\Theta(\varepsilon^{-3})}$ down to $2^{O(\ell/\varepsilon)}$ (`3,068.3x` at $\varepsilon = 0.10$, `12,065.4x` at $\varepsilon = 0.05$).
   - A matching unconditional $\mathbb{Z}^s$ grid edge-isoperimetric lower bound ($|E^+_{\mathbb{Z}^s}(A)| \le \frac{1}{2}|A|\log_2|A|$) paired with Schur-complement specialization proves $r = 2^{\Omega(R(1-R)/\varepsilon)}$ is unavoidable for black-box subfield-closing MCA (Theorem 2.2).
   - Direct Bihomogeneous-Bezout capacity RS curve MCA (Theorem 2.3, zero subfield, valid in every characteristic, joint failure $\le 2^{-100}$) achieves self-contained 128-bit capacity line MCA in `166.58` to `239.94` bits ($n = 2^{20}$), quadratic-curve MCA in `217.44` bits, and `170.58` to `243.76` bits at $n = 2^{24}$.
   - The strictly semistable $35$-dimensional $S_7$-module $U_{35} = \ker(D) \cap W_{\mathrm{ml}}(2, 7)$ ($n = 7, k = 5, \dim K_i = 26, \tau = 26/35 > 5/7$) satisfies the strict Hall condition on every proper subspace and refutes zero-slack subspace GM-MDS in every characteristic (Theorem 2.4).

2. **Linear-Field Binary RS Subspace Designs and Explicit-Domain Obstructions (Section 3):**
   - Tightened bihomogeneous-Bezout splitting trees with upper-semicontinuity fiber slicing prove linear-field existence of $\mathbb{F}_{q_0}$-subspace-design RS codes at $q = q_0^{O(1/\varepsilon^3)} n$ (low-rate $q_0^{O(1/\varepsilon^2)} n$; tightened constants `10.05` to `258.72` bits over $\mathbb{F}_2$, Theorem 3.1).
   - Sharp explicit-domain obstructions rule out polynomial pullbacks in $\mathbb{F}_{2^m}$ ($k \ge D + 1$, Theorem 3.2), naive double-Legendre Mobius traps and prime-field chord counting on $R \in (1/3, 1/2)$ via Katz Betti blowup $N^{2N} \gg p^N$ (while proving zero-exception Weil bounds for trace-zero odd-prime Legendre sets and $D_{\mathrm{Ell,irr}}$, Theorem 3.3), and finite-field cyclic Frobenius collapse plus the 2-point Velu isogeny pole obstruction despite $S_n$ big monodromy achieving $\tau(r) \le R + (r - 2)/n$ over $\mathbb{F}_q(t)$ (Theorem 3.4).

3. **Explicit Deterministic $O(N_n^3)$ Constant-Alphabet Plain $F$-Linear AG Subspace-Design Codes at Capacity (Section 4):**
   - Two-field decoupling $K_0 \subset K \subset F$ (Theorem 4.1) over explicit Kummer-over-GS2 towers $F_n = T_n(\sqrt[L]{x_1})$ with distinct odd-prime degree blocks $d_j$ and $L \mid (q - 1)$ yields deterministic $O_{r,\varepsilon}(N_n^3)$-time constant-alphabet plain $F$-linear AG subspace-design codes along geometric lengths $N_n \to \infty$ achieving combinatorial GSB capacity list decoding ($|F| = \exp^{(3)}(O(1/\varepsilon))$) and zero-loss curve MCA (Theorem 4.2), with Theorem 2.1 slashing $s_{\mathrm{dir}}$ by `447.5x` to `10,014.4x` (Corollary 4.1) and detailed comparison against Xing, Yuan, and Zhu (arXiv:2612.40389).

4. **Deterministic $\mathrm{poly}(N)$-Time Prime-Field Curves Breaking $q \ge N$ Down to $q = p = (R + o(1))N$ (Section 5):**
   - Proves the Curve Hasse-Schmidt Pole-Divisor Theorem ($\Delta_t = 2g - 1 + s_{\mathrm{ram}}$, wild ramification sharp on $\mathcal{H}_5$ at $j = 5$, Theorem 5.1) and derandomizes Serre's prime-field Golod-Shafarevich curves in $\mathrm{poly}_c(N)$ time via smooth finite flat integral-basis algebras, a one-line Hochschild-separability Frobenius lift and Gauss-Manin connection formula, and zero-cheat $p$-adic Khuri-Makdisi torsion snapping $X_{\mathrm{exact}} = p^{N_{\mathrm{target}}-1} X_0$ with 100% unit pivots (Theorem 5.2).

5. **Strict $O(N)$ Capacity MCA, 2D Expander Ceilings, Butterfly Wall, and Universal Johnson MCA (Section 6):**
   - Establishes the $\mathrm{PG}(2,q)$ and Grassmann barrier (Theorem 6.1), polynomial-$a_0$ strict $O(N)$ AEL curve MCA and odd-characteristic MSS 2-lift foldability (Theorem 6.2), the 2D Cayley ceiling $(1 - R)/(1 + R)$, the balanced-sampler wall $d \ge 2^{177.2}$, and a `146.8`-bit unbalanced Bernstein right-degree sharpening ($2^{190.2} \to 2^{43.4}$ over Folded-RS fields $|K| > 2^{143.2}$, Theorem 6.3).
   - Proves a five-line $\Omega(N \log N)$ addition-gate wall for canonical layered rate-preserving butterflies alongside evaluation-constrained Universal Johnson MCA ($t = 3 + k$ multilinear evaluations, $s_{\mathrm{ood}} \ge 2$) clearing `131.4` to `136.2` bits over $\mathbb{F}_{2^{160}}$ at $N = 2^{28}$ (Theorem 6.4).

6. **Multivariate Full-Degree Reed-Muller Curve MCA and Exact Tensor Closure (Section 7):**
   - Contrasts the isotropic PDE barrier with anisotropic $X_1$-PDE decoding (Theorem 7.1), proves full-degree $\mathrm{RM}_{\mathbb{F}_q}(\mathbb{F}_p^m, d)$ curve MCA up to $1 - d/p - \gamma$ with field exponent divided by $m$ via constant-factor all-normal hyperplane induction (Theorem 7.2), and establishes exact tensor subspace-design closure $1 - \tau_{\otimes}(r) \ge \prod_{j=1}^m (1 - \tau_j(r))$ plus $\log_2(k_2)$ multilinear MCA sharpening (Theorem 7.3).

7. **Complete Characteristic-2 Classification (Section 8):**
   - Synthesizes the four classical characteristic-2 obstructions (Theorem 8.1) and constructs unconditional deterministic $\mathrm{poly}(N)$-time beyond-Johnson decoders on $\mu_{2^e-3}$ ($\rho < 1/9$) and literal additive subspaces $V_d$ ($\rho < 1/4$, explicit odd-period family $d = 2^k + 1$ with $M \mid (d^2 - d + 1)$) via Trace-Collapse Compositional Gaps and all-weight Hensel Lucas-Cartier reductions, together with the sharp weight-2 $E = 0$ vs. $E \ne 0$ dichotomy (Theorem 8.2).
   - Proves the universal $|\det(M_{\le W})| = 1$ single-stage Frobenius-Hasse decoupling wall (with parity-sharp odd-$K$ vs. even-$K$ thresholds inside $\ker(D^{(1)})$, Theorem 8.3), a Bi-Graded Shifted-Pascal rank theorem for $\mathrm{TI}\;\ker(D^{(1)})$, exact `1,008/1,008` certification of Zhu's $\mathbb{F}_{64}$ algebraic-differential curve, and two-stage Leave-One-Out and smooth quotient-curve escapes (Theorem 8.4).

## Recompiling the Monograph from Source

```bash
tectonic main.tex
```

Compatible with standard TeX Live engines (`pdflatex`, `xelatex`, or `lualatex`) using `lmodern`, `geometry`, `amsmath`, `amssymb`, `amsthm`, `mathtools`, `booktabs`, `array`, `tabularx`, `multirow`, `enumitem`, `caption`, `microtype`, `placeins`, `fancyhdr`, `titlesec`, `tikz`, and `hyperref`.
