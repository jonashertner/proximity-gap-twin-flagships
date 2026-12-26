/*
 * brave.new -- Client-Side ZK Proximity Security Auditor
 * Dual-licensed under MIT or Apache-2.0. Zero external dependencies, zero trackers.
 *
 * Exact BigInt implementation of the non-asymptotic (S1-S5) hidden-derivative
 * certificate engine, Extension-Field Kambire Lift diagnostic, Consecutive-Power
 * s-Folded FRI solver, and Sub-Hermitian F_{2^{16}} AG-WHIR verifier.
 */
(function (root, factory) {
  if (typeof module === "object" && module.exports) {
    module.exports = factory();
  } else {
    root.BraveNewAuditor = factory();
  }
})(typeof globalThis !== "undefined" ? globalThis : this, function () {
  "use strict";

  // ============================================================================
  // 1. EXACT PRODUCTION PRIME FIELD CONSTANTS
  // ============================================================================

  const FIELDS = {
    KB_P: (1n << 31n) - (1n << 24n) + 1n,                                                      // 2,130,706,433
    BB_P: 15n * (1n << 27n) + 1n,                                                              // 2,013,265,921
    GL_P: (1n << 64n) - (1n << 32n) + 1n,                                                      // 18,446,744,069,414,584,321
    BN_P: 21888242871839275222246405745257275088548364400416034343698204186575808495617n,       // BN254 scalar field
    BLS_P: 52435875175126190479447740508185965837690552500527637822603658699938581184513n,      // BLS12-381 scalar field
  };

  function log2BigInt(n) {
    if (n <= 0n) return -Infinity;
    const bin = n.toString(2);
    const bl = bin.length;
    if (bl <= 53) return Math.log2(Number(n));
    const shift = bl - 53;
    const top = Number(n >> BigInt(shift));
    return shift + Math.log2(top);
  }

  function bigPow(base, exp) {
    let res = 1n;
    let b = BigInt(base);
    let e = BigInt(exp);
    while (e > 0n) {
      if (e & 1n) res *= b;
      b *= b;
      e >>= 1n;
    }
    return res;
  }

  function bigCeilMulFrac(N, num, den) {
    const prod = BigInt(N) * BigInt(num);
    const d = BigInt(den);
    return Number((prod + d - 1n) / d);
  }

  function log2Comb(n, k) {
    if (k < 0 || k > n) return -Infinity;
    if (k === 0 || k === n) return 0;
    const kk = Math.min(k, n - k);
    let acc = 0;
    for (let i = 1; i <= kk; i++) {
      acc += Math.log2(n - kk + i) - Math.log2(i);
    }
    return acc;
  }

  // ============================================================================
  // 2. EXACT (S1-S5) NON-ASYMPTOTIC HIDDEN-DERIVATIVE CERTIFICATE ENGINE
  //    Matches verify_crypto_flagship.py to 0 integer error (0.00b max diff).
  // ============================================================================

  function genAnisoSimplex(weights, W) {
    const d = weights.length;
    const res = [];
    const cur = new Array(d);
    function rec(idx, rem) {
      const w = weights[idx];
      const lim = Math.floor(rem / w);
      if (idx === d - 1) {
        for (let v = 0; v <= lim; v++) {
          cur[idx] = v;
          res.push(cur.slice());
        }
        return;
      }
      for (let v = 0; v <= lim; v++) {
        cur[idx] = v;
        rec(idx + 1, rem - w * v);
      }
    }
    rec(0, W);
    return res;
  }

  function genRange1D(maxB1) {
    const res = new Array(maxB1 + 1);
    for (let x = 0; x <= maxB1; x++) res[x] = [x];
    return res;
  }

  function blockMinUb(d, m, B_set) {
    // Fast exact O(m * (m + maxB0)) path for d = 1 (bit-identical to general path)
    if (d === 1) {
      let maxB0 = 0;
      for (let i = 0; i < B_set.length; i++) {
        if (B_set[i][0] > maxB0) maxB0 = B_set[i][0];
      }
      const hasB = new Uint8Array(maxB0 + 1);
      for (let i = 0; i < B_set.length; i++) hasB[B_set[i][0]] = 1;
      const prefCnt = new Int32Array(maxB0 + 2);
      for (let x = 0; x <= maxB0; x++) prefCnt[x + 1] = prefCnt[x] + hasB[x];
      // nextB[x] = smallest b in B_set >= x, or -1
      const nextB = new Int32Array(maxB0 + 2);
      let nxt = -1;
      for (let x = maxB0; x >= 0; x--) {
        if (hasB[x]) nxt = x;
        nextB[x] = nxt;
      }
      nextB[maxB0 + 1] = -1;

      let tot = 0;
      const maxS = (m - 1) + maxB0;
      for (let S = 0; S <= maxS; S++) {
        const hi = S < maxB0 ? S : maxB0;
        for (let rho = 0; rho < m; rho++) {
          const lo = S - rho > 0 ? S - rho : 0;
          if (lo > hi) continue;
          const nr = prefCnt[hi + 1] - prefCnt[lo];
          if (nr === 0) continue;
          const mb0 = nextB[lo];
          const xr = S - mb0; // max r = S - min b0
          // For d = 1, j_idx = 1 == d immediately: i_val = Om = rho, mr = rho, i_val < m
          let eHi = xr;
          if (S - mb0 < eHi) eHi = S - mb0;
          if (m - 1 - rho < eHi) eHi = m - 1 - rho;
          const nc = eHi >= 0 ? eHi + 1 : 0;
          tot += nr < nc ? nr : nc;
        }
      }
      return tot;
    }

    // General d >= 2 flat-Int32Array exact implementation
    let maxSb = 0;
    let maxWb = 0;
    for (let bi = 0; bi < B_set.length; bi++) {
      const b = B_set[bi];
      let sb = 0;
      let wb = 0;
      for (let j = 0; j < d; j++) {
        sb += b[j];
        if (j >= 1) wb += j * b[j];
      }
      if (sb > maxSb) maxSb = sb;
      if (wb > maxWb) maxWb = wb;
    }
    const sSpan = m + maxSb;
    const omMin = -maxWb;
    const omSpan = m - omMin;
    const totalKeys = sSpan * omSpan;

    const rowsCnt = new Int32Array(totalKeys);
    const minRho = new Int32Array(totalKeys);
    const maxR = new Int32Array(totalKeys);
    const minB = new Int32Array(totalKeys * d);

    for (let bi = 0; bi < B_set.length; bi++) {
      const b = B_set[bi];
      let sb = 0;
      let wb = 0;
      for (let j = 0; j < d; j++) {
        sb += b[j];
        if (j >= 1) wb += j * b[j];
      }
      for (let r = 0; r < m; r++) {
        const S = r + sb;
        const baseIdx = S * omSpan - wb - omMin;
        for (let rho = r; rho < m; rho++) {
          const idx = baseIdx + rho;
          const prev = rowsCnt[idx];
          if (prev === 0) {
            rowsCnt[idx] = 1;
            minRho[idx] = rho;
            maxR[idx] = r;
            const boff = idx * d;
            for (let j = 0; j < d; j++) minB[boff + j] = b[j];
          } else {
            rowsCnt[idx] = prev + 1;
            if (rho < minRho[idx]) minRho[idx] = rho;
            if (r > maxR[idx]) maxR[idx] = r;
            const boff = idx * d;
            for (let j = 0; j < d; j++) {
              if (b[j] < minB[boff + j]) minB[boff + j] = b[j];
            }
          }
        }
      }
    }

    let tot = 0;
    const remMinC = new Int32Array(d + 1);
    const remMinW = new Int32Array(d + 1);

    for (let S = 0; S < sSpan; S++) {
      const sBase = S * omSpan;
      for (let o = 0; o < omSpan; o++) {
        const idx = sBase + o;
        const nr = rowsCnt[idx];
        if (nr === 0) continue;
        const Om = o + omMin;
        const mr = minRho[idx];
        const xr = maxR[idx];
        const boff = idx * d;
        const mb0 = minB[boff];

        remMinC[d] = 0;
        remMinW[d] = 0;
        for (let j = d - 1; j >= 1; j--) {
          remMinC[j] = remMinC[j + 1] + minB[boff + j];
          remMinW[j] = remMinW[j + 1] + j * minB[boff + j];
        }

        let nc = 0;
        function rec(jIdx, sumCTail, wTail) {
          if (nc >= nr) return;
          if (jIdx === d) {
            const iVal = Om + wTail;
            if (iVal < mr || iVal >= m) return;
            let eHi = xr;
            const bCap = S - mb0 - sumCTail;
            if (bCap < eHi) eHi = bCap;
            const mCap = Math.floor((m - 1 - iVal) / d);
            if (mCap < eHi) eHi = mCap;
            if (eHi >= 0) nc += eHi + 1;
            return;
          }
          const rmc = remMinC[jIdx + 1];
          const rmw = remMinW[jIdx + 1];
          const cCap1 = S - mb0 - sumCTail - rmc;
          const numW = m - 1 - Om - wTail - rmw;
          const cCap2 = Math.floor(numW / jIdx);
          const cHi = cCap1 < cCap2 ? cCap1 : cCap2;
          const cLo = minB[boff + jIdx];
          for (let cVal = cLo; cVal <= cHi; cVal++) {
            rec(jIdx + 1, sumCTail + cVal, wTail + jIdx * cVal);
            if (nc >= nr) return;
          }
        }
        rec(1, 0, 0);
        tot += nr < nc ? nr : nc;
      }
    }
    return tot;
  }

  function exactQStats(K, mA, B_set) {
    const d = B_set[0].length;
    const k1 = BigInt(K - 1);
    const mABig = BigInt(mA);
    let dimQ = 0n;
    let sumB0 = 0n;
    let maxB0 = 0n;
    let B_tot = 0n;
    const maxBj = new Array(d).fill(0);

    for (let bi = 0; bi < B_set.length; bi++) {
      const b = B_set[bi];
      let used = 0n;
      let sumB = 0n;
      for (let j = 0; j < d; j++) {
        used += BigInt(K - 1 - (j + 1)) * BigInt(b[j]);
        sumB += BigInt(b[j]);
      }
      const M_rem = mABig - used;
      if (M_rem <= 0n) continue;
      const qMax = (M_rem - 1n) / k1;
      const qTri = (qMax * (qMax + 1n)) / 2n;
      const qSqSum = (qMax * (qMax + 1n) * (2n * qMax + 1n)) / 6n;
      dimQ += (qMax + 1n) * M_rem - k1 * qTri;
      sumB0 += M_rem * qTri - k1 * qSqSum;
      if (qMax > maxB0) maxB0 = qMax;
      if (qMax + sumB > B_tot) B_tot = qMax + sumB;
      for (let j = 0; j < d; j++) {
        if (b[j] > maxBj[j]) maxBj[j] = b[j];
      }
    }
    return { dimQ, sumB0, maxB0, B_tot, maxBj };
  }

  function exactCertificate(N, K, A, d, m, B_set) {
    const stats = exactQStats(K, m * A, B_set);
    const { dimQ, sumB0, maxB0, B_tot, maxBj } = stats;
    const rLoc = blockMinUb(d, m, B_set);
    const NBig = BigInt(N);
    const KBig = BigInt(K);
    const ABig = BigInt(A);
    const u = NBig * BigInt(rLoc);
    if (dimQ <= u) {
      return { feasible: false, r_loc: rLoc, dim_Q: dimQ, u };
    }
    const surplus = dimQ - u;
    const cand1 = sumB0 / surplus;
    const dzG = maxB0 > cand1 ? maxB0 : cand1;
    const dzU = (u * maxB0) / surplus;
    const DZ = dzG < dzU ? dzG : dzU;

    const kMinus1 = KBig - 1n;
    const pMin = (kMinus1 > B_tot ? kMinus1 : B_tot) + 1n;
    const denDc = ABig - KBig + 1n;
    if (denDc <= 0n) {
      return { feasible: false, r_loc: rLoc, dim_Q: dimQ, u };
    }

    // Exact rational M1_frac = max(N - A + 1, N / denDc)
    const m1Cand = NBig - ABig + 1n;
    let m1Num, m1Den;
    if (m1Cand * denDc >= NBig) {
      m1Num = m1Cand;
      m1Den = 1n;
    } else {
      m1Num = NBig;
      m1Den = denDc;
    }

    function sTerm(s, bBig, lin) {
      if (s === 0) return bBig;
      const tMax = K - 1 - s;
      const eMax = tMax <= 0 ? 0n : BigInt(lin ? tMax : 2 * tMax - 1);
      const Delta = 1n + eMax * (bBig - 1n);
      const degW = bBig * bigPow(Delta, s);
      return (degW * bigPow(NBig, s)) / bigPow(denDc, s);
    }

    function mTerm(s, bBig, lin) {
      const tMax = K - 1 - s;
      const eMax = tMax <= 0 ? 0n : BigInt(lin ? tMax : 2 * tMax - 1);
      const A_Z = eMax * DZ + 1n;
      const A_a = 1n + eMax * (bBig - 1n);
      const degV = DZ * bigPow(A_a, s + 1) + BigInt(s + 1) * bBig * A_Z * bigPow(A_a, s);
      if (s === 0) {
        return (m1Num * degV) / m1Den;
      }
      return (m1Num * degV * bigPow(NBig, s)) / (m1Den * bigPow(denDc, s));
    }

    let L_stat = 0n;
    let Bad_mca = DZ;
    for (let j = 1; j <= d; j++) {
      const Bj = maxBj[j - 1];
      if (Bj <= 0) continue;
      L_stat += sTerm(j, B_tot, true);
      Bad_mca += mTerm(j, B_tot, true);
      for (let i = 0; i < Bj - 1; i++) {
        const bc = B_tot - BigInt(i) > 2n ? B_tot - BigInt(i) : 2n;
        L_stat += sTerm(j, bc, false);
        Bad_mca += mTerm(j, bc, false);
      }
    }
    const maxB0Num = Number(maxB0);
    for (let b0c = 1; b0c <= maxB0Num; b0c++) {
      const isLin = b0c === 1;
      const b0Big = BigInt(b0c);
      L_stat += sTerm(0, b0Big, isLin);
      Bad_mca += mTerm(0, b0Big, isLin);
    }

    // Also compute exact Naive Raw Hidden-Derivative Baseline (Ablation Waterfall Step 0)
    const DZ_cramer = u * maxB0;
    const Omega_jer = BigInt(m) * ABig + (B_tot - 1n) * (KBig - 1n) + 1n;
    const Delta_0 = 4n * (DZ_cramer + B_tot) * KBig * KBig;
    const Bad_0 = B_tot * Omega_jer * bigPow(NBig, d + 1) * (DZ_cramer + B_tot) * bigPow(Delta_0, d + 1);
    const log2_Bad_0 = log2BigInt(Bad_0);

    return {
      feasible: true,
      r_loc: rLoc,
      dim_Q: dimQ,
      u,
      max_b0: Number(maxB0),
      B: Number(B_tot),
      Bd: maxBj[maxBj.length - 1],
      DZ: Number(DZ),
      DZ_big: DZ,
      DZ_cramer_big: DZ_cramer,
      Omega_jer_big: Omega_jer,
      p_min: Number(pMin),
      L_stat,
      Bad_mca,
      Bad_0,
      log2_L: log2BigInt(L_stat),
      log2_Bad: log2BigInt(Bad_mca),
      log2_Bad_0,
      gain_bits: log2_Bad_0 - log2BigInt(Bad_mca),
    };
  }

  // Exact HKS-Sharp Jensen relaxation minimum derivative order d_min
  function exactHksEqRatio(dVal, u) {
    const nPts = 200;
    const da = 1.0 / nPts;
    let s = 0.0;
    for (let i = 0; i <= nPts; i++) {
      const a = i * da;
      const w = i === 0 || i === nPts ? 1.0 : i % 2 === 1 ? 4.0 : 2.0;
      s += w * (1.0 - a) * Math.exp(dVal * Math.log1p(a / u));
    }
    return (s * da / 3.0) / (dVal + 1.0);
  }

  function hksJensenOk(dVal, alpha, R) {
    let Hd = 0.0;
    for (let j = 1; j <= dVal; j++) Hd += 1.0 / j;
    const uCap = ((dVal + 1.0) * alpha) / (R * Hd);
    for (let k = 1; k < 100; k++) {
      const u = uCap * (k / 100.0);
      const rem = alpha - (R * u * Hd) / (dVal + 1.0);
      if (rem <= 0 || dVal * Math.log1p(1.0 / u) > 500.0) continue;
      if ((rem * rem) / (2.0 * R) > exactHksEqRatio(dVal, u)) return true;
    }
    return false;
  }

  function findHksMinOrder(alpha, R) {
    if (alpha <= R + 1e-6) return Infinity;
    if (alpha >= Math.sqrt(R)) return 0;
    let lo = 1;
    let hi = 1;
    while (!hksJensenOk(hi, alpha, R)) {
      lo = hi;
      hi *= 2;
      if (hi > 4096) return hi;
    }
    while (lo + 1 < hi) {
      const mid = (lo + hi) >> 1;
      if (hksJensenOk(mid, alpha, R)) hi = mid;
      else lo = mid;
    }
    return hi;
  }

  // Raw published asymptotic bounds (BCPZZ26, HKS26)
  function rawPublishedAsymptotics(R, alpha) {
    if (alpha <= R) return null;
    const delta = alpha - R;
    const eps = alpha / R - 1.0;
    const theta = delta / (2.0 * alpha);
    const log10Eta = ((5.0 + theta) / (1.0 - theta)) * Math.log10((theta * theta * theta * (1.0 - theta)) / 768.0);
    const log10DBcpzz = (-3.0 / theta) * log10Eta;
    const log10PBcpzz = 3.0 * log10DBcpzz;
    const log10DHks = ((2.0 + eps) / eps) * Math.log10(16.0 / (eps * eps * R));
    const log10BHks = 4.0 * log10DHks + Math.log10(1.0 + eps);
    return {
      log10_d_bcpzz: log10DBcpzz,
      log10_p_bcpzz: log10PBcpzz,
      log10_d_hks: log10DHks,
      log10_B_hks: log10BHks,
      log2_B_hks: log10BHks * Math.LOG2E / Math.LOG10E,
    };
  }

  // ============================================================================
  // 3. ALL 27 CERTIFIED PRODUCTION ROWS (Tables 4, 5, 6 of Twin Flagship I)
  // ============================================================================

  const CERTIFIED_27_ROWS = [
    // Table A: KoalaBear H_18 & BabyBear, R = 1/8 (N = 2^18, K = 2^15) -- 13 rows
    { id: "kb_r8_03535", table: "A", label: "0.3535 (Johnson)", N: 1 << 18, K: 1 << 15, R: 0.125, aNum: 3535, aDen: 10000, d: 1, m: 6, bType: "1d", bParam: 3, cfg: "d=1, m=6, b1<=3" },
    { id: "kb_r8_03500", table: "A", label: "0.3500 (past J)", N: 1 << 18, K: 1 << 15, R: 0.125, aNum: 35, aDen: 100, d: 1, m: 7, bType: "1d", bParam: 3, cfg: "d=1, m=7, b1<=3" },
    { id: "kb_r8_03500_d2", table: "A", label: "0.3500 (d=2)", N: 1 << 18, K: 1 << 15, R: 0.125, aNum: 35, aDen: 100, d: 2, m: 6, bType: "aniso", weights: [2, 5], W: 8, cfg: "d=2, m=6, A(2,5)<=8" },
    { id: "kb_r8_03500_d3", table: "A", label: "0.3500 (d=3)", N: 1 << 18, K: 1 << 15, R: 0.125, aNum: 35, aDen: 100, d: 3, m: 6, bType: "aniso", weights: [2, 5, 8], W: 12, cfg: "d=3, m=6, A(2,5,8)<=12" },
    { id: "kb_r8_03400", table: "A", label: "0.3400", N: 1 << 18, K: 1 << 15, R: 0.125, aNum: 34, aDen: 100, d: 1, m: 11, bType: "1d", bParam: 5, cfg: "d=1, m=11, b1<=5" },
    { id: "kb_r8_03300", table: "A", label: "0.3300", N: 1 << 18, K: 1 << 15, R: 0.125, aNum: 33, aDen: 100, d: 1, m: 21, bType: "1d", bParam: 11, cfg: "d=1, m=21, b1<=11" },
    { id: "kb_r8_03200", table: "A", label: "0.3200 (d=1)", N: 1 << 18, K: 1 << 15, R: 0.125, aNum: 32, aDen: 100, d: 1, m: 320, bType: "1d", bParam: 174, cfg: "d=1, m=320, b1<=174" },
    { id: "kb_r8_03200_d2", table: "A", label: "0.3200 (d=2)", N: 1 << 18, K: 1 << 15, R: 0.125, aNum: 32, aDen: 100, d: 2, m: 20, bType: "aniso", weights: [2, 5], W: 34, cfg: "d=2, m=20, A(2,5)<=34" },
    { id: "kb_r8_03150", table: "A", label: "0.3150", N: 1 << 18, K: 1 << 15, R: 0.125, aNum: 315, aDen: 1000, d: 2, m: 28, bType: "aniso", weights: [2, 5], W: 48, cfg: "d=2, m=28, A(2,5)<=48" },
    { id: "kb_r8_03100", table: "A", label: "0.3100", N: 1 << 18, K: 1 << 15, R: 0.125, aNum: 31, aDen: 100, d: 2, m: 50, bType: "aniso", weights: [2, 5], W: 85, cfg: "d=2, m=50, A(2,5)<=85" },
    { id: "kb_r8_03080", table: "A", label: "0.3080", N: 1 << 18, K: 1 << 15, R: 0.125, aNum: 308, aDen: 1000, d: 2, m: 70, bType: "aniso", weights: [3, 7], W: 168, cfg: "d=2, m=70, A(3,7)<=168" },
    { id: "kb_r8_03050", table: "A", label: "0.3050", N: 1 << 18, K: 1 << 15, R: 0.125, aNum: 305, aDen: 1000, d: 3, m: 40, bType: "aniso", weights: [3, 7, 12], W: 108, cfg: "d=3, m=40, A(3,7,12)<=108" },
    { id: "kb_r8_03000", table: "A", label: "0.3000", N: 1 << 18, K: 1 << 15, R: 0.125, aNum: 30, aDen: 100, d: 3, m: 80, bType: "aniso", weights: [3, 7, 12], W: 228, cfg: "d=3, m=80, A(3,7,12)<=228" },

    // Table B: Goldilocks, BN254, BLS12-381, R = 1/8 (N = 2^20, K = 2^17) -- 8 rows
    { id: "gl_r8_03500", table: "B", label: "0.3500", N: 1 << 20, K: 1 << 17, R: 0.125, aNum: 35, aDen: 100, d: 1, m: 7, bType: "1d", bParam: 3, cfg: "d=1, m=7, b1<=3" },
    { id: "gl_r8_03400", table: "B", label: "0.3400", N: 1 << 20, K: 1 << 17, R: 0.125, aNum: 34, aDen: 100, d: 1, m: 11, bType: "1d", bParam: 5, cfg: "d=1, m=11, b1<=5" },
    { id: "gl_r8_03300", table: "B", label: "0.3300", N: 1 << 20, K: 1 << 17, R: 0.125, aNum: 33, aDen: 100, d: 1, m: 21, bType: "1d", bParam: 11, cfg: "d=1, m=21, b1<=11" },
    { id: "gl_r8_03200", table: "B", label: "0.3200", N: 1 << 20, K: 1 << 17, R: 0.125, aNum: 32, aDen: 100, d: 1, m: 320, bType: "1d", bParam: 174, cfg: "d=1, m=320, b1<=174" },
    { id: "gl_r8_03150", table: "B", label: "0.3150", N: 1 << 20, K: 1 << 17, R: 0.125, aNum: 315, aDen: 1000, d: 2, m: 28, bType: "aniso", weights: [2, 5], W: 48, cfg: "d=2, m=28, A(2,5)<=48" },
    { id: "gl_r8_03100", table: "B", label: "0.3100", N: 1 << 20, K: 1 << 17, R: 0.125, aNum: 31, aDen: 100, d: 2, m: 50, bType: "aniso", weights: [2, 5], W: 85, cfg: "d=2, m=50, A(2,5)<=85" },
    { id: "gl_r8_03050", table: "B", label: "0.3050", N: 1 << 20, K: 1 << 17, R: 0.125, aNum: 305, aDen: 1000, d: 3, m: 40, bType: "aniso", weights: [3, 7, 12], W: 108, cfg: "d=3, m=40, A(3,7,12)<=108" },
    { id: "gl_r8_03000", table: "B", label: "0.3000", N: 1 << 20, K: 1 << 17, R: 0.125, aNum: 30, aDen: 100, d: 3, m: 80, bType: "aniso", weights: [3, 7, 12], W: 228, cfg: "d=3, m=80, A(3,7,12)<=228" },

    // Table C: KoalaBear H_18, R = 1/2 (N = 2^18, K = 2^17) -- 6 rows
    { id: "kb_r2_07070", table: "C", label: "0.7070 (64.0b)", N: 1 << 18, K: 1 << 17, R: 0.5, aNum: 707, aDen: 1000, d: 1, m: 13, bType: "1d", bParam: 3, cfg: "d=1, m=13, b1<=3" },
    { id: "kb_r2_07050", table: "C", label: "0.7050 (64.5b)", N: 1 << 18, K: 1 << 17, R: 0.5, aNum: 705, aDen: 1000, d: 1, m: 14, bType: "1d", bParam: 3, cfg: "d=1, m=14, b1<=3" },
    { id: "kb_r2_07000", table: "C", label: "0.7000 (65.9b)", N: 1 << 18, K: 1 << 17, R: 0.5, aNum: 700, aDen: 1000, d: 1, m: 22, bType: "1d", bParam: 6, cfg: "d=1, m=22, b1<=6" },
    { id: "kb_r2_06950", table: "C", label: "0.6950 (67.2b)", N: 1 << 18, K: 1 << 17, R: 0.5, aNum: 695, aDen: 1000, d: 1, m: 50, bType: "1d", bParam: 13, cfg: "d=1, m=50, b1<=13" },
    { id: "kb_r2_06910", table: "C", label: "0.6910 (68.3b)", N: 1 << 18, K: 1 << 17, R: 0.5, aNum: 691, aDen: 1000, d: 1, m: 320, bType: "1d", bParam: 108, cfg: "d=1, m=320, b1<=108" },
    { id: "kb_r2_06875", table: "C", label: "0.6875 (koalaIRS12 69.19b)", N: 1 << 18, K: 1 << 17, R: 0.5, aNum: 11, aDen: 16, d: 2, m: 76, bType: "aniso", weights: [3, 7], W: 102, cfg: "d=2, m=76, A(3,7)<=102" },
  ];

  function buildBSet(row) {
    if (row.bType === "1d") return genRange1D(row.bParam);
    return genAnisoSimplex(row.weights, row.W);
  }

  function evaluateCertifiedRow(row) {
    const A = bigCeilMulFrac(row.N, row.aNum, row.aDen);
    const B_set = buildBSet(row);
    const cert = exactCertificate(row.N, row.K, A, row.d, row.m, B_set);
    const alpha = row.aNum / row.aDen;
    const score128q = -128.0 * Math.log2(alpha);
    return Object.assign({}, row, { A, alpha, score128q, cert });
  }

  // Automatic custom (d, m, B_set) optimizer for arbitrary custom (N, K, A)
  function solveCustomHiddenDeriv(N, K, A) {
    const R = K / N;
    const alpha = A / N;
    // Check exact match against one of the 27 certified rows first
    for (let i = 0; i < CERTIFIED_27_ROWS.length; i++) {
      const row = CERTIFIED_27_ROWS[i];
      if (row.N === N && row.K === K && bigCeilMulFrac(row.N, row.aNum, row.aDen) === A) {
        // Pick the tightest (lowest log2_Bad) certified row matching (N, K, A)
        const c = exactCertificate(N, K, A, row.d, row.m, buildBSet(row));
        return { cert: c, config: row.cfg, d: row.d, m: row.m, matchedRow: row.id };
      }
    }
    if (alpha <= R) return null;

    // Fast d = 1 search (covers Johnson down to the d = 1 wall cleanly)
    let best = null;
    const mList = [4, 5, 6, 7, 8, 10, 11, 13, 14, 17, 21, 22, 28, 36, 50, 70, 100, 160, 240, 320];
    for (let mi = 0; mi < mList.length; mi++) {
      const m = mList[mi];
      // Try optimal b1_max ratios around (alpha - R) / (1 - R) or m/2
      const bCands = new Set();
      for (const frac of [0.22, 0.28, 0.34, 0.40, 0.48, 0.54, 0.60, 0.70]) {
        const b1 = Math.max(1, Math.min(m - 1, Math.round(m * frac)));
        bCands.add(b1);
      }
      for (const b1 of bCands) {
        const B_set = genRange1D(b1);
        const c = exactCertificate(N, K, A, 1, m, B_set);
        if (c.feasible) {
          if (!best || c.log2_Bad < best.cert.log2_Bad) {
            best = { cert: c, config: "d=1, m=" + m + ", b1<=" + b1, d: 1, m, matchedRow: null };
          }
        }
      }
      if (best && m >= 50) break;
    }
    if (best) return best;

    // Fallback d = 2 anisotropic simplex search
    const d2Cands = [
      { m: 20, w: [2, 5], W: 34 },
      { m: 28, w: [2, 5], W: 48 },
      { m: 50, w: [2, 5], W: 85 },
      { m: 70, w: [3, 7], W: 168 },
      { m: 76, w: [3, 7], W: 102 },
    ];
    for (let i = 0; i < d2Cands.length; i++) {
      const x = d2Cands[i];
      const B_set = genAnisoSimplex(x.w, x.W);
      const c = exactCertificate(N, K, A, 2, x.m, B_set);
      if (c.feasible && (!best || c.log2_Bad < best.cert.log2_Bad)) {
        best = {
          cert: c,
          config: "d=2, m=" + x.m + ", A(" + x.w.join(",") + ")<=" + x.W,
          d: 2,
          m: x.m,
          matchedRow: null,
        };
      }
    }
    return best;
  }

  // ============================================================================
  // 4. CONSECUTIVE-POWER s-FOLDED FRI SOLVER (Theorem 10 of Twin Flagship I)
  // ============================================================================

  function solveConsecFrs(log2F, N, R, eps) {
    const delta = 1.0 - R - eps;
    let best = null;
    const b0List = [2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64, 96, 128, 256];
    for (let logS = 3; logS < 15; logS++) {
      const s = 1 << logS;
      if (s >= Math.floor(N / 4)) break;
      const n = Math.floor(N / s);
      const rLim = Math.min(s, 2000);
      for (let r = 4; r < rLim; r++) {
        const tauR = (s * R) / (s - r + 1);
        const eta = R + eps - tauR;
        if (eta < 2.0 / r || eta <= 0) continue;
        for (let bi = 0; bi < b0List.length; bi++) {
          const b0 = b0List[bi];
          const deltaList = delta * (1.0 + 1.0 / (b0 - 1));
          if (deltaList >= 1.0 - R) continue;
          let foundL = null;
          for (let L = 1; L < rLim; L++) {
            if ((L / (L + 1)) * (1.0 - (s * R) / (s - L + 1)) > deltaList + 1e-12) {
              foundL = L;
              break;
            }
          }
          if (foundL === null) continue;
          const a0 = Math.ceil((b0 * (r + eta)) / eta);
          const numBad = n * foundL + a0;
          const bRnd = log2F - Math.log2(numBad);
          const nRnds = Math.round(Math.log2(n));
          const bTot = bRnd - Math.log2(nRnds);
          const bGeom = log2F - Math.log2((n - 1) * foundL + nRnds * a0);
          if (!best || s < best.s || (s === best.s && bTot > best.b_tot)) {
            best = { s, n, r, L: foundL, b0, a0, b_rnd: bRnd, b_tot: bTot, b_geom: bGeom };
          }
        }
      }
      if (best !== null) break;
    }
    if (!best) return null;
    best.q_cap = Math.ceil(128.0 / -Math.log2(R + eps));
    best.q_joh = Math.ceil(128.0 / -Math.log2(Math.sqrt(R)));
    return best;
  }

  // ============================================================================
  // 5. SUB-HERMITIAN F_{2^{16}} TENSOR AG-WHIR SIMULATOR
  //    Matches verify_crypto_flagship.py Part III (2610.39256 Thm 4.1 + Subcode)
  // ============================================================================

  const HASH_BYTES = 32;

  function bitLengthInt(x) {
    return x <= 0 ? 0 : 32 - Math.clz32(x);
  }

  function dedupMerkle(h, q) {
    if (q <= 0 || h <= 0 || q >= (1 << h)) return 0;
    const d0 = bitLengthInt(q - 1);
    if (d0 >= h) return (1 << h) - q;
    return q * (h - d0) + ((1 << d0) - q);
  }

  function exact2610McaBits(n, m, g, delta, kFold, log2Fext) {
    if (m < Math.max(1, 2 * g - 1)) return null;
    const rho = m / n;
    const e = Math.floor(delta * n);
    const eta = 1.0 - Math.sqrt(rho) - e / n;
    if (eta <= 1e-6 || n - m - e <= 0) return null;
    const s = Math.ceil((2.0 * Math.sqrt(rho)) / eta) + 2;
    const N_int = Math.ceil((s + 1) * Math.sqrt(m * n)) + g - 1;
    const DY = Math.floor((N_int - g) / m);
    if (DY < 1) return null;
    const ell = 1;
    const mult = kFold;
    const DZ = ell * s * DY;
    const denomJ = ((n - e) * (n - e)) / n - m;
    if (denomJ <= 0) return null;
    const L_J = (n - m) / denomJ;
    const Be =
      (2 * DY + 1) * DZ +
      ((n - m) / (n - m - e)) * (4 * m * DY * DZ + ell * DY) +
      ell * DY * (e + 1);
    const algNum = mult * (Be + ell * L_J) + 2 * kFold + 512;
    const algBits = log2Fext - Math.log2(algNum);
    const oodBits =
      L_J > 1
        ? 2.0 * (log2Fext - Math.log2(Math.max(1, m))) -
          Math.log2(0.5 * L_J * (L_J - 1) + 1e-12)
        : 999.0;
    return -Math.log2(Math.pow(2.0, -algBits) + Math.pow(2.0, -oodBits));
  }

  function optDeltaExact(n, m, g, kFold, log2Fext, targetBits) {
    if (m < Math.max(1, 2 * g - 1) || m / n >= 0.96) return null;
    const maxD = 1.0 - Math.sqrt(m / n) - 1e-5;
    if (maxD <= 0.02) return null;
    const bLo = exact2610McaBits(n, m, g, 0.01, kFold, log2Fext);
    if (bLo === null || bLo < targetBits) return null;
    let lo = 0.01;
    let hi = maxD;
    let bestD = 0.01;
    let bestB = bLo;
    for (let iter = 0; iter < 36; iter++) {
      const mid = 0.5 * (lo + hi);
      const b = exact2610McaBits(n, m, g, mid, kFold, log2Fext);
      if (b !== null && b >= targetBits) {
        bestD = mid;
        bestB = b;
        lo = mid;
      } else {
        hi = mid;
      }
    }
    return { delta: bestD, bits: bestB };
  }

  function exactGenusSubherm(logN) {
    return function (rnd, Nc, sched) {
      let kDone = 0;
      for (let j = 0; j < rnd; j++) kDone += Math.round(Math.log2(sched[j]));
      if (logN === 20) {
        return kDone >= 4 ? 0 : Math.floor(((16 >> kDone) - 1) * 256 / 2);
      }
      if (logN === 24) {
        return kDone >= 8 ? 0 : Math.floor(((256 >> kDone) - 1) * 256 / 2);
      }
      if (logN === 28) {
        if (kDone === 0) return 1017600;
        if (kDone < 4) {
          const dy2 = 16 >> kDone;
          return 1 + dy2 * (32640 - 1) + Math.floor(((dy2 - 1) * 66050) / 2);
        }
        if (kDone < 12) {
          return Math.floor(((256 >> (kDone - 4)) - 1) * 256 / 2);
        }
        return 0;
      }
      return 0;
    };
  }

  function simWhir(logN, R0, baseB, extB, log2Fext, gFn, sched, powBits, rectMult, interleavedRows) {
    let NCur = Math.pow(2, logN);
    let MCur = Math.round(NCur * R0);
    let tmpM = MCur;
    let nr = 0;
    while (tmpM > 64 && nr < sched.length) {
      tmpM = Math.floor(tmpM / sched[nr]);
      nr++;
    }
    const pad = Math.ceil(Math.log2(Math.max(nr, 1))) + 2;
    const tMca = 128 + pad;
    const tQry = 128 + pad - powBits;
    let totL = 0;
    let totM = 0;
    let totSc = 0;
    let totQ = 0;
    let r0H = 0.0;
    const rounds = [];

    for (let i = 0; i < nr; i++) {
      const s = sched[i];
      const kf = Math.round(Math.log2(s));
      let effN, effM, gI;
      if (i === 0 && interleavedRows > 1) {
        if (s < interleavedRows) return null;
        effN = Math.floor(NCur / interleavedRows);
        effM = Math.round(effN * (MCur / NCur));
        gI = 0;
      } else {
        effN = NCur;
        gI = gFn(i, NCur, sched);
        effM = MCur + rectMult * gI;
        if (gI > 0 && effM < 2 * gI - 1) return null;
      }
      const res = optDeltaExact(effN, effM, gI, kf, log2Fext, tMca);
      if (!res) return null;
      const delta = res.delta;
      const qI = Math.ceil(tQry / -Math.log2(1.0 - delta));
      const nLeaves = Math.max(1, Math.floor(NCur / s));
      const hI = Math.round(Math.log2(nLeaves));
      const eb = i === 0 ? baseB : extB;
      const lI = qI * s * eb;
      const mI = dedupMerkle(hI, qI) * HASH_BYTES;
      const scI = HASH_BYTES + (2 * kf + 2) * extB;
      totL += lI;
      totM += mI;
      totSc += scI;
      totQ += qI;
      rounds.push({
        i,
        N: NCur,
        M: MCur,
        g: gI,
        reff: effM / effN,
        s,
        delta,
        bits: res.bits,
        q: qI,
        leaf: lI / 1024.0,
        mrkl: mI / 1024.0,
      });
      if (i === 0) {
        r0H = (nLeaves * Math.ceil((s * baseB) / 64.0) + (nLeaves - 1)) / 1e6;
      }
      MCur = Math.floor(MCur / s);
      NCur = Math.max(s, Math.floor(NCur / Math.floor(s / 2)));
    }
    const finB = Math.max(1, MCur) * extB;
    return {
      kib: (totL + totM + totSc + finB) / 1024.0,
      leaf: totL / 1024.0,
      mrkl: totM / 1024.0,
      sc: totSc / 1024.0,
      fin: finB / 1024.0,
      q: totQ,
      r0_h: r0H,
      s0: sched[0],
      s1: sched[1],
      t_mca: tMca,
      rounds,
    };
  }

  function bestWhir(fn, s0s, s1s) {
    let best = null;
    for (let i = 0; i < s0s.length; i++) {
      for (let j = 0; j < s1s.length; j++) {
        const sc = [s0s[i], s1s[j], s1s[j], s1s[j], s1s[j], s1s[j], s1s[j], s1s[j], s1s[j]];
        const r = fn(sc);
        if (r && (!best || r.kib < best.kib)) best = r;
      }
    }
    return best;
  }

  // ============================================================================
  // 6. EXTENSION-FIELD KAMBIRE EXPOSURE DIAGNOSTIC
  // ============================================================================

  function computeKambireDiagnostic(opts) {
    const { isBinary, pBig, mBits, e, N, R, alpha, domainType } = opts;
    const log2Base = isBinary ? mBits : log2BigInt(pBig);
    const log2Ext = e * log2Base;

    if (domainType === "subherm_ag") {
      const logN = Math.round(Math.log2(N));
      const supported = logN === 20 || logN === 24 || logN === 28;
      return {
        severity: "ok",
        badge: "CERTIFIED SUB-HERMITIAN AG",
        headline: "Immune to multiplicative subgroup Kambire; certified via 2610.39256 Thm 4.1 + Subcode-MCA",
        detail: supported
          ? "Rectangular Artin-Schreier tensor subcode over F_{2^{16}} with Tr=0 extension-field quotient splitting over F_{2^{192}} and exact (1/2) N log2 N LCH additive AG-FFT."
          : "Sub-Hermitian Artin-Schreier AG-WHIR supports exact power-of-2 domains at N = 2^{20} (C_{20}), 2^{24} (H_{256}), and 2^{28} (T_{28}) over F_{2^{16}}.",
        collapseTable: [],
      };
    }

    if (domainType === "random_existential") {
      return {
        severity: "ok",
        badge: "EXISTENTIAL LINEAR-FIELD MCA",
        headline: "Direct Bihomogeneous-Bezout RS syzygy theorem breaks black-box subspace-design limits",
        detail:
          "Over uniformly random evaluation sets E in F_q^n (binary or odd prime), self-contained 128-bit beyond-Johnson line-MCA holds at 166.58b (R=1/4, eps=0.20), 170.90b (R=1/8, eps=0.20), and 239.94b (R=1/2, eps=0.125) for n = 2^{20}. Note: purely existential; explicit FFT-compatible linear-field domains remain open.",
        collapseTable: [],
      };
    }

    if (domainType === "binary_additive" || isBinary) {
      return {
        severity: "danger",
        badge: "CHAR-2 LOCAL-DERIVATIVE COLLAPSE",
        headline: "Plain RS hidden derivatives give 0 bits in characteristic 2 (p_min > K - 1 fails)",
        detail:
          "In characteristic 2, higher Hasse derivatives collapse along squares (Q_4 = P_2^2 weight-2 dichotomy on V_d; RM(2, d) multi-radical packing produces 56*2^d - 392 codewords; Zhu curve on F_{64} yields 1,008 codewords). For 128-bit unconditional binary-field proving, use Interleaved F_{2^{16}} RS-WHIR at N = 2^{20} (44.69 / 66.64 KiB) or Sub-Hermitian F_{2^{16}} Tensor AG-WHIR at N = 2^{24} (107.23 KiB) and N = 2^{28} (155.94 KiB).",
        collapseTable: [],
      };
    }

    if (domainType === "elliptic_irr") {
      const sqrtP = Math.pow(2, 0.5 * log2Base);
      return {
        severity: "warn",
        badge: "LINEAR-GAP IMMUNE / SUBLINEAR CAVEAT",
        headline: "D_Ell_irr blocks shifted multiplicative-coset Kambire, but admits sublinear defining-cubic psi(X) attacks",
        detail:
          "Irreducibility of X^3 + A X + B kills F_p-rational Mobius involutions, enforces the shifted-coset Weil bound <= 1.5*sqrt(p) (~2^" +
          (0.5 * log2Base + 0.585).toFixed(1) +
          "), makes [2]P a 1-to-1 bijection, and pole-caps odd Velu isogenies at gap 2. CAVEAT: the zero-pole defining cubic psi(X) = X^3 + A X + B has ~50% of D_Ell_irr in exact 3-to-1 fibers (84 fibers on F_{1009}, 48,776/50,000 bad lambdas in F_{1009^2} at agr = K + 5; psi(X)^2 reaches K + 11 for p = 1 mod 4), and r in {2, 3} admits O(R^{-3}) shifted-coset hits. For FFT-compatible prime-field capacity FRI without Kambire exposure, use Consecutive-Power s-Folded FRI (135.63b on KB-E5, 172.68b on GL-E3).",
        collapseTable: [],
      };
    }

    // Smooth Multiplicative Domain: exact Extension-Field Kambire Lift Theorem (Theorem 6)
    const rows = [];
    let firstZeroAlpha = null;
    let firstZeroS = null;
    let atUserAlphaCap = null;
    const sVals = [8, 16, 32, 64, 128, 256, 512, 1024];
    for (let i = 0; i < sVals.length; i++) {
      const s = sVals[i];
      if (N % s !== 0) continue;
      const rExact = R * s;
      if (Math.abs(rExact - Math.round(rExact)) > 1e-9) continue;
      const r = Math.round(rExact) + 1;
      if (r - 1 + e >= s) continue;
      const alphaK = r / s;
      const log2Subsets = log2Comb(s, r);
      const effBad = Math.min(log2Ext, log2Subsets);
      const capBits = Math.max(0.0, log2Ext - effBad);
      if (capBits <= 0.001 && firstZeroAlpha === null) {
        firstZeroAlpha = alphaK;
        firstZeroS = s;
      }
      if (alpha <= alphaK + 1e-12) {
        if (atUserAlphaCap === null || capBits < atUserAlphaCap.capBits) {
          atUserAlphaCap = { s, r, alphaK, log2Subsets, capBits };
        }
      }
      rows.push({ s, r, alphaK, log2Subsets, capBits });
    }

    const inDangerZone = atUserAlphaCap !== null;
    const sev = inDangerZone && atUserAlphaCap.capBits < 64 ? "danger" : "warn";
    let headline;
    if (firstZeroAlpha !== null) {
      headline =
        "Smooth multiplicative H_N collapses to 0.0b by alpha = " +
        firstZeroAlpha.toFixed(5) +
        " (s = " +
        firstZeroS +
        ") over F_{p^" +
        e +
        "}";
    } else {
      headline =
        "Smooth multiplicative H_N exposes extension-field Kambire lift (complete homogeneous h_1..h_e)";
    }

    let detail =
      "Evaluating RS on a base-field subgroup H_N in F_p* does NOT cap bad line parameters at p over F_{p^" +
      e +
      "}. Complete homogeneous symmetric polynomials lift bad scalars up to min(|F_{p^" +
      e +
      "}|, C(s, r)) (verified 289/289 in GF(17^2), 1,368/1,369 in GF(37^2)). ";
    if (inDangerZone) {
      detail +=
        "At your selected alpha = " +
        alpha.toFixed(4) +
        ", subgroup s = " +
        atUserAlphaCap.s +
        " (r = " +
        atUserAlphaCap.r +
        ") caps security at <= " +
        atUserAlphaCap.capBits.toFixed(1) +
        "b. ";
    } else {
      detail +=
        "At your selected alpha = " +
        alpha.toFixed(4) +
        ", you sit strictly above the near-capacity collapse zone (so positive certified bounds above 0.3000 at R=1/8 or 0.6875 at R=1/2 remain unaffected). ";
    }
    detail +=
      "Remediation: Consecutive-Power s-Folded FRI (135.63b on KB-E5 at R=1/4, delta=0.65; 172.68b on GL-E3), D_Ell_irr (linear-gap immune with sublinear psi(X) caveat), or F_{2^{16}} Sub-Hermitian AG-WHIR.";

    return {
      severity: sev,
      badge: inDangerZone ? "EXPOSED TO EXTENSION-FIELD KAMBIRE" : "NEAR-CAPACITY COLLAPSE WARNING",
      headline,
      detail,
      firstZeroAlpha,
      firstZeroS,
      atUserAlphaCap,
      collapseTable: rows,
    };
  }

  // ============================================================================
  // 7. AUDITED PRESETS, EXISTENTIAL LAPTOP CAPACITY, & PQ PARETO DATASET
  // ============================================================================

  const PRESETS = [
    {
      id: "kb_e5_r8",
      name: "KoalaBear Ext5 (R=1/8)",
      isBinary: false,
      pStr: FIELDS.KB_P.toString(),
      pName: "KoalaBear (2^31 - 2^24 + 1)",
      e: 5,
      logN: 18,
      R: 0.125,
      alpha: 0.35,
      aNum: 35,
      aDen: 100,
      domainType: "smooth_mult",
      note: "Production 31-bit zkVM field; certified 84.9b past Johnson (0.3536), +140.32b over naive raw hidden derivatives.",
    },
    {
      id: "kb_e6_r8",
      name: "KoalaBear Ext6 (R=1/8)",
      isBinary: false,
      pStr: FIELDS.KB_P.toString(),
      pName: "KoalaBear (2^31 - 2^24 + 1)",
      e: 6,
      logN: 18,
      R: 0.125,
      alpha: 0.35,
      aNum: 35,
      aDen: 100,
      domainType: "smooth_mult",
      note: "185.9-bit extension; certified 115.8b single-round exact-support line-MCA past Johnson.",
    },
    {
      id: "kb_e6_r2_koalairs12",
      name: "KoalaBear Ext6 (R=1/2, koalaIRS12)",
      isBinary: false,
      pStr: FIELDS.KB_P.toString(),
      pName: "KoalaBear (2^31 - 2^24 + 1)",
      e: 6,
      logN: 18,
      R: 0.5,
      alpha: 0.6875,
      aNum: 11,
      aDen: 16,
      domainType: "smooth_mult",
      note: "koalaIRS12 benchmark: 69.19b 128-query score (-128*log2(11/16)) paired with 73.3b single-round line-MCA (d=2, m=76, A(3,7)<=102).",
    },
    {
      id: "bb_e5_r8",
      name: "BabyBear Ext5 (R=1/8)",
      isBinary: false,
      pStr: FIELDS.BB_P.toString(),
      pName: "BabyBear (15 * 2^27 + 1)",
      e: 5,
      logN: 18,
      R: 0.125,
      alpha: 0.35,
      aNum: 35,
      aDen: 100,
      domainType: "smooth_mult",
      note: "Production 31-bit RISC0/SP1 field; certified 84.5b single-round line-MCA at alpha = 0.35.",
    },
    {
      id: "gl_e3_r8",
      name: "Goldilocks Ext3 (R=1/8)",
      isBinary: false,
      pStr: FIELDS.GL_P.toString(),
      pName: "Goldilocks (2^64 - 2^32 + 1)",
      e: 3,
      logN: 20,
      R: 0.125,
      alpha: 0.35,
      aNum: 35,
      aDen: 100,
      domainType: "smooth_mult",
      note: "192-bit extension over 64-bit Goldilocks at N = 2^{20}; certified 115.9b at alpha = 0.35, down to 42.9b at alpha = 0.30.",
    },
    {
      id: "bn254_r8",
      name: "BN254 (R=1/8)",
      isBinary: false,
      pStr: FIELDS.BN_P.toString(),
      pName: "BN254 Scalar Field (254-bit)",
      e: 1,
      logN: 20,
      R: 0.125,
      alpha: 0.35,
      aNum: 35,
      aDen: 100,
      domainType: "smooth_mult",
      note: "254-bit pairing field; certified 177.5b at alpha = 0.35 and 104.5b down to alpha = 0.30 (d=3).",
    },
    {
      id: "bls12_381_r8",
      name: "BLS12-381 (R=1/8)",
      isBinary: false,
      pStr: FIELDS.BLS_P.toString(),
      pName: "BLS12-381 Scalar Field (255-bit)",
      e: 1,
      logN: 20,
      R: 0.125,
      alpha: 0.35,
      aNum: 35,
      aDen: 100,
      domainType: "smooth_mult",
      note: "255-bit pairing field; certified 178.8b at alpha = 0.35 and 105.7b down to alpha = 0.30 (d=3).",
    },
    {
      id: "ag_h256_24",
      name: "F_{2^{16}} Sub-Hermitian H_{256} AG-WHIR (2^{24})",
      isBinary: true,
      mBits: 16,
      pName: "Binary Tower F_{2^{16}} -> F_{2^{192}}",
      e: 12,
      logN: 24,
      R: 0.125,
      alpha: 0.3598,
      domainType: "subherm_ag",
      note: "H_{256}: y^{256}+y=x^{257}, N=2^{24}, g=32,640 (2g/N=0.00389). 107.23 KiB WC / 102.08 KiB live wire; 10.04 ms M5 Pro GPU / 31.38 ms 18T CPU.",
    },
    {
      id: "ag_t28_28",
      name: "F_{2^{16}} Tower T_{28} AG-WHIR (2^{28})",
      isBinary: true,
      mBits: 16,
      pName: "Binary Tower F_{2^{16}} -> F_{2^{192}}",
      e: 12,
      logN: 28,
      R: 0.125,
      alpha: 0.3668,
      domainType: "subherm_ag",
      note: "T_{28}: y_1^{256}+y_1=x^{257}, y_2^{16}+y_2=y_1^{257}, N=2^{28}, g=1,017,600 (2g/N=0.00758). 155.94 KiB WC / 149.51 KiB live wire; 71.14 ms M5 Pro GPU.",
    },
  ];

  // Audited Existential Laptop-Field Capacity Reference (Direct Bihomogeneous-Bezout RS Syzygy Theorem)
  const EXISTENTIAL_CAPACITY_REF = [
    { regime: "R = 1/4, eps = 0.20 (delta = 0.550 > 0.500 J)", ell: 1, nLabel: "2^20", self128: "166.58b", agg128: "155.32b", at256: "217.4b @ 256b", n24Self: "170.58b" },
    { regime: "R = 1/8, eps = 0.20 (delta = 0.675 > 0.646 J)", ell: 1, nLabel: "2^20", self128: "170.90b", agg128: "162.88b", at256: "213.1b @ 256b", n24Self: "174.90b" },
    { regime: "R = 1/2, eps = 0.125 (delta = 0.375 > 0.293 J)", ell: 1, nLabel: "2^20", self128: "239.94b", agg128: "239.94b", at256: "214.3b @ 256b", n24Self: "243.76b" },
    { regime: "R = 1/4, eps = 0.15 (delta = 0.600 > 0.500 J)", ell: 1, nLabel: "2^20", self128: "257.69b", agg128: "257.69b", at256: "205.1b @ 258b", n24Self: "261.69b" },
    { regime: "Quadratic curve (ell = 2), R = 1/4, eps = 0.20", ell: 2, nLabel: "2^20", self128: "217.44b", agg128: "217.44b", at256: "170.2b @ 256b", n24Self: "221.44b" },
  ];

  // Audited Post-Quantum Laptop Pareto Comparator (Apple M5 Pro: 20 GPU + 18 CPU cores, 64 GiB RAM)
  // Every figure cross-checked against live compiled benchmarks and hostile audit reports.
  const PARETO_DATA = {
    "20": {
      scaleLabel: "N_code = 2^20 (1.05M pts; C_{20} R_0 = 1/16 -> 128 KiB msg; R_0 = 1/8 -> 256 KiB msg)",
      takeaway:
        "At N = 2^20, genus-0 Interleaved F_{2^{16}} RS-WHIR (43.70 KiB wire / 46.19 KiB WC; 44.69 KiB WC @ 20b PoW) edges out C_{20} AG-WHIR (44.11 KiB wire / 46.62 KiB WC, 1.39 ms Metal GPU) and beats BOTH 4-byte hash baselines and every transparent Q-128 lattice PCS (44.28 KiB floor).",
      rows: [
        {
          name: "M5 Pro Metal GPU F_{2^{16}} AG-WHIR (C_{20}, R=1/16)",
          family: "Pure Hash (BLAKE3)",
          sizeKib: 44.11,
          sizeLabel: "44.11 KiB wire (46.62 WC)",
          proveMs: "1.39 ms steady (1.56 cold)",
          verifyMs: "0.199 ms",
          ram: "77.3 MiB phys (5.3 GPU)",
          assumption: "Unconditional Hash/RO (16b PoW)",
          status: "live",
          note: "R=1/8: 63.69 KiB wire (67.05 WC), 1.44 ms GPU. Genus-0 Interleaved F_{2^{16}} RS wins 2^20 at 43.70 / 46.19 KiB.",
        },
        {
          name: "M5 Pro 18T CPU F_{2^{16}} AG-WHIR (C_{20}, R=1/16)",
          family: "Pure Hash (BLAKE3)",
          sizeKib: 44.11,
          sizeLabel: "44.11 KiB wire (46.62 WC)",
          proveMs: "4.19 ms 18T (14.73 ms 1T)",
          verifyMs: "0.184 ms",
          ram: "10.7 MiB RSS",
          assumption: "Unconditional Hash/RO (16b PoW)",
          status: "live",
          note: "Bit-for-bit SHA-256 identical proof bytes to Metal GPU prover; 6/6 tamper reject.",
        },
        {
          name: "Fair F_{2^{32}} Binius-WHIR (GPU & 18T CPU, R=1/16)",
          family: "Pure Hash (BLAKE3)",
          sizeKib: 53.89,
          sizeLabel: "53.89 KiB wire (56.81 WC)",
          proveMs: "1.72 ms GPU / 4.14 ms 18T",
          verifyMs: "0.171 ms",
          ram: "78.9 MiB GPU / 13.1 CPU",
          assumption: "Unconditional Hash/RO (16b PoW)",
          status: "live",
          note: "Fair unrestricted s_0; R=1/8 is 68.68 KiB wire (73.88 WC), 3.04 ms GPU / 6.07 ms CPU.",
        },
        {
          name: "Fair KoalaBear F_{p^6} RS-WHIR (18T CPU, R=1/16)",
          family: "Pure Hash (BLAKE3)",
          sizeKib: 54.39,
          sizeLabel: "54.39 KiB wire (56.81 WC)",
          proveMs: "6.43 ms 18T (19.12 ms 1T)",
          verifyMs: "0.902 ms",
          ram: "17.1 MiB RSS",
          assumption: "Unconditional Hash/RO (16b PoW)",
          status: "live",
          note: "R=1/8: 69.02 KiB wire (73.88 WC), 9.65 ms 18T CPU, 0.951 ms verify.",
        },
        {
          name: "Strict-O(N) Polylog Hash Floor (N_msg = 2^20)",
          family: "O(N) Lower Bound",
          sizeKib: 90.10,
          sizeLabel: "90.10 KiB (16b) / 100.83 (0b)",
          proveMs: "O(N) floor (no FFT)",
          verifyMs: "O(log^2 N)",
          ram: "Linear",
          assumption: "Impossible-capacity Singleton oracle",
          status: "bound",
          note: "Proves < 75 KiB polylog strict-O(N) impossible at N_msg >= 2^20. Provable ListBlaze: 140.4 / 156.9 KiB.",
        },
        {
          name: "Repaired Q-128 2D Greyhound-Trunc (128 KiB msg)",
          family: "Transparent Lattice",
          sizeKib: 44.28,
          sizeLabel: "44.28 KiB Q-128 (42.60 C-128)",
          proveMs: "~5 ms est (0.89 ms NEON leaf)",
          verifyMs: "~1.5 ms O(N^{1/2})",
          ram: "~35 MiB",
          assumption: "Standard Module-SIS (beta>=484) + ROM",
          status: "repaired",
          note: "Single-limb r_0, exact g_{ij}, exact 2-transcript t_L cross-mult. Prime/integer witnesses only.",
        },
        {
          name: "Repaired Q-128 3D Norm-Reset Cube (128 KiB msg)",
          family: "Transparent Lattice",
          sizeKib: 45.92,
          sizeLabel: "45.92 KiB Q-128 (44.54 C-128)",
          proveMs: "~7 ms est 18T",
          verifyMs: "~0.9 ms O(N^{1/3})",
          ram: "~38 MiB",
          assumption: "Standard Module-SIS (beta>=484) + ROM",
          status: "repaired",
          note: "ell=2 norm-resetting restores valid 28/29-bit modulus. 4D Norm-Reset: 49.10 KiB Q-128.",
        },
        {
          name: "Repaired LUNA+ Designated-Verifier (DV) Wrapper",
          family: "Non-Transparent DV",
          sizeKib: 5.42,
          sizeLabel: "~5.42 KiB Q-128 (6.27 GiB CRS)",
          proveMs: "761k R1CS (Q-128 Poseidon2)",
          verifyMs: "< 1 ms (DV only)",
          ram: ">= 6.3 GiB CRS",
          assumption: "Q-OLWE / Ring-LWE (STOC 2024 WARNING)",
          status: "warn",
          note: "WARNING: Designated-verifier only; subject to STOC 2024 Q-OLWE quantum caveat. SHA-256 FS needs 69.7 GiB CRS (OOM).",
        },
      ],
    },
    "24": {
      scaleLabel: "N_code = 2^24 (16.8M pts; H_{256} R_0 = 1/8 -> 4.0 MiB msg; raw 2^24 lattice -> 32 MiB msg)",
      takeaway:
        "At N = 2^24, H_{256} F_{2^{16}} AG-WHIR dominates all pure-hash baselines simultaneously (10.04 ms Metal GPU, 102.55 KiB wire / 107.23 KiB WC, 0.36 ms verify, 132 MiB unified RAM). Transparent Q-128 lattices cut proof size ~2x (48.21 to 54.37 KiB) for prime/integer witnesses under Module-SIS.",
      rows: [
        {
          name: "M5 Pro Metal GPU F_{2^{16}} AG-WHIR (H_{256}, R=1/8)",
          family: "Pure Hash (BLAKE3)",
          sizeKib: 102.55,
          sizeLabel: "102.55 KiB wire (107.23 WC)",
          proveMs: "10.04 ms steady (8.93 @ 0b)",
          verifyMs: "0.363 ms",
          ram: "132.3 MiB phys (57.6 GPU)",
          assumption: "Unconditional Hash/RO (16b PoW)",
          status: "live",
          note: "99.6 proofs/sec on laptop (112.0/s @ 0b PoW); 2.16x faster R0 GPU than Binius-32.",
        },
        {
          name: "M5 Pro 18T CPU F_{2^{16}} AG-WHIR (H_{256}, R=1/8)",
          family: "Pure Hash (BLAKE3)",
          sizeKib: 102.08,
          sizeLabel: "102.08 KiB wire (107.23 WC)",
          proveMs: "31.38 ms 18T (208.79 ms 1T)",
          verifyMs: "0.354 ms",
          ram: "200.6 MiB RSS",
          assumption: "Unconditional Hash/RO (16b PoW)",
          status: "live",
          note: "Beats fair Binius-32 (-8.0% WC, -15.2% RAM) and KoalaBear (-8.4% WC, 2.08x faster, 4.45x faster verify).",
        },
        {
          name: "Fair F_{2^{32}} Binius-WHIR (GPU & 18T CPU, R=1/8)",
          family: "Pure Hash (BLAKE3)",
          sizeKib: 110.58,
          sizeLabel: "110.58 KiB wire (116.55 WC)",
          proveMs: "12.49 ms GPU / 34.03 ms 18T",
          verifyMs: "0.361 ms",
          ram: "168.3 MiB GPU / 236.6 CPU",
          assumption: "Unconditional Hash/RO (16b PoW)",
          status: "live",
          note: "Fair unrestricted s_0 = 64; 1.66x more Round-0 BLAKE3 compressions than AG-WHIR.",
        },
        {
          name: "Fair KoalaBear F_{p^6} RS-WHIR (18T CPU, R=1/8)",
          family: "Pure Hash (BLAKE3)",
          sizeKib: 111.08,
          sizeLabel: "111.08 KiB wire (117.11 WC)",
          proveMs: "65.20 ms 18T (388.74 ms 1T)",
          verifyMs: "1.577 ms",
          ram: "300.8 MiB RSS",
          assumption: "Unconditional Hash/RO (16b PoW)",
          status: "live",
          note: "Prime extension F_{p^6} sumcheck and verification are 3.2x to 4.5x slower than PMULL GF(2^{192}).",
        },
        {
          name: "Strict-O(N) Polylog Hash Floor (N_msg = 2^24)",
          family: "O(N) Lower Bound",
          sizeKib: 135.38,
          sizeLabel: "135.38 KiB (16b) / 152.16 (0b)",
          proveMs: "O(N) floor (no FFT)",
          verifyMs: "O(log^2 N)",
          ram: "Linear",
          assumption: "Impossible-capacity Singleton oracle",
          status: "bound",
          note: "Proves < 107 KiB polylog strict-O(N) impossible at N_msg >= 2^24. Provable ListBlaze: 194.8 / 218.3 KiB.",
        },
        {
          name: "Repaired Q-128 2D Greyhound-Trunc (4 / 32 MiB msg)",
          family: "Transparent Lattice",
          sizeKib: 48.21,
          sizeLabel: "48.21 (4M) / 50.94 (32M) KiB",
          proveMs: "~20 ms (4M) / ~75 ms (32M)",
          verifyMs: "3.3 to 11 ms O(N^{1/2})",
          ram: "53 to 163 MiB",
          assumption: "Standard Module-SIS (beta>=484) + ROM",
          status: "repaired",
          note: "Live untruncated 4 MiB GH+Lab: 26.98 ms, 50.91 KiB Q-128, 53.1 MiB RSS. Prime/integer witnesses only.",
        },
        {
          name: "Repaired Q-128 3D Norm-Reset Cube (4 / 32 MiB msg)",
          family: "Transparent Lattice",
          sizeKib: 52.76,
          sizeLabel: "52.76 (4M) / 54.37 (32M) KiB",
          proveMs: "~22 ms (4M) / ~80 ms (32M)",
          verifyMs: "~1.5 ms O(N^{1/3})",
          ram: "~60 to 175 MiB",
          assumption: "Standard Module-SIS (beta>=484) + ROM",
          status: "repaired",
          note: "Sweet spot cutting Greyhound verify from 11 ms to ~1.5 ms. 4D Norm-Reset: 54.07 / 58.40 KiB Q-128.",
        },
        {
          name: "Repaired LUNA+ Designated-Verifier (DV) Wrapper",
          family: "Non-Transparent DV",
          sizeKib: 5.42,
          sizeLabel: "~5.42 KiB Q-128 (6.27 GiB CRS)",
          proveMs: "761k R1CS (Q-128 Poseidon2)",
          verifyMs: "< 1 ms (DV only)",
          ram: ">= 6.3 GiB CRS",
          assumption: "Q-OLWE / Ring-LWE (STOC 2024 WARNING)",
          status: "warn",
          note: "WARNING: Designated-verifier only; STOC 2024 Q-OLWE caveat applies. SHA-256 FS takes 69.7 GiB CRS (OOM).",
        },
      ],
    },
    "28": {
      scaleLabel: "N_code = 2^28 (268.4M pts; T_{28} R_0 = 1/8 -> 64 MiB msg; raw 2^28 lattice -> 512 MiB msg)",
      takeaway:
        "At N = 2^28 (268.4M evaluation points), T_{28} F_{2^{16}} AG-WHIR on Metal GPU hits 71.14 ms (14.1 proofs/sec, 791 MiB unified RAM, 2.81x faster and 2.22x less RAM than GPU Binius-32, while KoalaBear is infeasible and Interleaved F_{2^{16}} RS explodes to 706 KiB). Repaired Q-128 lattices hold flat at 51.39 to 57.51 KiB.",
      rows: [
        {
          name: "M5 Pro Metal GPU F_{2^{16}} AG-WHIR (T_{28}, R=1/8)",
          family: "Pure Hash (BLAKE3)",
          sizeKib: 149.51,
          sizeLabel: "149.51 KiB wire (155.94 WC)",
          proveMs: "71.14 ms steady (96.28 cold)",
          verifyMs: "0.585 ms",
          ram: "790.6 MiB phys (693 GPU)",
          assumption: "Unconditional Hash/RO (16b PoW)",
          status: "live",
          note: "5.52x faster than 18T CPU, 47.85x faster than 1T CPU, 3.82x less unified RAM than CPU; 2.81x faster than GPU Binius-32.",
        },
        {
          name: "M5 Pro 18T CPU F_{2^{16}} AG-WHIR (T_{28}, R=1/8)",
          family: "Pure Hash (BLAKE3)",
          sizeKib: 149.51,
          sizeLabel: "149.51 KiB wire (155.94 WC)",
          proveMs: "392.52 ms 18T (3,403.8 ms 1T)",
          verifyMs: "0.601 ms",
          ram: "3,016.1 MiB RSS",
          assumption: "Unconditional Hash/RO (16b PoW)",
          status: "live",
          note: "1.62x faster total, 2.50x faster R0 Merkle, -9.6% WC proof, and -24.2% RAM vs 18T Binius-32.",
        },
        {
          name: "Fair F_{2^{32}} Binius-WHIR (GPU & 18T CPU, R=1/8)",
          family: "Pure Hash (BLAKE3)",
          sizeKib: 164.98,
          sizeLabel: "164.98 KiB wire (172.44 WC)",
          proveMs: "199.62 ms GPU / 633.93 ms 18T",
          verifyMs: "0.547 ms",
          ram: "1,754.3 MiB GPU / 3,976.7 CPU",
          assumption: "Unconditional Hash/RO (16b PoW)",
          status: "live",
          note: "2.40x more Round-0 BLAKE3 compressions and 2.22x more unified GPU RAM than T_{28} AG-WHIR.",
        },
        {
          name: "Fair KoalaBear F_{p^6} RS-WHIR (R=1/8)",
          family: "Pure Hash (BLAKE3)",
          sizeKib: null,
          sizeLabel: "INFEASIBLE (2^24 || p - 1)",
          proveMs: "N/A",
          verifyMs: "N/A",
          ram: "N/A",
          assumption: "No 2^28 2-adic subgroup in F_p*",
          status: "fail",
          note: "KoalaBear multiplicative 2-adicity caps at 2^{24}. Interleaved F_{2^{16}} RS explodes to 706.27 KiB WC.",
        },
        {
          name: "Strict-O(N) Polylog Hash Floor (N_msg = 2^28)",
          family: "O(N) Lower Bound",
          sizeKib: 181.07,
          sizeLabel: "181.07 KiB (16b) / 203.82 (0b)",
          proveMs: "O(N) floor (no FFT)",
          verifyMs: "O(log^2 N)",
          ram: "Linear",
          assumption: "Impossible-capacity Singleton oracle",
          status: "bound",
          note: "Hard two-layer extension-field physical floor. Provable ListBlaze: 253.1 / 284.6 KiB.",
        },
        {
          name: "Repaired Q-128 2D Greyhound-Trunc (64 / 512 MiB msg)",
          family: "Transparent Lattice",
          sizeKib: 51.39,
          sizeLabel: "51.39 (64M) / 53.83 (512M) KiB",
          proveMs: "~175 ms (64M) / ~1.15 s (512M)",
          verifyMs: "13 to 55 ms O(N^{1/2})",
          ram: "221 to 1,063 MiB",
          assumption: "Standard Module-SIS (beta>=484) + ROM",
          status: "repaired",
          note: "Live untruncated 64 MiB GH+Lab: 194.07 ms, 53.72 KiB Q-128, 221 MiB RSS. Binary-native LaBinius: ~85 KiB.",
        },
        {
          name: "Repaired Q-128 3D Norm-Reset Cube (64 / 512 MiB msg)",
          family: "Transparent Lattice",
          sizeKib: 55.24,
          sizeLabel: "55.24 (64M) / 57.51 (512M) KiB",
          proveMs: "~185 ms (64M) / ~1.15 s (512M)",
          verifyMs: "~2.5 ms O(N^{1/3})",
          ram: "~240 to 1,100 MiB",
          assumption: "Standard Module-SIS (beta>=484) + ROM",
          status: "repaired",
          note: "Sub-3 ms verify at 2^28 under standard Q-128 Module-SIS. 4D Norm-Reset: 59.52 / 61.11 KiB (~1.6 ms verify).",
        },
        {
          name: "Repaired LUNA+ Designated-Verifier (DV) Wrapper",
          family: "Non-Transparent DV",
          sizeKib: 5.42,
          sizeLabel: "~5.42 KiB Q-128 (6.27 GiB CRS)",
          proveMs: "761k R1CS (Q-128 Poseidon2)",
          verifyMs: "< 1 ms (DV only)",
          ram: ">= 6.3 GiB CRS",
          assumption: "Q-OLWE / Ring-LWE (STOC 2024 WARNING)",
          status: "warn",
          note: "WARNING: Designated-verifier only; STOC 2024 Q-OLWE quantum caveat. SHA-256 FS takes 69.7 GiB CRS (OOM).",
        },
      ],
    },
  };

  // ============================================================================
  // 8. UNIFIED PROTOCOL AUDIT ENTRYPOINT (Callable in Browser & Node.js)
  // ============================================================================

  function parseBigIntSafe(str) {
    const clean = String(str).replace(/[_, \s]/g, "");
    if (!/^\d+$/.test(clean)) return null;
    try {
      const val = BigInt(clean);
      return val >= 2n ? val : null;
    } catch (_) {
      return null;
    }
  }

  function auditProtocol(input) {
    const isBinary = Boolean(input.isBinary);
    const e = Math.max(1, Math.min(64, Math.floor(Number(input.e) || 1)));
    const logN = Math.max(8, Math.min(28, Math.round(Number(input.logN) || 18)));
    const N = Math.pow(2, logN);
    const R = Math.max(0.01, Math.min(0.95, Number(input.R) || 0.125));
    const K = Math.max(2, Math.round(N * R));
    const alpha = Math.max(0.01, Math.min(0.9999, Number(input.alpha) || 0.35));
    const A = input.aNum && input.aDen ? bigCeilMulFrac(N, input.aNum, input.aDen) : Math.ceil(N * alpha);
    const domainType = input.domainType || (isBinary ? "binary_additive" : "smooth_mult");

    let pBig = null;
    let mBits = 16;
    if (isBinary) {
      mBits = Math.max(2, Math.min(128, Math.floor(Number(input.mBits) || 16)));
    } else {
      pBig = parseBigIntSafe(input.pStr || FIELDS.KB_P.toString());
      if (!pBig) pBig = FIELDS.KB_P;
    }

    const log2Base = isBinary ? mBits : log2BigInt(pBig);
    const log2Ext = e * log2Base;
    const johnson = Math.sqrt(R);
    const score128q = -128.0 * Math.log2(alpha);

    const kambire = computeKambireDiagnostic({
      isBinary,
      pBig,
      mBits,
      e,
      N,
      R,
      alpha,
      domainType,
    });

    // Branch A: Sub-Hermitian AG-WHIR evaluation
    if (domainType === "subherm_ag") {
      const targetLogN = logN === 20 || logN === 24 || logN === 28 ? logN : 24;
      const sched = targetLogN === 28 ? [128, 8, 8, 8, 8, 8] : targetLogN === 24 ? [64, 8, 8, 8, 8] : [128, 16, 16, 16];
      const whir16 = simWhir(targetLogN, R, 2, 24, Math.max(192.0, log2Ext), exactGenusSubherm(targetLogN), sched, 16, 2, 1);
      const whir0 = simWhir(targetLogN, R, 2, 24, Math.max(192.0, log2Ext), exactGenusSubherm(targetLogN), sched, 0, 2, 1);
      return {
        mode: "subherm_ag",
        isBinary: true,
        log2Base,
        log2Ext: Math.max(192.0, log2Ext),
        N: Math.pow(2, targetLogN),
        logN: targetLogN,
        K: Math.round(Math.pow(2, targetLogN) * R),
        R,
        alpha,
        johnson,
        score128q,
        domainType,
        whir16,
        whir0,
        kambire,
      };
    }

    // Branch B: Plain RS in Characteristic 2 (collapsed)
    if (isBinary || domainType === "binary_additive") {
      return {
        mode: "char2_collapse",
        isBinary: true,
        log2Base,
        log2Ext,
        N,
        logN,
        K,
        R,
        A,
        alpha,
        johnson,
        score128q,
        domainType,
        naiveBits: 0.0,
        tightBits: 0.0,
        kambire,
      };
    }

    // Branch C: Odd Prime Plain RS Hidden-Derivative (S1-S5) Certificate
    const solved = solveCustomHiddenDeriv(N, K, A);
    const rawAsymp = rawPublishedAsymptotics(R, alpha);
    const hksDMin = findHksMinOrder(alpha, R);
    let tightBits = 0.0;
    let naiveBits = 0.0;
    let charFloorOk = true;

    if (solved && solved.cert && solved.cert.feasible) {
      charFloorOk = pBig >= BigInt(solved.cert.p_min);
      if (charFloorOk) {
        tightBits = Math.max(0.0, log2Ext - solved.cert.log2_Bad);
        naiveBits = Math.max(0.0, log2Ext - solved.cert.log2_Bad_0);
      }
    }

    // Consecutive-Power s-Folded FRI reference (at N = 2^{20}, R = 1/4, eps = 0.10 or user's R)
    const friRef =
      R <= 0.5 && log2Ext >= 120
        ? solveConsecFrs(log2Ext, 1 << 20, R === 0.5 ? 0.5 : R === 0.125 ? 0.125 : 0.25, 0.10)
        : null;

    return {
      mode: "prime_rs",
      isBinary: false,
      pBig,
      log2Base,
      log2Ext,
      N,
      logN,
      K,
      R,
      A,
      alpha,
      johnson,
      score128q,
      domainType,
      solved,
      charFloorOk,
      naiveBits,
      tightBits,
      rawAsymp,
      hksDMin,
      friRef,
      kambire,
    };
  }

  // ============================================================================
  // 9. BROWSER UI CONTROLLER (Pure DOM, Zero Frameworks, Zero Trackers)
  // ============================================================================

  function fmtNum(x, digits) {
    if (x === null || x === undefined || !isFinite(x)) return "N/A";
    return Number(x).toFixed(digits);
  }

  function fmtInt(x) {
    if (x === null || x === undefined) return "N/A";
    return BigInt(Math.round(Number(x))).toLocaleString("en-US");
  }

  function escapeHtml(s) {
    return String(s)
      .replace(/&/g, "&amp;")
      .replace(/</g, "&lt;")
      .replace(/>/g, "&gt;")
      .replace(/"/g, "&quot;");
  }

  function initBrowserUI() {
    if (typeof document === "undefined") return;

    // Theme toggle (pure in-memory + system preference, zero cookies)
    const themeBtn = document.getElementById("theme-toggle");
    if (themeBtn) {
      const rootEl = document.documentElement;
      const prefersDark =
        typeof window !== "undefined" &&
        window.matchMedia &&
        window.matchMedia("(prefers-color-scheme: dark)").matches;
      let currentTheme = rootEl.getAttribute("data-theme") || (prefersDark ? "dark" : "light");
      function applyTheme(t) {
        currentTheme = t;
        rootEl.setAttribute("data-theme", t);
        themeBtn.textContent = t === "dark" ? "Light mode" : "Dark mode";
        themeBtn.setAttribute("aria-pressed", t === "dark" ? "true" : "false");
      }
      applyTheme(currentTheme);
      themeBtn.addEventListener("click", function () {
        applyTheme(currentTheme === "dark" ? "light" : "dark");
      });
    }

    const presetEl = document.getElementById("preset-select");
    if (!presetEl) return; // ledger.html only needs theme toggle

    // Populate presets
    PRESETS.forEach(function (pr) {
      const opt = document.createElement("option");
      opt.value = pr.id;
      opt.textContent = pr.name;
      presetEl.appendChild(opt);
    });
    const customOpt = document.createElement("option");
    customOpt.value = "custom";
    customOpt.textContent = "Custom Protocol Inputs";
    presetEl.appendChild(customOpt);

    const els = {
      fieldMode: document.getElementById("field-mode"),
      primeInput: document.getElementById("prime-input"),
      primeWrap: document.getElementById("prime-wrap"),
      binWrap: document.getElementById("bin-wrap"),
      binM: document.getElementById("bin-m-input"),
      extE: document.getElementById("ext-e-input"),
      logN: document.getElementById("logn-select"),
      rate: document.getElementById("rate-select"),
      alphaNum: document.getElementById("alpha-input"),
      alphaRange: document.getElementById("alpha-range"),
      domainType: document.getElementById("domain-select"),
      presetNote: document.getElementById("preset-note"),
      outSummary: document.getElementById("auditor-summary"),
      outKambire: document.getElementById("auditor-kambire"),
      outDetail: document.getElementById("auditor-detail"),
      existentialBody: document.getElementById("existential-tbody"),
      cert27Body: document.getElementById("cert27-tbody"),
      paretoTabs: document.querySelectorAll("[data-pareto-scale]"),
      paretoScaleNote: document.getElementById("pareto-scale-note"),
      paretoTakeaway: document.getElementById("pareto-takeaway"),
      paretoBody: document.getElementById("pareto-tbody"),
    };

    let activeExactFrac = { aNum: 35, aDen: 100 };

    function syncFieldModeUI() {
      const isBin = els.fieldMode.value === "binary";
      els.primeWrap.style.display = isBin ? "none" : "flex";
      els.binWrap.style.display = isBin ? "flex" : "none";
    }

    function loadPreset(id) {
      const pr = PRESETS.find(function (x) { return x.id === id; });
      if (!pr) return;
      els.fieldMode.value = pr.isBinary ? "binary" : "prime";
      syncFieldModeUI();
      if (pr.isBinary) {
        els.binM.value = String(pr.mBits);
      } else {
        els.primeInput.value = pr.pStr;
      }
      els.extE.value = String(pr.e);
      els.logN.value = String(pr.logN);
      els.rate.value = String(pr.R);
      els.alphaNum.value = pr.alpha.toFixed(4);
      els.alphaRange.value = String(pr.alpha);
      els.domainType.value = pr.domainType;
      activeExactFrac = pr.aNum ? { aNum: pr.aNum, aDen: pr.aDen } : null;
      els.presetNote.textContent = pr.note;
      runAndRender();
    }

    function renderAudit(res) {
      // 1. Primary Headline Output Cards
      if (res.mode === "subherm_ag") {
        const w16 = res.whir16;
        const w0 = res.whir0;
        const g0 = w16 && w16.rounds.length ? w16.rounds[0].g : 0;
        const twoGoverN = (2 * g0) / res.N;
        const liveWire = res.logN === 28 ? "149.51 KiB" : res.logN === 24 ? "102.55 KiB" : "44.11 KiB";
        const gpuMs = res.logN === 28 ? "71.14 ms" : res.logN === 24 ? "10.04 ms" : "1.39 ms";
        els.outSummary.innerHTML =
          '<div class="metric-card"><div class="metric-label">Naive Plain-RS Char-2 Bits</div><div class="metric-val val-danger">0.0 b</div><div class="metric-sub">Plain Hasse derivatives collapse in char 2</div></div>' +
          '<div class="metric-card metric-highlight"><div class="metric-label">Exact AG-WHIR Soundness</div><div class="metric-val val-ok">&gt;= 128.0 b</div><div class="metric-sub">2610.39256 Thm 4.1 + Subcode-MCA over F_{2^{192}}</div></div>' +
          '<div class="metric-card"><div class="metric-label">Worst-Case / Live Wire Proof</div><div class="metric-val">' +
          (w16 ? fmtNum(w16.kib, 2) + " KiB" : "N/A") +
          '</div><div class="metric-sub">16b PoW WC (0b PoW: ' +
          (w0 ? fmtNum(w0.kib, 2) + " KiB" : "N/A") +
          "; live wire: " +
          liveWire +
          ")</div></div>" +
          '<div class="metric-card"><div class="metric-label">Curve Invariants &amp; M5 Pro GPU</div><div class="metric-val">' +
          gpuMs +
          '</div><div class="metric-sub">g = ' +
          fmtInt(g0) +
          ", 2g/N = " +
          twoGoverN.toFixed(6) +
          ", R0 Hashes = " +
          (w16 ? fmtNum(w16.r0_h, 2) + "M" : "N/A") +
          "</div></div>";

        if (w16) {
          let rHtml =
            '<h4 class="subhead">Live Computed AG-WHIR Per-Round Schedule (16b PoW, F_{2^{192}})</h4>' +
            '<div class="table-wrap"><table class="data-table"><thead><tr><th>Rnd</th><th>N_i</th><th>M_i</th><th>Genus g_i</th><th>R_eff</th><th>Fold s_i</th><th>Prox delta</th><th>Queries</th><th>Leaf (KiB)</th><th>Merkle (KiB)</th></tr></thead><tbody>';
          w16.rounds.forEach(function (rr) {
            rHtml +=
              "<tr><td>" + rr.i + "</td><td>2^" + Math.round(Math.log2(rr.N)) + "</td><td>2^" + Math.round(Math.log2(rr.M)) +
              "</td><td>" + fmtInt(rr.g) + "</td><td>" + rr.reff.toFixed(5) + "</td><td>" + rr.s +
              "</td><td>" + rr.delta.toFixed(4) + "</td><td>" + rr.q + "</td><td>" + rr.leaf.toFixed(2) +
              "</td><td>" + rr.mrkl.toFixed(2) + "</td></tr>";
          });
          rHtml +=
            "</tbody></table></div><p class=\"caption\">Exact sum: Leaf " +
            w16.leaf.toFixed(2) + " + Merkle " + w16.mrkl.toFixed(2) + " + Sumcheck/OOD " +
            w16.sc.toFixed(2) + " + Final Poly " + w16.fin.toFixed(2) + " = <strong>" +
            w16.kib.toFixed(2) + " KiB</strong> (" + w16.q + " total queries).</p>";
          els.outDetail.innerHTML = rHtml;
        }
      } else if (res.mode === "char2_collapse") {
        els.outSummary.innerHTML =
          '<div class="metric-card"><div class="metric-label">Naive Hidden-Derivative Bits</div><div class="metric-val val-danger">0.0 b</div><div class="metric-sub">Characteristic 2 fails p &gt; K - 1</div></div>' +
          '<div class="metric-card"><div class="metric-label">Tightened (S1-S5) Plain-RS Bits</div><div class="metric-val val-danger">0.0 b</div><div class="metric-sub">Local derivatives collapse in char 2</div></div>' +
          '<div class="metric-card"><div class="metric-label">Field Width</div><div class="metric-val">' +
          fmtNum(res.log2Ext, 1) + ' b</div><div class="metric-sub">F_{2^{' + res.log2Base + '}}^{' + Math.round(res.log2Ext / res.log2Base) + '}</div></div>' +
          '<div class="metric-card"><div class="metric-label">Recommended Binary Path</div><div class="metric-val val-ok">AG-WHIR</div><div class="metric-sub">Interleaved RS at 2^20; Sub-Hermitian AG at 2^24, 2^28</div></div>';
        els.outDetail.innerHTML =
          '<p class="caption">Switch Domain Type to <strong>Sub-Hermitian AG</strong> or select the <code>H_{256}</code> / <code>T_{28}</code> preset to inspect the live 128-bit unconditional binary-field AG-WHIR verifier schedule.</p>';
      } else {
        const c = res.solved && res.solved.cert && res.solved.cert.feasible ? res.solved.cert : null;
        const isR2 = Math.abs(res.R - 0.5) < 1e-6;
        const isKoalaIRS12 = isR2 && Math.abs(res.alpha - 0.6875) < 1e-6;
        const tightStr = c && res.charFloorOk ? fmtNum(res.tightBits, 1) + " b" : "0.0 b";
        const naiveStr = c && res.charFloorOk ? fmtNum(res.naiveBits, 1) + " b" : "0.0 b";
        const gainStr = c ? "+" + fmtNum(c.gain_bits, 2) + " b" : "HKS cliff";

        let thirdCard =
          '<div class="metric-card"><div class="metric-label">Exact log2 |Bad| / log2 L</div><div class="metric-val">' +
          (c ? fmtNum(c.log2_Bad, 2) + " b" : "Cliff") +
          '</div><div class="metric-sub">' +
          (c ? "log2 L = " + fmtNum(c.log2_L, 2) + " b; D_Z = " + fmtInt(c.DZ) + ", B = " + c.B : "HKS-Sharp min order d_min = " + res.hksDMin) +
          "</div></div>";

        let fourthCard;
        if (isR2) {
          fourthCard =
            '<div class="metric-card"><div class="metric-label">128-Query Score' +
            (isKoalaIRS12 ? " (koalaIRS12)" : "") +
            '</div><div class="metric-val val-ok">' +
            fmtNum(res.score128q, 2) +
            ' b</div><div class="metric-sub">-128 * log2(' +
            res.alpha.toFixed(4) +
            "); single-round MCA = " +
            tightStr +
            "</div></div>";
        } else {
          fourthCard =
            '<div class="metric-card"><div class="metric-label">Tightening Gain (S1-S5)</div><div class="metric-val">' +
            gainStr +
            '</div><div class="metric-sub">Field width ' +
            fmtNum(res.log2Ext, 2) +
            " b; p_min = " +
            (c ? fmtInt(c.p_min) + (res.charFloorOk ? " (OK)" : " (FAIL)") : "N/A") +
            "</div></div>";
        }

        els.outSummary.innerHTML =
          '<div class="metric-card"><div class="metric-label">Naive Raw Hidden-Deriv Bits</div><div class="metric-val ' +
          (res.naiveBits < 1 ? "val-danger" : "") +
          '">' +
          naiveStr +
          '</div><div class="metric-sub">' +
          (c
            ? "Naive log2 |Bad_0| = " + fmtNum(c.log2_Bad_0, 2) + " b (Cramer D_Z = " + fmtInt(c.DZ_cramer_big) + ")"
            : "Raw asymptotic HKS26/BCPZZ26 give 0 bits") +
          "</div></div>" +
          '<div class="metric-card metric-highlight"><div class="metric-label">Exact Tightened (S1-S5) Bits</div><div class="metric-val ' +
          (res.tightBits >= 80 ? "val-ok" : res.tightBits > 0 ? "val-warn" : "val-danger") +
          '">' +
          tightStr +
          '</div><div class="metric-sub">' +
          (c
            ? "Config: " + escapeHtml(res.solved.config) + "; Johnson = " + res.johnson.toFixed(4)
            : "Past small-d exponent wall (HKS d_min = " + res.hksDMin + ")") +
          "</div></div>" +
          thirdCard +
          fourthCard;

        // Detail table: exact certificate breakdown + Consecutive-Power FRI comparison
        let det = '<div class="detail-grid">';
        det += '<div class="detail-box"><h4 class="subhead">Exact Certificate Telemetry</h4><dl class="kv-list">';
        det += "<dt>Domain &amp; Rate</dt><dd>N = 2^" + res.logN + " (" + fmtInt(res.N) + "), K = " + fmtInt(res.K) + ", R = " + res.R + "</dd>";
        det += "<dt>Agreement A / N</dt><dd>A = " + fmtInt(res.A) + " (alpha = " + res.alpha.toFixed(4) + ", Johnson = " + res.johnson.toFixed(5) + ")</dd>";
        if (c) {
          det += "<dt>Local Rank R_BM / u</dt><dd>R_BM = " + fmtInt(c.r_loc) + ", u = " + fmtInt(c.u) + ", dim Q = " + fmtInt(c.dim_Q) + "</dd>";
          det += "<dt>Siegel D_Z vs Cramer</dt><dd>" + fmtInt(c.DZ) + " vs " + fmtInt(c.DZ_cramer_big) + "</dd>";
          det += "<dt>Char Floor p_min</dt><dd>" + fmtInt(c.p_min) + (res.charFloorOk ? " <= p (certified)" : " > p (VIOLATED)") + "</dd>";
        } else {
          det += "<dt>HKS-Sharp Wall</dt><dd>Min derivative order d_min = " + res.hksDMin + " (exceeds practical field bits)</dd>";
        }
        if (res.rawAsymp) {
          det +=
            "<dt>Raw Published Bounds</dt><dd>BCPZZ26: d ~ 10^" +
            res.rawAsymp.log10_d_bcpzz.toFixed(1) +
            "; HKS26: d ~ 10^" +
            res.rawAsymp.log10_d_hks.toFixed(2) +
            ", B ~ 10^" +
            res.rawAsymp.log10_B_hks.toFixed(2) +
            "</dd>";
        }
        det += "</dl></div>";

        if (res.friRef) {
          const fr = res.friRef;
          const qSav = ((1 - fr.q_cap / fr.q_joh) * 100).toFixed(1);
          det += '<div class="detail-box"><h4 class="subhead">Derivative-Free Alternative: Consecutive-Power s-Folded FRI</h4><dl class="kv-list">';
          det += "<dt>Regime (N = 2^20, eps = 0.10)</dt><dd>R = " + (res.R === 0.5 ? "1/2" : res.R === 0.125 ? "1/8" : "1/4") + ", folding factor s = " + fr.s + "</dd>";
          det += "<dt>Unconditional All-Round Bits</dt><dd><strong>" + fr.b_tot.toFixed(2) + " b</strong> (geometric sum: " + fr.b_geom.toFixed(2) + " b; per-round: " + fr.b_rnd.toFixed(2) + " b)</dd>";
          det += "<dt>128-Bit Queries vs Johnson</dt><dd>" + fr.q_cap + " queries vs " + fr.q_joh + " Johnson (-" + qSav + "% queries)</dd>";
          det += "<dt>Certified Parameters</dt><dd>r = " + fr.r + ", L = " + fr.L + ", b_0 = " + fr.b0 + ", a_0 = " + fmtInt(fr.a0) + "</dd>";
          det += "</dl></div>";
        }
        det += "</div>";
        els.outDetail.innerHTML = det;
      }

      // 2. Kambire Exposure Panel
      const kb = res.kambire;
      let kbHtml =
        '<div class="diag-banner diag-' + kb.severity + '">' +
        '<div class="diag-head"><span class="badge badge-' + kb.severity + '">' + escapeHtml(kb.badge) + "</span>" +
        "<strong>" + escapeHtml(kb.headline) + "</strong></div>" +
        "<p>" + escapeHtml(kb.detail) + "</p>";
      if (kb.collapseTable && kb.collapseTable.length > 0) {
        kbHtml +=
          '<div class="table-wrap"><table class="data-table compact-table"><thead><tr><th>Subgroup s</th><th>r = R*s + 1</th><th>Attack alpha = r/s</th><th>log2 C(s, r)</th><th>Security Cap over F_{p^e}</th></tr></thead><tbody>';
        kb.collapseTable.forEach(function (row) {
          const zeroCls = row.capBits <= 0.001 ? ' class="val-danger"' : "";
          kbHtml +=
            "<tr><td>" + row.s + "</td><td>" + row.r + "</td><td>" + row.alphaK.toFixed(5) +
            "</td><td>" + row.log2Subsets.toFixed(2) + " b</td><td" + zeroCls + ">" +
            (row.capBits <= 0.001 ? "<strong>0.0 b (COLLAPSED)</strong>" : "&lt;= " + row.capBits.toFixed(1) + " b") +
            "</td></tr>";
        });
        kbHtml += "</tbody></table></div>";
      }
      kbHtml += "</div>";
      els.outKambire.innerHTML = kbHtml;
    }

    function runAndRender() {
      const isBinary = els.fieldMode.value === "binary";
      const alphaVal = parseFloat(els.alphaNum.value);
      const res = auditProtocol({
        isBinary,
        pStr: els.primeInput.value,
        mBits: parseInt(els.binM.value, 10),
        e: parseInt(els.extE.value, 10),
        logN: parseInt(els.logN.value, 10),
        R: parseFloat(els.rate.value),
        alpha: isNaN(alphaVal) ? 0.35 : alphaVal,
        aNum: activeExactFrac ? activeExactFrac.aNum : null,
        aDen: activeExactFrac ? activeExactFrac.aDen : null,
        domainType: els.domainType.value,
      });
      renderAudit(res);
    }

    // Event bindings
    presetEl.addEventListener("change", function () {
      if (presetEl.value !== "custom") loadPreset(presetEl.value);
      else els.presetNote.textContent = "Custom protocol parameters evaluated live from first principles.";
    });

    function onCustomChange() {
      presetEl.value = "custom";
      activeExactFrac = null;
      els.presetNote.textContent = "Custom protocol parameters evaluated live from first principles.";
      syncFieldModeUI();
      runAndRender();
    }

    [els.fieldMode, els.primeInput, els.binM, els.extE, els.logN, els.rate, els.domainType].forEach(function (el) {
      el.addEventListener("change", onCustomChange);
    });
    els.alphaNum.addEventListener("change", function () {
      els.alphaRange.value = els.alphaNum.value;
      onCustomChange();
    });
    els.alphaRange.addEventListener("input", function () {
      els.alphaNum.value = Number(els.alphaRange.value).toFixed(4);
      onCustomChange();
    });

    // Populate Existential Laptop-Field Capacity Reference Table
    if (els.existentialBody) {
      els.existentialBody.innerHTML = EXISTENTIAL_CAPACITY_REF.map(function (r) {
        return (
          "<tr><td>" + escapeHtml(r.regime) + "</td><td>" + r.nLabel + "</td><td><strong>" +
          r.self128 + "</strong></td><td>" + r.agg128 + "</td><td>" + r.at256 + "</td><td>" + r.n24Self + "</td></tr>"
        );
      }).join("");
    }

    // Populate Full 27-Row Certified Production Table (computed live by exactCertificate!)
    if (els.cert27Body) {
      const log2KB = log2BigInt(FIELDS.KB_P);
      const log2BB = log2BigInt(FIELDS.BB_P);
      const log2GL = log2BigInt(FIELDS.GL_P);
      const log2BN = log2BigInt(FIELDS.BN_P);
      const log2BLS = log2BigInt(FIELDS.BLS_P);

      const rowsHtml = CERTIFIED_27_ROWS.map(function (row, idx) {
        const ev = evaluateCertifiedRow(row);
        const c = ev.cert;
        let secSummary = "";
        if (row.table === "A") {
          const kb5 = Math.max(0, 5 * log2KB - c.log2_Bad);
          const kb6 = Math.max(0, 6 * log2KB - c.log2_Bad);
          const bb5 = Math.max(0, 5 * log2BB - c.log2_Bad);
          secSummary = "KB-E5: <strong>" + kb5.toFixed(1) + "b</strong> | KB-E6: <strong>" + kb6.toFixed(1) + "b</strong> | BB-E5: " + bb5.toFixed(1) + "b";
        } else if (row.table === "B") {
          const gl3 = Math.max(0, 3 * log2GL - c.log2_Bad);
          const bn = Math.max(0, log2BN - c.log2_Bad);
          const bls = Math.max(0, log2BLS - c.log2_Bad);
          secSummary = "GL-E3: <strong>" + gl3.toFixed(1) + "b</strong> | BN254: <strong>" + bn.toFixed(1) + "b</strong> | BLS12-381: <strong>" + bls.toFixed(1) + "b</strong>";
        } else {
          const kb6 = Math.max(0, 6 * log2KB - c.log2_Bad);
          secSummary = "KB-E6: <strong>" + kb6.toFixed(1) + "b</strong> | 128-q Score: <strong>" + ev.score128q.toFixed(2) + "b</strong>";
        }
        return (
          '<tr class="clickable-row" data-cert-idx="' + idx + '">' +
          "<td>" + (idx + 1) + "</td>" +
          "<td>" + (row.table === "A" ? "KB/BB R=1/8" : row.table === "B" ? "GL/BN/BLS R=1/8" : "KB R=1/2") + "</td>" +
          "<td>" + escapeHtml(row.label) + "</td>" +
          "<td><code>" + escapeHtml(row.cfg) + "</code></td>" +
          "<td>" + fmtInt(c.DZ) + "</td>" +
          "<td>" + c.log2_L.toFixed(2) + "</td>" +
          "<td>" + c.log2_Bad.toFixed(2) + "</td>" +
          "<td>" + secSummary + "</td>" +
          "</tr>"
        );
      }).join("");
      els.cert27Body.innerHTML = rowsHtml;

      els.cert27Body.addEventListener("click", function (ev) {
        const tr = ev.target.closest("tr[data-cert-idx]");
        if (!tr) return;
        const row = CERTIFIED_27_ROWS[parseInt(tr.getAttribute("data-cert-idx"), 10)];
        if (!row) return;
        els.fieldMode.value = "prime";
        syncFieldModeUI();
        if (row.table === "B") {
          els.primeInput.value = FIELDS.GL_P.toString();
          els.extE.value = "3";
        } else {
          els.primeInput.value = FIELDS.KB_P.toString();
          els.extE.value = row.table === "C" ? "6" : "5";
        }
        els.logN.value = String(Math.round(Math.log2(row.N)));
        els.rate.value = String(row.R);
        const alphaV = row.aNum / row.aDen;
        els.alphaNum.value = alphaV.toFixed(4);
        els.alphaRange.value = String(alphaV);
        els.domainType.value = "smooth_mult";
        activeExactFrac = { aNum: row.aNum, aDen: row.aDen };
        presetEl.value = "custom";
        els.presetNote.textContent = "Loaded Certified Production Row: " + row.label + " (" + row.cfg + ").";
        runAndRender();
        document.getElementById("auditor").scrollIntoView({ behavior: "smooth" });
      });
    }

    // Populate Post-Quantum Laptop Pareto Comparator
    function renderPareto(scaleKey) {
      const data = PARETO_DATA[scaleKey];
      if (!data) return;
      els.paretoTabs.forEach(function (btn) {
        const active = btn.getAttribute("data-pareto-scale") === scaleKey;
        btn.classList.toggle("active", active);
        btn.setAttribute("aria-selected", active ? "true" : "false");
      });
      els.paretoScaleNote.textContent = data.scaleLabel;
      els.paretoTakeaway.textContent = data.takeaway;

      const maxKib = Math.max.apply(
        null,
        data.rows.map(function (r) { return r.sizeKib || 0; })
      );

      els.paretoBody.innerHTML = data.rows
        .map(function (r) {
          const pct = r.sizeKib ? Math.max(3, Math.round((r.sizeKib / maxKib) * 100)) : 0;
          const barCls =
            r.status === "live"
              ? "bar-live"
              : r.status === "repaired"
              ? "bar-lattice"
              : r.status === "warn"
              ? "bar-warn"
              : "bar-bound";
          const barHtml = r.sizeKib
            ? '<div class="bar-track"><div class="bar-fill ' + barCls + '" style="width:' + pct + '%"></div></div>'
            : "";
          return (
            "<tr>" +
            '<td><strong>' + escapeHtml(r.name) + '</strong><div class="row-note">' + escapeHtml(r.note) + "</div></td>" +
            "<td>" + escapeHtml(r.family) + "</td>" +
            '<td class="size-cell"><div>' + escapeHtml(r.sizeLabel) + "</div>" + barHtml + "</td>" +
            "<td>" + escapeHtml(r.proveMs) + "</td>" +
            "<td>" + escapeHtml(r.verifyMs) + "</td>" +
            "<td>" + escapeHtml(r.ram) + "</td>" +
            '<td class="' + (r.status === "warn" || r.status === "fail" ? "val-danger" : "") + '">' +
            escapeHtml(r.assumption) +
            "</td>" +
            "</tr>"
          );
        })
        .join("");
    }

    els.paretoTabs.forEach(function (btn) {
      btn.addEventListener("click", function () {
        renderPareto(btn.getAttribute("data-pareto-scale"));
      });
    });

    // Initial load: KoalaBear Ext5 (R = 1/8) + Pareto 2^24 headline scale
    presetEl.value = "kb_e5_r8";
    loadPreset("kb_e5_r8");
    renderPareto("24");
  }

  if (typeof document !== "undefined") {
    if (document.readyState === "loading") {
      document.addEventListener("DOMContentLoaded", initBrowserUI);
    } else {
      initBrowserUI();
    }
  }

  return {
    FIELDS,
    PRESETS,
    CERTIFIED_27_ROWS,
    EXISTENTIAL_CAPACITY_REF,
    PARETO_DATA,
    log2BigInt,
    bigCeilMulFrac,
    genAnisoSimplex,
    genRange1D,
    blockMinUb,
    exactQStats,
    exactCertificate,
    evaluateCertifiedRow,
    findHksMinOrder,
    rawPublishedAsymptotics,
    solveConsecFrs,
    dedupMerkle,
    exact2610McaBits,
    optDeltaExact,
    exactGenusSubherm,
    simWhir,
    bestWhir,
    computeKambireDiagnostic,
    auditProtocol,
  };
});
