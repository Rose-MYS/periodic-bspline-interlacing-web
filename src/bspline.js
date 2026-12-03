/* S 模块：周期 B 样条引擎（arXiv:2611.30717 第 3 节）
 * 周期 1，m 个基函数 / 控制点，节点 U[0]=0 < U[1] < … < U[m]=1，按 U[k+m] = U[k] + 1 周期延拓。
 * 论文的 N_{i,p} 支撑为 [u_{i-p}, u_{i+1}]；周期基 N_j = Σ_ℓ N_{j+ℓm}（式 3）。
 * 只依赖本文件，浏览器 <script> 和 Node require 都能用。 */
(function (root) {
  'use strict';

  function mod(a, m) { return ((a % m) + m) % m; }

  /** 周期延拓的节点：k 可为任意整数 */
  function knotAt(U, k) {
    const m = U.length - 1;
    return U[mod(k, m)] + Math.floor(k / m);
  }

  /** u ∈ [0,1) 所在区间 k：U[k] ≤ u < U[k+1] */
  function findSpan(U, u) {
    const m = U.length - 1;
    let lo = 0, hi = m;
    while (hi - lo > 1) { const mid = (lo + hi) >> 1; if (U[mid] <= u) lo = mid; else hi = mid; }
    return lo;
  }

  /** 在 u 处求非零基函数及 0..nd 阶导数（NURBS Book A2.3，节点用周期延拓）。
   *  返回 {idx:[p+1 个周期下标 j], ders:[nd+1][p+1]} */
  function basisDers(U, p, u, nd) {
    const m = U.length - 1;
    u = u - Math.floor(u);
    const k = findSpan(U, u);
    const ndu = []; for (let i = 0; i <= p; i++) ndu.push(new Float64Array(p + 1));
    const left = new Float64Array(p + 1), right = new Float64Array(p + 1);
    ndu[0][0] = 1;
    for (let j = 1; j <= p; j++) {
      left[j] = u - knotAt(U, k + 1 - j);
      right[j] = knotAt(U, k + j) - u;
      let saved = 0;
      for (let r = 0; r < j; r++) {
        ndu[j][r] = right[r + 1] + left[j - r];
        const temp = ndu[r][j - 1] / ndu[j][r];
        ndu[r][j] = saved + right[r + 1] * temp;
        saved = left[j - r] * temp;
      }
      ndu[j][j] = saved;
    }
    const ders = []; for (let i = 0; i <= nd; i++) ders.push(new Float64Array(p + 1));
    for (let j = 0; j <= p; j++) ders[0][j] = ndu[j][p];
    const a = [new Float64Array(p + 1), new Float64Array(p + 1)];
    for (let r = 0; r <= p; r++) {
      let s1 = 0, s2 = 1; a[0][0] = 1;
      for (let kk = 1; kk <= nd; kk++) {
        let d = 0; const rk = r - kk, pk = p - kk;
        if (r >= kk) { a[s2][0] = a[s1][0] / ndu[pk + 1][rk]; d = a[s2][0] * ndu[rk][pk]; }
        const j1 = rk >= -1 ? 1 : -rk;
        const j2 = (r - 1 <= pk) ? kk - 1 : p - r;
        for (let j = j1; j <= j2; j++) { a[s2][j] = (a[s1][j] - a[s1][j - 1]) / ndu[pk + 1][rk + j]; d += a[s2][j] * ndu[rk + j][pk]; }
        if (r <= pk) { a[s2][kk] = -a[s1][kk - 1] / ndu[pk + 1][r]; d += a[s2][kk] * ndu[r][pk]; }
        ders[kk][r] = d;
        const t = s1; s1 = s2; s2 = t;
      }
    }
    let rr = p;
    for (let kk = 1; kk <= nd; kk++) { for (let j = 0; j <= p; j++) ders[kk][j] *= rr; rr *= (p - kk); }
    // 标准下标 B_{k-p+r} ↔ 论文 N_{k+r}（支撑 [u_{k+r-p}, u_{k+r+1}]）→ 周期下标 (k+r) mod m
    const idx = []; for (let r = 0; r <= p; r++) idx.push(mod(k + r, m));
    return { idx, ders };
  }

  /** 稠密矩阵工具：数组的数组 */
  function zeros(r, c) { const A = []; for (let i = 0; i < r; i++) A.push(new Float64Array(c)); return A; }

  /** 配置矩阵 N[i][j] = N_j(t_i)，行数 = t 的个数，列数 = m（式 6） */
  function collocation(U, p, t) {
    const m = U.length - 1;
    const N = zeros(t.length, m);
    for (let i = 0; i < t.length; i++) {
      const b = basisDers(U, p, t[i], 0);
      for (let r = 0; r <= p; r++) N[i][b.idx[r]] += b.ders[0][r];
    }
    return N;
  }

  /** Gauss-Legendre 节点和权（[-1,1]，g 点，对次数 ≤ 2g-1 的多项式精确），牛顿迭代求勒让德多项式零点 */
  const GL_CACHE = {};
  function gaussLegendre(g) {
    if (GL_CACHE[g]) return GL_CACHE[g];
    const x = new Float64Array(g), w = new Float64Array(g);
    for (let i = 0; i < g; i++) {
      let z = Math.cos(Math.PI * (i + 0.75) / (g + 0.5)), dp = 0;
      for (let it = 0; it < 100; it++) {
        let p0 = 1, p1 = 0;
        for (let j = 1; j <= g; j++) { const p2 = p1; p1 = p0; p0 = ((2 * j - 1) * z * p1 - (j - 1) * p2) / j; }
        dp = g * (z * p0 - p1) / (z * z - 1);
        const dz = p0 / dp; z -= dz;
        if (Math.abs(dz) < 1e-16) break;
      }
      x[g - 1 - i] = z; w[g - 1 - i] = 2 / ((1 - z * z) * dp * dp);
    }
    return (GL_CACHE[g] = { x, w });
  }

  /** 刚度矩阵 K = α∫b'b'ᵀ + β∫b''b''ᵀ（式 15），逐节点区间高斯积分 */
  function stiffness(U, p, alpha, beta) {
    const m = U.length - 1;
    const K = zeros(m, m);
    const GL = gaussLegendre(p + 1); // 被积函数次数 ≤ 2(p-1)，p+1 点已精确
    const GL_X = GL.x, GL_W = GL.w;
    for (let k = 0; k < m; k++) {
      const a = U[k], b = U[k + 1], hw = (b - a) / 2, mid = (a + b) / 2;
      for (let g = 0; g < GL_X.length; g++) {
        const u = mid + hw * GL_X[g], w = hw * GL_W[g];
        const bd = basisDers(U, p, u, Math.min(2, p));
        for (let r = 0; r <= p; r++) for (let s = 0; s <= p; s++) {
          let v = alpha * bd.ders[1][r] * bd.ders[1][s];
          if (p >= 2) v += beta * bd.ders[2][r] * bd.ders[2][s];
          K[bd.idx[r]][bd.idx[s]] += w * v;
        }
      }
    }
    return K;
  }

  /** 列主元高斯消元解 A X = B（B 为 r×c 矩阵）。奇异时抛错。 */
  function solve(A, B) {
    const n = A.length, c = B[0].length;
    const M = A.map(r => Float64Array.from(r)), X = B.map(r => Float64Array.from(r));
    let scale = 0; for (const r of M) for (const v of r) scale = Math.max(scale, Math.abs(v));
    for (let col = 0; col < n; col++) {
      let piv = col;
      for (let i = col + 1; i < n; i++) if (Math.abs(M[i][col]) > Math.abs(M[piv][col])) piv = i;
      if (Math.abs(M[piv][col]) <= 1e-13 * scale) throw new Error('singular matrix');
      if (piv !== col) { [M[piv], M[col]] = [M[col], M[piv]]; [X[piv], X[col]] = [X[col], X[piv]]; }
      for (let i = col + 1; i < n; i++) {
        const f = M[i][col] / M[col][col];
        if (f === 0) continue;
        for (let j = col; j < n; j++) M[i][j] -= f * M[col][j];
        for (let j = 0; j < c; j++) X[i][j] -= f * X[col][j];
      }
    }
    for (let i = n - 1; i >= 0; i--) {
      for (let j = 0; j < c; j++) {
        let s = X[i][j];
        for (let k = i + 1; k < n; k++) s -= M[i][k] * X[k][j];
        X[i][j] = s / M[i][i];
      }
    }
    return X;
  }

  /** 对称矩阵特征值（循环 Jacobi） */
  function symEigenvalues(S) {
    const n = S.length, A = S.map(r => Float64Array.from(r));
    for (let sweep = 0; sweep < 100; sweep++) {
      let off = 0;
      for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) off += A[i][j] * A[i][j];
      if (off < 1e-30) break;
      for (let p = 0; p < n; p++) for (let q = p + 1; q < n; q++) {
        if (Math.abs(A[p][q]) < 1e-300) continue;
        const theta = (A[q][q] - A[p][p]) / (2 * A[p][q]);
        const t = Math.sign(theta || 1) / (Math.abs(theta) + Math.sqrt(theta * theta + 1));
        const c = 1 / Math.sqrt(t * t + 1), s = t * c;
        for (let k = 0; k < n; k++) {
          const akp = A[k][p], akq = A[k][q];
          A[k][p] = c * akp - s * akq; A[k][q] = s * akp + c * akq;
        }
        for (let k = 0; k < n; k++) {
          const apk = A[p][k], aqk = A[q][k];
          A[p][k] = c * apk - s * aqk; A[q][k] = s * apk + c * aqk;
        }
      }
    }
    return Array.from({ length: n }, (_, i) => A[i][i]).sort((a, b) => a - b);
  }

  /** 2-范数条件数 κ₂ = σmax/σmin（σ² 为 AᵀA 的特征值）；奇异返回 Infinity */
  function cond2(A) {
    const n = A.length;
    const AtA = zeros(n, n);
    for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) { let s = 0; for (let k = 0; k < n; k++) s += A[k][i] * A[k][j]; AtA[i][j] = s; }
    const ev = symEigenvalues(AtA);
    const lo = Math.max(ev[0], 0), hi = ev[n - 1];
    if (lo <= hi * 1e-28) return Infinity;
    return Math.sqrt(hi / lo);
  }

  /** 行列式（带列主元），用于小例子测试奇异 */
  function det(A) {
    const n = A.length, M = A.map(r => Float64Array.from(r));
    let d = 1;
    for (let col = 0; col < n; col++) {
      let piv = col;
      for (let i = col + 1; i < n; i++) if (Math.abs(M[i][col]) > Math.abs(M[piv][col])) piv = i;
      if (M[piv][col] === 0) return 0;
      if (piv !== col) { [M[piv], M[col]] = [M[col], M[piv]]; d = -d; }
      d *= M[col][col];
      for (let i = col + 1; i < n; i++) { const f = M[i][col] / M[col][col]; for (let j = col; j < n; j++) M[i][j] -= f * M[col][j]; }
    }
    return d;
  }

  /** 能量 F = tr(PᵀKP) */
  function energyOf(K, P) {
    let F = 0; const m = P.length, d = P[0].length;
    for (let c = 0; c < d; c++) for (let i = 0; i < m; i++) { let s = 0; for (let j = 0; j < m; j++) s += K[i][j] * P[j][c]; F += P[i][c] * s; }
    return F;
  }

  /** 曲线点和导数：返回 [C, C', C''] 每个是 [x, y] */
  function evalCurve(U, p, P, u) {
    const nd = Math.min(2, p);
    const b = basisDers(U, p, u, nd);
    const out = [];
    for (let k = 0; k <= 2; k++) {
      const v = [0, 0];
      if (k <= nd) for (let r = 0; r <= p; r++) { v[0] += b.ders[k][r] * P[b.idx[r]][0]; v[1] += b.ders[k][r] * P[b.idx[r]][1]; }
      out.push(v);
    }
    return out;
  }

  /** 方形插值：求 P 使 N P = Q，并给出能量、条件数 */
  function interpolate(U, p, t, Q, alpha, beta, opts) {
    const N = collocation(U, p, t);
    const P = solve(N, Q);
    const K = stiffness(U, p, alpha, beta);
    const res = { U, p, t, P, F: energyOf(K, P) };
    if (opts && opts.cond) res.cond = cond2(N);
    return res;
  }

  const api = { gaussLegendre, mod, knotAt, findSpan, basisDers, collocation, stiffness, solve, symEigenvalues, cond2, det, energyOf, evalCurve, interpolate, zeros };
  root.BSpline = api;
  if (typeof module !== 'undefined' && module.exports) module.exports = api;
})(typeof globalThis !== 'undefined' ? globalThis : this);
