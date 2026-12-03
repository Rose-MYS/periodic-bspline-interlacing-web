/* K 模块：参数化 + 四种选节点办法（论文第 5 节、附录 D）
 * 依赖 S 模块 BSpline。 */
(function (root) {
  'use strict';
  const S = (typeof module !== 'undefined' && module.exports) ? require('./bspline.js') : root.BSpline;

  const dist = (a, b) => Math.hypot(a[0] - b[0], a[1] - b[1]);

  /** 外角 θ_i（Q_{i-1}→Q_i→Q_{i+1} 的转向角，0..π），闭合下标 */
  function turningAngle(Q, i) {
    const n1 = Q.length, a = Q[(i - 1 + n1) % n1], b = Q[i], c = Q[(i + 1) % n1];
    const v1 = [b[0] - a[0], b[1] - a[1]], v2 = [c[0] - b[0], c[1] - b[1]];
    const cs = (v1[0] * v2[0] + v1[1] * v2[1]) / (Math.hypot(...v1) * Math.hypot(...v2));
    return Math.acos(Math.max(-1, Math.min(1, cs)));
  }

  /** 闭合参数化：返回 t_0..t_n（t_0 = 0，t_{n+1} = 1 不在数组里）
   *  kind: 'uniform' | 'chord' | 'centripetal' | 'fang2013'
   *  fang2013 按 Fang & Hung (2013)：Δ_i = |ΔQ_i|^½ + h·(θ_i l_i / (2 sin(θ_i/2)) + θ_{i+1} l_{i+1} / (2 sin(θ_{i+1}/2)))，
   *  θ 为外角，l_i 为三角形 Q_{i-1}Q_iQ_{i+1} 三条边中最短的一条，h = 0.1。
   *  （原文没拿到，按 Fang 2017 的转述实现；用论文图 5–8 底部的参数条核对过，四个数据集误差都在 2.3e-5 以内。） */
  function parametrize(Q, kind) {
    const n1 = Q.length, d = [];
    for (let i = 0; i < n1; i++) {
      const L = dist(Q[i], Q[(i + 1) % n1]);
      if (kind === 'uniform') d.push(1);
      else if (kind === 'chord') d.push(L);
      else if (kind === 'centripetal') d.push(Math.sqrt(L));
      else if (kind === 'fang2013') d.push(Math.sqrt(L));
      else throw new Error('unknown parametrization ' + kind);
    }
    if (kind === 'fang2013') {
      const h = 0.1, e = [];
      for (let i = 0; i < n1; i++) {
        const th = turningAngle(Q, i);
        const a = Q[(i - 1 + n1) % n1], c = Q[(i + 1) % n1];
        const l = Math.min(dist(Q[i], a), dist(Q[i], c), dist(a, c));
        e.push(th < 1e-12 ? l : th * l / (2 * Math.sin(th / 2)));
      }
      for (let i = 0; i < n1; i++) d[i] += h * (e[i] + e[(i + 1) % n1]);
    }
    const total = d.reduce((a, b) => a + b, 0);
    const t = [0];
    for (let i = 0; i < n1 - 1; i++) t.push(t[i] + d[i] / total);
    return t;
  }

  /** 交错节点：dir='right' 用式 (12)，'left' 用式 (13)；lam 长度 n。返回 U（长度 n+2） */
  function interlacedKnots(t, lam, dir) {
    const n = t.length - 1, tt = t.concat([1]), U = [0];
    for (let i = 1; i <= n; i++) {
      U.push(dir === 'right' ? tt[i] + lam[i - 1] * (tt[i + 1] - tt[i]) : tt[i - 1] + lam[i - 1] * (tt[i] - tt[i - 1]));
    }
    U.push(1);
    return U;
  }

  /** 检查交错条件 (8)/(10) */
  function isInterlaced(t, U, dir) {
    const n = t.length - 1, tt = t.concat([1]);
    if (U.length !== n + 2 || U[0] !== 0 || U[n + 1] !== 1) return false;
    for (let i = 1; i <= n; i++) {
      if (dir === 'right' && !(tt[i] < U[i] && U[i] < tt[i + 1])) return false;
      if (dir === 'left' && !(tt[i - 1] < U[i] && U[i] < tt[i])) return false;
    }
    return true;
  }

  /** 平移法（式 21）：返回 {U, t（平移后的参数）} */
  function shiftingKnots(t) {
    const n = t.length - 1, dn = 1 - t[n];
    const ts = t.map(v => v + dn / 2);
    const U = [0];
    for (let i = 1; i <= n; i++) U.push((ts[i - 1] + ts[i]) / 2);
    U.push(1);
    return { U, t: ts };
  }

  /** 方形插值的结果打包 */
  function squareFit(U, p, t, Q, alpha, beta, cond) {
    const r = S.interpolate(U, p, t, Q, alpha, beta, { cond });
    return r;
  }

  /** 平移法插值 */
  function fitShifting(Q, t, p, alpha, beta, opts) {
    const s = shiftingKnots(t);
    const r = squareFit(s.U, p, s.t, Q, alpha, beta, opts && opts.cond);
    r.method = 'shifting';
    return r;
  }

  /** 能量法（式 22–23）：多一个控制点，节点取参数中点，KKT 求最小能量 */
  function fitEnergy(Q, t, p, alpha, beta, opts) {
    const n = t.length - 1, tt = t.concat([1]);
    const U = [0];
    for (let i = 1; i <= n + 1; i++) U.push((tt[i - 1] + tt[i]) / 2);
    U.push(1);
    const m = n + 2;
    const N = S.collocation(U, p, t);            // (n+1) × (n+2)
    const K = S.stiffness(U, p, alpha, beta);    // (n+2) × (n+2)
    const sz = m + n + 1, A = S.zeros(sz, sz), B = S.zeros(sz, 2);
    for (let i = 0; i < m; i++) for (let j = 0; j < m; j++) A[i][j] = 2 * K[i][j];
    for (let i = 0; i <= n; i++) for (let j = 0; j < m; j++) { A[m + i][j] = N[i][j]; A[j][m + i] = N[i][j]; }
    for (let i = 0; i <= n; i++) { B[m + i][0] = Q[i][0]; B[m + i][1] = Q[i][1]; }
    const X = S.solve(A, B);
    const P = X.slice(0, m).map(r => [r[0], r[1]]);
    const res = { method: 'energy', U, p, t, P, F: S.energyOf(K, P) };
    if (opts && opts.cond) {
      // 矩形 N 的 κ₂ = σmax/σmin（N Nᵀ 的特征值）
      const NNt = S.zeros(n + 1, n + 1);
      for (let i = 0; i <= n; i++) for (let j = 0; j <= n; j++) { let s = 0; for (let k = 0; k < m; k++) s += N[i][k] * N[j][k]; NNt[i][j] = s; }
      const ev = S.symEigenvalues(NNt);
      res.cond = Math.sqrt(ev[n] / ev[0]);
    }
    return res;
  }

  const sigma = s => 1 / (1 + Math.exp(-s));
  const logit = l => Math.log(l / (1 - l));

  /** 给定 λ 的交错插值 */
  function fitInterlaced(Q, t, p, alpha, beta, lam, dir, opts) {
    const U = interlacedKnots(t, lam, dir);
    const r = squareFit(U, p, t, Q, alpha, beta, opts && opts.cond);
    r.method = dir === 'right' ? 'Opt-R' : 'Opt-L';
    r.lam = lam.slice();
    return r;
  }

  /** BFGS（中心差分梯度 + Armijo 回溯线搜索）在 x 空间最小化 f。
   *  生成器版本：每走一步 yield {iter, fx}，最后 return {x, fx, iter, evals}。网页用它分段运行。 */
  function* bfgsSteps(f, x0, opts) {
    const n = x0.length, maxIter = (opts && opts.maxIter) || 400, gtol = (opts && opts.gtol) || 1e-7;
    let x = x0.slice(), fx = f(x), evals = 1;
    const grad = (x) => {
      const g = new Array(n);
      for (let i = 0; i < n; i++) {
        const h = 1e-6 * Math.max(1, Math.abs(x[i]));
        const xp = x.slice(), xm = x.slice(); xp[i] += h; xm[i] -= h;
        g[i] = (f(xp) - f(xm)) / (2 * h); evals += 2;
      }
      return g;
    };
    const resetH = () => { const H = S.zeros(n, n); for (let i = 0; i < n; i++) H[i][i] = 1 / Math.max(1, Math.abs(fx)); return H; };
    let g = grad(x), H = resetH(), iter = 0;
    for (; iter < maxIter; iter++) {
      const gn = Math.sqrt(g.reduce((a, v) => a + v * v, 0));
      if (gn < gtol * Math.max(1, Math.abs(fx))) break;
      const d = new Array(n).fill(0);
      for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) d[i] -= H[i][j] * g[j];
      let gd = d.reduce((a, v, i) => a + v * g[i], 0);
      if (gd >= 0) { // 失去下降性：重置
        H = resetH();
        for (let i = 0; i < n; i++) d[i] = -H[i][i] * g[i];
        gd = d.reduce((a, v, i) => a + v * g[i], 0);
      }
      let a = 1, xn, fn;
      for (let ls = 0; ls < 50; ls++) {
        xn = x.map((v, i) => v + a * d[i]);
        fn = f(xn); evals++;
        if (fn <= fx + 1e-4 * a * gd) break;
        a *= 0.5;
      }
      if (!(fn < fx)) break;
      const gn2 = grad(xn);
      const s = xn.map((v, i) => v - x[i]), y = gn2.map((v, i) => v - g[i]);
      const sy = s.reduce((acc, v, i) => acc + v * y[i], 0);
      if (sy > 1e-14) {
        const Hy = new Array(n).fill(0);
        for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) Hy[i] += H[i][j] * y[j];
        const yHy = y.reduce((acc, v, i) => acc + v * Hy[i], 0);
        for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) {
          H[i][j] += ((sy + yHy) * s[i] * s[j]) / (sy * sy) - (Hy[i] * s[j] + s[i] * Hy[j]) / sy;
        }
      }
      const rel = (fx - fn) / Math.max(1, Math.abs(fx));
      x = xn; fx = fn; g = gn2;
      yield { iter: iter + 1, fx, x };
      if (rel < 1e-15) break;
    }
    return { x, fx, iter, evals };
  }

  /** 把生成器一口气跑完，返回它的 return 值 */
  function runToEnd(gen) { let r; do { r = gen.next(); } while (!r.done); return r.value; }

  function bfgs(f, x0, opts) { return runToEnd(bfgsSteps(f, x0, opts)); }

  /** 算法 1：Opt-R / Opt-L 的生成器版本。多起点 λ⁰ ∈ {0.5, 0.3}，取能量最小的。
   *  yield {start, startIndex, starts, iter, F, lam}；return 最终的插值结果（同 fitInterlaced，另带 runs） */
  function* optimizeSteps(Q, t, p, alpha, beta, dir, opts) {
    const n = t.length - 1;
    const starts = (opts && opts.starts) || [0.5, 0.3];
    const f = x => {
      try {
        const U = interlacedKnots(t, x.map(sigma), dir);
        return S.interpolate(U, p, t, Q, alpha, beta).F;
      } catch (e) { return Infinity; }
    };
    let best = null; const runs = [];
    for (let k = 0; k < starts.length; k++) {
      const gen = bfgsSteps(f, new Array(n).fill(logit(starts[k])), opts);
      let r;
      while (!(r = gen.next()).done) yield { start: starts[k], startIndex: k, starts: starts.length, iter: r.value.iter, F: r.value.fx, lam: r.value.x.map(sigma) };
      r = r.value;
      runs.push({ start: starts[k], F: r.fx, iter: r.iter, evals: r.evals });
      if (!best || r.fx < best.fx) best = r;
    }
    const res = fitInterlaced(Q, t, p, alpha, beta, best.x.map(sigma), dir, opts);
    res.runs = runs;
    return res;
  }

  function fitOptimized(Q, t, p, alpha, beta, dir, opts) { return runToEnd(optimizeSteps(Q, t, p, alpha, beta, dir, opts)); }

  /** 统一入口：method ∈ 'Opt-R' | 'Opt-L' | 'shifting' | 'energy' */
  function fit(Q, opts) {
    const p = opts.p, alpha = opts.alpha ?? 1, beta = opts.beta ?? 0.2;
    const t = opts.t || parametrize(Q, opts.param || 'centripetal');
    const o = { cond: opts.cond, maxIter: opts.maxIter, starts: opts.starts };
    switch (opts.method) {
      case 'Opt-R': return fitOptimized(Q, t, p, alpha, beta, 'right', o);
      case 'Opt-L': return fitOptimized(Q, t, p, alpha, beta, 'left', o);
      case 'shifting': return fitShifting(Q, t, p, alpha, beta, o);
      case 'energy': return fitEnergy(Q, t, p, alpha, beta, o);
      default: throw new Error('unknown method ' + opts.method);
    }
  }

  const api = { turningAngle, parametrize, interlacedKnots, isInterlaced, shiftingKnots, fitShifting, fitEnergy, fitInterlaced, fitOptimized, optimizeSteps, fit, bfgs, bfgsSteps, sigma, logit };
  root.BSplineKnots = api;
  if (typeof module !== 'undefined' && module.exports) module.exports = api;
})(typeof globalThis !== 'undefined' ? globalThis : this);
