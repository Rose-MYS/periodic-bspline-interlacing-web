/* M 模块：曲线质量指标（论文式 16–17）和自相交检测。依赖 S 模块。 */
(function (root) {
  'use strict';
  const S = (typeof module !== 'undefined' && module.exports) ? require('./bspline.js') : root.BSpline;

  function distToSegment(c, a, b) {
    const vx = b[0] - a[0], vy = b[1] - a[1], L2 = vx * vx + vy * vy;
    let s = L2 > 0 ? ((c[0] - a[0]) * vx + (c[1] - a[1]) * vy) / L2 : 0;
    s = Math.max(0, Math.min(1, s));
    return Math.hypot(c[0] - a[0] - s * vx, c[1] - a[1] - s * vy);
  }

  /** WC = 1/(n+1) Σ (1 + K_i) D_i（取精确的最大值）。opts: {samples=200, clipAtOne=false}。K_i：区间 (t_i, t_{i+1}) 上最大 |曲率|；D_i：区间上曲线到线段 Q_iQ_{i+1} 的最大距离。
   *  fit.t 是插值用的参数（平移法为平移后的），最后一个区间到 t_0 + 1。 */
  function curvatureAt(fit, u) {
    const r = S.evalCurve(fit.U, fit.p, fit.P, u), d1 = r[1], d2 = r[2];
    const sp = Math.hypot(d1[0], d1[1]);
    return Math.abs(d1[0] * d2[1] - d1[1] * d2[0]) / (sp * sp * sp);
  }

  /** 在 [a,b] 上求 g 的最大值：先均匀采样，再对最高的几个采样峰做黄金分割细化。
   *  曲率在尖角附近的峰很窄，只靠采样会明显偏小（400 点时 fingers 偏小 3%）。 */
  function maximize(g, a, b, samples) {
    const xs = [], ys = [];
    for (let s = 0; s <= samples; s++) { const u = a + (b - a) * s / samples; xs.push(u); ys.push(g(u)); }
    const peaks = [];
    for (let s = 0; s <= samples; s++) {
      const l = s > 0 ? ys[s - 1] : -Infinity, r = s < samples ? ys[s + 1] : -Infinity;
      if (ys[s] >= l && ys[s] >= r) peaks.push(s);
    }
    peaks.sort((i, j) => ys[j] - ys[i]);
    let best = Math.max(...ys);
    const gr = (Math.sqrt(5) - 1) / 2;
    for (const s of peaks.slice(0, 4)) {
      let lo = xs[Math.max(0, s - 1)], hi = xs[Math.min(samples, s + 1)];
      let x1 = hi - gr * (hi - lo), x2 = lo + gr * (hi - lo), f1 = g(x1), f2 = g(x2);
      for (let it = 0; it < 60 && hi - lo > 1e-15; it++) {
        if (f1 > f2) { hi = x2; x2 = x1; f2 = f1; x1 = hi - gr * (hi - lo); f1 = g(x1); }
        else { lo = x1; x1 = x2; f1 = f2; x2 = lo + gr * (hi - lo); f2 = g(x2); }
      }
      best = Math.max(best, f1, f2);
    }
    return best;
  }

  function wc(fit, Q, opts) {
    const samples = (opts && opts.samples) || 200;
    const n1 = Q.length, t = fit.t, K = [], D = [];
    let sum = 0;
    for (let i = 0; i < n1; i++) {
      // 开区间 (t_i, t_{i+1})：两端各缩进一点点。p=2 时曲率在节点处跳变，u₀ = t₀ 是节点，
      // 若在 u = 1 处求值会绕回 u = 0，取到下一段的曲率。
      // clipAtOne：最后一段只算到 u = 1（论文表 5 平移法的数字是这样算出来的，见 对照论文_v1.md）
      const a0 = t[i], b0 = i + 1 < n1 ? t[i + 1] : ((opts && opts.clipAtOne) ? 1 : t[0] + 1), eps = 1e-9 * (b0 - a0);
      const a = a0 + eps, b = b0 - eps;
      const qa = Q[i], qb = Q[(i + 1) % n1];
      const kmax = maximize(u => curvatureAt(fit, u), a, b, samples);
      const dmax = maximize(u => distToSegment(S.evalCurve(fit.U, fit.p, fit.P, u)[0], qa, qb), a, b, samples);
      K.push(kmax); D.push(dmax); sum += (1 + kmax) * dmax;
    }
    return { WC: sum / n1, K, D };
  }

  function segCross(p1, p2, p3, p4) {
    const d = (a, b, c) => (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
    const d1 = d(p3, p4, p1), d2 = d(p3, p4, p2), d3 = d(p1, p2, p3), d4 = d(p1, p2, p4);
    return ((d1 > 0) !== (d2 > 0)) && ((d3 > 0) !== (d4 > 0)) && d1 !== 0 && d2 !== 0 && d3 !== 0 && d4 !== 0;
  }

  /** 把整条曲线细分成折线，检查不相邻的小段有没有相交 */
  function selfIntersects(fit, opts) {
    const N = (opts && opts.samples) || 2000;
    const pts = [];
    for (let k = 0; k < N; k++) pts.push(S.evalCurve(fit.U, fit.p, fit.P, k / N)[0]);
    const box = [];
    for (let i = 0; i < N; i++) {
      const a = pts[i], b = pts[(i + 1) % N];
      box.push([Math.min(a[0], b[0]), Math.max(a[0], b[0]), Math.min(a[1], b[1]), Math.max(a[1], b[1])]);
    }
    for (let i = 0; i < N; i++) {
      for (let j = i + 2; j < N; j++) {
        if (i === 0 && j === N - 1) continue;
        const A = box[i], B = box[j];
        if (A[1] < B[0] || B[1] < A[0] || A[3] < B[2] || B[3] < A[2]) continue;
        if (segCross(pts[i], pts[(i + 1) % N], pts[j], pts[(j + 1) % N])) return true;
      }
    }
    return false;
  }

  const api = { wc, selfIntersects, distToSegment };
  root.BSplineMetrics = api;
  if (typeof module !== 'undefined' && module.exports) module.exports = api;
})(typeof globalThis !== 'undefined' ? globalThis : this);
