/* R 模块：只负责画，不做任何计算以外的求解（曲线采样用 S 模块的 evalCurve）。 */
(function (root) {
  'use strict';
  const S = root.BSpline;

  const COLORS = { 'Opt-R': '#c8322d', 'Opt-L': '#2a5fb8', shifting: '#2f8a46', energy: '#df8a1a', ink: '#142438', muted: '#6b7f90', grid: '#dde7ec', ctrl: '#9aaab5' };

  /** 让 canvas 按 CSS 尺寸 × devicePixelRatio 绘制，返回 {ctx, w, h}（CSS 像素） */
  function setup(canvas) {
    const dpr = Math.max(1, root.devicePixelRatio || 1);
    const w = canvas.clientWidth, h = canvas.clientHeight;
    if (canvas.width !== Math.round(w * dpr) || canvas.height !== Math.round(h * dpr)) { canvas.width = Math.round(w * dpr); canvas.height = Math.round(h * dpr); }
    const ctx = canvas.getContext('2d');
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.clearRect(0, 0, w, h);
    return { ctx, w, h };
  }

  /** 把一组点放进 w×h 的画布（等比例，y 轴向上） */
  function makeView(pointSets, w, h, pad) {
    let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
    for (const pts of pointSets) for (const p of pts) { x0 = Math.min(x0, p[0]); x1 = Math.max(x1, p[0]); y0 = Math.min(y0, p[1]); y1 = Math.max(y1, p[1]); }
    if (!isFinite(x0)) { x0 = -0.5; x1 = 0.5; y0 = -0.5; y1 = 0.5; }
    const s = Math.min((w - 2 * pad) / Math.max(x1 - x0, 1e-9), (h - 2 * pad) / Math.max(y1 - y0, 1e-9));
    const cx = (x0 + x1) / 2, cy = (y0 + y1) / 2;
    return {
      s, X: x => w / 2 + (x - cx) * s, Y: y => h / 2 - (y - cy) * s,
      inv: (px, py) => [cx + (px - w / 2) / s, cy - (py - h / 2) / s],
    };
  }

  function curvePoints(fit, N) {
    const pts = [];
    for (let k = 0; k <= N; k++) pts.push(S.evalCurve(fit.U, fit.p, fit.P, k / N)[0]);
    return pts;
  }

  function path(ctx, view, pts, close) {
    ctx.beginPath();
    pts.forEach((p, i) => (i ? ctx.lineTo(view.X(p[0]), view.Y(p[1])) : ctx.moveTo(view.X(p[0]), view.Y(p[1]))));
    if (close) ctx.closePath();
  }

  /** 曲线场景：scene = {Q, curves:[{fit, color, width, dash}], ctrl:{P, color}?, polygon:bool, hover:index?, singular:bool} */
  function drawScene(ctx, view, scene) {
    if (scene.polygon) {
      ctx.strokeStyle = COLORS.grid; ctx.lineWidth = 1; ctx.setLineDash([]);
      path(ctx, view, scene.Q, true); ctx.stroke();
    }
    if (scene.ctrl) {
      ctx.strokeStyle = COLORS.ctrl; ctx.lineWidth = 1; ctx.setLineDash([4, 3]);
      path(ctx, view, scene.ctrl.P, true); ctx.stroke(); ctx.setLineDash([]);
      ctx.fillStyle = '#fff'; ctx.strokeStyle = COLORS.ctrl;
      for (const p of scene.ctrl.P) { ctx.beginPath(); ctx.arc(view.X(p[0]), view.Y(p[1]), 3, 0, 7); ctx.fill(); ctx.stroke(); }
    }
    for (const c of scene.curves || []) {
      ctx.strokeStyle = c.color; ctx.lineWidth = c.width || 2; ctx.setLineDash(c.dash || []);
      path(ctx, view, curvePoints(c.fit, c.samples || 700), false); ctx.stroke();
    }
    ctx.setLineDash([]);
    const n1 = scene.Q.length;
    scene.Q.forEach((q, i) => {
      const r = i === scene.hover ? 6.5 : (scene.small ? 2.6 : 4.2);
      ctx.beginPath(); ctx.arc(view.X(q[0]), view.Y(q[1]), r, 0, 7);
      ctx.fillStyle = i === 0 ? '#c2378f' : i === n1 - 1 ? '#1597b8' : COLORS.ink; ctx.fill();
      if (i === scene.hover) { ctx.strokeStyle = '#e69a54'; ctx.lineWidth = 2; ctx.stroke(); }
    });
  }

  /** 参数条：一条 [0,1] 的轴，● 参数 t、◇ 节点 U。返回每个节点的屏幕 x（给拖动用）。
   *  opts = {x, y, w, t, U, color, label, active:index?, bad:bool, tickLabels:bool} */
  function drawStrip(ctx, o) {
    const X = v => o.x + v * o.w;
    ctx.strokeStyle = '#90a2ae'; ctx.lineWidth = 1;
    ctx.beginPath(); ctx.moveTo(o.x, o.y); ctx.lineTo(o.x + o.w, o.y); ctx.stroke();
    if (o.label) { ctx.fillStyle = COLORS.ink; ctx.font = '12px "Microsoft YaHei", sans-serif'; ctx.textAlign = 'right'; ctx.textBaseline = 'middle'; ctx.fillText(o.label, o.x - 10, o.y); }
    if (o.tickLabels) {
      ctx.fillStyle = COLORS.muted; ctx.font = '11px Consolas, monospace'; ctx.textAlign = 'center'; ctx.textBaseline = 'top';
      ctx.fillText('0', X(0), o.y + 12); ctx.fillText('1', X(1), o.y + 12);
    }
    const xs = [];
    o.U.forEach((v, i) => {
      const x = X(v); xs.push(x);
      if (i === o.U.length - 1) return; // u_{m} = 1 和 u_0 = 0 是同一个点
      const r = i === o.active ? 7.5 : 5.5;
      ctx.beginPath(); ctx.moveTo(x, o.y - r); ctx.lineTo(x + r * 0.75, o.y); ctx.lineTo(x, o.y + r); ctx.lineTo(x - r * 0.75, o.y); ctx.closePath();
      ctx.fillStyle = '#fff'; ctx.fill(); ctx.strokeStyle = o.bad ? '#c0561f' : (o.color || '#2a5fb8'); ctx.lineWidth = i === o.active ? 2.4 : 1.6; ctx.stroke();
    });
    // ● 画在 ◇ 上面：重合时（如 u₀ = t₀）能同时看见两个
    for (const v of o.t) { ctx.beginPath(); ctx.arc(X(v - Math.floor(v)), o.y, 3.3, 0, 7); ctx.fillStyle = COLORS.ink; ctx.fill(); }
    return xs;
  }

  /** 折线图：series = [{label, color, ys, dash}]，x 为下标 1..n；y ∈ [ymin, ymax] */
  function drawLines(ctx, w, h, series, o) {
    const pad = { l: 44, r: 12, t: 12, b: 32 }, W = w - pad.l - pad.r, H = h - pad.t - pad.b;
    const n = Math.max(...series.map(s => s.ys.length));
    const ymin = o.ymin, ymax = o.ymax;
    const X = i => pad.l + (n <= 1 ? W / 2 : (i / (n - 1)) * W), Y = v => pad.t + H - ((v - ymin) / (ymax - ymin)) * H;
    ctx.font = '11px Consolas, monospace'; ctx.fillStyle = COLORS.muted; ctx.strokeStyle = COLORS.grid; ctx.lineWidth = 1;
    for (const v of o.yticks) {
      ctx.beginPath(); ctx.moveTo(pad.l, Y(v)); ctx.lineTo(pad.l + W, Y(v)); ctx.stroke();
      ctx.textAlign = 'right'; ctx.textBaseline = 'middle'; ctx.fillText(o.yfmt ? o.yfmt(v) : String(v), pad.l - 6, Y(v));
    }
    ctx.textAlign = 'center'; ctx.textBaseline = 'top';
    const step = Math.max(1, Math.ceil(n / 10));
    for (let i = 0; i < n; i += step) ctx.fillText(String(o.x0 + i), X(i), pad.t + H + 6);
    if (o.xlabel) { ctx.fillStyle = COLORS.muted; ctx.fillText(o.xlabel, pad.l + W / 2, pad.t + H + 18); }
    for (const s of series) {
      ctx.strokeStyle = s.color; ctx.lineWidth = s.width || 1.8; ctx.setLineDash(s.dash || []);
      ctx.beginPath(); s.ys.forEach((v, i) => { const y = Y(Math.max(ymin, Math.min(ymax, v))); i ? ctx.lineTo(X(i), y) : ctx.moveTo(X(i), y); }); ctx.stroke();
      ctx.setLineDash([]);
      if (s.dots) { ctx.fillStyle = s.color; s.ys.forEach((v, i) => { ctx.beginPath(); ctx.arc(X(i), Y(v), 2.4, 0, 7); ctx.fill(); }); }
    }
    return { X, Y, pad, W, H };
  }

  root.BSplineRender = { COLORS, setup, makeView, curvePoints, drawScene, drawStrip, drawLines };
})(typeof globalThis !== 'undefined' ? globalThis : this);
