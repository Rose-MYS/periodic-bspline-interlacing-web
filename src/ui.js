/* U 模块：页签、沙盒交互、论文复现页、反例页。所有计算都调用 S / K / M 模块。 */
(function () {
  'use strict';
  const S = window.BSpline, Kn = window.BSplineKnots, M = window.BSplineMetrics, Rd = window.BSplineRender;
  const PF = window.PAPER_FIGURES, PT = window.PAPER_TABLES, RES = window.BSPLINE_RESULTS;
  const C = Rd.COLORS;
  const ALPHA = PT.alpha, BETA = PT.beta;
  const $ = id => document.getElementById(id);
  const fmt = (v, d) => (v === undefined || v === null || !isFinite(v)) ? '—' : v.toFixed(d);
  const PARAM_NAMES = { chord: '弦长', centripetal: '向心', fang2013: 'fang2013', uniform: '均匀' };
  const METHOD_NAMES = { 'Opt-R': 'Opt-R', 'Opt-L': 'Opt-L', shifting: '平移法', energy: '能量法' };
  const cal = v => -0.01 + 1.02 * v; // 论文图 5–8 位置条的轴覆盖 [−0.01, 1.01]

  /* ---------------- 页签 ---------------- */
  const tabs = ['sandbox', 'paper', 'counter'];
  let active = 'sandbox';
  function showTab(name) {
    active = name;
    for (const t of tabs) {
      const b = $('tab-' + t), sel = t === name;
      b.setAttribute('aria-selected', sel); b.tabIndex = sel ? 0 : -1; $(t).hidden = !sel;
    }
    redrawActive();
  }
  tabs.forEach((t, i) => {
    $('tab-' + t).addEventListener('click', () => showTab(t));
    $('tab-' + t).addEventListener('keydown', e => {
      if (e.key !== 'ArrowRight' && e.key !== 'ArrowLeft') return;
      const nt = tabs[(i + (e.key === 'ArrowRight' ? 1 : tabs.length - 1)) % tabs.length];
      showTab(nt); $('tab-' + nt).focus();
    });
  });
  function redrawActive() { if (active === 'sandbox') sbDraw(); else if (active === 'paper') ppRender(); else cbDraw(); }
  let resizeTimer = 0;
  window.addEventListener('resize', () => { clearTimeout(resizeTimer); resizeTimer = setTimeout(redrawActive, 80); });

  function resultRow(shape, param, method) { return RES && RES.rows.find(r => r.shape === shape && r.param === param && r.method === method); }

  /* =====================================================================
   * 沙盒
   * ===================================================================== */
  const SHAPES = [];
  for (const [name, info] of Object.entries(PT.SHAPES)) SHAPES.push({ key: name, label: `${name}（论文图 4，${info.n} 点，p=${info.p}）`, Q: PF.fig4[name].points, p: info.p, paper: true });
  PF.fig10.forEach((s, i) => SHAPES.push({ key: 'E' + (i + 1), label: `附录 E 形状 ${i + 1}（${s.n_points} 点）`, Q: s.points, p: 2 }));
  SHAPES.push({ key: 'oct', label: '正八边形（8 点）', Q: Array.from({ length: 8 }, (_, k) => [0.35 * Math.cos(k * Math.PI / 4), 0.35 * Math.sin(k * Math.PI / 4)]), p: 2 });

  const sb = { shape: SHAPES[0], Q: null, p: 2, param: 'centripetal', method: 'right', lam: { right: [], left: [] }, freeU: null, pristine: true,
    showCtrl: true, hover: -1, drag: null, stripDrag: -1, fit: null, t: null, singular: false, err: '', opt: null, view: null, metricsTimer: 0 };

  const shapeSel = $('sb-shape');
  SHAPES.forEach((s, i) => { const o = document.createElement('option'); o.value = i; o.textContent = s.label; shapeSel.appendChild(o); });

  function sbLoadShape(i) {
    sb.shape = SHAPES[i]; sb.Q = sb.shape.Q.map(q => q.slice()); sb.pristine = true; sb.freeU = null;
    sb.p = sb.shape.p; document.querySelector(`input[name="sb-degree"][value="${sb.p}"]`).checked = true;
    sbResetLam(); sbCancelOpt(); sbCompute();
  }
  /** λ 初值：论文形状、论文的次数和参数化 → 用离线优化结果；否则全 0.5 */
  function sbResetLam(forceHalf) {
    const n = sb.Q.length - 1;
    for (const dir of ['right', 'left']) {
      let lam = null;
      if (!forceHalf && sb.pristine && sb.shape.paper && sb.p === sb.shape.p) {
        const r = resultRow(sb.shape.key, sb.param, dir === 'right' ? 'Opt-R' : 'Opt-L');
        if (r && r.lam && r.lam.length === n) lam = r.lam.slice();
      }
      sb.lam[dir] = lam || new Array(n).fill(0.5);
    }
  }

  function sbCompute() {
    const Q = sb.Q, p = sb.p, n = Q.length - 1;
    sb.singular = false; sb.err = ''; sb.fit = null;
    sb.t = Kn.parametrize(Q, sb.param);
    if (n < p) { sb.err = `点太少：${p} 次至少要 ${p + 1} 个点`; sb.singular = true; return sbAfterCompute(); }
    try {
      if (sb.method === 'right' || sb.method === 'left') {
        if (sb.lam[sb.method].length !== n) sbResetLam(true);
        const U = Kn.interlacedKnots(sb.t, sb.lam[sb.method], sb.method);
        sb.fit = S.interpolate(U, p, sb.t, Q, ALPHA, BETA, { cond: true });
      } else if (sb.method === 'shifting') sb.fit = Kn.fitShifting(Q, sb.t, p, ALPHA, BETA, { cond: true });
      else if (sb.method === 'energy') sb.fit = Kn.fitEnergy(Q, sb.t, p, ALPHA, BETA, { cond: true });
      else {
        if (!sb.freeU || sb.freeU.length !== n + 2) sb.freeU = Kn.interlacedKnots(sb.t, new Array(n).fill(0.5), 'right');
        sb.fit = S.interpolate(sb.freeU, p, sb.t, Q, ALPHA, BETA, { cond: true });
      }
      if (!(sb.fit.cond < 1e10)) { sb.singular = true; sb.err = '矩阵奇异 · 解不出曲线'; }
    } catch (e) { sb.singular = true; sb.err = '矩阵奇异 · 解不出曲线'; sb.fit = null; }
    sbAfterCompute();
  }

  function sbAfterCompute() {
    const f = sb.fit;
    $('sb-title').textContent = sb.shape.key + (sb.pristine ? '' : '（已改动）');
    $('sb-info').textContent = `${sb.Q.length} 点 · p = ${sb.p} · ${PARAM_NAMES[sb.param]}`;
    $('sb-singular').hidden = !sb.singular; $('sb-singular').textContent = sb.err;
    let inter = '';
    const U = sb.method === 'free' ? sb.freeU : f && f.U;
    if (sb.method === 'right') inter = '<span class="ok">右交错 ✓</span>';
    else if (sb.method === 'left') inter = '<span class="ok">左交错 ✓</span>';
    else if (sb.method === 'shifting') inter = '<span class="ok">左交错 ✓（平移后）</span>';
    else if (sb.method === 'energy') inter = '中点（多 1 个控制点）';
    else if (U) inter = Kn.isInterlaced(sb.t, U, 'right') ? '<span class="ok">右交错 ✓</span>' : Kn.isInterlaced(sb.t, U, 'left') ? '<span class="ok">左交错 ✓</span>' : '<span class="bad">不交错 ✗</span>';
    $('sb-inter').innerHTML = inter || '—';
    $('sb-cond').textContent = f && !sb.singular ? fmt(f.cond, 3) : (sb.singular ? '∞' : '—');
    $('sb-F').textContent = f && !sb.singular ? fmt(f.F, 2) : '—';
    $('sb-wc').textContent = '…'; $('sb-self').textContent = '…';
    const canOpt = sb.method === 'right' || sb.method === 'left';
    $('sb-opt').disabled = !canOpt || !!sb.opt || sb.singular; $('sb-half').disabled = !canOpt || !!sb.opt;
    clearTimeout(sb.metricsTimer);
    sb.metricsTimer = setTimeout(sbMetrics, sb.drag !== null || sb.stripDrag >= 0 || sb.opt ? 250 : 30);
    sbDraw();
  }

  function sbMetrics() {
    if (!sb.fit || sb.singular) { $('sb-wc').textContent = '—'; $('sb-self').textContent = '—'; return; }
    const w = M.wc(sb.fit, sb.Q, { samples: 120 });
    $('sb-wc').textContent = fmt(w.WC, 4);
    const si = M.selfIntersects(sb.fit, { samples: 1500 });
    $('sb-self').innerHTML = si ? '<span class="bad">有</span>' : '<span class="ok">无</span>';
  }

  function sbDraw() {
    if (active !== 'sandbox' || !sb.Q) return;
    const cv = $('sb-canvas'), { ctx, w, h } = Rd.setup(cv);
    const sets = [sb.Q]; if (sb.fit && !sb.singular) sets.push(Rd.curvePoints(sb.fit, 200));
    if (!sb.drag) sb.view = Rd.makeView(sets, w, h, 36); // 拖动时不缩放，免得画面跳
    const scene = { Q: sb.Q, polygon: true, hover: sb.hover, curves: [] };
    if (sb.fit && !sb.singular) {
      if (sb.showCtrl) scene.ctrl = { P: sb.fit.P };
      scene.curves.push({ fit: sb.fit, color: C['Opt-R'], width: 2.4, samples: 900 });
    }
    Rd.drawScene(ctx, sb.view, scene);
    // 参数轴
    const sc = $('sb-strip'), s2 = Rd.setup(sc);
    const U = sb.method === 'free' ? sb.freeU : sb.fit && sb.fit.U;
    const t = sb.fit ? sb.fit.t : sb.t;
    const color = sb.method === 'left' ? C['Opt-L'] : sb.method === 'shifting' ? C.shifting : sb.method === 'energy' ? C.energy : C['Opt-R'];
    const bad = sb.method === 'free' && U && !Kn.isInterlaced(sb.t, U, 'right') && !Kn.isInterlaced(sb.t, U, 'left');
    sb.stripGeom = { x: 70, w: s2.w - 100, y: 32 };
    if (U) Rd.drawStrip(s2.ctx, { ...sb.stripGeom, t, U, color, label: '参数轴', active: sb.stripDrag, bad, tickLabels: true });
  }

  // 画布交互：拖点、双击加 / 删点
  const cv = $('sb-canvas');
  function canvasPos(e, el) { const r = el.getBoundingClientRect(); return [e.clientX - r.left, e.clientY - r.top]; }
  function nearestPoint(px, py) {
    let best = -1, bd = 14;
    sb.Q.forEach((q, i) => { const d = Math.hypot(sb.view.X(q[0]) - px, sb.view.Y(q[1]) - py); if (d < bd) { bd = d; best = i; } });
    return best;
  }
  function changedPoints() { sb.pristine = false; sbCancelOpt(); }
  cv.addEventListener('pointerdown', e => {
    const [px, py] = canvasPos(e, cv), i = nearestPoint(px, py);
    if (i >= 0) { sb.drag = i; cv.setPointerCapture(e.pointerId); }
  });
  cv.addEventListener('pointermove', e => {
    const [px, py] = canvasPos(e, cv);
    if (sb.drag !== null) {
      sb.Q[sb.drag] = sb.view.inv(px, py); changedPoints(); sbCompute();
    } else {
      const i = nearestPoint(px, py);
      if (i !== sb.hover) { sb.hover = i; cv.style.cursor = i >= 0 ? 'grab' : 'default'; sbDraw(); }
    }
  });
  const endDrag = () => { if (sb.drag !== null) { sb.drag = null; sbCompute(); } };
  cv.addEventListener('pointerup', endDrag); cv.addEventListener('pointercancel', endDrag);
  cv.addEventListener('dblclick', e => {
    const [px, py] = canvasPos(e, cv), i = nearestPoint(px, py);
    if (i >= 0) {
      if (sb.Q.length <= Math.max(4, sb.p + 1)) return;
      sb.Q.splice(i, 1);
    } else {
      const P = sb.view.inv(px, py); let best = 0, bd = Infinity;
      for (let k = 0; k < sb.Q.length; k++) { const d = M.distToSegment(P, sb.Q[k], sb.Q[(k + 1) % sb.Q.length]); if (d < bd) { bd = d; best = k; } }
      sb.Q.splice(best + 1, 0, P);
    }
    changedPoints(); sb.freeU = null; sbResetLam(true); sb.hover = -1; sbCompute();
  });

  // 参数轴交互：拖 ◇
  const sc = $('sb-strip');
  function stripKnotAt(px) {
    const U = sb.method === 'free' ? sb.freeU : sb.fit && sb.fit.U; if (!U || !sb.stripGeom) return -1;
    if (!['right', 'left', 'free'].includes(sb.method)) return -1;
    let best = -1, bd = 12;
    for (let i = 1; i < U.length - 1; i++) { const d = Math.abs(sb.stripGeom.x + U[i] * sb.stripGeom.w - px); if (d < bd) { bd = d; best = i; } }
    return best;
  }
  sc.addEventListener('pointerdown', e => {
    const [px] = canvasPos(e, sc), i = stripKnotAt(px);
    if (i >= 0) { sbCancelOpt(); sb.stripDrag = i; sc.setPointerCapture(e.pointerId); sbDraw(); }
  });
  sc.addEventListener('pointermove', e => {
    if (sb.stripDrag < 0) return;
    const [px] = canvasPos(e, sc), u = (px - sb.stripGeom.x) / sb.stripGeom.w, i = sb.stripDrag;
    const tt = sb.t.concat([1]);
    if (sb.method === 'right' || sb.method === 'left') {
      const lo = sb.method === 'right' ? tt[i] : tt[i - 1], hi = sb.method === 'right' ? tt[i + 1] : tt[i];
      sb.lam[sb.method][i - 1] = Math.min(0.999, Math.max(0.001, (u - lo) / (hi - lo)));
    } else {
      const lo = sb.freeU[i - 1] + 1e-4, hi = sb.freeU[i + 1] - 1e-4;
      sb.freeU[i] = Math.min(hi, Math.max(lo, u));
    }
    sbCompute();
  });
  const endStrip = () => { if (sb.stripDrag >= 0) { sb.stripDrag = -1; sbCompute(); } };
  sc.addEventListener('pointerup', endStrip); sc.addEventListener('pointercancel', endStrip);

  // 设置
  shapeSel.addEventListener('change', () => sbLoadShape(+shapeSel.value));
  document.querySelectorAll('input[name="sb-degree"]').forEach(r => r.addEventListener('change', () => { sb.p = +r.value; sbCancelOpt(); sbResetLam(); sbCompute(); }));
  $('sb-param').addEventListener('change', e => { sb.param = e.target.value; sbCancelOpt(); sbResetLam(); sb.freeU = null; sbCompute(); });
  $('sb-method').addEventListener('change', e => { sb.method = e.target.value; sbCancelOpt(); sbCompute(); });
  $('sb-ctrl').addEventListener('change', e => { sb.showCtrl = e.target.checked; sbDraw(); });
  $('sb-half').addEventListener('click', () => { sb.lam[sb.method] = new Array(sb.Q.length - 1).fill(0.5); sbCompute(); });

  // BFGS 优化：分段运行，每帧最多算 ~30 毫秒，节点边算边动
  function sbCancelOpt() { if (sb.opt) { sb.opt = null; $('sb-progress').hidden = true; } }
  $('sb-opt').addEventListener('click', () => {
    const dir = sb.method; if (dir !== 'right' && dir !== 'left') return;
    const gen = Kn.optimizeSteps(sb.Q, sb.t, sb.p, ALPHA, BETA, dir);
    const job = { gen, dir, t0: performance.now() }; sb.opt = job;
    $('sb-progress').hidden = false; $('sb-opt').disabled = true;
    const tick = () => {
      if (sb.opt !== job) return;
      const end = performance.now() + 30; let r;
      do { r = gen.next(); } while (!r.done && performance.now() < end);
      if (r.done) {
        sb.lam[dir] = r.value.lam.slice(); sb.opt = null;
        $('sb-progress-label').textContent = `完成：F = ${r.value.F.toFixed(2)}，用时 ${((performance.now() - job.t0) / 1000).toFixed(1)} 秒（两个起点：${r.value.runs.map(x => x.F.toFixed(2)).join(' / ')}）`;
        $('sb-progress-bar').value = 1; sbCompute(); return;
      }
      const v = r.value; sb.lam[dir] = v.lam.slice();
      $('sb-progress-label').textContent = `起点 λ⁰ = ${v.start} · 第 ${v.iter} 步 · F = ${v.F.toFixed(2)}`;
      $('sb-progress-bar').value = Math.min(0.99, (v.startIndex + Math.min(1, v.iter / 180)) / v.starts);
      sbCompute(); requestAnimationFrame(tick);
    };
    requestAnimationFrame(tick);
  });

  /* =====================================================================
   * 论文复现
   * ===================================================================== */
  const pp = { shape: 'rabbit', param: 'centripetal', live: {}, job: null };
  function radios(containerId, name, items, current, onChange) {
    const box = $(containerId);
    items.forEach(([v, label]) => {
      const l = document.createElement('label');
      l.innerHTML = `<input type="radio" name="${name}" value="${v}" ${v === current ? 'checked' : ''}><span>${label}</span>`;
      l.querySelector('input').addEventListener('change', () => onChange(v));
      box.appendChild(l);
    });
  }
  radios('pp-shape', 'pp-shape', Object.keys(PT.SHAPES).map(k => [k, `${k}（p=${PT.SHAPES[k].p}）`]), pp.shape, v => { pp.shape = v; ppRender(); });
  radios('pp-param', 'pp-param', PT.PARAMS.map(k => [k, PARAM_NAMES[k]]), pp.param, v => { pp.param = v; ppRender(); });
  $('pp-legend').innerHTML = PT.METHODS.map(m => `<span><i style="background:${C[m]}"></i>${METHOD_NAMES[m]}</span>`).join('');

  const rowKey = (s, p, m) => `${s}|${p}|${m}`;
  function ppRow(shape, param, method) { return pp.live[rowKey(shape, param, method)] || resultRow(shape, param, method); }
  const rel = (a, b) => a / b - 1;

  function ppSummary() {
    if (!RES) { $('pp-summary').innerHTML = '<div><b>—</b><span>没有离线结果：先运行 node tools/run-tables.js</span></div>'; return; }
    let wF = 0, wC = 0, wW = 0, wU = 0, si = 0;
    for (const r of RES.rows) {
      const k = PT.METHODS.indexOf(r.method);
      wF = Math.max(wF, Math.abs(rel(r.F, PT.F[r.shape][r.param][k])));
      wC = Math.max(wC, Math.abs(rel(r.cond, PT.cond[r.shape][r.param][k])));
      wW = Math.max(wW, Math.abs(rel(r.method === 'shifting' ? r.WCclip : r.WC, PT.WC[r.shape][r.param][k])));
      if (r.selfIntersect === !!PT.selfIntersect[r.shape][r.param][k]) si++;
      if (r.method.startsWith('Opt')) { const fig = PF.strips[r.shape].panels[r.method + '|' + r.param].u.map(cal); wU = Math.max(wU, ...r.U.map((v, i) => Math.abs(v - fig[i]))); }
    }
    $('pp-summary').innerHTML = [
      [`${(wF * 100).toFixed(3)}%`, '48 个能量 F 和论文表 4 的最大差'],
      [`${(wC * 100).toFixed(3)}%`, '48 个条件数 κ₂ 和论文表 3 的最大差'],
      [wU.toExponential(1), '24 组 Opt 节点位置和论文图 5–8 的最大差（图的读数精度约 2e-5）'],
      [`${(wW * 100).toFixed(2)}%`, '48 个 WC 和论文表 5 的最大差（平移法按论文的算法）'],
      [`${si} / 48`, '自相交和论文正文的说法一致'],
    ].map(([b, s]) => `<div><b>${b}</b><span>${s}</span></div>`).join('');
  }

  function ppRender() {
    if (active !== 'paper') return;
    const shape = pp.shape, param = pp.param, Q = PF.fig4[shape].points;
    const rows = PT.METHODS.map(m => ppRow(shape, param, m));
    // 曲线
    { const { ctx, w, h } = Rd.setup($('pp-curves')); const view = Rd.makeView([Q], w, h, 22);
      Rd.drawScene(ctx, view, { Q, polygon: true, small: true, curves: rows.filter(Boolean).map(r => ({ fit: r, color: C[r.method], width: 1.6, samples: 1200 })) }); }
    // 位置条
    { const { ctx, w, h } = Rd.setup($('pp-strips')); const gap = h / 4;
      rows.forEach((r, i) => { if (r) Rd.drawStrip(ctx, { x: 70, w: w - 90, y: gap * (i + 0.5), t: r.t, U: r.U, color: C[r.method], label: METHOD_NAMES[r.method], tickLabels: i === 3 }); }); }
    // 表
    const body = $('pp-table').querySelector('tbody'); body.innerHTML = '';
    const dcls = d => Math.abs(d) < 0.001 ? 'd-good' : Math.abs(d) < 0.01 ? 'd-mid' : 'd-bad';
    const pct = d => (d >= 0 ? '+' : '') + (d * 100).toFixed(2) + '%';
    for (const prm of PT.PARAMS) for (const m of PT.METHODS) {
      const r = ppRow(shape, prm, m), k = PT.METHODS.indexOf(m); if (!r) continue;
      const pc = PT.cond[shape][prm][k], pF = PT.F[shape][prm][k], pW = PT.WC[shape][prm][k], pS = !!PT.selfIntersect[shape][prm][k];
      const wcOurs = m === 'shifting' ? r.WCclip : r.WC, dF = rel(r.F, pF), dW = rel(wcOurs, pW);
      const tr = document.createElement('tr'); if (pp.live[rowKey(shape, prm, m)]) tr.className = 'live';
      if (prm === param) tr.style.fontWeight = '700';
      tr.innerHTML = `<td>${PARAM_NAMES[prm]}</td><td class="method" style="color:${C[m]}">${METHOD_NAMES[m]}${pp.live[rowKey(shape, prm, m)] ? ' · 浏览器实算' : ''}</td>
        <td>${fmt(r.cond, 3)}</td><td>${fmt(pc, 3)}</td><td>${fmt(r.F, 2)}</td><td>${fmt(pF, 2)}</td><td class="${dcls(dF)}">${pct(dF)}</td>
        <td>${m === 'shifting' ? `${fmt(r.WC, 4)} (${fmt(r.WCclip, 4)})` : fmt(r.WC, 4)}</td><td>${fmt(pW, 4)}</td><td class="${dcls(dW)}">${pct(dW)}</td>
        <td>${r.selfIntersect ? '有' : '无'}${r.selfIntersect === pS ? ' ✓' : ` ✗（论文${pS ? '有' : '无'}）`}</td>`;
      body.appendChild(tr);
    }
    // λ 图
    const series = [], legend = [];
    const pcol = { chord: C['Opt-R'], centripetal: C['Opt-L'], fang2013: C.shifting };
    for (const prm of PT.PARAMS) for (const m of ['Opt-R', 'Opt-L']) {
      const r = ppRow(shape, prm, m); if (!r || !r.lam) continue;
      series.push({ color: pcol[prm], ys: r.lam, dash: m === 'Opt-L' ? [5, 4] : [], dots: true, width: prm === param ? 2.4 : 1.3 });
    }
    PT.PARAMS.forEach(prm => legend.push(`<span><i style="background:${pcol[prm]}"></i>${PARAM_NAMES[prm]}</span>`));
    legend.push('<span>实线 Opt-R · 虚线 Opt-L</span>');
    $('lam-legend').innerHTML = legend.join('');
    { const { ctx, w, h } = Rd.setup($('pp-lambda'));
      Rd.drawLines(ctx, w, h, series, { ymin: 0, ymax: 1, yticks: [0, 0.25, 0.5, 0.75, 1], x0: 1, xlabel: '数据点下标 i' }); }
    $('pp-run').disabled = !!pp.job;
  }

  $('pp-run').addEventListener('click', () => {
    const shape = pp.shape, param = pp.param, Q = PF.fig4[shape].points, p = PT.SHAPES[shape].p;
    const t = Kn.parametrize(Q, param);
    const methods = ['Opt-R', 'Opt-L'];
    const job = { k: 0, gen: null, t0: performance.now(), tm: 0 }; pp.job = job; $('pp-run').disabled = true;
    const tick = () => {
      if (pp.job !== job) return;
      if (!job.gen) { job.gen = Kn.optimizeSteps(Q, t, p, ALPHA, BETA, methods[job.k] === 'Opt-R' ? 'right' : 'left'); job.tm = performance.now(); }
      const end = performance.now() + 40; let r;
      do { r = job.gen.next(); } while (!r.done && performance.now() < end);
      if (!r.done) {
        const v = r.value;
        $('pp-progress-label').textContent = `${shape} · ${PARAM_NAMES[param]} · ${methods[job.k]} · 起点 λ⁰ = ${v.start} · 第 ${v.iter} 步 · F = ${v.F.toFixed(2)}`;
        $('pp-progress').value = (job.k + (v.startIndex + Math.min(1, v.iter / 200)) / v.starts) / methods.length;
        requestAnimationFrame(tick); return;
      }
      const f = r.value, ms = performance.now() - job.tm;
      const fc = Kn.fitInterlaced(Q, t, p, ALPHA, BETA, f.lam, methods[job.k] === 'Opt-R' ? 'right' : 'left', { cond: true });
      const w = M.wc(f, Q), si = M.selfIntersects(f, { samples: 3000 });
      pp.live[rowKey(shape, param, methods[job.k])] = { shape, p, param, method: methods[job.k], F: f.F, cond: fc.cond, WC: w.WC, WCclip: w.WC, selfIntersect: si, ms, t: f.t, U: f.U, lam: f.lam, P: f.P };
      job.k++; job.gen = null;
      if (job.k < methods.length) { requestAnimationFrame(tick); return; }
      pp.job = null; $('pp-progress').value = 1;
      $('pp-progress-label').textContent = `浏览器实算完成：用时 ${((performance.now() - job.t0) / 1000).toFixed(1)} 秒（论文用 C / Wolfram，每组约 0.07 秒）。表里标「浏览器实算」的行是这次的结果。`;
      ppRender();
    };
    requestAnimationFrame(tick);
  });

  /* =====================================================================
   * 两个反例
   * ===================================================================== */
  const cb = { delta: 0, curve: null };
  const UB = Array.from({ length: 13 }, (_, j) => j / 12);
  const tB = d => Array.from({ length: 12 }, (_, j) => (j + d) / 12);
  function condB(d) { return S.cond2(S.collocation(UB, 2, tB(d))); }
  $('cb-delta').addEventListener('input', e => { cb.delta = +e.target.value; $('cb-delta-out').textContent = cb.delta.toFixed(2); cbDraw(); });

  function cbDraw() {
    if (active !== 'counter') return;
    // 附录 B
    { const { ctx, w } = Rd.setup($('cb-strip')); Rd.drawStrip(ctx, { x: 60, w: w - 80, y: 40, t: tB(cb.delta), U: UB, color: C['Opt-L'], label: 'p = 2', tickLabels: true, bad: cb.delta === 0 }); }
    if (!cb.curve) { cb.curve = []; for (let k = 0; k <= 200; k++) { const c = condB(k / 200); cb.curve.push(Math.min(16, Math.log10(c))); } }
    { const { ctx, w, h } = Rd.setup($('cb-cond'));
      const g = Rd.drawLines(ctx, w, h, [{ color: C['Opt-R'], ys: cb.curve, width: 2 }], { ymin: 0, ymax: 16, yticks: [0, 4, 8, 12, 16], yfmt: v => '1e' + v, x0: 0, xlabel: '' });
      // x 轴按 δ 标
      ctx.fillStyle = '#fff'; ctx.fillRect(g.pad.l - 4, g.pad.t + g.H + 4, g.W + 8, 14);
      ctx.fillStyle = C.muted; ctx.font = '11px Consolas, monospace'; ctx.textAlign = 'center'; ctx.textBaseline = 'top';
      [0, 0.25, 0.5, 0.75, 1].forEach(v => ctx.fillText('δ=' + v, g.X(v * 200), g.pad.t + g.H + 6));
      const x = g.X(cb.delta * 200); ctx.strokeStyle = C.ink; ctx.setLineDash([3, 3]); ctx.beginPath(); ctx.moveTo(x, g.pad.t); ctx.lineTo(x, g.pad.t + g.H); ctx.stroke(); ctx.setLineDash([]);
      ctx.textAlign = 'left'; ctx.fillStyle = C.muted; ctx.fillText('条件数 κ₂（对数）', g.pad.l + 6, g.pad.t + 2); }
    const N = S.collocation(UB, 2, tB(cb.delta)), c = S.cond2(N);
    let alt = 0; for (const row of N) { let s = 0; row.forEach((v, j) => { s += v * (j % 2 ? -1 : 1); }); alt = Math.max(alt, Math.abs(s)); }
    $('cb-verdict').innerHTML = (c > 1e10 || alt < 1e-14)
      ? `<span class="bad">δ = ${cb.delta.toFixed(2)}：矩阵奇异</span>（κ₂ ${c === Infinity ? '= ∞' : '≈ ' + c.toExponential(1)}，交替向量被每一行消成 ${alt.toExponential(0)}）。参数和节点重合，不是论文的交错条件。`
      : `<span class="ok">δ = ${cb.delta.toFixed(2)}：可逆</span>，κ₂ = ${c.toFixed(3)}。每两个 ● 之间恰好一个 ◇。`;
    // 附录 C
    const t = [0, 2, 4, 13, 15, 17, 19, 21, 23, 25, 27, 29].map(v => v / 31), s = Kn.shiftingKnots(t);
    { const { ctx, w } = Rd.setup($('cc-strip')); Rd.drawStrip(ctx, { x: 60, w: w - 80, y: 40, t: s.t, U: s.U, color: C.shifting, label: '平移法', tickLabels: true }); }
    const NC = S.collocation(s.U, 2, s.t), row = NC[2], cc = S.cond2(NC);
    { const { ctx, w, h } = Rd.setup($('cc-row'));
      const pad = { l: 44, r: 16, t: 16, b: 34 }, W = w - pad.l - pad.r, H = h - pad.t - pad.b, Y = v => pad.t + H - v / 0.6 * H;
      ctx.strokeStyle = C.grid; ctx.fillStyle = C.muted; ctx.font = '11px Consolas, monospace'; ctx.textAlign = 'right'; ctx.textBaseline = 'middle';
      [0, 0.2, 0.4, 0.6].forEach(v => { ctx.beginPath(); ctx.moveTo(pad.l, Y(v)); ctx.lineTo(pad.l + W, Y(v)); ctx.stroke(); ctx.fillText(v.toFixed(1), pad.l - 6, Y(v)); });
      const bw = W / 12;
      row.forEach((v, j) => {
        ctx.fillStyle = v > 1e-12 ? C.shifting : '#cfd8dd';
        ctx.fillRect(pad.l + j * bw + bw * 0.18, Y(v), bw * 0.64, Math.max(1, Y(0) - Y(v)));
        ctx.fillStyle = C.muted; ctx.textAlign = 'center'; ctx.textBaseline = 'top'; ctx.fillText('P' + j, pad.l + (j + 0.5) * bw, pad.t + H + 6);
        if (v > 1e-12) { ctx.fillStyle = C.ink; ctx.textBaseline = 'bottom'; ctx.fillText(String(Math.round(v * 605)), pad.l + (j + 0.5) * bw, Y(v) - 3); }
      });
      ctx.strokeStyle = C['Opt-R']; ctx.setLineDash([6, 4]); ctx.beginPath(); ctx.moveTo(pad.l, Y(0.5)); ctx.lineTo(pad.l + W, Y(0.5)); ctx.stroke(); ctx.setLineDash([]);
      ctx.fillStyle = C['Opt-R']; ctx.textAlign = 'right'; ctx.textBaseline = 'bottom'; ctx.fillText('½：对角占优需要有一个元素超过它', pad.l + W, Y(0.5) - 3); }
    $('cc-verdict').innerHTML = `第 3 行三个非零元素都 < ½ → <span class="bad">不可能对角占优</span>；但矩阵<span class="ok">可逆</span>，κ₂ = ${cc.toFixed(4)}（论文 ≈ 3.09）。节点满足左交错：${s.U.slice(1, -1).every((u, i) => s.t[i] < u && u < s.t[i + 1]) ? '✓' : '✗'}。`;
  }

  /* ---------------- 启动 ---------------- */
  ppSummary();
  sbLoadShape(0);
  window.__bsplineDebug = { sb, pp };
  window.__bsplineReady = true;
})();
