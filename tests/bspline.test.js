// X 模块：node tests/bspline.test.js
const path = require('path');
const R = path.join(__dirname, '..');
const S = require(path.join(R, 'src', 'bspline.js'));
const Kn = require(path.join(R, 'src', 'knots.js'));
const M = require(path.join(R, 'src', 'metrics.js'));
const PF = require(path.join(R, 'data', 'paper-figures.js'));
const PT = require(path.join(R, 'data', 'paper-tables.js'));
let RES = null;
try { RES = require(path.join(R, 'data', 'results.js')); } catch (e) { /* 还没跑离线脚本 */ }

let pass = 0, fail = 0;
function test(name, fn) {
  const t0 = Date.now();
  try { const note = fn(); pass++; console.log(`✓ ${name}${note ? '  — ' + note : ''}  (${Date.now() - t0} ms)`); }
  catch (e) { fail++; console.log(`✗ ${name}\n    ${e.message}`); }
}
function assert(c, msg) { if (!c) throw new Error(msg || 'assertion failed'); }
function rng(seed) { let s = seed >>> 0; return () => { s = (s * 1664525 + 1013904223) >>> 0; return s / 4294967296; }; }
function randomIncreasing(r, count) { // 0 = x0 < … < x_{count-1} < 1，间距差别很大
  const w = []; for (let i = 0; i < count; i++) w.push(0.05 + Math.pow(r(), 3) * 5);
  const tot = w.reduce((a, b) => a + b, 0), x = [0];
  for (let i = 0; i < count - 1; i++) x.push(x[i] + w[i] / tot);
  return x;
}
const cal = v => -0.01 + 1.02 * v; // 图 5–8 位置条的轴覆盖 [−0.01, 1.01]
const relErr = (a, b) => Math.abs(a / b - 1);

test('周期基函数单位分解：Σ N̄_j(u) = 1，p = 1…6', () => {
  const r = rng(1);
  for (let p = 1; p <= 6; p++) for (let trial = 0; trial < 20; trial++) {
    const m = p + 1 + Math.floor(r() * 10), U = randomIncreasing(r, m).concat([1]);
    for (let k = 0; k < 30; k++) {
      const b = S.basisDers(U, p, r(), 0); const s = b.ders[0].reduce((a, v) => a + v, 0);
      assert(Math.abs(s - 1) < 1e-12, `p=${p} 和为 ${s}`);
    }
  }
});

test('曲线一阶、二阶导数和差分一致', () => {
  const r = rng(2);
  for (const p of [2, 4]) {
    const m = 9, U = randomIncreasing(r, m).concat([1]), P = Array.from({ length: m }, () => [r(), r()]);
    for (let k = 0; k < 20; k++) {
      const u = r(), h = 1e-5;
      const [c, d1, d2] = S.evalCurve(U, p, P, u), cp = S.evalCurve(U, p, P, u + h), cm = S.evalCurve(U, p, P, u - h);
      for (let a = 0; a < 2; a++) {
        assert(Math.abs((cp[0][a] - cm[0][a]) / (2 * h) - d1[a]) < 1e-4 * (1 + Math.abs(d1[a])), 'C′ 不对');
        assert(Math.abs((cp[1][a] - cm[1][a]) / (2 * h) - d2[a]) < 1e-3 * (1 + Math.abs(d2[a])), 'C″ 不对');
      }
    }
  }
});

test('刚度矩阵：能量 = 数值积分 α∫|C′|² + β∫|C″|²', () => {
  const r = rng(3), p = 4, m = 8, U = randomIncreasing(r, m).concat([1]), P = Array.from({ length: m }, () => [r(), r()]);
  const K = S.stiffness(U, p, 1, 0.2), F = S.energyOf(K, P);
  let I = 0; const N = 200000;
  for (let k = 0; k < N; k++) { const [, d1, d2] = S.evalCurve(U, p, P, (k + 0.5) / N); I += (d1[0] ** 2 + d1[1] ** 2 + 0.2 * (d2[0] ** 2 + d2[1] ** 2)) / N; }
  assert(relErr(F, I) < 1e-6, `F=${F} 积分=${I}`);
  return `F = ${F.toFixed(4)}`;
});

test('定理 1 / 推论 1：随机交错节点全部可逆（p = 2、4、6，奇偶点数，右 / 左各 1000 次）', () => {
  const r = rng(20261203); let worst = 0, count = 0;
  for (const p of [2, 4, 6]) for (const dir of ['right', 'left']) for (let trial = 0; trial < 1000; trial++) {
    const n1 = p + 1 + Math.floor(r() * 25), t = randomIncreasing(r, n1);
    const lam = t.slice(1).map(() => 0.001 + 0.998 * r());
    const U = Kn.interlacedKnots(t, lam, dir);
    assert(Kn.isInterlaced(t, U, dir), '交错检查没通过');
    const c = S.cond2(S.collocation(U, p, t));
    assert(isFinite(c) && c < 1e10, `p=${p} ${dir} n+1=${n1} κ₂=${c}`);
    worst = Math.max(worst, c); count++;
  }
  return `${count} 个，最大 κ₂ = ${worst.toExponential(2)}`;
});

test('附录 B：均匀节点的三个反例矩阵奇异', () => {
  const U = Array.from({ length: 13 }, (_, j) => j / 12);
  const cases = [[1, j => (j + 0.5) / 12], [3, j => (j + 0.5) / 12], [2, j => j / 12]];
  const out = [];
  for (const [p, tf] of cases) {
    const t = Array.from({ length: 12 }, (_, j) => tf(j));
    const N = S.collocation(U, p, t), c = S.cond2(N);
    // 交替向量 (1,−1,…) 被每一行消掉（精确奇异）；κ₂ 经 AᵀA 计算，浮点下最多到 ~1e8 量级
    let maxRes = 0;
    for (const row of N) { let s = 0; row.forEach((v, j) => { s += v * (j % 2 ? -1 : 1); }); maxRes = Math.max(maxRes, Math.abs(s)); }
    assert(maxRes < 1e-14 && c > 1e7, `p=${p} 残差 ${maxRes} κ₂ ${c}`);
    out.push(`p=${p} κ₂=${c === Infinity ? '∞' : c.toExponential(1)}`);
  }
  return out.join('，');
});

test('附录 C：平移法那一行 = (297, 298, 10)/605，没有元素 > 1/2，但 κ₂ ≈ 3.09', () => {
  const t = [0, 2, 4, 13, 15, 17, 19, 21, 23, 25, 27, 29].map(v => v / 31);
  const s = Kn.shiftingKnots(t);
  const expectT = [1, 3, 5, 14, 16, 18, 20, 22, 24, 26, 28, 30].map(v => v / 31);
  const expectU = [0, 2 / 31, 4 / 31, 19 / 62, 15 / 31, 17 / 31, 19 / 31, 21 / 31, 23 / 31, 25 / 31, 27 / 31, 29 / 31, 1];
  s.t.forEach((v, i) => assert(Math.abs(v - expectT[i]) < 1e-15, '平移参数不对'));
  s.U.forEach((v, i) => assert(Math.abs(v - expectU[i]) < 1e-15, '节点不对'));
  const N = S.collocation(s.U, 2, s.t);
  const row = N[2].filter(v => v > 1e-15).map(v => v * 605);
  const want = [297, 298, 10];
  assert(row.length === 3 && row.every((v, i) => Math.abs(v - want[i]) < 1e-9), `第 3 行 ×605 = ${row}`);
  const c = S.cond2(N);
  assert(Math.abs(c - 3.09) < 0.005, `κ₂ = ${c}`);
  return `κ₂ = ${c.toFixed(4)}`;
});

test('平移法满足左交错（t̃_{i−1} < u_i < t̃_i）', () => {
  const r = rng(5);
  for (let k = 0; k < 200; k++) {
    const t = randomIncreasing(r, 5 + Math.floor(r() * 30)), s = Kn.shiftingKnots(t);
    for (let i = 1; i < t.length; i++) assert(s.t[i - 1] < s.U[i] && s.U[i] < s.t[i], '不交错');
  }
});

test('能量法：插值约束成立，多出一个控制点', () => {
  const Q = PF.fig4.rabbit.points, f = Kn.fit(Q, { p: 2, method: 'energy', param: 'chord' });
  assert(f.P.length === Q.length + 1, '控制点个数');
  for (let i = 0; i < Q.length; i++) { const c = S.evalCurve(f.U, 2, f.P, f.t[i])[0]; assert(Math.hypot(c[0] - Q[i][0], c[1] - Q[i][1]) < 1e-10, '没穿过数据点'); }
});

test('数据：四个形状的点数、首末点标记、包围盒对角线 = 1', () => {
  for (const [name, info] of Object.entries(PT.SHAPES)) {
    const s = PF.fig4[name]; assert(s.points.length === info.n && s.first_last_markers_match, name);
    const xs = s.points.map(p => p[0]), ys = s.points.map(p => p[1]);
    const d = Math.hypot(Math.max(...xs) - Math.min(...xs), Math.max(...ys) - Math.min(...ys));
    assert(Math.abs(d - 1) < 1e-6, `${name} 对角线 ${d}`);
  }
});

test('三种参数化和论文图 5–8 底部的参数条一致（读数精度 ~2e-5）', () => {
  let worst = 0;
  for (const name of Object.keys(PT.SHAPES)) for (const param of PT.PARAMS) {
    const t = Kn.parametrize(PF.fig4[name].points, param), fig = PF.strips[name].panels['Opt-R|' + param].t.map(cal);
    const e = Math.max(...t.map((v, i) => Math.abs(v - fig[i]))); worst = Math.max(worst, e);
    assert(e < 5e-5, `${name} ${param} 差 ${e}`);
  }
  return `最大差 ${worst.toExponential(1)}`;
});

test('平移法、能量法的 F 和 κ₂ 与论文表 3、表 4 一致（相对误差 < 0.05%）', () => {
  let worstF = 0, worstC = 0;
  for (const [name, info] of Object.entries(PT.SHAPES)) for (const param of PT.PARAMS) for (const method of ['shifting', 'energy']) {
    const k = PT.METHODS.indexOf(method), f = Kn.fit(PF.fig4[name].points, { p: info.p, method, param, cond: true });
    const eF = relErr(f.F, PT.F[name][param][k]), eC = relErr(f.cond, PT.cond[name][param][k]);
    worstF = Math.max(worstF, eF); worstC = Math.max(worstC, eC);
    assert(eF < 5e-4 && eC < 5e-4, `${name} ${param} ${method}: F ${f.F} vs ${PT.F[name][param][k]}, κ ${f.cond} vs ${PT.cond[name][param][k]}`);
  }
  return `F 最大 ${(worstF * 100).toFixed(3)}%，κ₂ 最大 ${(worstC * 100).toFixed(3)}%`;
});

test('Opt-R（rabbit、向心）现场优化：λ 在 (0,1)、能量不高于起点、节点和图 5 一致', () => {
  const Q = PF.fig4.rabbit.points, f = Kn.fit(Q, { p: 2, method: 'Opt-R', param: 'centripetal' });
  assert(f.lam.every(l => l > 0 && l < 1) && Kn.isInterlaced(f.t, f.U, 'right'), 'λ 越界');
  const f0 = Kn.fitInterlaced(Q, f.t, 2, 1, 0.2, f.lam.map(() => 0.5), 'right');
  assert(f.F <= f0.F, 'F 比起点还大');
  const fig = PF.strips.rabbit.panels['Opt-R|centripetal'].u.map(cal);
  const e = Math.max(...f.U.map((v, i) => Math.abs(v - fig[i])));
  assert(e < 5e-5, `节点差 ${e}`);
  assert(relErr(f.F, PT.F.rabbit.centripetal[0]) < 2e-4, `F ${f.F}`);
  return `F = ${f.F.toFixed(2)}（论文 ${PT.F.rabbit.centripetal[0]}），节点最大差 ${e.toExponential(1)}`;
});

if (RES) {
  test('离线结果：24 组 Opt 的节点和论文图 5–8 一致、F 和 κ₂ 和表 3、4 一致', () => {
    let wu = 0, wF = 0, wC = 0;
    for (const r of RES.rows) {
      const k = PT.METHODS.indexOf(r.method);
      wF = Math.max(wF, relErr(r.F, PT.F[r.shape][r.param][k])); wC = Math.max(wC, relErr(r.cond, PT.cond[r.shape][r.param][k]));
      if (r.method.startsWith('Opt')) {
        const fig = PF.strips[r.shape].panels[r.method + '|' + r.param].u.map(cal);
        wu = Math.max(wu, Math.max(...r.U.map((v, i) => Math.abs(v - fig[i]))));
      }
    }
    assert(wu < 5e-5 && wF < 2e-4 && wC < 5e-4, `节点 ${wu} F ${wF} κ ${wC}`);
    return `节点最大差 ${wu.toExponential(1)}，F 最大 ${(wF * 100).toFixed(3)}%，κ₂ 最大 ${(wC * 100).toFixed(3)}%`;
  });

  test('离线结果：WC 和表 5（平移法按「最后一段截到 u=1」）相差 < 1%；自相交和正文一致', () => {
    let worst = 0;
    for (const r of RES.rows) {
      const k = PT.METHODS.indexOf(r.method), paper = PT.WC[r.shape][r.param][k];
      const ours = r.method === 'shifting' ? r.WCclip : r.WC;
      worst = Math.max(worst, relErr(ours, paper));
      assert(relErr(ours, paper) < 0.01, `${r.shape} ${r.param} ${r.method}: ${ours} vs ${paper}`);
      assert(r.selfIntersect === !!PT.selfIntersect[r.shape][r.param][k], `${r.shape} ${r.param} ${r.method} 自相交不一致`);
    }
    return `最大 ${(worst * 100).toFixed(2)}%`;
  });
} else console.log('（没有 data/results.js，跳过离线结果的两条测试：先跑 node tools/run-tables.js）');

console.log(`\n${pass} 通过，${fail} 失败`);
process.exit(fail ? 1 : 0);
