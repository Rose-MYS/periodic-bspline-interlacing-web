// N 模块：离线算论文表 3–5 的全部 48 组，写 data/results.json 和 data/results.js
// 用法：node tools/run-tables.js   （单进程，约 3 分钟）
const path = require('path');
const fs = require('fs');
const R = path.join(__dirname, '..');
const Kn = require(path.join(R, 'src', 'knots.js'));
const M = require(path.join(R, 'src', 'metrics.js'));
const PF = require(path.join(R, 'data', 'paper-figures.js'));
const PT = require(path.join(R, 'data', 'paper-tables.js'));

const rows = [];
const t00 = Date.now();
for (const [shape, info] of Object.entries(PT.SHAPES)) {
  const Q = PF.fig4[shape].points;
  for (const param of PT.PARAMS) {
    for (const method of PT.METHODS) {
      const t0 = process.hrtime.bigint();
      const fit = Kn.fit(Q, { p: info.p, method, param, alpha: PT.alpha, beta: PT.beta });
      const ms = Number(process.hrtime.bigint() - t0) / 1e6;
      // 条件数单独算（不计入耗时）；Opt 不重跑优化，直接用最优 λ
      const cond = fit.lam
        ? Kn.fitInterlaced(Q, fit.t, info.p, PT.alpha, PT.beta, fit.lam, method === 'Opt-R' ? 'right' : 'left', { cond: true }).cond
        : Kn.fit(Q, { p: info.p, method, param, alpha: PT.alpha, beta: PT.beta, cond: true }).cond;
      const w = M.wc(fit, Q);
      const wPaperStyle = M.wc(fit, Q, { clipAtOne: true });
      const si = M.selfIntersects(fit, { samples: 3000 });
      rows.push({ shape, p: info.p, param, method, F: fit.F, cond, WC: w.WC, WCclip: wPaperStyle.WC, selfIntersect: si, ms,
        t: fit.t, U: fit.U, lam: fit.lam || null, P: fit.P.map(q => [q[0], q[1]]), runs: fit.runs || null });
      const k = PT.METHODS.indexOf(method);
      console.log(shape.padEnd(8), param.padEnd(12), method.padEnd(9),
        'F', fit.F.toFixed(2).padStart(8), '/', PT.F[shape][param][k].toFixed(2).padStart(8),
        ' cond', cond.toFixed(3).padStart(7), '/', PT.cond[shape][param][k].toFixed(3).padStart(7),
        ' WC', w.WC.toFixed(4), wPaperStyle.WC.toFixed(4), '/', PT.WC[shape][param][k].toFixed(4),
        ' self', si ? 'Y' : '-', '/', PT.selfIntersect[shape][param][k] ? 'Y' : '-', ' ', ms.toFixed(1), 'ms');
    }
  }
}
const out = { generated: new Date().toISOString(), alpha: PT.alpha, beta: PT.beta, seconds: (Date.now() - t00) / 1000, rows };
fs.writeFileSync(path.join(R, 'data', 'results.json'), JSON.stringify(out, null, 1));
fs.writeFileSync(path.join(R, 'data', 'results.js'), 'globalThis.BSPLINE_RESULTS = ' + JSON.stringify(out) + ';\nif (typeof module !== "undefined") module.exports = globalThis.BSPLINE_RESULTS;\n');
console.log('done in', out.seconds, 's');
