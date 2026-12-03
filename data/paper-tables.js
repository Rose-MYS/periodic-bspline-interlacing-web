/* 论文 arXiv:2611.30717v2 表 3–6 的数字（从 PDF 文字手抄，2026-12-03 claude-host 抄写并逐行核对）。
 * 取值：PAPER_TABLES.F[形状][参数化] = [Opt-R, Opt-L, shifting, energy]。
 * PDF 文字提取时 octopus、giraffe、fingers 有几行错位，已按表格版式还原（见 工作文件/论文拆解_v1.md）。 */
(function (root) {
  const METHODS = ['Opt-R', 'Opt-L', 'shifting', 'energy'];
  const PARAMS = ['chord', 'centripetal', 'fang2013'];
  const SHAPES = { rabbit: { p: 2, n: 19 }, octopus: { p: 4, n: 20 }, giraffe: { p: 2, n: 27 }, fingers: { p: 4, n: 20 } };
  const cond = { // 表 3：κ₂(N_per)
    rabbit: { chord: [4.047, 3.032, 3.085, 3.083], centripetal: [3.363, 2.670, 2.178, 2.166], fang2013: [3.359, 2.683, 2.177, 2.164] },
    octopus: { chord: [5.494, 5.501, 5.353, 5.029], centripetal: [5.104, 5.121, 4.913, 4.756], fang2013: [5.100, 5.119, 4.911, 4.756] },
    giraffe: { chord: [5.711, 6.141, 5.620, 5.554], centripetal: [2.566, 2.921, 2.575, 2.554], fang2013: [2.581, 2.928, 2.587, 2.567] },
    fingers: { chord: [11.976, 11.980, 14.621, 14.536], centripetal: [6.410, 6.425, 6.292, 6.260], fang2013: [6.445, 6.460, 6.381, 6.352] },
  };
  const F = { // 表 4：能量 F
    rabbit: { chord: [1596.75, 1629.96, 1528.57, 1527.37], centripetal: [1267.69, 1307.49, 1223.13, 1222.10], fang2013: [1275.51, 1316.00, 1231.26, 1230.23] },
    octopus: { chord: [3200.07, 3200.19, 3217.09, 3216.40], centripetal: [3162.78, 3163.22, 3173.47, 3172.51], fang2013: [3167.21, 3167.65, 3177.92, 3176.95] },
    giraffe: { chord: [8050.14, 8533.88, 8086.63, 8052.81], centripetal: [5436.89, 5569.42, 5451.19, 5444.96], fang2013: [5527.27, 5660.93, 5540.95, 5534.66] },
    fingers: { chord: [4168.82, 4168.93, 4274.76, 4262.40], centripetal: [3548.07, 3550.83, 3548.27, 3546.75], fang2013: [3579.00, 3581.66, 3578.81, 3577.24] },
  };
  const WC = { // 表 5：Fang–Hung 指标
    rabbit: { chord: [0.5560, 0.5241, 0.4371, 0.4807], centripetal: [0.5004, 0.4710, 0.4062, 0.4612], fang2013: [0.5072, 0.4706, 0.4049, 0.4630] },
    octopus: { chord: [2.0718, 2.0739, 1.8873, 1.9331], centripetal: [2.1914, 2.1944, 1.9398, 1.9842], fang2013: [2.1706, 2.1736, 1.9344, 1.9782] },
    giraffe: { chord: [0.5485, 0.5880, 0.5350, 0.5367], centripetal: [0.4995, 0.5237, 0.4811, 0.4820], fang2013: [0.4947, 0.5206, 0.4777, 0.4788] },
    fingers: { chord: [5.2360, 5.2367, 10.7566, 10.6820], centripetal: [3.6007, 3.6640, 2.5748, 2.6031], fang2013: [3.4824, 3.5433, 2.5384, 2.5664] },
  };
  const ms = { // 表 6：耗时（毫秒，作者的 C / Wolfram 实现）
    rabbit: { chord: [75.18, 78.69, 0.32, 0.73], centripetal: [69.09, 81.86, 0.15, 0.34], fang2013: [76.89, 75.36, 0.20, 0.40] },
    octopus: { chord: [68.73, 69.40, 0.22, 0.50], centripetal: [74.73, 64.07, 0.61, 0.72], fang2013: [68.04, 71.08, 0.20, 0.83] },
    giraffe: { chord: [74.06, 83.87, 0.20, 0.66], centripetal: [86.74, 68.62, 0.24, 0.54], fang2013: [67.21, 72.08, 0.25, 0.55] },
    fingers: { chord: [84.94, 72.80, 0.20, 0.50], centripetal: [76.06, 73.84, 0.40, 0.92], fang2013: [97.70, 93.34, 0.27, 0.53] },
  };
  // 正文第 6.2 节：octopus chord 下平移法、能量法自相交；fingers chord 下四种都自相交（表 5 的记号在 PDF 文字里丢了）
  const selfIntersect = {
    rabbit: { chord: [0, 0, 0, 0], centripetal: [0, 0, 0, 0], fang2013: [0, 0, 0, 0] },
    octopus: { chord: [0, 0, 1, 1], centripetal: [0, 0, 0, 0], fang2013: [0, 0, 0, 0] },
    giraffe: { chord: [0, 0, 0, 0], centripetal: [0, 0, 0, 0], fang2013: [0, 0, 0, 0] },
    fingers: { chord: [1, 1, 1, 1], centripetal: [0, 0, 0, 0], fang2013: [0, 0, 0, 0] },
  };
  const T = { METHODS, PARAMS, SHAPES, cond, F, WC, ms, selfIntersect, alpha: 1, beta: 0.2 };
  root.PAPER_TABLES = T;
  if (typeof module !== 'undefined' && module.exports) module.exports = T;
})(typeof globalThis !== 'undefined' ? globalThis : this);
