# 闭合 B 样条的交错节点 · 网页复现

**在线试玩：<https://rose-mys.github.io/periodic-bspline-interlacing-web/>**

复现论文 *Fairness-optimized interlacing knots for even-degree periodic B-spline interpolation*（Tang & Zhao，[arXiv:2611.30717](https://arxiv.org/abs/2611.30717)，2026-11-24）。作者没有公开代码，也没有给数据坐标表；论文的图是矢量图，这里的数据点和节点位置是从论文 PDF 里直接读出来的（精度约 10⁻⁵），所以能逐个数字对照论文。纯 HTML + JavaScript，不用装任何东西，下载后双击 `index.html` 也能打开。

![论文复现页截图](docs/screenshot-paper.png)

## 论文在做什么

给一圈点，要画一条光滑的闭合曲线把它们都穿起来。曲线由一段段拼成，「接缝」叫节点。论文证明：偶数次（2、4、6…）时，**只要节点和数据点的参数一个隔一个地交错，插值方程组就一定有唯一解**。然后把每个节点在自己区间里的位置 λ 当旋钮，用 BFGS 让曲线的能量 F = ∫|C′|² + 0.2∫|C″|² 最小，得到 Opt-R / Opt-L，和老办法平移法、能量法比较。

## 和论文对得上吗

| 论文 | 内容 | 我们 |
|---|---|---|
| 表 4 | 能量 F，4 形状 × 3 参数化 × 4 办法 = 48 个 | 最大差 **0.011%** |
| 表 3 | 条件数 κ₂，48 个 | 最大差 **0.032%** |
| 图 5–8 | 24 组优化出的节点位置 | 最大差 **2.7×10⁻⁵**（图的读数精度） |
| 表 5 | 质量指标 WC，48 个 | 最大差 **0.74%**（平移法按论文的算法，见下） |
| 正文 | 哪些曲线自相交 | 48 / 48 一致 |
| 附录 B、C | 两个反例 | 逐个复现 |

![48 组相对差](docs/diff-vs-paper.png)

复现中发现的两处问题：

1. **表 5 平移法那一列少算了一截。** 平移法的最后一段参数区间跨过 u = 1；论文只算到 u = 1。按定义完整算，兔子形状的 WC 高 14–20%；按论文的方式截断，则对到小数点后第 4 位（例：0.4062 vs 论文 0.4062）。
2. **正文对图 9 的描述和图不符。** 正文说长颈鹿的 λ「几乎铺满 [0, 1]」，但图 9（和我们算的 λ 重合）里长颈鹿最集中（0.02–0.63），其他三个形状反而有 λ 被推到 0 附近。

fang2013 参数化的原文没拿到，按 Fang 2017 的转述实现；转述有两种读法，用论文图 5–8 的参数位置核对后定为「三角形三条边中最短」（误差 2×10⁻⁵）。

## 网页上能玩什么

- **沙盒**：拖数据点、双击加 / 删点，切换次数、参数化、选节点办法；拖参数轴上的 ◇ 改节点位置，点「BFGS 优化 λ」看节点边优化边移动；「自由节点」模式可以打破交错条件，看曲线怎么变坏。
- **论文复现**：四个形状的四条曲线、节点位置条、和论文并排的数字表、λ 图（论文图 9）；可在浏览器里重跑一组 Opt-R + Opt-L（约 12 秒）。
- **两个反例**：附录 B（窗口条件成立却奇异，可拖 δ 看条件数）、附录 C（平移法不对角占优却可逆）。

![沙盒截图](docs/screenshot-sandbox.png)

## 文件

| 文件 | 内容 |
|---|---|
| `src/bspline.js` | 周期 B 样条引擎：基函数和导数、配置矩阵、刚度矩阵、解方程、条件数 |
| `src/knots.js` | 三种参数化、交错节点、平移法、能量法（KKT）、Opt-R / Opt-L（logistic 换元 + BFGS，可分段运行） |
| `src/metrics.js` | WC 指标（精确最大值）、自相交检测 |
| `src/render.js`、`src/ui.js`、`index.html`、`style.css` | 画面和交互 |
| `data/paper-figures.*` | 从论文矢量图读出的坐标，由 `tools/extract-from-pdf.py` 生成（需自己下载论文 PDF） |
| `data/paper-tables.js` | 论文表 3–6 的数字 |
| `data/results.*` | 48 组离线结果，由 `node tools/run-tables.js` 生成（约 2 分钟） |
| `tests/bspline.test.js` | 14 条测试：单位分解、导数、刚度矩阵、随机 6000 组交错节点全部可逆、附录 B / C、和论文表 3–5 及图 5–8 对照。运行：`node tests/bspline.test.js` |

## English

A browser reproduction of arXiv:2611.30717 (no code or coordinate tables were released). The data points and knot positions were read directly from the paper's vector figures, so the four shapes, three parametrizations and four knot-placement methods can be compared number by number: all 48 fairness energies (Table 4) agree within 0.011%, condition numbers (Table 3) within 0.032%, and the optimized knots of Opt-R/Opt-L match Figures 5–8 within 2.7×10⁻⁵. Two findings: the shifting-method column of Table 5 truncates the last (wrap-around) parameter interval at u = 1 — doing the same reproduces it to four decimals, while the full interval gives up to 20% higher WC; and the text's description of Figure 9 (giraffe λ spanning [0, 1]) contradicts the figure itself. Plain HTML + JavaScript, no dependencies; 14 Node tests.

## License

MIT
