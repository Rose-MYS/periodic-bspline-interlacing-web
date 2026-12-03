"""从论文 PDF 的矢量图里取出数据点（图 4、图 10）和节点/参数条（图 5-8 底部）。
PDF 不进仓库：先自己下载 https://arxiv.org/pdf/2611.30717v2 。
用法：python -I tools/extract-from-pdf.py tools <paper.pdf> data/paper-figures.json
同时写 data/paper-figures.js（给双击打开的网页用）。"""
import sys, json
sys.path.insert(0, sys.argv[1])
import pdfvec, pypdf

pdf = sys.argv[2]
out = {}

# ---- Figure 4: four data sets (stroked polylines, in order; first vertex magenta) ----
items = pdfvec.parse(pdfvec.form(pdf, 7, 'Im3'))
polys = [i for i in items if i['op'] == 'stroke' and len(i['pts']) > 10]
names = ['rabbit', 'octopus', 'giraffe', 'fingers']
mag = [i for i in items if i['op'] == 'fill' and i['color'] == (0.9, 0.1, 0.9) and len(i['pts']) > 5]
cya = [i for i in items if i['op'] == 'fill' and i['color'] == (0.0, 0.7, 0.9) and len(i['pts']) > 5]
sets = {}
for name, pl in zip(names, sorted(polys, key=lambda i: i['cx'])):
    pts = pl['pts'][:-1] if pl['pts'][0] == pl['pts'][-1] else pl['pts']
    first = min(mag, key=lambda m: (m['cx'] - pts[0][0]) ** 2 + (m['cy'] - pts[0][1]) ** 2)
    last = min(cya, key=lambda m: (m['cx'] - pts[-1][0]) ** 2 + (m['cy'] - pts[-1][1]) ** 2)
    ok = abs(first['cx'] - pts[0][0]) < 0.05 and abs(last['cx'] - pts[-1][0]) < 0.05
    sets[name] = {'n_points': len(pts), 'first_last_markers_match': ok,
                  'pdf_points': [[x, -y] for x, y in pts]}  # flip y back to y-up
out['fig4'] = sets

# ---- Figure 10 (Appendix E): data = black filled markers grouped by panel (red curve bbox) ----
items = pdfvec.parse(pdfvec.form(pdf, 18, 'Im18'))
curves = [i for i in items if i['op'] == 'stroke' and i['color'] == (0.85, 0.1, 0.1) and len(i['pts']) > 100]
dots = [i for i in items if i['op'] == 'fill' and i['color'] == (0.0, 0.0, 0.0) and len(i['pts']) > 5]
extra = []
for k, c in enumerate(curves):
    xs = [p[0] for p in c['pts']]; ys = [p[1] for p in c['pts']]
    box = (min(xs) - 3, max(xs) + 3, min(ys) - 3, max(ys) + 3)
    mine = [d for d in dots if box[0] <= d['cx'] <= box[1] and box[2] <= d['cy'] <= box[3]]
    extra.append({'panel': k, 'n_points': len(mine), 'pdf_points': [[d['cx'], -d['cy']] for d in mine]})
out['fig10'] = extra
out['fig10_dots_total'] = len(dots)

# ---- Figures 5-8 bottom strips ----
strips = {}
pages = {'rabbit': 10, 'octopus': 11, 'giraffe': 12, 'fingers': 13}
methods = ['Opt-R', 'Opt-L', 'shifting', 'energy']
params = ['chord', 'centripetal', 'fang2013']
r = pypdf.PdfReader(pdf)
for name, pg in pages.items():
    xo = r.pages[pg - 1]['/Resources']['/XObject'].get_object()
    chosen = None
    for key in xo.keys():
        its = pdfvec.parse(xo[key].get_object().get_data())
        axes = [i for i in its if i['op'] == 'stroke' and len(i['pts']) == 2 and i['w'] > 100 and i['h'] < 0.01
                and i['color'][0] == i['color'][1] and 0.3 < i['color'][0] < 0.6]
        if len(axes) == 12:
            chosen = (key, its, axes)
    key, its, axes = chosen
    dots = [i for i in its if i['op'] == 'fill' and len(i['pts']) > 5]
    ticks = [i for i in its if i['op'] == 'stroke' and len(i['pts']) == 2 and i['w'] < 0.01 and i['h'] > 0.5]
    rows = sorted(set(round(a['cy'], 1) for a in axes))
    res = {}
    for a in axes:
        x0 = min(p[0] for p in a['pts']); x1 = max(p[0] for p in a['pts'])
        ri = rows.index(round(a['cy'], 1))
        same_row = sorted([b for b in axes if round(b['cy'], 1) == round(a['cy'], 1)], key=lambda b: b['cx'])
        ci = same_row.index(a)
        t = sorted((d['cx'] - x0) / (x1 - x0) for d in dots if abs(d['cy'] - a['cy']) < 2 and x0 - 2 <= d['cx'] <= x1 + 2)
        u = sorted((k['cx'] - x0) / (x1 - x0) for k in ticks if abs(k['cy'] - a['cy']) < 4 and x0 - 1 <= k['cx'] <= x1 + 1)
        # 图里红点是节点 u（n+2 个，含 0 和 1），黑竖线是参数 t（n+1 个）
        res[f'{methods[ri]}|{params[ci]}'] = {'u': [round(v, 5) for v in t], 't': [round(v, 5) for v in u]}
    strips[name] = {'form': key, 'rows': len(rows), 'panels': res}
out['strips'] = strips
def normalize(pts):
    xs = [p[0] for p in pts]; ys = [p[1] for p in pts]
    cx, cy = (max(xs) + min(xs)) / 2, (max(ys) + min(ys)) / 2
    diag = ((max(xs) - min(xs)) ** 2 + (max(ys) - min(ys)) ** 2) ** 0.5
    return [[round((x - cx) / diag, 7), round((y - cy) / diag, 7)] for x, y in pts]

for s_ in list(out['fig4'].values()) + out['fig10']:
    s_['points'] = normalize(s_['pdf_points'])
out['source'] = 'arXiv:2611.30717v2, vector figures 4, 5-8 (bottom strips), 10'
json.dump(out, open(sys.argv[3], 'w'), indent=1)
open(sys.argv[3][:-5] + '.js', 'w').write('globalThis.PAPER_FIGURES = ' + json.dumps(out) + ';\n'
                                           'if (typeof module !== "undefined") module.exports = globalThis.PAPER_FIGURES;\n')
for n, s in sets.items():
    print(n, s['n_points'], s['first_last_markers_match'])
print('fig10', [e['n_points'] for e in extra], 'dots', len(dots))
for n, s in strips.items():
    print(n, s['form'], s['rows'], {k: (len(v['t']), len(v['u'])) for k, v in s['panels'].items()})
