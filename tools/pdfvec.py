"""Minimal PDF content-stream vector parser: returns drawn subpaths in order with colour and op."""
import re

NUM = re.compile(r'[-+]?(?:\d+\.?\d*|\.\d+)$')


def parse(data):
    text = data.decode('latin-1')
    # drop text objects
    text = re.sub(r'BT.*?ET', ' ', text, flags=re.S)
    toks = re.findall(r'\[[^\]]*\]|\([^)]*\)|/[^\s/\[\]()]+|[-+]?(?:\d+\.?\d*|\.\d+)|[A-Za-z*\']+', text)
    stack, path, cur = [], [], None
    fill = stroke = None
    items = []
    gstack = []
    for t in toks:
        if NUM.match(t):
            stack.append(float(t)); continue
        if t == 'q':
            gstack.append((fill, stroke))
        elif t == 'Q':
            if gstack: fill, stroke = gstack.pop()
        elif t == 'm':
            cur = [(stack[-2], stack[-1])]; path.append(cur)
        elif t in ('l', 'c', 'v', 'y'):
            cur.append((stack[-2], stack[-1]))
        elif t == 're':
            x, y, w, h = stack[-4:]
            path.append([(x, y), (x + w, y), (x + w, y + h), (x, y + h)])
        elif t == 'rg':
            fill = tuple(round(v, 2) for v in stack[-3:])
        elif t == 'RG':
            stroke = tuple(round(v, 2) for v in stack[-3:])
        elif t == 'g':
            fill = (round(stack[-1], 2),) * 3
        elif t == 'G':
            stroke = (round(stack[-1], 2),) * 3
        elif t in ('S', 's', 'f', 'f*', 'F', 'B', 'B*', 'b', 'b*'):
            op = 'stroke' if t in ('S', 's') else 'fill'
            for sp in path:
                xs = [p[0] for p in sp]; ys = [p[1] for p in sp]
                items.append({'op': op, 'color': stroke if op == 'stroke' else fill, 'pts': sp,
                              'cx': (max(xs) + min(xs)) / 2, 'cy': (max(ys) + min(ys)) / 2,
                              'w': max(xs) - min(xs), 'h': max(ys) - min(ys)})
            path = []
        elif t == 'n':
            path = []
        stack = []
    return items


def form(pdf_path, page, name):
    import pypdf
    r = pypdf.PdfReader(pdf_path)
    pg = r.pages[page - 1]
    xo = pg['/Resources']['/XObject'].get_object()
    return xo['/' + name].get_object().get_data()
