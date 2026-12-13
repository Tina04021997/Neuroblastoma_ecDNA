# Assemble Figures 1-2 and Supplementary Figures S1-S3 from the panel PDFs: A/B/C labels, PDF + 900 dpi PNG, size/font report.
# Usage: python3 06_figures/03_assemble_figures.py <panels_dir> <out_dir>
import sys
from pathlib import Path
import fitz

PT = 72
PAGE_W_MAIN = 7.0
LABEL_PT = 10
LABEL_BAND = 0.16
ROW_GAP = 0.06
MAX_H = 9.0
DPI = 900
ARIAL_BOLD = '/System/Library/Fonts/Supplemental/Arial Bold.ttf'

FIGURES = {
    'Figure1': (PAGE_W_MAIN, [[('A', 'fig1A_oncoprint.pdf')],
                              [('B', {'file': 'fig1B_NGP_cycleviz.pdf', 'crop': True, 'height': 2.6}),
                               ('', ['fig1B_NGP_chr2_cn.pdf', 'fig1B_SKNFI_chr2_cn.pdf'])]]),
    'Figure2': (PAGE_W_MAIN, [[('A', 'fig2A_MYCN_CN_vs_FPKM.pdf'), ('B', 'fig2B_MYCN_FPKM_boxplot.pdf'),
                               ('C', 'fig2C_volcano.pdf')],
                              [('D', 'fig2D_hallmark_dotplot.pdf'), ('E', 'fig2E_RS_genes_log2FC.pdf')]]),
    'SuppFigure_S1': (None, [[('A', 'SuppFig_S1_CRISPR.pdf'), ('B', 'SuppFig_S1_RNAi.pdf')]]),
    'SuppFigure_S2': (None, [[('', 'supp_batch_PCA.pdf')]]),
    'SuppFigure_S3': (PAGE_W_MAIN, [[('A', 'supp_fig2C_volcano_normal_shrunken.pdf'),
                                     ('B', 'supp_fig2C_volcano_apeglm_shrunken.pdf')]]),
}

if len(sys.argv) < 3:
    sys.exit('usage: python3 06_figures/03_assemble_figures.py <panels_dir> <out_dir>')
PANELS, OUT = Path(sys.argv[1]), Path(sys.argv[2])
OUT.mkdir(parents=True, exist_ok=True)


def content_rect(page):
    r = fitz.Rect()
    for d in page.get_drawings():
        if d['rect'].width < page.rect.width * 0.99:
            r |= d['rect']
    for b in page.get_text('dict')['blocks']:
        r |= fitz.Rect(b['bbox'])
    return r & page.rect


def item(spec):
    if isinstance(spec, str):
        spec = {'file': spec}
    if isinstance(spec, list):
        parts = [item(f) for f in spec]
        return {'stack': parts, 'w': max(p['w'] for p in parts), 'h': sum(p['h'] for p in parts), 'k': 1.0}
    with fitz.open(PANELS / spec['file']) as d:
        clip = content_rect(d[0]) if spec.get('crop') else d[0].rect
    k = spec['height'] * PT / clip.height if spec.get('height') else 1.0
    return {'file': spec['file'], 'clip': clip, 'w': clip.width * k, 'h': clip.height * k, 'k': k}


def draw(page, it, x, y):
    if 'stack' in it:
        for p in it['stack']:
            draw(page, p, x, y)
            y += p['h']
        return
    with fitz.open(PANELS / it['file']) as src:
        page.show_pdf_page(fitz.Rect(x, y, x + it['w'], y + it['h']), src, 0, clip=it['clip'])


def assemble(name, page_w_in, rows):
    items = [[item(f) for _, f in row] for row in rows]
    labelled = [any(lab for lab, _ in row) for row in rows]
    min_gap = 0.08 * PT
    natural = [sum(i['w'] for i in r) + min_gap * (len(r) - 1) for r in items]
    page_w = page_w_in * PT if page_w_in else max(natural)
    scales = [min(1.0, page_w / n) for n in natural]
    for r, k in zip(items, scales):
        for i in r:
            for p in i.get('stack', [i]):
                p['w'] *= k; p['h'] *= k
            i['w'] *= k; i['h'] *= k
    heights = [max(i['h'] for i in r) for r in items]
    page_h = sum(heights) + sum(LABEL_BAND * PT for l in labelled if l) + ROW_GAP * PT * (len(rows) - 1)
    doc = fitz.open()
    page = doc.new_page(width=page_w, height=page_h)
    page.insert_font(fontname='ArialBold', fontfile=ARIAL_BOLD)
    y = 0
    for row, r, h, lab_row in zip(rows, items, heights, labelled):
        band = LABEL_BAND * PT if lab_row else 0
        gap = (page_w - sum(i['w'] for i in r)) / (len(r) - 1) if len(r) > 1 else 0
        x = 0 if len(r) > 1 else (page_w - r[0]['w']) / 2
        for (lab, _), it in zip(row, r):
            draw(page, it, x, y + band + (h - it['h']) / 2)
            if lab:
                page.insert_text((x + 1, y + LABEL_PT * 0.95), lab, fontname='ArialBold', fontsize=LABEL_PT)
            x += it['w'] + gap
        y += band + h + ROW_GAP * PT
    pdf = OUT / f'{name}.pdf'
    doc.save(pdf, garbage=3, deflate=True)
    page.get_pixmap(dpi=DPI, alpha=False).save(OUT / f'{name}.png')

    sizes_pt, fonts = set(), set()
    for b in page.get_text('dict')['blocks']:
        for ln in b.get('lines', []):
            for sp in ln['spans']:
                if sp['text'].strip():
                    sizes_pt.add(round(sp['size'], 1))
                    fonts.add(sp['font'])
    doc.close()
    w_in, h_in = page_w / PT, page_h / PT
    flags = []
    if h_in > MAX_H:
        flags.append(f'height > {MAX_H} in')
    if min(scales) < 0.98:
        flags.append(f'row scaled to {min(scales):.2f}')
    other = sorted(f for f in fonts if not f.startswith('Arial'))
    if other:
        flags.append(f'non-Arial fonts: {other}')
    small = sorted(x for x in sizes_pt if x < 6)
    if small:
        flags.append(f'text below 6 pt: {small}')
    print(f'{name}: {w_in:.2f} x {h_in:.2f} in ({w_in * 25.4:.0f} x {h_in * 25.4:.0f} mm), PNG {DPI} dpi; '
          f'text {min(sizes_pt)}-{max(sizes_pt)} pt; fonts {", ".join(sorted(fonts))}'
          + (f'  !! {"; ".join(flags)}' if flags else ''))


for name, (w, rows) in FIGURES.items():
    assemble(name, w, rows)
