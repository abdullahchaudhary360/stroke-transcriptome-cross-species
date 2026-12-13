"""Fig 1a (v11): the study as an illustrated workflow, drawn here as SVG (own vector drawings, no outside artwork except the PhyloPic
species silhouettes that the other figures already use; database names are written as text, no logos).
build(n, icon_dir) returns (svg, height_mm); units are millimetres, width 180 mm, smallest text 6 pt.
Every number in the drawing comes from the dict `n` that build_figs_v11.py fills from the data tables and from fig1_inputs.json.
render(html, pdf, png) uses headless Chromium; check(html) reports overlapping text and the smallest font."""
import base64, html as _html, io, json, os, re, subprocess, tempfile
import numpy as np
from figs_p1 import SP, INK, MID, LIGHT, BAND, UP, DOWN, CTC

PT = 25.4 / 72; F6, F65, F7, F8 = 6 * PT, 6.5 * PT, 7 * PT, 8 * PT
TEAL = ["#E9EDF1", "#D3DDE5", "#A9CDD0", "#4E979D", "#17616B"]                      # light to dark, as the flow cards of v10
PLAT = {"microarray": "#DDCC77", "bulk RNA-seq": "#CC6677", "single-cell": "#882255", "spatial": "#88CCEE"}   # = Fig 1f
BRAIN, BLOOD, EDGE, METAL, METAL2 = "#5B7083", UP, "#AEB8C2", "#E3E8ED", "#C9D3DC"
CHROME = os.environ.get("CHROME_HEADLESS", os.path.expanduser("~/data/ms-playwright/chromium_headless_shell-1248/chrome-headless-shell-mac-arm64/chrome-headless-shell"))
W = 180.0


# ------------------------------------------------------------------ SVG primitives
def esc(s): return _html.escape(str(s), quote=False)
def T(x, y, s, size=F6, anchor="start", weight="normal", fill=INK, extra=""):
    return '<text x="%.2f" y="%.2f" font-size="%.3f" text-anchor="%s" font-weight="%s" fill="%s" %s>%s</text>' % (x, y, size, anchor, weight, fill, extra, s)
def B(s): return '<tspan font-weight="bold">%s</tspan>' % esc(s)
def R(x, y, w, h, fill, rx=0, stroke="none", sw=0.2, extra=""):
    return '<rect x="%.2f" y="%.2f" width="%.2f" height="%.2f" rx="%.2f" fill="%s" stroke="%s" stroke-width="%.2f" %s/>' % (x, y, w, h, rx, fill, stroke, sw, extra)
def C(x, y, r, fill, stroke="none", sw=0.2, extra=""):
    return '<circle cx="%.2f" cy="%.2f" r="%.2f" fill="%s" stroke="%s" stroke-width="%.2f" %s/>' % (x, y, r, fill, stroke, sw, extra)
def E(x, y, rx, ry, fill, stroke="none", sw=0.2, extra=""):
    return '<ellipse cx="%.2f" cy="%.2f" rx="%.2f" ry="%.2f" fill="%s" stroke="%s" stroke-width="%.2f" %s/>' % (x, y, rx, ry, fill, stroke, sw, extra)
def P(d, fill="none", stroke=INK, sw=0.25, extra=""):
    return '<path d="%s" fill="%s" stroke="%s" stroke-width="%.2f" stroke-linecap="round" stroke-linejoin="round" %s/>' % (d, fill, stroke, sw, extra)
def L(x1, y1, x2, y2, stroke=MID, sw=0.25, extra=""):
    return '<line x1="%.2f" y1="%.2f" x2="%.2f" y2="%.2f" stroke="%s" stroke-width="%.2f" stroke-linecap="round" %s/>' % (x1, y1, x2, y2, stroke, sw, extra)
def G(items, tx=0.0, ty=0.0, s=1.0, rot=0.0, extra=""):
    return '<g transform="translate(%.2f %.2f) rotate(%.1f) scale(%.3f)" %s>%s</g>' % (tx, ty, rot, s, extra, "".join(items))


def arrow(x1, y1, x2, y2, c=MID, sw=0.4, head=1.1):
    """straight arrow with a filled head"""
    a = np.arctan2(y2 - y1, x2 - x1); ux, uy = np.cos(a), np.sin(a); bx, by = x2 - head * ux, y2 - head * uy; px, py = -uy * head * 0.5, ux * head * 0.5
    return L(x1, y1, bx, by, c, sw) + '<polygon points="%.2f,%.2f %.2f,%.2f %.2f,%.2f" fill="%s"/>' % (x2, y2, bx + px, by + py, bx - px, by - py, c)


def badge(x, y, k, title, c=TEAL[4]):
    return C(x, y, 1.85, c) + T(x, y + 0.78, k, F65, "middle", "bold", "white") + T(x + 2.9, y + 0.85, esc(title), F7, "start", "bold")


_SIL = {}
def sil(icon_dir, key, cx, ybase, h, color, flip=False):
    """PhyloPic silhouette (PNG mask recoloured), bottom-centre at (cx, ybase), height h mm"""
    from PIL import Image
    import matplotlib.colors as mc
    k = (key, color, flip)
    if k not in _SIL:
        a = np.asarray(Image.open(os.path.join(icon_dir, key + ".png")).convert("RGBA")).copy(); a[..., :3] = (np.array(mc.to_rgb(color)) * 255).astype(np.uint8)
        if flip: a = a[:, ::-1]
        buf = io.BytesIO(); Image.fromarray(a).save(buf, format="PNG"); _SIL[k] = (base64.b64encode(buf.getvalue()).decode(), a.shape[1] / a.shape[0])
    b64, asp = _SIL[k]; w = h * asp
    return '<image x="%.2f" y="%.2f" width="%.2f" height="%.2f" href="data:image/png;base64,%s"/>' % (cx - w / 2, ybase - h, w, h, b64)


# ------------------------------------------------------------------ drawings
def window(x, y, name, w=16.0, h=12.6, hit=TEAL[3], query="stroke"):
    """a browser window: title bar, the database name as text, a search bar with the query, result rows"""
    o = [R(x, y, w, h, "white", 0.9), R(x, y, w, 2.0, METAL, 0.9), R(x, y + 1.0, w, 1.0, METAL)]
    o += [C(x + 1.15 + 0.95 * i, y + 1.0, 0.3, c) for i, c in enumerate(("#D98880", "#E3C16F", "#8FC4A6"))]
    o += [T(x + 1.1, y + 4.55, esc(name), F6), R(x + 1.0, y + 5.35, w - 2.0, 2.75, BAND, 1.37, "#C5CDD6", 0.18),
          C(x + 2.25, y + 6.62, 0.52, "none", MID, 0.22), L(x + 2.62, y + 7.0, x + 3.0, y + 7.4, MID, 0.25), T(x + 3.6, y + 7.42, query, F6, fill=MID)]
    for i, cut in enumerate((0.0, 3.2, 1.4)):
        yr = y + 9.05 + 1.15 * i; o += [R(x + 1.2, yr, 2.2, 0.72, hit, 0.3), R(x + 3.9, yr, w - 5.2 - cut, 0.72, LIGHT, 0.3)]
    return "".join(o) + R(x, y, w, h, "none", 0.9, EDGE, 0.22)


def papers(x, y):
    """a stack of papers being text-mined: highlighted accession lines and a magnifier that reads 'GSE'"""
    o = []
    for dx, dy in ((1.7, 0.0), (0.85, 0.65), (0.0, 1.3)):
        o += [R(x + dx, y + dy, 8.4, 10.6, "white", 0.4, EDGE, 0.2)]
    o += [P("M%.2f,%.2f h1.6 l-1.6,-1.6 z" % (x + 6.8, y + 2.9), "#E3E8ED", EDGE, 0.15)]
    for i, (wl, hl) in enumerate(((4.4, 0), (6.2, 0), (5.2, 1), (6.4, 0), (4.6, 0), (6.0, 1), (5.4, 0))):
        yl = y + 2.6 + 1.2 * i
        o += [R(x + 1.0, yl - (0.18 if hl else 0), wl, 0.9 if hl else 0.5, "#F2CF6B" if hl else LIGHT, 0.2)]
    mx, my = x + 6.6, y + 8.2
    o += [L(mx + 1.9, my + 1.9, mx + 3.9, my + 3.9, INK, 0.95), C(mx, my, 2.75, "white", INK, 0.42), R(mx - 2.25, my - 1.05, 4.5, 2.1, "#F2CF6B", 0.4),
          T(mx, my + 0.72, "GSE", F6, "middle", "bold")]
    return "".join(o)


def funnel(cx, y0, levels, drops, pitch=5.3):
    """levels: [(count, label)] top to bottom; drops: [lines of text] leaving the funnel after each level (None = nothing)"""
    wd = [36, 32.5, 29, 25.5, 22.5, 20]; o = []
    for i, (cnt, lab) in enumerate(levels):
        ya, yb = y0 + pitch * i, y0 + pitch * (i + 1) - 0.4; wa, wb = wd[i], wd[i + 1] + (wd[i] - wd[i + 1]) * 0.4 / pitch
        o += ['<polygon points="%.2f,%.2f %.2f,%.2f %.2f,%.2f %.2f,%.2f" fill="%s"/>' % (cx - wa / 2, ya, cx + wa / 2, ya, cx + wb / 2, yb, cx - wb / 2, yb, TEAL[i]),
              T(cx, (ya + yb) / 2 + 0.78, B(cnt) + " " + esc(lab), F6, "middle", fill="white" if i >= 3 else INK)]
    for i, d in enumerate(drops):
        if not d: continue
        yb = y0 + pitch * (i + 1) - 0.2; xr = cx + wd[i + 1] / 2
        o += [P("M%.2f,%.2f q2.6,-1.5 5.0,0.5" % (xr + 0.5, yb), "none", MID, 0.3, 'stroke-dasharray="0.6 0.6"')]
        for dx, dy, rot in ((2.3, -1.55, -18), (4.6, 0.0, 22)):
            o += [G([R(-0.8, -1.0, 1.6, 2.0, "white", 0.2, MID, 0.2), L(-0.45, -0.4, 0.45, -0.4, LIGHT, 0.22), L(-0.45, 0.1, 0.45, 0.1, LIGHT, 0.22)], xr + dx + 0.5, yb + dy + 0.6, 1, rot)]
        for k, line in enumerate(d):
            o += [T(cx + wd[0] / 2 + 5.2, yb + 0.9 + (k - (len(d) - 1) / 2) * 2.45, line, F6, fill="#4A5663")]
    return "".join(o)


def brain(cx, cy, s, rodent=False, infarct=True):
    """lateral view, facing left; the infarct is the red area with a paler rim"""
    tissue, dark, line = "#CBD5DE", "#B3C0CC", "#7F8C99"
    if rodent:
        o = [P("M3,3.2 C5,4.6 8,4.8 10.5,4.2 L10.6,5.8 C7.5,6.6 4,6.2 1.5,4.4 Z", dark, line, 0.25), E(8.0, 0.6, 2.6, 3.0, dark, line, 0.25),
             P("M6.6,-0.8 C7.6,-1.4 8.8,-1.4 9.9,-0.7 M6.4,0.8 C7.6,0.2 9,0.2 10.2,0.9 M6.9,2.3 C7.8,1.8 8.9,1.8 9.8,2.4", "none", line, 0.22),
             E(-8.6, 1.3, 1.7, 1.2, dark, line, 0.25),
             P("M-7.5,1.5 C-7.5,-2.5 -4,-5 0.5,-5 C4,-5 6.3,-3.2 6.5,-0.5 C6.6,1.6 5.5,3 3.5,3.4 C0.5,3.9 -3,3.8 -5.5,3.2 C-6.8,2.9 -7.5,2.4 -7.5,1.5 Z", tissue, line, 0.25)]
        blob, c0 = "M-3.6,-1.2 C-3.4,-3 -1.2,-3.6 0.4,-2.7 C1.8,-1.9 2,-0.1 0.8,0.8 C-0.4,1.7 -2.4,1.5 -3.2,0.3 C-3.5,-0.2 -3.7,-0.7 -3.6,-1.2 Z", (-0.9, -0.9)
    else:
        o = [E(6.0, 5.2, 3.2, 1.9, dark, line, 0.25), P("M3.4,4.6 C4.6,4.2 6.2,4.2 8.3,4.7 M3.6,5.8 C5,5.4 6.8,5.5 8.6,6", "none", line, 0.22),
             P("M1.5,4 C2,6 2.5,7 3,8.2 L4.8,8 C4.2,6.8 4,5.5 4,4.2 Z", dark, line, 0.25),
             P("M-9,1 C-9.5,-3 -6,-6.5 -1,-6.8 C4,-7.1 8.5,-4.5 9,-0.5 C9.3,2 8,3.8 6,4.2 C4.5,4.5 3.5,3.6 2,3.8 C0.5,4 0,5.2 -2,5.2 C-4,5.2 -4.5,3.8 -6,3.5 C-7.8,3.2 -8.8,2.5 -9,1 Z", tissue, line, 0.25),
             P("M-6.5,1.8 C-3,1.2 0,1.5 3,0.2 C4.5,-0.4 6,-0.3 7,0.3 M-5.6,-4 C-4.6,-2.4 -5,-0.8 -3.8,0.6 M3,-6 C3.6,-3.8 3,-2.2 4,-0.6 M6,-3.8 C6.6,-2.6 6.3,-1.5 7.3,-0.9 M-7.4,-1.4 C-6.6,-0.6 -6.8,0.6 -6,1.3", "none", line, 0.22)]
        blob, c0 = "M-3.8,-2.6 C-3.6,-4.6 -1.2,-5.2 0.6,-4.2 C2.2,-3.3 2.4,-1.2 1,-0.2 C-0.4,0.8 -2.6,0.6 -3.4,-0.8 C-3.8,-1.4 -3.9,-2 -3.8,-2.6 Z", (-0.8, -2.3)
    if infarct:
        o += ['<g transform="translate(%.2f %.2f) scale(1.38) translate(%.2f %.2f)">%s</g>' % (c0[0], c0[1], -c0[0], -c0[1], P(blob, "#EDB3AB", "none", 0, 'opacity="0.85"')), P(blob, UP, "none", 0, 'opacity="0.92"')]
    return G(o, cx, cy, s)


def tube(cx, ytop, h=8.6, w=2.7):
    """blood collection tube"""
    body = "M%.2f,%.2f v%.2f a%.2f,%.2f 0 0 0 %.2f,0 v-%.2f z"
    return "".join([P(body % (cx - w / 2, ytop + 1.3, h - 1.3 - w / 2, w / 2, w / 2, w, h - 1.3 - w / 2), "white", EDGE, 0.22),
                    P(body % (cx - w / 2 + 0.22, ytop + 3.3, h - 3.3 - w / 2, w / 2 - 0.22, w / 2 - 0.22, w - 0.44, h - 3.3 - w / 2), BLOOD, "none", 0),
                    R(cx - w / 2 + 0.5, ytop + 3.8, 0.42, h - 6.4, "white", 0.2, extra='opacity="0.4"'), R(cx - w / 2 - 0.4, ytop, w + 0.8, 1.5, "#4F5D75", 0.4)])


def strands(x, y, c, n=3, tag=None):
    """RNA molecules; tag = colour of a fluorescent label at the end"""
    o = []
    for i in range(n):
        yy = y + 2.6 * i; x0 = x + (0.9 if i % 2 else 0)
        o += [P("M%.2f,%.2f q0.8,-1.5 1.6,0 t1.6,0 t1.6,0 t1.6,0" % (x0, yy), "none", c, 0.42)]
        if tag: o += [C(x0 + 6.9, yy, 0.62, tag, c, 0.2)]
    return "".join(o)


def chip(x, y, rng):
    """microarray: a slide with a grid of spots of different brightness"""
    o = [R(x, y, 8.6, 10.6, INK, 0.8), R(x + 0.5, y + 0.5, 7.6, 1.1, "#3A4A58", 0.4)]
    for i in range(5):
        for j in range(6): o += [C(x + 1.3 + 1.5 * i, y + 2.6 + 1.37 * j, 0.5, "#F0E442", extra='opacity="%.2f"' % rng.choice([0.12, 0.3, 0.55, 0.8, 1.0]))]
    return "".join(o)


def scanner(x, y):
    """array scanner: the chip in the slot under a light beam"""
    return "".join([R(x, y + 1.6, 10.4, 9.0, METAL, 1.0, EDGE, 0.22), R(x + 0.9, y + 0.3, 8.6, 2.4, METAL2, 0.9, EDGE, 0.22), R(x + 1.3, y + 7.3, 7.8, 1.5, INK, 0.35),
                    R(x + 2.0, y + 7.65, 4.2, 0.8, PLAT["microarray"], 0.15), '<polygon points="%.2f,%.2f %.2f,%.2f %.2f,%.2f" fill="#F0E442" opacity="0.55"/>' % (x + 5.2, y + 3.6, x + 2.6, y + 7.3, x + 7.8, y + 7.3),
                    C(x + 5.2, y + 3.7, 0.7, INK), C(x + 9.1, y + 4.0, 0.36, "#8FC4A6")])


def signal(x, y, c):
    """the read-out: one bar per gene"""
    o = [L(x, y, x, y + 10.4, INK, 0.25), L(x, y + 10.4, x + 9.2, y + 10.4, INK, 0.25)]
    for i, hh in enumerate((3.2, 7.6, 5.0, 9.0, 2.0, 6.2)): o += [R(x + 0.8 + 1.4 * i, y + 10.4 - hh, 1.0, hh, c)]
    return "".join(o)


def library(x, y, c):
    """sequencing library: fragments with an adapter at each end"""
    o = []
    for i, dx in enumerate((0.0, 1.3, 0.4, 1.7)):
        yy = y + 2.2 * i; o += [R(x + dx, yy, 1.2, 1.05, "#4F5D75", 0.25), R(x + dx + 1.2, yy, 4.4, 1.05, c), R(x + dx + 5.6, yy, 1.2, 1.05, TEAL[3], 0.25)]
    return "".join(o)


def sequencer(x, y):
    """sequencing instrument: screen, side panel, drawer for the flow cell"""
    o = [R(x, y + 1.0, 11.0, 9.6, METAL, 1.0, EDGE, 0.22), R(x + 1.1, y + 2.3, 5.4, 3.9, INK, 0.45), R(x + 7.4, y + 2.3, 2.5, 3.9, METAL2, 0.45), C(x + 8.65, y + 3.4, 0.38, "#8FC4A6"),
         L(x + 8.0, y + 4.7, x + 9.3, y + 4.7, EDGE, 0.25), L(x + 8.0, y + 5.4, x + 9.3, y + 5.4, EDGE, 0.25), R(x + 1.1, y + 7.5, 8.8, 1.7, METAL2, 0.35, EDGE, 0.18), L(x + 4.3, y + 8.35, x + 6.7, y + 8.35, MID, 0.4)]
    for i, (dx, dy) in enumerate(((0.9, 0.9), (2.1, 1.6), (3.4, 0.8), (4.4, 2.0), (1.4, 2.8), (3.0, 3.0), (4.6, 3.2), (0.8, 2.0))):
        o += [C(x + 1.1 + dx, y + 2.3 + dy, 0.26, ("#F0E442", "#CC6677", "#88CCEE", "#8FC4A6")[i % 4])]
    return "".join(o)


def reads(x, y, c):
    """reads piled on the exons of a gene"""
    ex = ((0.8, 3.4), (5.6, 2.4), (9.6, 3.0)); o = [L(x, y + 9.6, x + 13.4, y + 9.6, INK, 0.3)] + [R(x + a, y + 8.8, b, 1.6, INK, 0.2) for a, b in ex]
    piles = (((0.6, 2.2), (1.5, 2.3), (0.9, 2.0), (1.9, 1.6), (1.2, 1.8)), ((5.5, 2.2), (6.0, 2.0), (5.7, 1.6)), ((9.5, 2.3), (10.3, 2.2), (9.8, 2.0), (10.6, 1.7)))
    for p in piles:
        for k, (a, b) in enumerate(p): o += [R(x + a, y + 7.5 - 1.0 * k, b, 0.6, c, 0.15)]
    o += [P("M%.2f,%.2f q1.0,-1.4 2.0,0" % (x + 3.7, y + 5.8), "none", c, 0.25), R(x + 3.0, y + 5.5, 0.9, 0.6, c, 0.15), R(x + 5.5, y + 5.5, 0.9, 0.6, c, 0.15)]
    return "".join(o)


CELLC = [CTC["myeloid"], CTC["astrocyte"], CTC["neuronal"], CTC["endothelial"]]
def tissue(x, y):
    return "".join([P("M%.2f,%.2f c0.4,-3.6 4.4,-5.2 7.2,-3.6 c2.6,1.4 3.2,4.6 1.6,6.8 c-1.6,2.2 -5.2,2.6 -7.4,1 c-1.2,-0.9 -1.6,-2.6 -1.4,-4.2 z" % (x, y + 6.2), "#CBD5DE", "#7F8C99", 0.25),
                    P("M%.2f,%.2f c0.4,-1.6 2.4,-2 3.4,-0.8 c0.9,1.1 0.3,2.8 -1.1,3.1 c-1.4,0.3 -2.6,-0.9 -2.3,-2.3 z" % (x + 2.6, y + 5.0), UP, "none", 0, 'opacity="0.85"'),
                    P("M%.2f,%.2f c1.6,-0.4 3,0.2 4,1.2" % (x + 2.4, y + 8.4), "none", "#7F8C99", 0.22)])


def cells(x, y):
    o = []
    for i, (dx, dy, r) in enumerate(((1.2, 1.4, 1.0), (4.6, 0.9, 0.85), (7.4, 2.4, 1.05), (2.6, 4.4, 0.9), (5.6, 4.8, 1.0), (1.0, 7.6, 0.85), (4.0, 8.2, 1.05), (7.2, 7.4, 0.9), (8.6, 5.2, 0.7))):
        c = CELLC[i % 4]; o += [C(x + dx, y + dy, r, c, extra='opacity="0.9"'), C(x + dx + 0.15, y + dy + 0.1, r * 0.4, "white", extra='opacity="0.55"')]
    return "".join(o)


def bead(x, y, r, ticks=True):
    o = []
    if ticks:
        for k in range(8):
            a = k * np.pi / 4; o += [L(x + r * np.cos(a), y + r * np.sin(a), x + (r + 0.95) * np.cos(a), y + (r + 0.95) * np.sin(a), ("#4F5D75", TEAL[3], "#CC6677", "#D9B44A")[k % 4], 0.3)]
    return "".join(o) + C(x, y, r, "#9AA5B1", "#6B7785", 0.18)


def droplets(x, y):
    """droplet microfluidic chip: beads and cells meet, oil pinches off droplets that hold one cell and one barcoded bead"""
    ch, cw = "#BFD2DE", 1.5; jx, jy = x + 6.6, y + 6.6
    o = [R(x, y, 16.4, 11.0, "#F1F6F9", 1.0, "#9FB3C2", 0.25),
         P("M%.2f,%.2f H%.2f M%.2f,%.2f L%.2f,%.2f M%.2f,%.2f V%.2f M%.2f,%.2f H%.2f" % (x + 1.4, jy, jx, x + 1.8, y + 2.0, jx - 0.6, jy - 0.3, jx, y + 3.4, y + 9.8, jx, jy, x + 15.6), "none", ch, cw),
         C(x + 1.4, jy, 0.95, ch), C(x + 1.8, y + 2.0, 0.95, ch), C(jx, y + 3.2, 0.9, "#E8DFA8"), C(jx, y + 9.9, 0.9, "#E8DFA8"),
         P("M%.2f,%.2f V%.2f M%.2f,%.2f V%.2f" % (jx, y + 3.6, jy - 0.9, jx, y + 9.5, jy + 0.9), "none", "#E8DFA8", 0.8)]
    o += [bead(x + 2.2 + 1.25 * i, jy, 0.42, False) for i in range(3)]
    o += [C(x + 2.9 + 1.0 * i, y + 3.0 + 0.95 * i, 0.4, CELLC[i]) for i in range(3)]
    for i, dx in enumerate((9.3, 12.2, 15.0)):
        o += [C(x + dx, jy, 1.2, "white", "#6C8CA3", 0.22), bead(x + dx - 0.35, jy + 0.2, 0.42, False), C(x + dx + 0.45, jy - 0.3, 0.38, CELLC[(i + 1) % 4])]
    o += [bead(x + 12.6, y + 2.5, 0.95)]
    return "".join(o)


def umap(x, y, rng):
    o = [arrow(x, y + 10.6, x + 2.6, y + 10.6, MID, 0.25, 0.7), arrow(x, y + 10.6, x, y + 8.0, MID, 0.25, 0.7)]
    for (cx, cy, sx, sy), c in zip(((2.6, 2.6, 0.9, 0.8), (7.6, 2.2, 1.0, 0.7), (5.0, 6.2, 1.1, 0.8), (8.8, 7.6, 0.7, 0.8)), CELLC):
        for px, py in zip(rng.normal(cx, sx, 16), rng.normal(cy, sy, 16)): o += [C(x + px, y + py, 0.3, c, extra='opacity="0.85"')]
    return "".join(o)


def pseudobulk(x, y, rng, c):
    """one summed profile per sample: genes in rows, samples in columns"""
    o = []
    for i in range(4):
        for j in range(5): o += [R(x + 2.1 * i, y + 1.0 + 1.9 * j, 1.8, 1.6, c, 0.2, extra='opacity="%.2f"' % rng.choice([0.15, 0.35, 0.55, 0.8, 1.0]))]
    return "".join(o)


def volcano(x, y, rng):
    o = [L(x, y, x, y + 11, INK, 0.25), L(x, y + 11, x + 22, y + 11, INK, 0.25), L(x + 11, y + 0.6, x + 11, y + 11, LIGHT, 0.2)]
    fx = rng.normal(0, 1.15, 170); fy = 0.5 * fx ** 2 * rng.uniform(0.5, 1.3, 170) + rng.exponential(0.3, 170)
    for a, b in zip(fx, fy):
        if abs(a) > 2.9 or b > 4.0: continue
        c = (UP if a > 0 else DOWN) if (abs(a) > 1.0 and b > 1.0) else "#B8C2CC"
        o += [C(x + 11 + a * 3.5, y + 10.5 - b * 2.5, 0.36, c, extra='opacity="0.9"')]
    return "".join(o)


def tick(x, y, s=1.0, c=TEAL[4]): return P("M%.2f,%.2f l%.2f,%.2f l%.2f,%.2f" % (x - 0.7 * s, y, 0.55 * s, 0.6 * s, 1.05 * s, -1.25 * s), "none", c, 0.42)
def cross(x, y, s=1.0, c=UP): return P("M%.2f,%.2f l%.2f,%.2f M%.2f,%.2f l%.2f,%.2f" % (x - 0.6 * s, y - 0.6 * s, 1.2 * s, 1.2 * s, x + 0.6 * s, y - 0.6 * s, -1.2 * s, 1.2 * s), "none", c, 0.42)


def gates(x, y, rng):
    """quality gates: a checklist, and a sample far from the others that is removed"""
    o = [R(x, y + 0.6, 8.2, 10.2, "white", 0.6, EDGE, 0.22), R(x + 2.6, y, 3.0, 1.3, METAL2, 0.4)]
    for i in range(3): o += [tick(x + 1.7, y + 3.3 + 2.6 * i), R(x + 3.2, y + 2.9 + 2.6 * i, 3.8, 0.6, LIGHT, 0.2)]
    o += ['<ellipse cx="%.2f" cy="%.2f" rx="4.6" ry="3.6" fill="none" stroke="%s" stroke-width="0.25" stroke-dasharray="0.7 0.6"/>' % (x + 15.2, y + 6.6, MID)]
    for c, (mx, my) in ((UP, (13.6, 5.6)), (DOWN, (16.6, 7.6))):
        for px, py in zip(rng.normal(mx, 0.75, 5), rng.normal(my, 0.65, 5)): o += [C(x + px, y + py, 0.42, c)]
    o += [C(x + 21.0, y + 1.6, 0.5, "#B8C2CC"), cross(x + 21.0, y + 1.6, 1.3, UP)]
    return "".join(o)


def forest(x, y):
    o = [L(x + 11, y, x + 11, y + 11, MID, 0.25), L(x + 1, y + 11, x + 21, y + 11, INK, 0.25)]
    for i, (m, hw, sq) in enumerate(((14.8, 4.6, 0.55), (12.6, 2.6, 0.8), (15.6, 3.4, 0.65), (9.8, 4.2, 0.5), (13.8, 1.8, 0.95))):
        yy = y + 1.0 + 1.6 * i; o += [L(x + m - hw, yy, x + m + hw, yy, INK, 0.28), R(x + m - sq / 2, yy - sq / 2, sq, sq, INK)]
    o += ['<polygon points="%.2f,%.2f %.2f,%.2f %.2f,%.2f %.2f,%.2f" fill="%s"/>' % (x + 12.2, y + 9.4, x + 13.7, y + 8.6, x + 15.2, y + 9.4, x + 13.7, y + 10.2, TEAL[4])]
    return "".join(o)


def scatter(x, y, rng, icon_dir):
    o = [L(x + 3, y, x + 3, y + 11, INK, 0.25), L(x + 3, y + 11, x + 19, y + 11, INK, 0.25), L(x + 3.6, y + 10.4, x + 18.4, y + 1.0, MID, 0.25, 'stroke-dasharray="0.7 0.6"')]
    a = rng.normal(0, 1, 70); b = 0.45 * a + rng.normal(0, 0.9, 70)
    for p, q in zip(a, b):
        if abs(p) < 2.3 and abs(q) < 2.3: o += [C(x + 11 + p * 3.1, y + 5.6 - q * 2.1, 0.36, TEAL[3], extra='opacity="0.85"')]
    o += [sil(icon_dir, "human", x + 1.1, y + 6.2, 5.6, SP["Homo"][1]), sil(icon_dir, "mouse", x + 22.0, y + 11.2, 2.6, SP["Mus"][1])]
    return "".join(o)


def drug(x, y):
    """a drug and the protein it acts on, set in a cell membrane"""
    o = [G([R(-3.4, -1.25, 6.8, 2.5, "white", 1.25, BRAIN, 0.25), P("M0,-1.25 h2.15 a1.25,1.25 0 0 1 0,2.5 h-2.15 z", BRAIN, "none", 0)], x + 4.4, y + 3.0, 1, -32),
         arrow(x + 7.6, y + 4.9, x + 11.2, y + 6.6, MID, 0.4)]
    for yy in (y + 6.6, y + 9.0):
        o += [L(x + 9.6, yy, x + 21.6, yy, "#C9B79C", 0.9)]
    o += [R(x + 12.6, y + 4.6, 2.1, 6.4, TEAL[3], 1.0), R(x + 15.5, y + 4.6, 2.1, 6.4, TEAL[3], 1.0), C(x + 15.1, y + 4.4, 0.7, BRAIN)]
    return "".join(o)


# ------------------------------------------------------------------ the page
def build(n, icon_dir):
    rng = np.random.default_rng(11); f = lambda v: format(int(v), ","); o = []; Y0 = 3.4
    nds = lambda v: "%s dataset%s" % (f(v), "" if int(v) == 1 else "s")
    o += [T(0.0, 2.75, "a", F8, "start", "bold")]

    # ---- row A: 1 search, 2 screen, 3 where the data come from
    y = Y0; hA = 29.0
    o += [R(0, y, 49.0, hA, BAND, 1.6), badge(3.0, y + 3.4, 1, "Search")]
    for cx, fig_, cnt, sub in ((13.0, window(5.0, y + 6.6, "databases"), n["records_databases"], "GEO, ArrayExpress"), (36.0, papers(30.6, y + 6.6), n["records_mining"], "from %s papers" % f(n["papers_mined"]))):
        o += [fig_, T(cx, y + 23.4, B(f(cnt)) + " records", F7, "middle"), T(cx, y + 26.4, sub, anchor="middle", fill="#4A5663")]
    o += [arrow(50.0, y + hA / 2, 52.4, y + hA / 2, TEAL[4], 0.6, 1.4)]

    o += [R(53.4, y, 64.6, hA, BAND, 1.6), badge(56.4, y + 3.4, 2, "Screen")]
    lv = [(n["unique"], "screened", "%s not eligible" % f(n["not_eligible"])), (n["eligible"], "eligible", "%s not analysed" % f(n["not_analysed"])), (n["valid_datasets"], "with a comparison", "%s removed at quality review" % f(n["quality_removed"])), (n["datasets"], "datasets analysed", "")]
    wd = [34, 30.5, 27, 24.5, 22.5]; cx, pt = 73.6, 5.2
    for i, (cnt, lab, out) in enumerate(lv):
        ya, yb = y + 6.6 + pt * i, y + 6.6 + pt * (i + 1) - 0.45; wa, wb = wd[i], wd[i + 1]
        o += ['<polygon points="%.2f,%.2f %.2f,%.2f %.2f,%.2f %.2f,%.2f" fill="%s"/>' % (cx - wa / 2, ya, cx + wa / 2, ya, cx + wb / 2, yb, cx - wb / 2, yb, TEAL[i + 1]), T(cx, (ya + yb) / 2 + 0.8, B(f(cnt)) + " " + lab, F6, "middle", fill="white" if i >= 2 else INK)]
        if out: yo = yb + 0.95; o += [L(cx + wb / 2 + 1.0, yb + 0.2, cx + wb / 2 + 4.0, yb + 0.2, MID, 0.3, 'stroke-dasharray="0.6 0.6"'), T(cx + wb / 2 + 4.8, yo, out, F6, fill="#4A5663")]
    o += [arrow(119.0, y + hA / 2, 121.4, y + hA / 2, TEAL[4], 0.6, 1.4)]

    o += [R(122.4, y, 57.6, hA, BAND, 1.6), badge(125.4, y + 3.4, 3, "Datasets by species")]
    cols = [("Homo", "human", 6.2, False), ("Macaca", "macaque_mulatta", 4.7, False), ("Rattus", "rat", 3.3, True), ("Mus", "mouse", 3.1, True)]
    for yy, w_ in ((20.6, "brain"), (25.6, "blood")): o += [T(125.2, y + yy, w_, fill="#4A5663")]
    for k, (g, key, hh, rod) in enumerate(cols):
        cx = 138.6 + 11.8 * k; c = SP[g][1]
        o += [sil(icon_dir, key, cx, y + 13.2, hh, c), T(cx, y + 16.1, SP[g][0], anchor="middle", fill=c, weight="bold")]
        for yy, t_ in ((20.6, "brain"), (25.6, "blood")): o += [R(cx - 4.6, y + yy - 3.0, 9.2, 4.2, "white", 1.1), T(cx, y + yy, f(n[t_][g]), F7, "middle", "bold")]

    # ---- row B: 4 analysis
    y = y + hA + 2.2; hC = 20.6
    o += [R(0, y, W, hC, BAND, 1.6), badge(3.0, y + 3.4, 4, "Analysis")]
    steps = [("stroke vs control", lambda: volcano(0, 0, rng)), ("quality gates", lambda: gates(0, 0, rng)), ("pooled across datasets", lambda: forest(0, 0)), ("animal vs human", lambda: scatter(0, 0, rng, icon_dir)), ("drug targets", lambda: drug(0, 0))]
    for k, (lab, fn) in enumerate(steps):
        x0 = 11.0 + 34.6 * k; o += [G([fn()], x0, y + 5.4, 0.84), T(x0 + 9.4, y + 18.8, esc(lab), anchor="middle")]
        if k: o += [arrow(x0 - 10.2, y + 11.2, x0 - 5.8, y + 11.2, MID, 0.45, 1.2)]

    # ---- row D: 5 the question and the answer
    y = y + hC + 2.2; hD = 10.4
    o += [R(0, y, W, hD, TEAL[4], 1.6), R(84.0, y + 1.0, 95.0, hD - 2.0, "white", 1.2, extra='opacity="0.13"'), C(3.0, y + 3.4, 1.85, "white"), T(3.0, y + 4.18, 5, F65, "middle", "bold", TEAL[4])]
    o += [T(6.0, y + 4.3, "Do animals&#8217; stroke genes move the same", F7, weight="bold", fill="white"), T(6.0, y + 7.9, "way in the human brain?", F7, weight="bold", fill="white")]
    o += [sil(icon_dir, "mouse", 64.6, y + 7.6, 3.4, "white"), sil(icon_dir, "rat", 71.6, y + 7.9, 3.6, "white", True), arrow(76.4, y + 5.4, 79.0, y + 5.4, "white", 0.45, 1.1), sil(icon_dir, "human", 81.2, y + 9.0, 7.6, "white")]
    o += [T(86.4, y + 4.3, "%s of %s robust rodent genes move the same way in human brain" % (B("%.0f%%" % n["core_pct"]), f(n["core_n"])), fill="white"),
          T(86.4, y + 7.9, "all genes: r = %s (mouse), %s (rat) &#183; %s human brain datasets" % (B("%.2f" % n["r_mouse"]), B("%.2f" % n["r_rat"]), f(n["k_human"])), fill="white")]
    H = y + hD + 0.2
    return '<svg xmlns="http://www.w3.org/2000/svg" width="%gmm" height="%.2fmm" viewBox="0 0 %g %.2f" font-family="Arial, Helvetica, sans-serif">%s</svg>' % (W, H, W, H, "".join(o)), H


# ------------------------------------------------------------------ page, renderer, checker
CHECK_JS = """<script>
const T=[...document.querySelectorAll('svg#wf text')].map(t=>({s:t.textContent,b:t.getBoundingClientRect(),f:parseFloat(getComputedStyle(t).fontSize)}));
const V=document.querySelector('svg#wf').getBoundingClientRect(),ov=[],out=[];
for(let i=0;i<T.length;i++){const a=T[i].b;if(a.left<V.left-0.5||a.right>V.right+0.5||a.top<V.top-0.5||a.bottom>V.bottom+0.5)out.push(T[i].s);
 for(let j=i+1;j<T.length;j++){const b=T[j].b,w=Math.min(a.right,b.right)-Math.max(a.left,b.left),h=Math.min(a.bottom,b.bottom)-Math.max(a.top,b.top);if(w>0.6&&h>1.2)ov.push(T[i].s+' | '+T[j].s);}}
const p=document.createElement('pre');p.id='check';p.textContent=JSON.stringify({n:T.length,overlaps:ov,outside:out,minfont:Math.min(...T.map(t=>t.f))});document.body.appendChild(p);
</script>"""


def page(parts, height_mm, check=False):
    """parts: list of SVG strings stacked top to bottom on a 180 mm wide page"""
    return ('<!DOCTYPE html><html><head><meta charset="utf-8"><style>@page{size:%gmm %.2fmm;margin:0} html,body{margin:0;padding:0;background:#fff;width:%gmm;height:%.2fmm;overflow:hidden} '
            'svg{display:block}</style></head><body>%s%s</body></html>' % (W, height_mm, W, height_mm, "".join(parts), CHECK_JS if check else ""))


def _chrome(*args):
    with tempfile.TemporaryDirectory() as ud:
        r = subprocess.run([CHROME, "--headless", "--no-sandbox", "--disable-gpu", "--in-process-gpu", "--user-data-dir=" + ud, *args], capture_output=True, text=True, timeout=180)
    return r.stdout


def render(html_path, height_mm, pdf=None, png=None, dpi=300):
    url = "file://" + os.path.abspath(html_path)
    if pdf: _chrome("--no-pdf-header-footer", "--print-to-pdf=" + os.path.abspath(pdf), url); assert os.path.getsize(pdf) > 1000, pdf
    if png:
        css = 96 / 25.4; _chrome("--hide-scrollbars", "--force-device-scale-factor=%.6f" % (dpi / 96), "--window-size=%d,%d" % (round(W * css), round(height_mm * css)), "--screenshot=" + os.path.abspath(png), url)
        assert os.path.getsize(png) > 1000, png


def check(html_path):
    """text-on-text, text outside the drawing and the smallest font of the workflow (mm units: 6 pt = 2.117)"""
    m = re.search(r'<pre id="check">(.*?)</pre>', _chrome("--dump-dom", "file://" + os.path.abspath(html_path)), re.S); assert m, "the layout check of Fig 1a did not run"
    r = json.loads(_html.unescape(m.group(1))); bad = ["  text overlap: " + s for s in r["overlaps"]] + ["  text outside the drawing: " + s for s in r["outside"]]
    if r["minfont"] < F6 - 0.01: bad.append("  smallest font %.2f pt is below 6 pt" % (r["minfont"] / PT))
    print("layout Fig1a: %d texts, smallest font %.1f pt, %d issue(s)%s" % (r["n"], r["minfont"] / PT, len(bad), "".join("\n" + b for b in bad)), flush=True)
    return bad
