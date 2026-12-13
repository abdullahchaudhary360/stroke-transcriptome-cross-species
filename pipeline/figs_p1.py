"""Paper 1 main figures 1-6, drawn only from the result tables in <root>/meta_out, explore6 and meta (run figdata_p1.py first).
One command rebuilds them:  python figs_p1.py <root> [1 2 3 4 5 6]   ->  <root>/figures/FigN.pdf and .png
Order (v7, 6 Dec 2026): 1 data and flow, 2 agreement, 3 shared core and its cells, 4 drivers and time (circular map + exploratory panels
from figs_explore6_p1.py), 5 what explains agreement, 6 drug targets and model choice. Every figure passes check_layout (text on text,
text on points, bars, patches and lines, size) before it is written.
Palette: one colour per species everywhere (human = dark ink, the reference), red = up after stroke, blue = down.
Still to check against the target journal: exact width, fonts, file format. Fig 5 is a draft until the drug list is final."""
import os, sys
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.colors import LinearSegmentedColormap
from scipy import stats

SP = {"Mus": ("Mouse", "#E39A2D"), "Rattus": ("Rat", "#1B9E8F"), "Macaca": ("Macaque", "#8E6BBF"), "Homo": ("Human", "#22303C")}
INK, MID, LIGHT, BAND, UP, DOWN = "#22303C", "#8A94A0", "#D9DEE4", "#F3F5F7", "#C8463D", "#2F6FAE"
W = 7.2  # 183 mm, Nature double column (89 mm = 3.5 in single column); maximum height 170 mm = 6.69 in
PH = ["all", "acute", "subacute", "chronic"]
SPO = ["Mus_musculus", "Rattus_norvegicus", "Macaca_fascicularis", "Macaca_mulatta", "Homo_sapiens"]
RUN = {"meta_out": "Main analysis", "sens_without_largest_dataset": "Without the largest dataset", "sens_array_only": "Microarrays only",
       "sens_sequencing_only": "Sequencing only", "sens_hcop_orthologues": "One-to-one in HCOP too", "sens_brain_without_GSE56267": "Without GSE56267 (human)",
       "sens_blood_without_GSE16561": "Blood without GSE16561",
       "sens_blood_with_GSE199819": "Blood with GSE199819", "sens_blood_with_EMTAB2312": "Blood with E-MTAB-2312",
       "sens_check_blood_same": "Blood, repeat of main"}
LEVEL = {"unknown": "not stated", "Mus musculus": "mouse", "Rattus norvegicus": "rat", "Macaca fascicularis": "macaque (M. fascicularis)",
         "Macaca mulatta": "macaque (M. mulatta)", "transient (MCAO / ischaemia-reperfusion)": "transient MCAO",
         "distal MCAO, permanence not stated": "distal MCAO", "thrombotic / thromboembolic": "thromboembolic", "mixed": "several groups"}


CTO = ["myeloid", "endothelial", "astrocyte", "neuronal", "oligodendrocyte", "opc"]   # brain cell classes, same order and names in every figure
CTN = {"myeloid": "myeloid", "endothelial": "endothelial", "astrocyte": "astrocyte", "neuronal": "neuron", "oligodendrocyte": "oligodendrocyte", "opc": "OPC"}


LVORD = ["Rattus norvegicus", "Macaca fascicularis", "Macaca mulatta", "subacute", "chronic", "permanent MCAO", "MCAO, type not stated", "distal MCAO, permanence not stated",
         "photothrombotic", "thrombotic / thromboembolic", "male", "female", "mixed", "young", "adult", "middle-aged", "aged"]   # display order of factor levels; not stated last


def genus(s): return str(s).replace(" ", "_").split("_")[0]
def col(s): return SP[genus(s)][1]
def parts(stratum): return str(stratum).replace("__", "|").split("|")
def T(o, n): return pd.read_csv(os.path.join(o, n + ".csv"))
def pooled(o, n): return pd.read_csv(os.path.join(o, "pooled", n + ".tsv.gz"), sep="\t").set_index("gene")
def lev(x): return LEVEL.get(str(x), str(x))
def phase(ph): return "all phases" if ph == "all" else ph


def order_key(stratum):
    sp, t, ph = parts(stratum); return (0 if t == "brain" else 1, SPO.index(sp), PH.index(ph))


def name(s):
    s = str(s).replace(" ", "_")
    return SP[genus(s)][0] + (" (M. %s)" % s.split("_")[1] if genus(s) == "Macaca" and "_" in s else "")


def letter(ax, s):
    """panel letter: save() puts it at the top-left of the panel's drawn extent (labels included), on the panel title's line when there is
    one, and lines letters up across a row and down a column (8 pt bold lowercase, Nature style)"""
    ax.figure.__dict__.setdefault("_letters", []).append((ax, s))


def num(fmt, *v):
    """number text with a true minus sign (U+2212), as on the axes"""
    return (fmt % v).replace("-", "\u2212")


def zero(ax, vertical=True):
    (ax.axvline if vertical else ax.axhline)(0, color=MID, lw=0.5, zorder=0)


def species_legend(fig, keys, y=0.0):
    fig.legend(handles=[Line2D([], [], marker="o", ls="", color=SP[k][1], ms=4, label=SP[k][0]) for k in keys], loc="lower center",
               bbox_to_anchor=(0.5, y), ncol=len(keys), handletextpad=0.2, columnspacing=1.6)


def bold_heads(ax, heads):
    for t, h in zip(ax.get_yticklabels(), heads):
        if h: t.set_fontweight("bold")
    ax.tick_params(axis="y", length=0)


def save(fig, root, nm, width=W):
    """place the panel letters, check the layout, then write PDF (vector, fonts embedded) and PNG (300 dpi) at exactly `width` inches"""
    d = os.path.join(root, "figures"); os.makedirs(d, exist_ok=True)
    fig.set_dpi(300)   # measure at the PNG resolution: small text is up to 4% wider at 300 dpi than at 150 dpi
    place_letters(fig); box = check_layout(fig, nm, width)
    fig.savefig(os.path.join(d, nm + ".pdf"), bbox_inches=box); fig.savefig(os.path.join(d, nm + ".png"), dpi=300, bbox_inches=box)
    plt.close(fig); print("wrote", nm, flush=True)


def place_letters(fig):
    L = fig.__dict__.get("_letters", [])
    if not L: return
    fig.canvas.draw(); r = fig.canvas.get_renderer(); inv = fig.dpi_scale_trans.inverted(); P = []
    for ax, s in L:
        b = ax.get_tightbbox(r).transformed(inv); x, y = b.x0, b.y1 + 1.5 / 72
        tt = [t for t in (ax._left_title, ax.title) if t.get_visible() and t.get_text()]
        if tt:   # a title on the top line: the letter goes on the same line, left of it
            tb = tt[0].get_window_extent(r).transformed(inv)
            if tb.y1 >= b.y1 - 2 / 72 and tb.x0 - x >= 0.13: y = tb.y0
        P.append([x, y])
    P = np.array(P)
    for k, tol, f in ((1, 0.5, np.max), (0, 0.25, np.min)):   # rows share the highest top, columns the leftmost edge
        o = np.argsort(P[:, k]); grp = [[o[0]]]
        for i in o[1:]:
            (grp[-1].append(i) if P[i, k] - P[grp[-1][-1], k] < tol else grp.append([i]))
        for g in grp: P[g, k] = f(P[g, k])
    for (ax, s), (x, y) in zip(L, P):
        fig.text(x / fig.get_figwidth(), y / fig.get_figheight(), s, fontsize=8, fontweight="bold", va="bottom", ha="left", color=INK)


def _poly(t, r):
    """corners (display units) of a text's own box, rotated with the text (an annotation's leader line is not part of it)"""
    from matplotlib.text import Text
    e = Text.get_window_extent(t, r); rot = t.get_rotation()
    if rot % 180 == 0: return np.array([[e.x0, e.y0], [e.x1, e.y0], [e.x1, e.y1], [e.x0, e.y1]])
    t.set_rotation(0); e0 = Text.get_window_extent(t, r); t.set_rotation(rot)
    a = np.deg2rad(rot); R = np.array([[np.cos(a), -np.sin(a)], [np.sin(a), np.cos(a)]]); w, h = e0.width / 2, e0.height / 2
    return np.array([(e.x0 + e.x1) / 2, (e.y0 + e.y1) / 2]) + np.array([[-w, -h], [w, -h], [w, h], [-w, h]]) @ R.T


def _depth(P, Q):
    """overlap depth of two convex polygons (separating-axis test); 0 = apart"""
    d = np.inf
    for poly in (P, Q):
        for i in range(len(poly)):
            e = poly[(i + 1) % len(poly)] - poly[i]; n = np.array([-e[1], e[0]]); l = np.hypot(*n)
            if l == 0: continue
            a, b = P @ (n / l), Q @ (n / l); d = min(d, min(a.max(), b.max()) - max(a.min(), b.min()))
            if d <= 0: return 0.0
    return d


def check_layout(fig, nm, width):
    """report text that overlaps other text, text over data points, and the final size; returns the box to save (exact width)"""
    from matplotlib.text import Text
    from matplotlib.transforms import Bbox
    from matplotlib.collections import PathCollection
    from matplotlib.path import Path
    drawn, orig = [], Text.draw
    def rec(self, renderer):
        orig(self, renderer)
        if self.get_visible() and self.get_text().strip(): drawn.append(self)
    Text.draw = rec
    try: fig.canvas.draw()
    finally: Text.draw = orig
    r = fig.canvas.get_renderer(); pt = fig.dpi / 72; drawn = list(dict.fromkeys(drawn)); polys = [_poly(t, r) for t in drawn]; bad = []
    for i in range(len(drawn)):
        for j in range(i + 1, len(drawn)):
            if (polys[i][:, 0].max() < polys[j][:, 0].min() or polys[j][:, 0].max() < polys[i][:, 0].min() or
                    polys[i][:, 1].max() < polys[j][:, 1].min() or polys[j][:, 1].max() < polys[i][:, 1].min()): continue
            dd = _depth(polys[i], polys[j]) / pt
            if dd > 0.5: bad.append("  text overlap %.1f pt: %r | %r" % (dd, drawn[i].get_text()[:40], drawn[j].get_text()[:40]))
    pts = []
    for ax in fig.axes:
        ab = ax.get_window_extent(r)
        for a in list(ax.lines) + [c for c in ax.collections if isinstance(c, PathCollection)]:
            if not a.get_visible(): continue
            if hasattr(a, "get_marker"):
                if a.get_marker() in (None, "", "None", " ", "none") or a.get_marker() in ("|", "_"): continue
                xy = a.get_transform().transform(np.asarray(a.get_xydata(), float)); rad = np.full(len(xy), a.get_markersize() / 2 * pt)
            else:
                if not len(a.get_offsets()): continue
                xy = a.get_offset_transform().transform(np.asarray(a.get_offsets(), float)); s_ = np.asarray(a.get_sizes(), float)
                rad = np.sqrt(np.resize(s_ if len(s_) else [36.0], len(xy))) / 2 * pt
            k = np.isfinite(xy).all(axis=1)
            if a.get_clip_on(): k &= (xy[:, 0] >= ab.x0) & (xy[:, 0] <= ab.x1) & (xy[:, 1] >= ab.y0) & (xy[:, 1] <= ab.y1)
            pts.append(np.c_[xy[k], rad[k]])
    pts = np.vstack(pts) if pts else np.zeros((0, 3))
    # data marks other than points: bars and other patches (filled shapes) and drawn line paths, in data axes only
    # (diagram axes without axis lines - flow charts, the circular map - are checked for text-on-text only)
    shapes = []
    for ax in fig.axes:
        if not ax.axison: continue
        ab = ax.get_window_extent(r)
        for pa in ax.patches:
            if pa.get_visible() and pa.get_zorder() > 0 and pa.get_gid() != "bg":
                shapes.append(("bar or patch", pa.get_transform().transform_path(pa.get_path()), True, ab if pa.get_clip_on() else None))
        for ln in ax.lines:
            if ln.get_visible() and ln.get_zorder() >= 0 and ln.get_linestyle() not in ("None", "", " ", "none") and len(ln.get_xydata()) > 1:   # zorder < 0: faint background guides
                shapes.append(("line", ln.get_transform().transform_path(ln.get_path()), False, ab if ln.get_clip_on() else None))
        for sp_ in ax.spines.values():
            if sp_.get_visible(): shapes.append(("axis line", sp_.get_transform().transform_path(sp_.get_path()), False, None))
    sh = 0.6 * pt   # tolerance: the box of a text is a little larger than its letters
    for t, p in zip(drawn, polys):
        if t.get_gid() == "inmark": continue   # a label written inside its own mark on purpose (bubble, bar, cell)
        x0, y0 = p.min(axis=0) + sh; x1, y1 = p.max(axis=0) - sh
        if len(pts):   # points: centre within one marker radius of the text box
            dx = np.maximum(np.maximum(x0 - pts[:, 0], pts[:, 0] - x1), 0); dy = np.maximum(np.maximum(y0 - pts[:, 1], pts[:, 1] - y1), 0)
            k = int((np.hypot(dx, dy) < pts[:, 2]).sum())
            if k: bad.append("  text over %d data point(s): %r" % (k, t.get_text()[:50]))
        hit = {}
        for kind, path, filled, clip in shapes:
            bx = Bbox.from_extents(x0, y0, x1, y1)
            if clip is not None:
                if bx.x1 <= clip.x0 or bx.x0 >= clip.x1 or bx.y1 <= clip.y0 or bx.y0 >= clip.y1: continue
                bx = Bbox.from_extents(max(bx.x0, clip.x0), max(bx.y0, clip.y0), min(bx.x1, clip.x1), min(bx.y1, clip.y1))
            if bx.width > 0 and bx.height > 0 and path.intersects_bbox(bx, filled=filled): hit[kind] = hit.get(kind, 0) + 1
        for kind, k in hit.items(): bad.append("  text over %d %s(s): %r" % (k, kind, t.get_text()[:50]))
    tb = fig.get_tightbbox(r); cx = (tb.x0 + tb.x1) / 2
    box = Bbox.from_extents(cx - width / 2, tb.y0 - 0.03, cx + width / 2, tb.y1 + 0.03)
    if tb.width > width + 0.005: bad.append("  content is %.1f mm wide, more than %.0f mm" % (tb.width * 25.4, width * 25.4))
    for t, p in zip(drawn, polys):
        q = p / fig.dpi
        if q[:, 0].min() < box.x0 or q[:, 0].max() > box.x1 or q[:, 1].min() < box.y0 or q[:, 1].max() > box.y1: bad.append("  text outside the canvas: %r" % t.get_text()[:40])
    print("layout %s: %.0f x %.0f mm, %d texts, %d issue(s)%s" % (nm, width * 25.4, box.height * 25.4, len(drawn), len(bad), "".join("\n" + b for b in bad)), flush=True)
    return box


def setup():
    plt.style.use(os.path.join(os.path.dirname(os.path.abspath(__file__)), "nature.mplstyle"))
    plt.rcParams.update({"axes.labelpad": 2.5, "legend.handlelength": 1.2, "xtick.major.pad": 2, "ytick.major.pad": 2, "axes.edgecolor": INK,
                         "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK, "text.color": INK, "mathtext.default": "regular",
                         "axes.titlesize": 7, "axes.titleweight": "bold", "axes.titlelocation": "left", "axes.titlepad": 4})


# ------------------------------------------------------------------ silhouettes (PhyloPic, public domain / CC0) and drawn symbols
ROOT = None; _ICON = {}


def _symbol(kind):
    """brain and blood-drop symbols drawn here (no outside artwork); returned as an RGBA mask like the PhyloPic PNGs"""
    from matplotlib.patches import Ellipse, Polygon, Circle
    f = plt.figure(figsize=(2.4, 2.0), dpi=160); ax = f.add_axes([0, 0, 1, 1]); ax.set_xlim(-1.3, 1.3); ax.set_ylim(-1.1, 1.0); ax.axis("off"); f.patch.set_facecolor("white")
    if kind == "brain":
        for xy, w, h in (((-0.05, 0.12), 2.1, 1.25), ((-0.62, -0.02), 1.0, 0.95), ((0.55, 0.05), 1.05, 1.0), ((-0.15, -0.36), 1.25, 0.55), ((0.66, -0.52), 0.66, 0.44)):
            ax.add_patch(Ellipse(xy, w, h, color="black", lw=0))
        ax.add_patch(Polygon([(0.16, -0.45), (0.44, -0.45), (0.54, -1.0), (0.32, -1.0)], color="black", lw=0))
        for xs, ys in (([-0.82, -0.3, 0.2], [-0.22, -0.12, -0.02]), ([-0.02, -0.12, -0.2], [0.72, 0.42, 0.1]), ([0.45, 0.5, 0.42], [0.6, 0.3, 0.02]), ([-0.6, -0.55, -0.62], [0.52, 0.3, 0.1]), ([0.42, 0.66, 0.9], [-0.52, -0.46, -0.52])):
            ax.plot(xs, ys, color="white", lw=3.2, solid_capstyle="round")
    elif kind == "blood":
        ax.add_patch(Circle((0, -0.35), 0.62, color="black", lw=0)); ax.add_patch(Polygon([(-0.55, -0.07), (0.55, -0.07), (0, 0.95)], color="black", lw=0))
        ax.plot([-0.32, -0.38, -0.3], [-0.2, -0.45, -0.66], color="white", lw=3.5, solid_capstyle="round")
    elif kind == "microarray":   # a chip with a grid of spots
        ax.add_patch(Polygon([(-0.95, -0.95), (0.95, -0.95), (0.95, 0.95), (-0.95, 0.95)], color="black", lw=0))
        for i in range(4):
            for j in range(4): ax.add_patch(Circle((-0.6 + 0.4 * i, -0.6 + 0.4 * j), 0.12, color="white", lw=0))
    elif kind == "bulk":         # a tube with a tissue lysate
        ax.add_patch(Polygon([(-0.45, 0.9), (0.45, 0.9), (0.45, -0.2), (0.0, -1.0), (-0.45, -0.2)], color="black", lw=0)); ax.add_patch(Polygon([(-0.62, 0.95), (0.62, 0.95), (0.62, 0.72), (-0.62, 0.72)], color="black", lw=0))
        ax.add_patch(Polygon([(-0.27, 0.58), (0.27, 0.58), (0.27, 0.12), (-0.27, 0.12)], color="white", lw=0))
    elif kind == "singlecell":   # separate cells with nuclei
        for x, y, r in ((-0.6, 0.38, 0.38), (0.3, 0.55, 0.32), (0.72, -0.2, 0.36), (-0.12, -0.5, 0.42), (-0.9, -0.5, 0.24)):
            ax.add_patch(Circle((x, y), r, color="black", lw=0)); ax.add_patch(Circle((x + r * 0.2, y + r * 0.15), r * 0.36, color="white", lw=0))
    else:                        # spatial: a tissue section with a grid of capture spots
        ax.add_patch(Ellipse((0, 0), 2.3, 1.75, color="black", lw=0))
        for i in range(-2, 3):
            for j in range(-2, 3):
                if (i * 0.42) ** 2 / 1.1 + (j * 0.34) ** 2 / 0.62 < 0.9: ax.add_patch(Circle((i * 0.42, j * 0.34), 0.09, color="white", lw=0))
    f.canvas.draw(); g = np.asarray(f.canvas.buffer_rgba()).astype(float)[..., :3].mean(axis=2) / 255; plt.close(f)
    rows, cols = np.where(g < 0.5); g = g[rows.min():rows.max() + 1, cols.min():cols.max() + 1]
    out = np.zeros(g.shape + (4,)); out[..., 3] = 1 - g; return out


def icon(ax, key, xy, h_pt, color, xycoords="data", align=(0.5, 0.5), flip=False, offset=None):
    from matplotlib.offsetbox import OffsetImage, AnnotationBbox
    if key not in _ICON:
        if key in ("brain", "blood", "microarray", "bulk", "singlecell", "spatial"): _ICON[key] = _symbol(key)
        else:
            from PIL import Image
            _ICON[key] = np.asarray(Image.open(os.path.join(ROOT, "figures", "icons_phylopic", key + ".png")).convert("RGBA")).astype(float) / 255
    arr = _ICON[key].copy(); arr[..., :3] = matplotlib.colors.to_rgb(color)
    if flip: arr = arr[:, ::-1]
    kw = dict(xybox=offset, boxcoords="offset points") if offset else {}
    ax.add_artist(AnnotationBbox(OffsetImage(arr, zoom=h_pt / arr.shape[0]), xy, xycoords=xycoords, frameon=False, box_alignment=align, pad=0, annotation_clip=False, **kw))


# ------------------------------------------------------------------ Fig 1: what exists and who is missing
SEXC = [("male only", "#2F6FAE"), ("female only", "#C8463D"), ("both sexes", "#8A6FB0"), ("not stated", LIGHT)]
AGEC = [("young", "#A9CDD0"), ("adult", "#5FA3A8"), ("middle-aged", "#17616B"), ("several groups, none aged", "#8A94A0"), ("several groups, some aged", "#E39A2D"),
        ("aged only", "#C8463D"), ("not classified", "#EEF0F2"), ("not stated", LIGHT)]
PLATC = [("microarray", "#A9B4C0"), ("bulk RNA-seq", "#5B7083"), ("single-cell", "#17616B"), ("spatial", "#E39A2D")]
TT = dict(root=83.51, primate=28.90, rodent=13.27, macaque=3.21)   # TimeTree adjusted ages (Mya), TIMETREE-DIVERGENCE-2026-12-01.csv


def age_cat(x):   # same grouping as figs_supp_p1.s6
    if x.startswith("multiple groups"): return "several groups, some aged" if "aged" in x.replace("middle-aged", "") else "several groups, none aged"
    return {"young": "young", "adult": "adult", "middle-aged": "middle-aged", "aged": "aged only", "not stated": "not stated"}.get(x.split(" (")[0], "not classified")


def stacked(ax, rows, column, gencol, cats, min_label=4, callout=()):
    for k, gen in enumerate(rows):
        left = 0
        for cat, c in cats:
            v = int(((gencol == gen) & (column == cat)).sum())
            if v:
                ax.barh(k, v, left=left, color=c, edgecolor="white", linewidth=0.6, height=0.62)
                if v >= min_label: ax.text(left + v / 2, k, str(v), ha="center", va="center", fontsize=5.5 if v >= 8 else 4.8, gid="inmark",
                                           color=INK if c in (LIGHT, "#EEF0F2", "#A9CDD0", "#A9B4C0") else "white")
                elif cat in callout:   # a segment too thin to read gets a labelled pointer, so that small counts are not lost
                    ax.annotate("%s: %d" % (cat, v), xy=(left + v / 2, k - 0.31), xytext=(left + v / 2 + 9, k - 0.5), fontsize=5.5, color=c, fontweight="bold", va="bottom", ha="left",
                                arrowprops=dict(arrowstyle="-", color=c, lw=0.7, shrinkA=0, shrinkB=0))
                left += v
    ax.set_yticks(range(len(rows))); ax.set_yticklabels([SP[k][0] for k in rows]); ax.set_ylim(len(rows) - 0.5, -0.5)
    present = [(cat, c) for cat, c in cats if (column == cat).any()]
    return [Patch(facecolor=c, label=cat) for cat, c in present]


_a_PLAT = [("microarray", "#DDCC77"), ("bulk RNA-seq", "#CC6677"), ("single-cell", "#882255"), ("spatial", "#88CCEE")]   # Fig 1f only (Tol muted: colour-blind safe, no species colour)


def _a_glyph(ax, kind, x, y, s, c, lw=0.75):
    """small line pictograms for the flow in Fig 1a, drawn here (no outside artwork): centre (x, y), size s, in the axes' units"""
    from matplotlib.patches import Circle, Ellipse, Arc, Polygon, Rectangle
    kw = dict(fill=False, ec=c, lw=lw, joinstyle="round"); ln = dict(color=c, lw=lw, solid_capstyle="round", solid_joinstyle="round")
    if kind == "search":      # magnifier
        ax.add_patch(Circle((x - .08 * s, y + .08 * s), .3 * s, **kw)); ax.plot([x + .15 * s, x + .42 * s], [y - .15 * s, y - .42 * s], **dict(ln, lw=lw * 1.6))
    elif kind == "screen":    # filter funnel
        ax.add_patch(Polygon([(x - .44 * s, y + .38 * s), (x + .44 * s, y + .38 * s), (x + .1 * s, y), (x + .1 * s, y - .42 * s), (x - .1 * s, y - .3 * s), (x - .1 * s, y)], closed=True, **kw))
    elif kind == "data":      # database
        ax.add_patch(Ellipse((x, y + .28 * s), .76 * s, .26 * s, **kw))
        for dy in (0.0, -.28): ax.add_patch(Arc((x, y + dy * s), .76 * s, .26 * s, theta1=180, theta2=360, ec=c, lw=lw))
        for dx in (-.38, .38): ax.plot([x + dx * s] * 2, [y + .28 * s, y - .28 * s], **ln)
    elif kind == "quality":   # check mark
        ax.add_patch(Circle((x, y), .42 * s, **kw)); ax.plot([x - .2 * s, x - .04 * s, x + .22 * s], [y, y - .17 * s, y + .17 * s], **dict(ln, lw=lw * 1.4))
    else:                     # analysis: bars
        for dx, hh in ((-.3, .34), (0, .6), (.3, .86)): ax.add_patch(Rectangle((x + dx * s - .1 * s, y - .42 * s), .2 * s, hh * s, fc=c, ec="none"))


def _a_flow(ax, steps):
    """Fig 1a: the study flow as five cards (count, what it counts; a short note under each), light to dark towards the analysed set"""
    from matplotlib.patches import FancyBboxPatch, Polygon
    fig = ax.figure; p = ax.get_position(); w, h = p.width * fig.get_figwidth() * 72, p.height * fig.get_figheight() * 72   # axes units = points
    ax.axis("off"); ax.set_xlim(0, w); ax.set_ylim(0, h)
    shades = ["#E9EDF1", "#D3DDE5", "#A9CDD0", "#4E979D", "#17616B"]; gap = 14.0; cw = (w - gap * (len(steps) - 1)) / len(steps); y0 = 17.0; ym = (y0 + h) / 2
    for i, (n_, lab, sub, kind) in enumerate(steps):
        x0 = i * (cw + gap); fg = "white" if i >= 3 else INK
        ax.add_patch(FancyBboxPatch((x0, y0), cw, h - y0, boxstyle="round,pad=0,rounding_size=4.5", fc=shades[i], ec="none"))
        ax.text(x0 + 8, h - 16.5, n_, ha="left", va="baseline", fontsize=13, fontweight="bold", color=fg)
        for k, line in enumerate(lab.split("\n")): ax.text(x0 + 8, h - 28.5 - 6.9 * k, line, ha="left", va="baseline", fontsize=5.8, color=fg)   # line by line: the same baselines in every card
        _a_glyph(ax, kind, x0 + cw - 14, h - 13.5, 12, fg)
        for k, line in enumerate(sub.split("\n")): ax.text(x0 + 8, y0 - 8.0 - 6.2 * k, line, ha="left", va="baseline", fontsize=5.3, color="#5F6B78")
        if i: xm = x0 - gap / 2; ax.add_patch(Polygon([(xm - 2.4, ym + 3.4), (xm + 2.8, ym), (xm - 2.4, ym - 3.4)], closed=True, fc=MID, ec="none"))


def fig1(root):
    from matplotlib.patches import Polygon
    DE = pd.read_csv(os.path.join(root, "de", "DE_INDEX.csv")); DE = DE[DE.status == "ok"]
    A0 = pd.read_csv(os.path.join(root, "meta", "ANALYSIS_SET.csv")); A0 = A0[A0.tissue_class.isin(["brain", "blood"])]; A = A0.set_index("contrast_id")
    DE = DE.assign(tc=DE.contrast.map(A.tissue_class), platform=DE.contrast.map(A.platform), gen=[genus(x) for x in DE.species], phase=DE.contrast.map(A.phase)); DE = DE[DE.tc.isin(["brain", "blood"])]   # phase as used in the analysis (ANALYSIS_SET; DE_INDEX keeps the phase of the DE run)
    K = pd.read_csv(os.path.join(root, "figures", "STUDY-FLOW-COUNTS.csv")).set_index("stage")["count"].astype(int)   # same counts as Supplementary Fig. S8
    UC = pd.read_csv(os.path.join(root, "meta_out", "USED_CONTRASTS.csv")); npool = int(DE.contrast.isin(set(UC.contrast)).sum())
    cov = pd.read_csv(os.path.join(root, "meta", "DATASET_COVARIATES.csv"), dtype=str).fillna(""); an = cov[~cov.species.str.startswith("Homo")].assign(gen=lambda t: [genus(x) for x in t.species])
    nd, nc, nd0, nc0 = DE.accession.nunique(), len(DE), A0.accession.nunique(), len(A0)
    print("fig1 counts: valid datasets %d (%d comparisons) -> analysed datasets %d, comparisons %d, by genus %s" % (nd0, nc0, nd, nc, DE.groupby("gen").size().to_dict()), flush=True)
    fig = plt.figure(figsize=(W, 6.32)); G0 = fig.add_gridspec(3, 1, height_ratios=[0.44, 1.1, 0.72], hspace=0.38, left=0.07, right=0.985, top=0.975, bottom=0.1)

    p = G0[0].get_position(fig); ax = fig.add_axes([0.02, p.y0, p.x1 - 0.02, p.height]); f = lambda v: format(int(v), ",")   # full width: letter a lines up with b and d
    _a_flow(ax, [(f(K.records_databases + K.records_mining), "records found", "GEO and ArrayExpress search;\nmining of %s papers" % f(K.papers_mined), "search"),
                 (f(K.records_screened_first), "records screened", "%s excluded with reasons;\n%s eligible" % (f(K.records_screened_first - K.records_eligible), f(K.records_eligible)), "screen"),
                 (f(nd0), "GEO datasets with a\nvalid comparison", "%d comparisons" % nc0, "data"),
                 (f(nd), "datasets passed\nquality review", "%d comparisons removed (arm\nlabels, sample identity, scale)" % (nc0 - nc), "quality"),
                 (f(nc), "comparisons analysed", "%d enter the pooled profiles\n(one per dataset in each stratum)" % npool, "analysis")])
    letter(ax, "a")

    mid = G0[1].subgridspec(1, 5, width_ratios=[0.95, 1.0, 0.58, 0.5, 1.5], wspace=0.04)
    ax = fig.add_subplot(mid[0, 0]); tips = [("Homo", "human", "Human", 0, 30), ("Macaca", "macaque_mulatta", "Macaque\nM. mulatta", 1, 20), ("Macaca", "macaque_fascicularis", "Macaque\nM. fascicularis", 2, 23),
                                             ("Rattus", "rat", "Rat", 3, 14), ("Mus", "mouse", "Mouse", 4, 12)]
    def branch(x0, x1, y, c=INK): ax.plot([x0, x1], [y, y], color=c, lw=1.6, solid_capstyle="round")
    ym_, yp, yr = 1.5, 0.75, 3.5; yroot = (yp + yr) / 2
    branch(TT["macaque"], 0, 1, SP["Macaca"][1]); branch(TT["macaque"], 0, 2, SP["Macaca"][1]); ax.plot([TT["macaque"]] * 2, [1, 2], color=SP["Macaca"][1], lw=1.6, solid_capstyle="round")
    branch(TT["primate"], TT["macaque"], ym_, SP["Macaca"][1]); branch(TT["primate"], 0, 0, SP["Homo"][1]); ax.plot([TT["primate"]] * 2, [0, ym_], color=INK, lw=1.6, solid_capstyle="round")
    branch(TT["rodent"], 0, 3, SP["Rattus"][1]); branch(TT["rodent"], 0, 4, SP["Mus"][1]); ax.plot([TT["rodent"]] * 2, [3, 4], color=INK, lw=1.6, solid_capstyle="round")
    branch(TT["root"], TT["primate"], yp); branch(TT["root"], TT["rodent"], yr); ax.plot([TT["root"]] * 2, [yp, yr], color=INK, lw=1.6, solid_capstyle="round"); branch(TT["root"] + 5, TT["root"], yroot)
    for xx, yy in ((TT["root"], yroot), (TT["primate"], yp), (TT["rodent"], yr), (TT["macaque"], ym_)):
        ax.plot(xx, yy, "o", color="white", mec=INK, mew=1.0, ms=4.4, zorder=5); ax.text(xx + 3.4, yy - 0.2, "%.0f Mya" % xx, fontsize=5.5, ha="right", va="bottom", color=INK)
    for g_, key, lab, y_, hp in tips:
        icon(ax, key, (-3.5, y_), hp, SP[g_][1], align=(0, 0.5)); lab = lab.split("\n")
        ax.annotate(lab[0], (-3.5, y_), xytext=(40, 3.2 if len(lab) > 1 else 0), textcoords="offset points", ha="left", va="center", fontsize=6, color=SP[g_][1], fontweight="bold", annotation_clip=False)
        if len(lab) > 1: ax.annotate(lab[1], (-3.5, y_), xytext=(40, -3.6), textcoords="offset points", ha="left", va="center", fontsize=5.8, color=SP[g_][1], style="italic", annotation_clip=False)
    ax.set_xlim(TT["root"] + 7, -1); ax.set_ylim(4.65, -0.65); ax.set_yticks([]); ax.spines["left"].set_visible(False)
    ax.set_xticks([80, 60, 40, 20, 0]); ax.set_xlabel("Time since the species split (million years ago)"); letter(ax, "b")
    for xv in (80, 60, 40, 20): ax.axvline(xv, ymax=0.9, color=LIGHT, lw=0.5, ls=(0, (1, 2)), zorder=-2)   # stop below the key
    ax.plot(0.03, 0.975, "o", color="white", mec=INK, mew=0.9, ms=3.8, transform=ax.transAxes, clip_on=False); ax.text(0.065, 0.975, "last common ancestor, with its age", transform=ax.transAxes, va="center", fontsize=5.3, color=MID)

    ax = fig.add_subplot(mid[0, 2]); cnt = DE.assign(tip=[("Macaque\nM. %s" % str(x).split(" ")[1]) if g == "Macaca" else SP[g][0] for x, g in zip(DE.species, DE.gen)])
    for g, key, tip, y, hp in tips:
        for off, tc, al in ((-0.19, "brain", 1.0), (0.19, "blood", 0.42)):
            v = cnt[(cnt.tip == tip) & (cnt.tc == tc)].accession.nunique()
            ax.barh(y + off, v, height=0.34, color=SP[g][1], alpha=al, edgecolor="none"); ax.text(v + 2, y + off, str(v), va="center", fontsize=5.5, color=INK)
    ax.set_ylim(4.65, -0.65); ax.set_yticks([]); ax.spines["left"].set_visible(False); ax.set_xlim(0, cnt.groupby(["tip", "tc"]).accession.nunique().max() * 1.22); ax.set_xlabel("Datasets analysed")
    for yy, key, txt, c in ((0.965, "brain", "brain (dark bar)", MID), (0.885, "blood", "blood (light bar)", UP)):
        icon(ax, key, (0.36, yy), 8.5, c, xycoords="axes fraction", align=(0.5, 0.5)); ax.text(0.5, yy, txt, transform=ax.transAxes, va="center", fontsize=5.5, clip_on=False)

    ax = fig.add_subplot(mid[0, 4]); rows = ["Homo", "Macaca", "Rattus", "Mus"]; phs = ["acute", "subacute", "chronic", "unknown"]; mx = DE.groupby(["gen", "tc", "phase"]).size().max()
    grow = (0.9 * ax.get_position().width * W * 72 / 10.5) ** 2 - 42   # the largest bubble is 0.9 of the column pitch wide: neighbours never touch
    for bi, tc in enumerate(("brain", "blood")):
        for pi, ph in enumerate(phs):
            x = bi * 4.7 + pi
            for ri, g in enumerate(rows):
                v = int(((DE.gen == g) & (DE.tc == tc) & (DE.phase == ph)).sum())
                if v: ax.scatter(x, ri, s=42 + grow * v / mx, color=SP[g][1], alpha=0.95 if tc == "brain" else 0.45, linewidths=0); ax.text(x, ri, str(v), ha="center", va="center", fontsize=5.5, gid="inmark", color="white" if (tc == "brain" and (g == "Homo" or v / mx > 0.1)) else INK)
                else: ax.plot(x, ri, "o", color=LIGHT, ms=2.2)
        icon(ax, tc, (bi * 4.7 + 0.7, -1.0), 11, MID if tc == "brain" else UP); ax.text(bi * 4.7 + 1.6, -1.0, tc.capitalize(), ha="left", va="center", fontsize=6.5, fontweight="bold")
    for ri, (g, key, hp) in enumerate((("Homo", "human", 17), ("Macaca", "macaque_mulatta", 11), ("Rattus", "rat", 8.5), ("Mus", "mouse", 8))): icon(ax, key, (-1.35, ri), hp, SP[g][1])
    ax.set_xticks([bi * 4.7 + pi for bi in range(2) for pi in range(4)]); ax.set_xticklabels(["acute", "subacute", "chronic", "not stated"] * 2, fontsize=5.5, rotation=35, ha="right", rotation_mode="anchor")
    ax.set_yticks(range(4)); ax.set_yticklabels([SP[g][0] for g in rows]); ax.set_ylim(3.6, -0.75); ax.set_xlim(-2.1, 8.4); ax.tick_params(length=0); ax.tick_params(axis="y", pad=2)
    for sname in ("left", "bottom"): ax.spines[sname].set_visible(False)
    ax.set_xlabel("Time after stroke (number = comparisons)"); letter(ax, "c")
    q = ax.get_position(); ax.set_position([q.x0, q.y0 + 0.02, q.width, q.height - 0.02])   # keeps the axis title clear of the title of panel f below

    bot = G0[2].subgridspec(1, 3, width_ratios=[1, 1, 1], wspace=0.5); agec = an.age_class.map(age_cat); rod = an.gen.isin(["Mus", "Rattus"])
    ax = fig.add_subplot(bot[0, 0]); h = stacked(ax, ["Mus", "Rattus", "Macaca"], an.sex, an.gen, SEXC, callout=("female only",)); ax.set_xlabel("Animal datasets"); ax.set_title("Sex of the animals", loc="left", fontweight="bold", pad=4); ax.set_ylim(2.75, -0.75)
    ax.text(0.98, 0.04, "female only:\n%d of %d datasets" % (int((an.sex == "female only").sum()), len(an)), transform=ax.transAxes, ha="right", fontsize=6, color=UP, fontweight="bold")
    ax.legend(handles=h, loc="upper left", bbox_to_anchor=(-0.02, -0.25), ncol=2, columnspacing=0.9, handletextpad=0.3, handlelength=0.9); letter(ax, "d")
    ax = fig.add_subplot(bot[0, 1]); h = stacked(ax, ["Mus", "Rattus"], agec, an.gen, AGEC, callout=("aged only", "several groups, some aged")); ax.set_xlabel("Rodent datasets"); ax.set_title("Age of the animals", loc="left", fontweight="bold", pad=4); ax.set_ylim(2.05, -0.75)
    ax.text(0.98, 0.04, "any aged animals:\n%d of %d datasets" % (int((rod & agec.isin(["aged only", "several groups, some aged"])).sum()), int(rod.sum())), transform=ax.transAxes, ha="right", fontsize=6, color=UP, fontweight="bold")
    ax.legend(handles=h, loc="upper left", bbox_to_anchor=(-0.02, -0.25), ncol=2, columnspacing=0.9, handletextpad=0.3, handlelength=0.9); letter(ax, "e")
    ax = fig.add_subplot(bot[0, 2]); ds = DE.drop_duplicates(["accession", "platform"]); plat = ds.platform.map(lambda x: "bulk RNA-seq" if str(x).startswith("bulk RNA-seq") else str(x))
    h = stacked(ax, ["Mus", "Rattus", "Macaca", "Homo"], plat, ds.gen, _a_PLAT); ax.set_xlabel("Datasets"); ax.set_title("Measurement platform", loc="left", fontweight="bold", pad=4)
    for t in ax.texts:   # dark numbers on the two light colours
        if any(b.contains_point(ax.transData.transform(t.get_position())) and b.get_facecolor()[:3] in [matplotlib.colors.to_rgb(c) for _, c in (_a_PLAT[0], _a_PLAT[3])] for b in ax.patches): t.set_color(INK)
    for (xx, yy), (pname, pc), key in zip(((0.03, -0.35), (0.5, -0.35), (0.03, -0.52), (0.5, -0.52)), _a_PLAT, ("microarray", "bulk", "singlecell", "spatial")):
        icon(ax, key, (xx, yy), 10, pc, xycoords="axes fraction", align=(0.5, 0.5)); ax.text(xx + 0.1, yy, pname, transform=ax.transAxes, va="center", fontsize=5.8, clip_on=False)
    letter(ax, "f")
    save(fig, root, "Fig1")


# ------------------------------------------------------------------ Fig 2: how well do species agree
def fig2(root):
    o = os.path.join(root, "meta_out"); C = T(o, "CONCORDANCE")
    fig = plt.figure(figsize=(W, 6.9)); G0 = fig.add_gridspec(2, 1, height_ratios=[1, 1.8], hspace=0.36)
    top = G0[0].subgridspec(1, 3, width_ratios=[1, 1, 1.05], wspace=0.62)
    bot = G0[1].subgridspec(1, 2, width_ratios=[1.6, 1], wspace=0.17)
    hum = pooled(o, "Homo_sapiens__brain__all")
    for i, sp in enumerate(("Mus_musculus", "Rattus_norvegicus")):
        ax = fig.add_subplot(top[0, i]); an = pooled(o, sp + "__brain__all")
        j = an.index.intersection(hum.index); x, y = an.loc[j, "log2fc"].to_numpy(float), hum.loc[j, "log2fc"].to_numpy(float)
        ok = np.isfinite(x) & np.isfinite(y); x, y = x[ok], y[ok]
        row = C[(C.animal == sp + "|brain|all") & (C.human == "Homo_sapiens|brain|all")].iloc[0]
        # self-check: the cloud drawn here is the gene set behind the number printed on it
        assert abs(stats.spearmanr(x, y)[0] - row.raw_spearman) < 0.005 and len(x) == int(row.n_genes), (sp, len(x), row.n_genes)
        # axes cover the central 99.5% of genes on each side; the few outside are left out of the drawing (not piled on the edge)
        (x0, x1), (y0, y1) = np.quantile(x, [0.0025, 0.9975]), np.quantile(y, [0.0025, 0.9975]); k = (x >= x0) & (x <= x1) & (y >= y0) & (y <= y1)
        ax.hexbin(x[k], y[k], gridsize=58, extent=(x0, x1, y0, y1), bins="log", linewidths=0, mincnt=1, rasterized=True,
                  cmap=LinearSegmentedColormap.from_list("d", ["#E6E9ED", col(sp), "#1B1F24"]))
        ax.set_xlim(x0, x1); ax.set_ylim(y0, y1); print("fig2 %s: %.1f%% of %d genes inside the axes" % (sp, k.mean() * 100, len(x)), flush=True)
        zero(ax); zero(ax, False)
        ax.set_title("r = %.2f" % row.raw_spearman, fontsize=8, pad=11)   # numbers above the plot, clear of the genes and the zero lines
        ax.text(0.0, 1.02, "%s genes, %.0f%% move the same way" % (format(int(row.n_genes), ","), np.mean(np.sign(x) == np.sign(y)) * 100), transform=ax.transAxes, va="bottom", fontsize=5.5, color=INK)
        ax.set_xlabel("%s brain (%d datasets)\npooled log$_2$ fold change" % (name(sp), row.k_animal))
        ax.set_ylabel("Human brain (%d datasets)\npooled log$_2$ fold change" % row.k_human); letter(ax, "ab"[i])
        icon(ax, "mouse" if sp.startswith("Mus") else "rat", (0.97, 0.04), 11, col(sp), xycoords="axes fraction", align=(1, 0)); icon(ax, "human", (0.97, 0.97), 22, SP["Homo"][1], xycoords="axes fraction", align=(1, 1))

    ax = fig.add_subplot(top[0, 2]); B = T(o, "BENCHMARK_MATCHED_SIZE"); D = T(o, "BENCHMARK_DRAWS"); labs = []
    for k, (_, r) in enumerate(B.iterrows()):
        c = col(r.drawn_species)
        for b in ax.violinplot(D.rho[D.benchmark == r.benchmark].dropna().to_numpy(), positions=[k], orientation="horizontal", widths=0.8, showextrema=False)["bodies"]:
            b.set_facecolor(c); b.set_alpha(0.4); b.set_edgecolor("none")
        ax.plot([r.p2_5, r.p97_5], [k, k], color=c, lw=1.3, solid_capstyle="round"); ax.plot(r["median"], k, "o", mfc="white", mec=c, mew=0.9, ms=3.8)
        ax.plot(r.observed_human_vs_reference, k, "D", color=SP["Homo"][1], ms=4.2, zorder=5)
        a, b_ = name(r.drawn_species).lower(), name(r.reference).lower()
        labs.append("%d %s vs\n%s" % (r.k_drawn, a, "the other %s" % a if a == b_ else "all %s" % b_))
    ax.set_yticks(range(len(B))); ax.set_yticklabels(labs); ax.invert_yaxis()
    ax.set_xlabel("Agreement (Spearman r) that\n3 datasets reach")
    ax.legend(handles=[Line2D([], [], marker="D", ls="", color=SP["Homo"][1], ms=4.2, label="the 3 human datasets"),
                       Patch(facecolor=MID, alpha=0.4, label="%s random sets of 3 animal datasets" % format(int(B.draws.iloc[0]), ","))],
              loc="lower right", bbox_to_anchor=(1.02, 1.0), handletextpad=0.4, borderaxespad=0.1)
    letter(ax, "c")

    left = bot[0].subgridspec(1, 2, width_ratios=[0.56, 1], wspace=0.02); ax = fig.add_subplot(left[0, 1])
    C2 = C.assign(key=[order_key(a) for a in C.animal]).sort_values("key").reset_index(drop=True)
    y, ticks, labs, heads = 0.0, [], [], []
    for tissue, head in (("brain", "Brain: animal vs human brain, all phases"), ("blood", "Blood: animal vs human blood, same phase")):
        ticks.append(y); labs.append(head); heads.append(True); y0 = y; y += 1
        for _, r in C2[[parts(a)[1] == tissue for a in C2.animal]].iterrows():
            sp, _, ph = parts(r.animal); c = col(sp)
            if np.isfinite(r.ci_lo): ax.plot([max(r.ci_lo, -1), min(r.ci_hi, 1)], [y, y], color=c, lw=1.0, alpha=0.45, solid_capstyle="butt")
            if str(r.metric).startswith("noise-corrected") and np.isfinite(r.estimate): ax.plot(np.clip(r.estimate, -1, 1), y, "D", mfc="white", mec=c, mew=0.9, ms=3.6)
            if np.isfinite(r.raw_spearman): ax.plot(r.raw_spearman, y, "o" if tissue == "brain" else "s", color=c, ms=4.2)
            ticks.append(y); labs.append("%s, %s (%d vs %d)" % (name(sp), phase(ph), r.k_animal, r.k_human)); heads.append(False); y += 1
        if tissue == "brain": ax.axhspan(y0 + 0.5, y - 0.5, color=BAND, zorder=-1)
        y += 0.5
    zero(ax); ax.set_xlim(-1.05, 1.05); ax.set_ylim(y - 1, -0.7); ax.set_yticks(ticks); ax.set_yticklabels(labs, fontsize=5.5); bold_heads(ax, heads)
    ax.set_xlabel("Agreement with human (Spearman r)")
    ax.legend(handles=[Line2D([], [], marker="o", ls="", color=MID, ms=4.2, label="brain, as measured"), Line2D([], [], marker="s", ls="", color=MID, ms=4.2, label="blood, as measured"),
                       Line2D([], [], marker="D", ls="-", lw=1.0, color=MID, mfc="white", ms=3.6, label="corrected for noise, with interval")],
              loc="upper right", bbox_to_anchor=(1.0, -0.085), ncol=3, columnspacing=1.0, handletextpad=0.3, borderaxespad=0)
    letter(ax, "d")

    right = bot[1].subgridspec(2, 2, width_ratios=[0.86, 1], height_ratios=[1.3, 1], hspace=0.5, wspace=0.02)
    ax = fig.add_subplot(right[0, 1])
    R = pd.concat([C[["animal", "rel_animal"]].set_axis(["s", "rel"], axis=1), C[["human", "rel_human"]].set_axis(["s", "rel"], axis=1)]).dropna()
    R = R.groupby("s", as_index=False).rel.median()   # the reliability of a stratum differs slightly with the gene overlap
    R = R.assign(key=[order_key(s) for s in R.s]).sort_values("key").reset_index(drop=True)
    for k, r in R.iterrows():
        sp, t, ph = parts(r.s); ax.plot([0, r.rel], [k, k], color=col(sp), lw=1.0, alpha=0.45); ax.plot(r.rel, k, "o" if t == "brain" else "s", color=col(sp), ms=4)
    ax.set_yticks(range(len(R))); ax.set_yticklabels(["%s %s, %s" % (name(parts(s)[0]), parts(s)[1], phase(parts(s)[2])) for s in R.s], fontsize=5.5)
    ax.set_ylim(len(R) - 0.5, -0.5); ax.set_xlim(min(0, R.rel.min() - 0.03), 1); ax.set_xlabel("How repeatable each pooled\nprofile is (split-half reliability)"); letter(ax, "e")

    ax = fig.add_subplot(right[1, 1]); S = T(o, "SENS_SUMMARY"); S = S[S.animal.str.contains("brain") & S.raw_spearman.notna()]
    runs = [r for r in RUN if r in set(S.run)]
    for _, r in S[S.run == "meta_out"].iterrows(): ax.axvline(r.raw_spearman, color=col(r.animal), lw=0.6, alpha=0.5, zorder=0)
    for k, run in enumerate(runs):
        for _, r in S[S.run == run].iterrows(): ax.plot(r.raw_spearman, k, "o", color=col(r.animal), ms=4.2)
    ax.set_yticks(range(len(runs))); ax.set_yticklabels([RUN[r] for r in runs], fontsize=5.5); ax.set_ylim(len(runs) - 0.5, -0.5); ax.set_xlim(0, 0.5)
    ax.set_xlabel("Agreement with human brain when\nthe analysis is changed (Spearman r)"); letter(ax, "f")
    species_legend(fig, ["Mus", "Rattus", "Macaca", "Homo"], y=0.0)
    save(fig, root, "Fig2")


# ------------------------------------------------------------------ panels of Fig 3 (the shared core and its cells) and Supplementary Fig. S9
CTC = {"myeloid": "#CC79A7", "endothelial": "#D9B44A", "astrocyte": "#6A994E", "neuronal": "#4F5D75", "oligodendrocyte": "#9C6644", "opc": "#C9B79C"}   # cell classes: not species or direction colours


def column_labels(ax, pts, labs, x_text, ha, start=None, **kw):
    """labels in a column at x_text, in the order of their points' heights and at least 7.5 pt apart, each joined to its point by a thin line
    (start: put the column below this height instead of next to the points)"""
    h_in = ax.get_position().height * ax.figure.get_figheight(); y0, y1 = sorted(ax.get_ylim()); gap = 7.5 / 72 / h_in * (y1 - y0)
    o = np.argsort([-p_[1] for p_ in pts]); yl = [pts[i][1] if start is None else start for i in o]
    for k in range(1, len(yl)): yl[k] = min(yl[k], yl[k - 1] - gap)
    sh = max(0.0, y0 + gap - yl[-1]) if yl else 0.0
    if start is not None and 1 < len(o) <= 7:   # a column away from the points: the slot order whose leader lines do not cross, then the shortest
        import itertools
        def cr(u, v): return u[0] * v[1] - u[1] * v[0]
        def cross(a, b, c, d): return (cr(b - a, c - a) * cr(b - a, d - a) < 0) and (cr(d - c, a - c) * cr(d - c, b - c) < 0)
        P = np.asarray(pts, float); S_ = np.array([[x_text, y_ + sh] for y_ in yl])
        def cost(pm): return (sum(cross(P[pm[i]], S_[i], P[pm[j]], S_[j]) for i in range(len(pm)) for j in range(i + 1, len(pm))), sum(np.hypot(*(P[pm[i]] - S_[i])) for i in range(len(pm))))
        o = min(itertools.permutations(range(len(P))), key=cost)
    for i, y_ in zip(o, yl):
        ax.annotate(labs[i], tuple(pts[i]), xytext=(x_text, y_ + sh), textcoords="data", ha=ha, va="center",
                    arrowprops=dict(arrowstyle="-", color=MID, lw=0.4, shrinkA=1, shrinkB=2.5, relpos=(1, 0.5) if ha == "left" else (0, 0.5)), **kw)


def p_share(ax, S):
    n = float(S.of_those_measured_in_human); b = 0.0
    assert S.four_species + S.three_species_not_in_macaque + S.three_species_macaque_discordant == S.core
    segs = [("same in human,\nmacaque agrees", S.four_species, "#17616B"), ("same in human,\nno macaque value", S.three_species_not_in_macaque, "#5FA3A8"),
            ("same in human,\nmacaque opposite", S.three_species_macaque_discordant, "#A9CDD0"), ("opposite in human", n - S.core, LIGHT)]
    mids = []
    for lab, v, c in segs:
        h = v / n * 100; ax.bar(0, h, bottom=b, color=c, width=0.62, edgecolor="white", linewidth=0.6); mids.append(b + h / 2); b += h
    ly = list(mids)   # label heights: at the segment middle, pushed apart to at least 13 % of the axis so that two-line labels never touch
    for i in range(1, len(ly)): ly[i] = max(ly[i], ly[i - 1] + 13)
    for (lab, v, c), m, yl_ in zip(segs, mids, ly):
        ax.plot([0.32, 0.42, 0.52], [m, m, yl_] if abs(yl_ - m) > 0.5 else [m, m, m], color=MID, lw=0.5, clip_on=False)
        ax.text(0.58, yl_, "%s: %s" % (lab, format(int(v), ",")), va="center", fontsize=5.5, linespacing=1.0)
    ch = S.perm_null_mean / n * 100
    ax.plot([-0.62, 0.31], [ch, ch], color=INK, lw=0.8, ls=(0, (3, 2))); ax.text(-0.66, ch, "chance", fontsize=5.5, ha="right", va="center")
    ax.set_xlim(-1.45, 2.7); ax.set_xticks([]); ax.spines["bottom"].set_visible(False); ax.set_ylim(0, 100)
    ax.set_ylabel("Share of the %s robust\nrodent genes (%%)" % format(int(n), ","))
    ax.text(-1.45, 104, "%.0f%%" % (S.prop_same_sign_in_human * 100), fontsize=13, fontweight="bold", color="#17616B", va="bottom", clip_on=False)
    ax.text(0.85, 104, "move the same way\nin human brain\n(95%% CI %.1f to %.1f)" % (S.binom_ci_lo * 100, S.binom_ci_hi * 100), fontsize=5.5, va="bottom", clip_on=False)


def p_pathways(ax, PW):
    pw = PW[(PW.core_direction == "up") & (PW.fdr < 0.05)].sort_values("p").head(10).reset_index(drop=True)   # down-genes: 2 small sets only, shown in the supplementary table
    x = -np.log10(pw.fdr.to_numpy())
    ax.barh(range(len(pw)), x, color=UP, height=0.66)
    for k, r in pw.iterrows(): ax.text(x[k] + x.max() * 0.02, k, "%d of %d" % (r.overlap, r.set_in_universe), va="center", fontsize=5.5, color=INK)
    ax.set_yticks(range(len(pw))); ax.set_yticklabels(pw.pathway, fontsize=5.8); ax.set_ylim(len(pw) - 0.5, -0.5); ax.set_xlim(0, x.max() * 1.25)
    ax.set_xlabel("$-$log$_{10}$ FDR (number = core genes in the set)"); ax.set_title("Hallmark pathways among the core genes that go up (exploratory)")


def p_heat(ax, G):
    hsb = G.human_supported.astype(str) == "True"; hs = G[hsb].sort_values("human_p")
    sel = pd.concat([hs[hs.direction == "up"].head(24).sort_values("mouse_log2fc", ascending=False), hs[hs.direction == "down"].head(24).sort_values("mouse_log2fc")])
    cm = plt.get_cmap("RdBu_r").copy(); cm.set_bad("#EEF0F2")
    im = ax.imshow(np.ma.masked_invalid(sel[["mouse_log2fc", "rat_log2fc", "macaque_log2fc", "human_log2fc"]].to_numpy(float).T), cmap=cm, vmin=-2, vmax=2, aspect="auto")
    ax.set_yticks(range(4)); ax.set_yticklabels(["Mouse", "Rat", "Macaque", "Human"]); ax.set_xticks(range(len(sel))); ax.set_xticklabels(sel.gene, rotation=90, fontsize=5, style="italic")
    ax.set_xticks(np.arange(-0.5, len(sel), 1), minor=True); ax.set_yticks(np.arange(-0.5, 4, 1), minor=True); ax.grid(which="minor", color="white", lw=0.7); ax.tick_params(which="both", length=0)
    for s in ax.spines.values(): s.set_visible(False)
    nu = int((sel.direction == "up").sum()); ax.axvline(nu - 0.5, color="white", lw=3)
    ax.text((nu - 1) / 2, -0.75, "up after stroke in rodents and human", ha="center", va="bottom", fontsize=6, color=UP, fontweight="bold")
    ax.text(nu + (len(sel) - nu - 1) / 2, -0.75, "down after stroke in rodents and human", ha="center", va="bottom", fontsize=6, color=DOWN, fontweight="bold")
    cax = ax.inset_axes([1.012, 0.0, 0.01, 1.0]); cb = ax.figure.colorbar(im, cax=cax); cb.set_label("log$_2$ fold change", fontsize=5.5); cb.outline.set_visible(False); cb.ax.tick_params(labelsize=5, length=1.5)


def p_markers(ax, E):
    cts = CTO
    for d, c, off in (("up", UP, -0.16), ("down", DOWN, 0.16)):
        e = E[E.core_direction == d].set_index("cell_type").reindex(cts); yy = np.arange(len(cts)) + off; x = e.odds_ratio.clip(lower=0.1)
        ax.hlines(yy, 1, x, color=c, lw=0.9, alpha=0.5)
        ax.scatter(x, yy, s=20, facecolors=[c if s else "white" for s in (e.fdr < 0.05)], edgecolors=c, linewidths=0.8, zorder=3)
    ax.axvline(1, color=MID, lw=0.5, zorder=0); ax.set_xscale("log"); ax.set_yticks(range(len(cts))); ax.set_yticklabels([CTN[c] for c in cts]); ax.set_ylim(len(cts) - 0.5, -0.5)
    tk = [t for t in (0.1, 0.3, 1, 3, 10, 30) if ax.get_xlim()[0] <= t <= ax.get_xlim()[1]]; ax.set_xticks(tk); ax.set_xticklabels(["%g" % t for t in tk]); ax.minorticks_off()
    ax.set_xlabel("Marker genes among\nthe core genes (odds ratio)")
    ax.legend(handles=[Line2D([], [], marker="o", ls="", color=UP, ms=4.4, label="core genes up"), Line2D([], [], marker="o", ls="", color=DOWN, ms=4.4, label="core genes down"),
                       Line2D([], [], marker="o", ls="", mfc="white", mec=MID, ms=4.4, label="not significant (FDR > 0.05)")], loc="lower left", bbox_to_anchor=(-0.02, 1.0), handletextpad=0.2, borderaxespad=0.1)


def p_ctsignal(ax, DM):
    dm = DM[(DM.phase == "all") & DM.ci_lo.notna()]; cts = CTO; sps = [x for x in ("Mus musculus", "Rattus norvegicus") if x in set(dm.species)]
    for sp, off in zip(sps, (-0.17, 0.17)):
        e = dm[dm.species == sp].set_index("cell_type").reindex(cts); yy = np.arange(len(cts)) + off
        ax.hlines(yy, e.ci_lo, e.ci_hi, color=col(sp), lw=1.2); ax.plot(e.pooled_g, yy, "o", color=col(sp), ms=4, label="%s (%d datasets)" % (name(sp), int(e.datasets.max())))
    zero(ax); ax.set_yticks(range(len(cts))); ax.set_ylim(len(cts) - 0.5, -0.5)
    ax.set_xlabel("Change of cell-type signal\nafter stroke (Hedges g)"); ax.legend(loc="lower left", bbox_to_anchor=(-0.02, 1.0), handletextpad=0.2, borderaxespad=0.1)


def p_cttime(ax, DM):
    px = {"acute": 0, "subacute": 1, "chronic": 2}; CT = ["myeloid", "endothelial", "neuronal"]
    for sp, ls, mk, off in (("Mus musculus", "-", "o", -0.05), ("Rattus norvegicus", (0, (3, 2)), "s", 0.05)):
        for ct in CT:
            e = DM[(DM.species == sp) & (DM.cell_type == ct) & DM.phase.isin(list(px)) & DM.ci_lo.notna()]
            e = e.assign(x=e.phase.map(px)).sort_values("x"); c = CTC[ct]
            ax.plot(e.x + off, e.pooled_g, ls=ls, color=c, lw=1.1, marker=mk, ms=3.8, mfc=c if mk == "o" else "white", mec=c)
            ax.vlines(e.x + off, e.ci_lo, e.ci_hi, color=c, lw=0.7, alpha=0.7)
    zero(ax, False); ax.set_xticks([0, 1, 2]); ax.set_xticklabels(["acute", "subacute", "chronic"]); ax.set_xlim(-0.3, 2.3)
    ax.set_xlabel("Time after stroke"); ax.set_ylabel("Change of cell-type\nsignal (Hedges g)")
    ax.legend(handles=[Line2D([], [], color=CTC[ct], lw=1.3, label=CTN[ct]) for ct in CT] + [Line2D([], [], color=INK, lw=1.0, marker="o", ms=3.5, label="mouse"),
                       Line2D([], [], color=INK, lw=1.0, ls=(0, (3, 2)), marker="s", mfc="white", ms=3.5, label="rat")],
              loc="lower left", bbox_to_anchor=(-0.02, 1.0), ncol=2, columnspacing=0.9, handletextpad=0.3, borderaxespad=0.1, handlelength=1.5)


def p_core_scatter(ax, G):
    hsb = G.human_supported.astype(str) == "True"
    ax.scatter(G.mouse_log2fc[~hsb], G.human_log2fc[~hsb], s=2.5, color=LIGHT, linewidths=0, rasterized=True)
    for d, c in (("up", UP), ("down", DOWN)):
        k = hsb & (G.direction == d); ax.scatter(G.mouse_log2fc[k], G.human_log2fc[k], s=6, color=c, linewidths=0, alpha=0.9)
    l = float(np.nanmax(np.abs(G.human_log2fc))) * 1.05
    ax.plot([-l, l], [-l, l], color=INK, lw=0.6, ls=(0, (3, 2))); zero(ax); zero(ax, False); ax.set_ylim(-l, l)
    ax.set_xlabel("Mouse brain, pooled log$_2$ fold change"); ax.set_ylabel("Human brain, pooled log$_2$ fold change")
    ax.legend(handles=[Line2D([], [], marker="o", ls="", color=UP, ms=3.5, label="up, significant in human alone (%d)" % (hsb & (G.direction == "up")).sum()),
                       Line2D([], [], marker="o", ls="", color=DOWN, ms=3.5, label="down, significant in human alone (%d)" % (hsb & (G.direction == "down")).sum()),
                       Line2D([], [], marker="o", ls="", color=LIGHT, ms=3.5, label="other core genes (%s)" % format(int((~hsb).sum()), ",")),
                       Line2D([], [], ls=(0, (3, 2)), lw=0.6, color=INK, label="same change in both")],
              loc="lower left", bbox_to_anchor=(-0.02, 1.0), ncol=2, columnspacing=0.8, handletextpad=0.3, borderaxespad=0.1, handlelength=1.4)


def p_examples(fig, spec, G, GF):
    genes = list(GF.sort_values("example_rank").gene.unique()); rng = np.random.default_rng(1); order = ["Mus", "Rattus", "Macaca", "Homo"]; first = None
    sub = spec.subgridspec(1, len(genes), wspace=0.32)
    for i, gname in enumerate(genes):
        ax = fig.add_subplot(sub[0, i]); first = first or ax; gf = GF[GF.gene == gname].assign(gen=lambda t: [genus(parts(s)[0]) for s in t.stratum]); zero(ax, False)
        core = G[G.gene == gname].iloc[0]; pooledv = dict(Mus=core.mouse_log2fc, Rattus=core.rat_log2fc, Macaca=core.macaque_log2fc, Homo=core.human_log2fc)
        for k, gen in enumerate(order):
            v = gf.log2fc[gf.gen == gen].to_numpy()
            ax.scatter(k + rng.uniform(-0.22, 0.22, len(v)), v, s=6, color=SP[gen][1], alpha=0.6, linewidths=0)
            if np.isfinite(pooledv[gen]): ax.plot([k - 0.34, k + 0.34], [pooledv[gen]] * 2, color=INK, lw=1.3, solid_capstyle="round", zorder=4)
        ax.set_xticks(range(4)); ax.set_xticklabels([SP[g][0] for g in order], rotation=40, ha="right", fontsize=5.5); ax.set_xlim(-0.6, 3.6)
        ax.set_title(gname, style="italic", color=UP if core.direction == "up" else DOWN, fontsize=7, pad=3, loc="center", fontweight="normal")
        if i == 0: ax.set_ylabel("log$_2$ fold change after stroke\n(dot = one dataset, bar = pooled)")
    return first


def fig3(root):
    o = os.path.join(root, "meta_out"); S = T(o, "CORE_SUMMARY").set_index("tissue").loc["brain"]
    G = T(o, "CORE_GENES_brain"); E = T(o, "CORE_MARKER_ENRICHMENT"); PW = T(o, "CORE_PATHWAYS"); DM = T(o, "DECONV_META")
    fig = plt.figure(figsize=(W, 6.5)); G0 = fig.add_gridspec(3, 1, height_ratios=[0.88, 0.42, 0.9], hspace=0.74, left=0.115, right=0.935, top=0.95, bottom=0.07)
    top = G0[0].subgridspec(1, 2, width_ratios=[0.78, 1.5], wspace=0.62)
    ax = fig.add_subplot(top[0, 0]); p_share(ax, S); letter(ax, "a")
    ax = fig.add_subplot(top[0, 1]); p_pathways(ax, PW); letter(ax, "b")
    ax = fig.add_subplot(G0[1]); p_heat(ax, G); letter(ax, "c")
    bt = G0[2].subgridspec(1, 2, width_ratios=[1.75, 1], wspace=0.42); de = bt[0, 0].subgridspec(1, 2, wspace=0.1)   # d and e share the cell-type axis
    ax = fig.add_subplot(de[0, 0]); p_markers(ax, E); letter(ax, "d")
    ax2 = fig.add_subplot(de[0, 1], sharey=ax); p_ctsignal(ax2, DM); ax2.tick_params(labelleft=False); letter(ax2, "e")
    ax = fig.add_subplot(bt[0, 1]); p_cttime(ax, DM); letter(ax, "f")
    save(fig, root, "Fig3")


# ------------------------------------------------------------------ Fig 4: what drives the core and what persists (circular map + exploratory panels)
def p_circle(ax, lax, G, cell):
    from matplotlib.colors import ListedColormap
    fig = ax.figure; p = ax.get_position(); R = min(p.width * fig.get_figwidth(), p.height * fig.get_figheight()) * 36; u = R / 92.0   # radius of the axes in points (radii below are points); gene names run outside it
    up = G[G.direction == "up"].sort_values("mouse_log2fc", ascending=False); dn = G[G.direction == "down"].sort_values("mouse_log2fc")
    gap = int(0.012 * len(G)); top = int(0.25 * len(G)); N = len(G) + top + gap     # opening at the top: wide enough for the ring key
    top0 = int(0.16 * len(G)); N0 = len(G) + top0 + gap                             # the gene names are chosen on the first layout (16 % opening), so the same genes stay named
    blocks = [(top // 2, top0 // 2, up, UP), (top // 2 + len(up) + gap, top0 // 2 + len(up) + gap, dn, DOWN)]   # (first slot, first slot for the choice of names, genes, colour); clockwise from the top
    ax.set_theta_zero_location("N"); ax.set_theta_direction(-1); ax.set_axis_off(); ax.set_ylim(0, R)
    hole, pitch, thick = 33.0 * u, 12.8 * u, 11.5 * u; rc0 = hole + 4 * pitch + 0.2 * u; rc1 = rc0 + 3.2 * u     # four species rings, then the thin cell-type ring
    cm = plt.get_cmap("RdBu_r").copy(); cm.set_bad("#E6E9ED")
    rings = [("mouse_log2fc", "Mouse", "mouse", 7.2 * u, "Mus"), ("rat_log2fc", "Rat", "rat", 6.8 * u, "Rattus"), ("macaque_log2fc", "Macaque", "macaque_mulatta", 9.2 * u, "Macaca"), ("human_log2fc", "Human", "human", 10.4 * u, "Homo")]
    keys = CTO; cmc = ListedColormap([CTC[k] for k in keys]); cmc.set_bad("#F3F5F7"); im = None
    for s0, s0n, B, c in blocks:
        th = 2 * np.pi * (s0 + np.arange(len(B) + 1)) / N
        for k, ring in enumerate(rings):
            im = ax.pcolormesh(th, [hole + k * pitch, hole + k * pitch + thick], np.ma.masked_invalid(B[ring[0]].to_numpy(float))[None, :], cmap=cm, vmin=-2, vmax=2, shading="flat", rasterized=True)
        v = np.array([keys.index(cell[g]) if cell.get(g) in keys else np.nan for g in B.gene.str.upper()], float)
        ax.pcolormesh(th, [rc0, rc1], np.ma.masked_invalid(v)[None, :], cmap=cmc, vmin=-0.5, vmax=len(keys) - 0.5, shading="flat", rasterized=True)
        ax.plot(np.linspace(th[0], th[-1], 240), np.full(240, hole - 2.8 * u), color=c, lw=1.1, solid_capstyle="butt")   # red arc = up half, blue arc = down half (as the counts in the centre)
        # gene names: human-supported four-species genes with the smallest human p, kept at least 3.4 degrees apart
        cand = B.assign(slot=np.arange(len(B)))[(B.tier == "four species") & (B.human_supported.astype(str) == "True")].sort_values("human_p"); used = []
        for _, r in cand.iterrows():
            d0 = 360 * (s0n + r.slot + 0.5) / N0
            if all(abs(d0 - u) >= 3.4 for u in used) and len(used) < 18:
                used.append(d0); deg = 360 * (s0 + r.slot + 0.5) / N; t = np.deg2rad(deg); ax.plot([t, t], [rc1 + 0.7, rc1 + 3.2], color=MID, lw=0.4)
                ax.text(t, rc1 + 4.4, r.gene, rotation=(90 - deg) if deg <= 180 else (270 - deg), rotation_mode="anchor", ha="left" if deg <= 180 else "right", va="center", fontsize=5, style="italic", color=INK)
    for k, (_, lab, key, hp, gen) in enumerate(rings):   # ring key in the opening: silhouette | name, on one vertical line, each on its own ring
        rm = hole + k * pitch + thick / 2; icon(ax, key, (0, rm), hp, SP[gen][1], align=(1, 0.5), offset=(-5.5, 0))
        ax.annotate(lab, (0, rm), xytext=(-2.5, 0), textcoords="offset points", ha="left", va="center", fontsize=5.5, fontweight="bold", color=SP[gen][1])
    ax.annotate("cell type", (0, (rc0 + rc1) / 2), xytext=(-2.5, 0.6), textcoords="offset points", ha="left", va="center", fontsize=5, color=MID)
    for txt, dy, kw in ((format(len(G), ","), 12.0, dict(fontsize=9, fontweight="bold")), ("core genes", 3.6, dict(fontsize=6)),
                        ("%s up" % format(len(up), ","), -8.0, dict(fontsize=5.3, fontweight="bold", color=UP)), ("%s down" % format(len(dn), ","), -15.0, dict(fontsize=5.3, fontweight="bold", color=DOWN))):
        ax.annotate(txt, (0, 0), xytext=(0, dy), textcoords="offset points", ha="center", va="center", **kw)
    ax.plot([np.arctan2(-10, -2.6), np.arctan2(10, -2.6)], [np.hypot(10, 2.6)] * 2, color=LIGHT, lw=0.6)
    lax.set_axis_off(); cax = lax.inset_axes([0.0, 0.62, 0.36, 0.115]); cb = lax.figure.colorbar(im, cax=cax, orientation="horizontal"); cb.outline.set_visible(False)
    cb.ax.tick_params(labelsize=5, length=1.5); cb.set_label("pooled log$_2$ fold change (cut at 2)", fontsize=5.5, labelpad=3, loc="left"); cb.ax.xaxis.set_label_position("top")
    lax.legend(handles=[Patch(facecolor=CTC[k], label=CTN[k]) for k in keys] + [Patch(facecolor="#E6E9ED", label="not measured")], loc="upper right", bbox_to_anchor=(1.0, 1.0), ncol=2, fontsize=5.3,
               columnspacing=0.9, handletextpad=0.3, handlelength=0.9, title="outer ring: marker gene of", title_fontsize=5.5, borderaxespad=0, alignment="left")
    print("fig4 circle: genes %d, up %d, down %d, with a cell-type marker %d" % (len(G), len(up), len(dn), sum(cell.get(g) in keys for g in G.gene.str.upper())), flush=True)


def fig4(root):
    import figs_explore6_p1 as X
    o = os.path.join(root, "meta_out"); G = T(o, "CORE_GENES_brain"); E = os.path.join(root, "explore6")
    mk = pd.read_csv(os.path.join(root, "meta", "MARKERS_McKenzie2018_BRETIGEA103_all.tsv"), sep="\t")
    gcol = [c for c in mk.columns if c.lower().startswith(("marker", "gene", "symbol"))][0]; ccol = [c for c in mk.columns if c.lower().startswith("cell")][0]
    short = {"mic": "myeloid", "end": "endothelial", "ast": "astrocyte", "neu": "neuronal", "oli": "oligodendrocyte", "opc": "opc"}
    cell = {str(g).upper(): short.get(str(c).lower()[:3], str(c).lower()) for g, c in zip(mk[gcol], mk[ccol])}
    fig = plt.figure(figsize=(W, 6.8)); G0 = fig.add_gridspec(2, 2, width_ratios=[1.12, 1.0], height_ratios=[1.62, 0.9], hspace=0.34, wspace=0.42, left=0.0, right=0.89, top=0.97, bottom=0.07)
    p = G0[0, 0].get_position(fig); S = 2.56; sw, sh = S / W, S / fig.get_figheight(); cx = 0.2215   # the circular map: rings in a 2.56 in square, gene names around it, colour keys below
    ax = fig.add_axes([cx - sw / 2, p.y1 - sh, sw, sh], projection="polar"); lax = fig.add_axes([cx - 0.2, p.y1 - sh - 0.14, 0.4, 0.078])
    p_circle(ax, lax, G, cell); letter(ax, "a")
    rt = G0[0, 1].subgridspec(2, 1, height_ratios=[1.18, 1.0], hspace=0.56)   # b has 13 rows of names: a little more height than c
    ax = fig.add_subplot(rt[0, 0]); X.p_tf(ax, E); letter(ax, "b")
    ax.legend(handles=[Line2D([], [], marker="o", ls="", color=SP[k][1], ms=4, label=SP[k][0]) for k in ("Mus", "Rattus", "Homo")], loc="lower right", bbox_to_anchor=(1.0, 0.0), ncol=3,
              handletextpad=0.2, columnspacing=1.2, borderaxespad=0.3)   # the species key sits in the panel that uses it
    ax = fig.add_subplot(rt[1, 0]); X.p_progeny(ax, E); letter(ax, "c")
    bt = G0[1, :].subgridspec(1, 4, width_ratios=[0.34, 1.05, 0.3, 1], wspace=0.0)   # spacers hold the tick labels
    ax = fig.add_subplot(bt[0, 1]); X.p_cells(ax, E); letter(ax, "d")
    ax = fig.add_subplot(bt[0, 3]); X.p_decomp(ax, E); letter(ax, "e")
    save(fig, root, "Fig4")


# ------------------------------------------------------------------ Fig 5: what explains agreement
_b_GRP = {"species": INK, "phase": "#BF4480", "stroke_model": "#3F6CB4", "sex": "#6E8B2F", "age": "#A8612F"}   # Fig 5a: one accent per covariate block (species rows keep the species colours)


_b_D = ["#D1345B", "#2F7FC1", "#8E3FA8"]   # Fig 6d, targets of failed drugs: up in both (crimson), down in both (blue), opposite directions (purple = the two mixed)
_b_E = ["#F6ECE7", "#F3D9D5", "#EBB7BF", "#DC8AA6", "#C25F94", "#9A3F88", "#6B2A78", "#40195C"]   # Fig 6e: rose to plum, lightness falling in even steps


def _b_ax(fig, x, y, w, h):
    """axes placed in inches, measured from the top-left corner of the figure"""
    fw, fh = fig.get_size_inches(); return fig.add_axes([x / fw, 1 - (y + h) / fh, w / fw, h / fh])


def _b_mix(c, a):
    """colour c mixed with white (a = share of the colour)"""
    return tuple(1 - a * (1 - np.array(matplotlib.colors.to_rgb(c))))


def _b_ink(c):
    """dark ink or white, whichever reads better on the colour c (WCAG contrast ratio)"""
    def lum(q): return float(np.dot([v / 12.92 if v <= 0.03928 else ((v + 0.055) / 1.055) ** 2.4 for v in matplotlib.colors.to_rgb(q)], (0.2126, 0.7152, 0.0722)))
    return "white" if 1.05 / (lum(c) + 0.05) > (lum(c) + 0.05) / (lum(INK) + 0.05) else INK


def _b_key(s):
    """silhouette file and height (pt) for a species or genus name"""
    s = str(s).replace(" ", "_")
    return {"Mus": ("mouse", 8.0), "Rattus": ("rat", 8.0), "Homo": ("human", 12.5)}.get(genus(s)) or (("macaque_fascicularis", 11.0) if "fascicularis" in s else ("macaque_mulatta", 10.0))


def fig5(root):
    from matplotlib.patches import Rectangle
    o = os.path.join(root, "meta_out"); M = T(o, "METAREG"); DC = T(o, "DATASET_CONCORDANCE")
    P = T(o, "PHASE_MATCH_RODENT").reset_index(drop=True); H = T(o, "H1_SECONDARY")
    d = DC[DC.tissue == "brain"].sort_values(["n", "contrast"], ascending=[False, True]).drop_duplicates("accession")   # = metareg_p1.one_per_dataset
    fig = plt.figure(figsize=(W, 6.5))

    # a: the meta-regression as a table - one tinted block per covariate, species silhouettes, number of datasets as bars
    A0, AW = 2.42, 1.2; ax = _b_ax(fig, A0, 0.36, AW, 5.56); m = M[(M.model == "brain") & M.beta_z.notna()]; tr = ax.get_yaxis_transform()
    def X(inch): return (inch - A0) / AW   # inches from the left edge of the figure -> x in axes units
    def n_of(cov, lv): return int((d[cov].astype(str) == lv).sum())
    blocks = []
    for cov, title in [("species", "Species"), ("phase", "Time after stroke"), ("stroke_model", "Stroke model"), ("sex", "Sex of the animals"), ("age", "Age of the animals")]:
        mm = m[m.term.str.startswith(cov + ": ")]
        if not len(mm): continue
        mm = mm.assign(_k=[LVORD.index(t.split(": ", 1)[1].rsplit(" vs ", 1)[0]) if t.split(": ", 1)[1].rsplit(" vs ", 1)[0] in LVORD else 50 for t in mm.term]).sort_values("_k", kind="stable")
        blocks.append((cov, title, mm.term.iloc[0].rsplit(" vs ", 1)[1], [(r.term.split(": ", 1)[1].rsplit(" vs ", 1)[0], r) for _, r in mm.iterrows()]))
    nmax = max(n_of(cov, lv) for cov, _, ref, rr in blocks for lv in [ref] + [q[0] for q in rr]); BL = 0.42 / AW; y = 0.0   # BL: the longest bar
    for cov, title, ref, rr in blocks:
        g = _b_GRP[cov]; y0 = y
        ax.text(X(0.17), y, title, transform=tr, ha="left", va="center", fontsize=6.8, fontweight="bold", color=g); y += 1.05
        for lv, r in [(ref, None)] + rr:
            n_ = n_of(cov, lv); c = col(lv) if cov == "species" else g; xt = X(0.2)
            if cov == "species": key, hp = _b_key(lv); icon(ax, key, (X(0.4), y), hp, c, xycoords=tr); xt = X(0.64)
            ax.text(xt, y, ("both sexes" if cov == "sex" and lv == "mixed" else lev(lv)) + (" (reference)" if r is None else ""), transform=tr, ha="left", va="center", fontsize=6.2, color=MID if r is None else INK)
            ax.add_patch(Rectangle((X(1.78), y - 0.27), BL * n_ / nmax, 0.54, transform=tr, facecolor=_b_mix(c, 0.5), lw=0, clip_on=False, zorder=2))
            ax.text(X(1.78) + BL * n_ / nmax + 0.03, y, "%d" % n_, transform=tr, ha="left", va="center", fontsize=5.8, color=MID if r is None else INK)
            if r is None: ax.plot(0, y, "D", mfc="white", mec=c, mew=0.9, ms=4.2)
            else:
                ax.plot([r.ci_lo, r.ci_hi], [y, y], color=c, lw=1.5, solid_capstyle="round"); ax.plot(r.beta_z, y, "o", color=c, mec="white", mew=0.5, ms=3.6 + 1.7 * np.log10(max(n_, 1)))
                ax.text(X(3.68), y, num("%+.2f (%.2f to %.2f)", r.beta_z, r.ci_lo, r.ci_hi), transform=tr, ha="left", va="center", fontsize=5.6, color="#4A5663")
            y += 1
        for x1, fc, z in ((X(4.56), _b_mix(g, 0.07), -2), (X(0.04) + 0.03 / AW, g, -1)):   # the block's tinted band and its coloured edge
            ax.add_patch(Rectangle((X(0.04), y0 - 0.72), x1 - X(0.04), y - y0 + 0.27, transform=tr, facecolor=fc, lw=0, clip_on=False, zorder=z, gid="bg"))
        y += 0.8
    ax.text(X(1.78), -1.35, "datasets", transform=tr, ha="left", va="center", fontsize=6, fontweight="bold"); ax.text(X(3.68), -1.35, "change (95% CI)", transform=tr, ha="left", va="center", fontsize=6, fontweight="bold")
    zero(ax); ax.set_xlim(-0.45, 0.45); ax.set_ylim(y - 1.1, -2.0); ax.set_yticks([]); ax.spines["left"].set_visible(False); ax.set_xticks([-0.25, 0, 0.25])
    ax.set_xlabel("$\\leftarrow$ less like human      more like human $\\rightarrow$\nChange in agreement with human (Fisher z; %d datasets)" % int(m.n.iloc[0])); letter(ax, "a")

    # b: every dataset, by stroke model; the species key (silhouettes) sits above the panel
    ax = _b_ax(fig, 5.86, 0.62, 1.28, 2.2); rng = np.random.default_rng(1)
    order = list(d.groupby("stroke_model").rho.median().sort_values(ascending=False).index)
    for k, mc in enumerate(order):
        s_ = d[d.stroke_model == mc]
        ax.boxplot(s_.rho.dropna(), positions=[k], orientation="horizontal", widths=0.62, showfliers=False, patch_artist=True, boxprops=dict(facecolor="#EDF0F3", edgecolor=MID, linewidth=0.6),
                   medianprops=dict(color=INK, linewidth=1.3), whiskerprops=dict(color=MID, linewidth=0.6), capprops=dict(visible=False))
        ax.scatter(s_.rho, k + rng.uniform(-0.2, 0.2, len(s_)), s=9, c=[col(x) for x in s_.species], linewidths=0.3, edgecolors="white", alpha=0.95, zorder=3)
    zero(ax); ax.set_yticks(range(len(order))); ax.set_yticklabels(["%s (%d)" % (lev(mc), (d.stroke_model == mc).sum()) for mc in order], fontsize=6); ax.set_ylim(len(order) - 0.5, -0.5)
    ax.tick_params(axis="y", length=0); ax.set_xlabel("Agreement of each animal dataset\nwith pooled human brain (Spearman r)", loc="right")
    for xf, g_ in ((-0.42, "Mus"), (0.12, "Rattus"), (0.62, "Macaca")):
        key, hp = _b_key(g_); icon(ax, key, (xf - 0.035, 1.065), hp, SP[g_][1], xycoords="axes fraction", align=(1, 0.5)); ax.text(xf, 1.065, SP[g_][0], transform=ax.transAxes, ha="left", va="center", fontsize=6)
    letter(ax, "b")

    # c: slope chart - the same rodent comparison when the time after stroke differs (open) and when it is the same (filled)
    ax = _b_ax(fig, 5.16, 3.58, 1.98, 1.08)
    for xx in (0, 1): ax.axvline(xx, color=LIGHT, lw=0.5, zorder=-1)
    for k, r in P.iterrows():
        c = col(r.tested); key, hp = _b_key(r.tested); pt = (1, r.mean_rho_matched)
        ax.plot([0, 1], [r.mean_rho_mismatched, r.mean_rho_matched], color=c, lw=1.8, solid_capstyle="round", zorder=2)
        ax.plot(0, r.mean_rho_mismatched, "o", mfc="white", mec=c, mew=1.1, ms=5, zorder=3); ax.plot(1, r.mean_rho_matched, "o", color=c, mec="white", mew=0.5, ms=5.8, zorder=3)
        icon(ax, key, pt, hp, c, align=(1, 0.5), offset=(25, 4))
        ax.annotate("%s (%d) vs %s" % (name(r.tested), r.k_tested, name(r.reference).lower()), pt, xytext=(28, 4), textcoords="offset points", ha="left", va="center", fontsize=6, fontweight="bold")
        ax.annotate(num("difference %+.2f (%.2f to %.2f)", r.mean_diff_z, r.ci_lo, r.ci_hi), pt, xytext=(8, -4.4), textcoords="offset points", ha="left", va="center", fontsize=5.5)
    ax.set_xlim(-0.4, 4.15); ax.set_ylim(P.mean_rho_mismatched.min() - 0.035, P.mean_rho_matched.max() + 0.035); ax.set_xticks([0, 1]); ax.set_xticklabels(["different\nphase", "same\nphase"])
    ax.spines["bottom"].set_bounds(-0.4, 1.4); ax.tick_params(axis="x", length=0); ax.set_ylabel("Agreement between\nrodents (r)"); letter(ax, "c")

    # d: immune minus neuron marker genes, one row per species
    ax = _b_ax(fig, 5.6, 5.16, 1.54, 0.76); tr = ax.get_yaxis_transform()
    h = H[H.boot_lo.notna() & H.animal.astype(str).str.endswith("all") & (H.panel_top_n == 50)]
    h = h.assign(_k=[SPO.index(parts(a)[0]) for a in h.animal]).sort_values("_k").reset_index(drop=True)
    for k, r in h.iterrows():
        c = col(r.animal); key, hp = _b_key(parts(r.animal)[0])
        ax.plot([r.boot_lo, r.boot_hi], [k, k], color=c, lw=1.5, solid_capstyle="round"); ax.plot(r.delta, k, "o", color=c, mec="white", mew=0.5, ms=5.4)
        ax.text(-0.04, k, SP[genus(r.animal)][0], transform=tr, ha="right", va="center", fontsize=6); icon(ax, key, (-0.41, k), hp, c, xycoords=tr)
    for xf, ha, s in ((0.02, "left", "\u2190 neuron genes\nagree more"), (0.98, "right", "immune genes\nagree more \u2192")):
        ax.text(xf, -0.82, s, transform=tr, ha=ha, va="center", fontsize=5.2, color=MID, linespacing=1.0)
    zero(ax); ax.set_yticks([]); ax.spines["left"].set_visible(False); ax.set_ylim(len(h) - 0.5, -1.35)
    ax.set_xlabel("Immune minus neuron marker genes:\ndifference in agreement with human (r)"); letter(ax, "d")
    save(fig, root, "Fig5")


# ------------------------------------------------------------------ Fig 6: what it means for drug testing and model choice
H4SHORT = ["Failed in trials, database targets", "Failed, targets found by both readers", "Failed, database or review targets", "Failed according to reader A",
           "Failed according to reader B", "Review wording: failed", "Review wording: failed or neutral", "Every agent tested", "Positive in trials (descriptive)"]
OUTC = [("no_benefit", "no benefit", "#5B7083"), ("harm", "harm", UP), ("mixed", "mixed results", "#E39A2D"), ("positive", "positive", "#17616B"),
        ("no_efficacy_result", "no efficacy result yet", "#A9B4C0"), ("not_verified", "no primary source found", LIGHT), ("disputed", "readers disagree", "#8A6FB0")]


def fig6(root):
    o = os.path.join(root, "meta_out"); SC = T(o, "H4_SPEC"); ND = T(o, "H4_NULL_DRAWS"); TG = T(o, "H4_TARGET_GENES"); DC = T(o, "DATASET_CONCORDANCE")
    F = pd.read_csv(os.path.join(root, "meta", "H4_FINAL.csv"), dtype=str).fillna("")
    AN = ["Mus_musculus__brain__all", "Rattus_norvegicus__brain__all"]
    fig = plt.figure(figsize=(W, 6.5)); G0 = fig.add_gridspec(2, 1, height_ratios=[1, 1.08], hspace=0.5)
    top = G0[0].subgridspec(1, 3, width_ratios=[1.05, 0.85, 2.0], wspace=0.3)

    sa = top[0, 0].subgridspec(1, 2, width_ratios=[0.95, 1], wspace=0.02); ax = fig.add_subplot(sa[0, 1]); cnts = F.label_final.value_counts()
    for k, (key, lab, c) in enumerate(OUTC):
        v = int(cnts.get(key, 0)); ax.barh(k, v, color=c, height=0.66); ax.text(v + 1, k, str(v), va="center", fontsize=5.5)
    ax.set_yticks(range(len(OUTC))); ax.set_yticklabels([lab for _, lab, _ in OUTC], fontsize=5.5); ax.set_ylim(len(OUTC) - 0.5, -0.5); ax.set_xlim(0, max(cnts) * 1.25)
    ax.set_xlabel("Agents (of %d tested\nin patients)" % len(F)); ax.spines["left"].set_visible(False); ax.tick_params(axis="y", length=0); letter(ax, "a")

    sb = top[0, 1].subgridspec(2, 1, hspace=0.18); prim = SC[SC.primary_display.astype(str) == "True"].set_index("animal"); axb = None
    for i, k in enumerate(AN):
        ax = fig.add_subplot(sb[i, 0], sharex=axb); axb = axb or ax; r = prim.loc[k]; c = col(k)
        hv, _, _ = ax.hist(ND.rho[ND.animal == k], bins=40, color=LIGHT, edgecolor="none"); ax.axvline(r.spearman_in_set, color=c, lw=1.6)
        ax.set_yticks([]); ax.spines["left"].set_visible(False); ax.set_ylim(0, hv.max() * 2.3)   # head room so the text stays clear of the bars
        ax.text(0.02, 0.97, name(parts(k)[0]), transform=ax.transAxes, va="top", fontsize=6.5, fontweight="bold", color=c)
        ax.text(0.02, 0.74, num("targets r = %.2f\nrandom sets %.2f", r.spearman_in_set, r.null_mean), transform=ax.transAxes, va="top", fontsize=5.5, linespacing=1.0)
        if i == 0: plt.setp(ax.get_xticklabels(), visible=False); letter(ax, "b")
        else: ax.set_xlabel("Agreement with human brain (r)\nof the target genes")

    sc = top[0, 2].subgridspec(1, 2, width_ratios=[1.02, 1], wspace=0.02); ax = fig.add_subplot(sc[0, 1]); specs = list(dict.fromkeys(SC.spec)); labs = []
    for k, sp in enumerate(specs):
        for a, off in zip(AN, (-0.18, 0.18)):
            r = SC[(SC.spec == sp) & (SC.animal == a)].iloc[0]
            ax.plot([r.null_p2_5, r.null_p97_5], [k + off] * 2, color=LIGHT, lw=3.4, solid_capstyle="butt"); ax.plot(r.null_mean, k + off, "|", color=MID, ms=5)
            ax.plot(r.spearman_in_set, k + off, "o", color=col(a), ms=4.2, zorder=4)
        labs.append("%s (%d genes)" % (H4SHORT[k] if k < len(H4SHORT) else sp, int(SC[SC.spec == sp].n_in_set.max())))
        if k % 2 == 0: ax.axhspan(k - 0.5, k + 0.5, color=BAND, zorder=-1)
    zero(ax); ax.set_yticks(range(len(specs))); ax.set_yticklabels(labs, fontsize=5.5); ax.set_ylim(len(specs) - 0.5, -0.5); ax.tick_params(axis="y", length=0)
    ax.set_xlabel("Agreement with human brain (Spearman r)")
    ax.legend(handles=[Line2D([], [], marker="o", ls="", color=SP["Mus"][1], ms=4.2, label="mouse"), Line2D([], [], marker="o", ls="", color=SP["Rattus"][1], ms=4.2, label="rat"),
                       Line2D([], [], color=LIGHT, lw=3.4, label="95% of random gene sets")], loc="lower left", bbox_to_anchor=(-0.6, 1.0), ncol=3, columnspacing=1.0, handletextpad=0.5, borderaxespad=0.1)
    letter(ax, "c")

    bot = G0[1].subgridspec(1, 2, width_ratios=[1, 1.55], wspace=0.28); ax = fig.add_subplot(bot[0, 0])
    x, y = TG.Mus_musculus_log2fc, TG.Homo_sapiens_log2fc; fl = (TG.outcome_class == "failed") & x.notna() & y.notna()
    lx, ly = float(np.nanmax(np.abs(x[fl]))) * 1.12, float(np.nanmax(np.abs(y[fl]))) * 1.15
    conc = np.sign(x) == np.sign(y)   # the same test as the count written in the panel
    cats = [("failed drug, up in both", fl & conc & (y > 0), _b_D[0]), ("failed drug, down in both", fl & conc & ~(y > 0), _b_D[1]), ("failed drug, opposite directions", fl & ~conc, _b_D[2])]
    ax.fill_between([0, lx], 0, ly, color=_b_mix(_b_D[0], 0.09), zorder=-1, lw=0); ax.fill_between([-lx, 0], -ly, 0, color=_b_mix(_b_D[1], 0.09), zorder=-1, lw=0)
    ax.scatter(x[~fl], y[~fl], s=7, color=LIGHT, linewidths=0)
    for _, k_, c_ in cats[::-1]: ax.scatter(x[k_], y[k_], s=12, color=c_, linewidths=0.3, edgecolors="white", alpha=0.9)
    zero(ax); zero(ax, False); ax.set_xlim(-lx, lx); ax.set_ylim(-ly, ly)
    same = int((np.sign(x[fl]) == np.sign(y[fl])).sum())
    ax.text(0.03, 0.97, "%d of %d targets\nof failed drugs\nmove the same\nway (shaded)" % (same, int(fl.sum())), transform=ax.transAxes, va="top", fontsize=5.5)
    lab = TG[fl].assign(a=lambda t: t.Mus_musculus_log2fc.abs()).sort_values("a", ascending=False).head(9)   # the 9 failed-drug targets with the largest mouse change
    for side, xt, ha, st in ((lab.Mus_musculus_log2fc < 0, -0.96 * lx, "left", None), (lab.Mus_musculus_log2fc > 0, 0.97 * lx, "right", -0.42)):
        q = lab[side]; column_labels(ax, q[["Mus_musculus_log2fc", "Homo_sapiens_log2fc"]].to_numpy(float), list(q.gene), xt, ha, start=st, fontsize=5, style="italic", color=INK)
    ax.set_xlabel("Mouse brain, pooled log$_2$ fold change"); ax.set_ylabel("Human brain, pooled log$_2$ fold change")
    ax.legend(handles=[Line2D([], [], marker="o", ls="", color=c_, ms=3.8, label=l_) for l_, _, c_ in cats] + [Line2D([], [], marker="o", ls="", color=LIGHT, ms=3.6, label="another tested agent")],
              loc="lower left", bbox_to_anchor=(-0.05, 1.0), ncol=2, columnspacing=1.0, handletextpad=0.2, borderaxespad=0.1, labelspacing=0.3)
    letter(ax, "d")

    se = bot[0, 1].subgridspec(1, 2, width_ratios=[0.5, 1], wspace=0.02); ax = fig.add_subplot(se[0, 1])
    b = DC[DC.tissue == "brain"].sort_values(["n", "contrast"], ascending=[False, True]).drop_duplicates(["accession", "phase"])
    cols = ["acute", "subacute", "chronic", "unknown"]; med = b.pivot_table(index="stroke_model", columns="phase", values="rho", aggfunc="median").reindex(columns=cols)
    cnt = b.pivot_table(index="stroke_model", columns="phase", values="rho", aggfunc="count").reindex(columns=cols).fillna(0)
    order = list(cnt.sum(axis=1).sort_values(ascending=False).index); med, cnt = med.loc[order], cnt.loc[order]
    cm = LinearSegmentedColormap.from_list("b_rose_plum", _b_E); cm.set_bad("white")
    im = ax.imshow(np.ma.masked_invalid(med.to_numpy(float)), cmap=cm, vmin=0, vmax=0.3, aspect="auto")
    for i in range(len(order)):
        for j in range(len(cols)):
            n_ = int(cnt.iloc[i, j])
            if n_:
                v = med.iloc[i, j]; ax.text(j, i, num("%.2f\n(%d)", v, n_), ha="center", va="center", fontsize=5.5, linespacing=1.2, color=_b_ink(cm(min(max(v / 0.3, 0), 1))), alpha=1.0 if n_ >= 3 else 0.7, gid="inmark")
    ax.set_xticks(range(len(cols))); ax.set_xticklabels(["acute", "subacute", "chronic", "not stated"]); ax.set_yticks(range(len(order))); ax.set_yticklabels([lev(m) for m in order], fontsize=5.5)
    ax.set_xticks(np.arange(-0.5, len(cols), 1), minor=True); ax.set_yticks(np.arange(-0.5, len(order), 1), minor=True); ax.grid(which="minor", color="white", lw=1.8); ax.tick_params(which="both", length=0)
    for sname in ax.spines.values(): sname.set_visible(False)
    ax.set_xlabel("Time after stroke\n(cell: median r, number of datasets)"); cax = ax.inset_axes([0.5, 1.09, 0.5, 0.03]); cb = fig.colorbar(im, cax=cax, orientation="horizontal", ticks=[0, 0.1, 0.2, 0.3]); cb.outline.set_visible(False)
    cb.ax.tick_params(labelsize=5.5, length=1.5, pad=1.5); cax.text(-0.05, 0.5, "median agreement\nwith human brain (r)", transform=cax.transAxes, ha="right", va="center", fontsize=5.5, linespacing=1.0)
    letter(ax, "e")
    save(fig, root, "Fig6")


if __name__ == "__main__":
    setup(); ROOT = sys.argv[1]
    for n in (sys.argv[2:] or ["1", "2", "3", "4", "5", "6"]):
        {"1": fig1, "2": fig2, "3": fig3, "4": fig4, "5": fig5, "6": fig6}[n](sys.argv[1])
