"""Paper 1 supplementary figures S2-S6, S8 and S9, drawn only from result tables (S1 = quality control, made in R; S7 and S10 = figs_explore6_p1.py).
   python figs_supp_p1.py <root> [2 3 4 5 6 8 9]   ->  <root>/figures/FigS*.pdf and .png      (same style and helpers as figs_p1.py)
   S8 (study flow) reads the record counts from <root>/figures/STUDY-FLOW-COUNTS.csv (each count with its source) and computes every
   dataset and comparison count from meta/ANALYSIS_SET.csv, qc/QC_LOG.csv, de/DE_INDEX.csv and meta_out/USED_CONTRASTS.csv."""
import os, sys
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt, matplotlib.ticker
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from figs_p1 import p_core_scatter, p_examples, SP, INK, MID, LIGHT, BAND, UP, DOWN, W, RUN, PH, SPO, T, col, name, parts, genus, phase, letter, zero, save, species_legend, setup, num, CTO, CTN


def s2(root):   # every sensitivity run, brain and blood
    o = os.path.join(root, "meta_out"); S = T(o, "SENS_SUMMARY")
    fig, axs = plt.subplots(1, 2, figsize=(W, 3.1), gridspec_kw=dict(wspace=1.05, left=0.23, right=0.94, bottom=0.2, top=0.9))
    for ax, tissue, let in zip(axs, ("brain", "blood"), "ab"):
        s = S[S.animal.str.contains(tissue)]; runs = [r for r in RUN if r in set(s.run)]
        for k, run in enumerate(runs):
            for _, r in s[s.run == run].iterrows():
                off = -0.17 if genus(r.animal) == "Mus" else 0.17; c = col(r.animal)
                if tissue == "brain" and np.isfinite(r.ci_lo): ax.plot([max(r.ci_lo, -1), min(r.ci_hi, 1)], [k + off] * 2, color=c, lw=1.0, alpha=0.45)
                if tissue == "brain" and str(r.metric).startswith("noise-corrected") and np.isfinite(r.estimate): ax.plot(np.clip(r.estimate, -1, 1), k + off, "D", mfc="white", mec=c, mew=0.9, ms=3.6)
                if np.isfinite(r.raw_spearman): ax.plot(r.raw_spearman, k + off, "o" if tissue == "brain" else "s", color=c, ms=4)
                ax.text(1.1, k + off, "%d vs %d" % (r.k_animal, r.k_human), fontsize=5, va="center", color=c, clip_on=False)
        zero(ax); ax.set_xlim(-1.05, 1.05); ax.set_yticks(range(len(runs))); ax.set_yticklabels([RUN[r] for r in runs], fontsize=5.5); ax.set_ylim(len(runs) - 0.5, -0.5)
        ax.set_xlabel("Agreement with human %s, all phases (Spearman r)" % tissue); ax.set_title(tissue.capitalize(), loc="left", fontweight="bold", pad=4); letter(ax, let)
    fig.legend(handles=[Line2D([], [], marker="o", ls="", color=SP[k][1], ms=4, label=SP[k][0]) for k in ("Mus", "Rattus")] +
               [Line2D([], [], marker="o", ls="", color=MID, ms=4, label="as measured"), Line2D([], [], marker="D", ls="-", lw=1, color=MID, mfc="white", ms=3.6, label="corrected for noise, with interval (brain only; unstable in blood)"),
                Line2D([], [], ls="", label="numbers: animal vs human datasets")], loc="lower center", ncol=5, columnspacing=1.2, handletextpad=0.3)
    save(fig, root, "FigS2_sensitivity")


def _c_swarm(x, d):
    """beeswarm: sideways offsets (same unit as x) that keep dots of diameter d from touching; the same input always gives the same picture"""
    x = np.asarray(x, float); off = np.zeros(len(x)); done = []
    for i in np.argsort(x, kind="stable"):
        near = [(x[j], off[j]) for j in done if abs(x[j] - x[i]) < d]; cand = [0.0]
        for xj, oj in near:
            dy = np.sqrt(d * d - (xj - x[i]) ** 2); cand += [oj + dy, oj - dy]
        off[i] = next(c for c in sorted(cand, key=abs) if all((xj - x[i]) ** 2 + (oj - c) ** 2 >= d * d - 1e-6 for xj, oj in near)); done.append(i)
    assert len(x) < 2 or (np.hypot(x[:, None] - x, off[:, None] - off) + 2 * d * np.eye(len(x))).min() > d - 1e-3, "dots overlap"
    return off


def _a_mix(c, a):
    """colour c mixed with white (a = share of the colour)"""
    return tuple(1 - a * (1 - np.array(matplotlib.colors.to_rgb(c))))


def _a_curve(pts, closed=True):
    """a smooth curve through the points (Catmull-Rom spline written as cubic Beziers)"""
    from matplotlib.path import Path
    P = np.asarray(pts, float); n = len(P); at = (lambda i: P[i % n]) if closed else (lambda i: P[min(max(i, 0), n - 1)])
    v, c = [P[0]], [Path.MOVETO]
    for i in range(n if closed else n - 1):
        v += [at(i) + (at(i + 1) - at(i - 1)) / 6, at(i + 1) - (at(i + 2) - at(i)) / 6, at(i + 1)]; c += [Path.CURVE4] * 3
    return Path(v + [P[0]], c + [Path.CLOSEPOLY]) if closed else Path(v, c)


def _a_pic(ax, kind, xy, h, c, xycoords="data", align=(0.5, 0.5), offset=None):
    """pictograms for the factor levels of Fig. S3a, drawn here (no outside artwork); h = height in points, c = colour.
    Same call as figs_p1.icon(). Shapes are written in units of the height (y from 0 to 1)."""
    from matplotlib.offsetbox import DrawingArea, AnnotationBbox
    from matplotlib.patches import Circle, Ellipse, Rectangle, Polygon, FancyBboxPatch
    pale, off = _a_mix(c, 0.3), "#DDE2E8"; S = []; lw = 0.085 * h
    def line(xs, ys, col=c, w=lw, cap="round", **k): S.append(Line2D(xs, ys, color=col, lw=w, solid_capstyle=cap, dash_capstyle="butt", **k))
    def male(x, s): S.append(Circle((x + .36 * s, .5 - .14 * s), .27 * s, fill=False, ec=c, lw=lw)); line([x + .56 * s, x + .86 * s], [.5 + .06 * s, .5 + .36 * s]); line([x + .58 * s, x + .86 * s, x + .86 * s], [.5 + .36 * s, .5 + .36 * s, .5 + .08 * s], solid_joinstyle="miter")
    def female(x, s): S.append(Circle((x + .3 * s, .5 + .17 * s), .27 * s, fill=False, ec=c, lw=lw)); line([x + .3 * s] * 2, [.5 - .1 * s, .5 - .46 * s]); line([x + .12 * s, x + .48 * s], [.5 - .29 * s] * 2)
    def vessel(x0, x1, y=0.33, t=0.34, flow=True): S.append(Rectangle((x0, y), x1 - x0, t, fc=pale if flow else "white", ec=pale, lw=0.4))
    if kind == "male": wd = 0.9; male(0, 1)
    elif kind == "female": wd = 0.6; female(0, 1)
    elif kind == "both": wd = 1.5; female(0, 0.92); male(0.66, 0.92)
    elif kind in ("acute", "subacute", "chronic"):   # a time line from the stroke (tick): the level's stretch is filled
        wd = 2.2; line([0.04, 0.04], [0.1, 0.9], w=lw * 1.1, cap="butt")
        for k, (x, w_) in enumerate(((0.16, 0.36), (0.6, 0.6), (1.28, 0.92))): S.append(Rectangle((x, 0.32), w_, 0.36, fc=c if kind == ("acute", "subacute", "chronic")[k] else off, lw=0))
    elif kind in ("young", "adult", "aged", "ages"):  # rising bars: the level's bar is filled (all of them for several age groups)
        wd = 1.14
        for k, hh in enumerate((0.4, 0.68, 0.96)): S.append(Rectangle((0.42 * k, 0.02), 0.3, hh, fc=c if kind in (("young", "adult", "aged")[k], "ages") else off, lw=0))
    elif kind == "transient":   # the vessel is open again: flow arrow through the place of the withdrawn filament
        wd = 2.1; vessel(0, 2.1); S.append(Rectangle((0.8, 0.18), 0.34, 0.64, fill=False, ec=c, lw=0.45)); line([0.14, 1.7], [0.5, 0.5], w=lw * 0.9, cap="butt")
        S.append(Polygon([(1.66, 0.68), (1.98, 0.5), (1.66, 0.32)], fc=c, lw=0))
    elif kind in ("permanent", "mcao"):   # the vessel stays blocked (dashed beyond the block: not stated whether it reopens)
        wd = 2.1; vessel(0, 0.8); vessel(1.14, 2.1, flow=False); S.append(Rectangle((0.8, 0.2), 0.34, 0.6, fc=c, lw=0))
        if kind == "mcao": S[-2].set(ec=c, ls=(0, (1.6, 1.2)), lw=0.45)
    elif kind == "distal":      # a branch far from the stem is blocked
        wd = 2.1; line([0, 0.85], [0.5, 0.5], col=pale, w=0.3 * h, cap="butt"); line([0.8, 2.1], [0.47, 0.14], col=pale, w=0.22 * h, cap="butt"); line([0.8, 1.42], [0.53, 0.72], col=pale, w=0.22 * h, cap="butt")
        line([1.42, 1.7], [0.72, 0.805], w=0.36 * h, cap="butt"); line([1.7, 2.1], [0.805, 0.925], col=off, w=0.22 * h, cap="butt")
    elif kind == "photo":       # light from above makes a clot in the vessel under it
        wd = 2.1; vessel(0, 2.1, y=0.02, t=0.3); S.append(Polygon([(0.9, 0.98), (1.2, 0.98), (1.52, 0.36), (0.58, 0.36)], fc=_a_mix(c, 0.5), lw=0)); S.append(Rectangle((0.82, 0.9), 0.46, 0.1, fc=c, lw=0))
        S.append(Ellipse((1.05, 0.17), 0.62, 0.3, fc=c, lw=0))
    elif kind == "clot":        # a clot lodged in the vessel
        wd = 2.1; vessel(0, 0.86); vessel(1.2, 2.1, flow=False)
        for x, y, r in ((0.92, 0.5, 0.21), (1.17, 0.61, 0.17), (1.17, 0.38, 0.17)): S.append(Circle((x, y), r, fc=c, lw=0))
    elif kind == "chip":        # colour chip: the same colour as on the brain map
        wd = 1.0; S.append(FancyBboxPatch((0.14, 0.14), 0.72, 0.72, boxstyle="round,pad=0,rounding_size=0.16", fc=c, ec="#5B6672", lw=0.35))
    else:                       # not stated
        wd = 1.0; S.append(Circle((0.5, 0.5), 0.3, fill=False, ec=c, lw=0.55, ls=(0, (1.5, 1.3))))
    da = DrawingArea(wd * h, h, 0, 0, clip=False)
    for a in S: a.set_transform(matplotlib.transforms.Affine2D().scale(h) + da.get_transform()); da.add_artist(a)
    kw = dict(xybox=offset, boxcoords="offset points") if offset else {}
    ax.add_artist(AnnotationBbox(da, xy, xycoords=xycoords, frameon=False, box_alignment=align, pad=0, annotation_clip=False, **kw))


def _a_brain(ax, fill, text):
    """Fig. S3d brain map, drawn here (no outside artwork): a cross-section of a rodent brain with the infarct in the left half (region
    levels that state the side) above a side view with the spinal cord (levels that do not). fill(level) = the colour of a region level,
    None if it was not fitted (left white); text(level) = its label. Units: half the width of the cross-section = 1."""
    from matplotlib.patches import PathPatch, Ellipse
    from matplotlib.path import Path
    EC, SOFT = "#5B6672", "#A9B2BD"
    def put(p, k=None, z=2, **kw): return ax.add_patch(PathPatch(p, **{**dict(fc=(k and fill(k)) or "white", ec=EC if k else SOFT, lw=0.4, zorder=z, joinstyle="round"), **kw}))
    def band(pts, k, w, z=3):   # a narrow structure: a thick line with an outline
        for c_, lw in ((EC, w + 0.8), (fill(k) or "white", w)): ax.add_patch(PathPatch(_a_curve(pts, closed=False), fill=False, ec=c_, lw=lw, capstyle="round", zorder=z))
    def note(k, xy, xt, ha, va="center", s=None):   # label with a leader to a dot on the region
        if s is None and fill(k) is None: return
        ax.annotate(s or text(k), xy, xytext=xt, ha=ha, va=va, fontsize=5.6, color=MID if s else INK, zorder=7,
                    arrowprops=dict(arrowstyle="-", color=EC, lw=0.4, shrinkA=1.5, shrinkB=0, relpos=({"left": 0, "right": 1, "center": 0.5}[ha], {"center": 0.5, "top": 1, "bottom": 0}[va])))
        ax.plot(*xy, "o", ms=1.4, color=EC, zorder=7)
    # cross-section: left half = the side of the infarct (ipsilateral), right half = the other side (contralateral)
    th = np.linspace(-90, 90, 181); t = np.radians(th); r = (np.abs(np.cos(t)) ** 2.6 + np.abs(np.sin(t) / np.where(th > 0, 0.74, 0.66)) ** 2.6) ** (-1 / 2.6)
    r = r * (1 - 0.1 * np.exp(-((th - 90) / 9) ** 2) - 0.04 * np.exp(-((th + 90) / 12) ** 2)); ri = r - 0.2 * np.clip((th + 46) / 26, 0, 1); X, Y, xi, yi = r * np.cos(t), r * np.sin(t), ri * np.cos(t), ri * np.sin(t); k0 = np.searchsorted(th, -46)   # the cortex thins out towards the base
    for sg, hemi, ctx in ((-1, "ipsilateral hemisphere", "ipsilateral cortex"), (1, "contralateral", "contralateral cortex")):
        h = put(Path(np.c_[sg * X, Y]), hemi, ec=EC); put(Path(np.r_[np.c_[sg * X[k0:], Y[k0:]], np.c_[sg * xi[k0:], yi[k0:]][::-1]]), ctx, z=3, ec=EC)
        ax.add_patch(Ellipse((sg * 0.43, -0.05), 0.4, 0.46, angle=sg * 12, fill=False, ec=EC, lw=0.35, ls=(0, (1.5, 1.5)), zorder=3))   # striatum and ventricle: for orientation only
        ax.add_patch(Ellipse((sg * 0.2, 0.19), 0.06, 0.24, angle=-sg * 28, fc="white", ec=EC, lw=0.35, zorder=4))
        if sg < 0:
            core = np.array([(-0.99, 0.1), (-0.88, 0.36), (-0.63, 0.34), (-0.5, 0.06), (-0.58, -0.22), (-0.82, -0.3), (-0.98, -0.14)]); c0 = core.mean(axis=0)
            put(_a_curve(c0 + 1.42 * (core - c0)), "peri-infarct", z=4, ec=EC).set_clip_path(h); put(_a_curve(core), z=5, fc="#7B8794", ec="white", lw=0.5).set_clip_path(h)
            put(Path(np.c_[sg * X, Y]), z=5, fill=False, ec=EC)
    put(_a_curve([(-0.7, 0.04), (-0.5, 0.27), (0, 0.36), (0.5, 0.27), (0.7, 0.04)], closed=False), z=4, fill=False, ec=EC, lw=0.35)   # corpus callosum, for orientation
    note("ipsilateral cortex", (-0.4, 0.62), (-1.22, 0.56), "right"); note(None, (-0.8, 0.06), (-1.22, 0.2), "right", s="infarct"); note("peri-infarct", (-0.8, -0.37), (-1.22, -0.16), "right")
    note("ipsilateral hemisphere", (-0.25, -0.42), (-1.22, -0.54), "right"); note("contralateral cortex", (0.76, 0.44), (1.22, 0.44), "left"); note("contralateral", (0.4, -0.48), (1.22, -0.54), "left")
    # side view, front to the left: hemisphere, cortex, white matter, striatum, subventricular zone, hippocampus; cerebellum and brainstem for orientation; spinal cord
    P = lambda pts: np.asarray(pts, float) + (-0.56, -2.2)
    put(_a_curve(P([(0.55, -0.32), (0.8, -0.1), (1.15, -0.06), (1.5, -0.08), (1.62, -0.2), (1.5, -0.38), (1.1, -0.46), (0.75, -0.46)])), z=1)
    put(_a_curve(P([(1.5, -0.1), (1.9, -0.19), (2.36, -0.29), (2.42, -0.36), (2.36, -0.43), (1.9, -0.41), (1.5, -0.39)])), "spinal cord", z=0)
    put(_a_curve(P([(0.86, 0.08), (0.9, 0.38), (1.12, 0.52), (1.4, 0.44), (1.52, 0.2), (1.42, 0.0), (1.1, -0.06)])), z=1)
    for q in ([(1.0, 0.42), (1.14, 0.2), (1.12, 0.02)], [(1.24, 0.5), (1.3, 0.24), (1.3, 0.02)]): put(_a_curve(P(q), closed=False), z=1, fill=False, lw=0.3)
    out = _a_curve(P([(-1.3, -0.18), (-1.18, -0.02), (-0.96, 0.04), (-0.8, 0.22), (-0.5, 0.48), (-0.05, 0.62), (0.4, 0.6), (0.72, 0.42), (0.85, 0.12), (0.78, -0.12), (0.5, -0.3), (0.0, -0.4), (-0.5, -0.42), (-0.9, -0.36), (-1.16, -0.32)]))
    h = put(out, "hemisphere", ec=EC)
    put(_a_curve(P([(-1.0, 0.02), (-0.84, 0.24), (-0.52, 0.52), (-0.05, 0.66), (0.42, 0.64), (0.76, 0.44), (0.9, 0.12), (0.72, 0.1), (0.6, 0.32), (0.34, 0.46), (-0.05, 0.48), (-0.42, 0.36), (-0.7, 0.13), (-0.88, 0.03)])), "cortex", z=3).set_clip_path(h)
    put(out, z=5, fill=False, ec=EC); band(P([(-0.56, 0.16), (-0.3, 0.32), (0.0, 0.38), (0.3, 0.35), (0.5, 0.24)]), "white matter", 1.5)
    ax.add_patch(Ellipse(P([(-0.38, -0.02)])[0], 0.52, 0.34, angle=14, fc=fill("striatum") or "white", ec=EC, lw=0.4, zorder=3)); band(P([(-0.6, 0.06), (-0.42, 0.17), (-0.2, 0.2)]), "svz", 1.2, z=4)
    put(_a_curve(P([(0.16, 0.24), (0.36, 0.26), (0.52, 0.16), (0.6, -0.02), (0.52, -0.16), (0.42, -0.06), (0.4, 0.06), (0.3, 0.14), (0.16, 0.15)])), "hippocampus", z=4)
    for k, xy, xt in (("cortex", (-0.78, 0.25), -1.2), ("svz", (-0.4, 0.17), -0.1), ("white matter", (0.3, 0.35), 1.1)): note(k, P([xy])[0], P([(xt, 0.88)])[0], "center", "bottom")
    for k, xy, xt in (("striatum", (-0.45, -0.08), -1.0), ("hemisphere", (0.05, -0.28), 0.0), ("hippocampus", (0.55, -0.1), 0.95), ("spinal cord", (2.0, -0.33), 2.05)): note(k, P([xy])[0], P([(xt, -0.68)])[0], "center", "top")
    ax.set_aspect("equal"); ax.axis("off")


def s3(root):   # the full meta-regression with a pictogram for every level, two continuous covariates, and the brain-region estimates on a brain
    import figs_p1; from figs_p1 import LVORD, lev, icon; figs_p1.ROOT = root
    from matplotlib.colors import LinearSegmentedColormap
    from matplotlib.patches import Rectangle
    o = os.path.join(root, "meta_out"); M = T(o, "METAREG"); DC = T(o, "DATASET_CONCORDANCE")
    d = DC[DC.tissue == "brain"].sort_values(["n", "contrast"], ascending=[False, True]).drop_duplicates("accession")
    mb = M[(M.model == "brain") & M.beta_z.notna() & (M.term != "intercept")].reset_index(drop=True); ma = M[(M.model == "all") & M.beta_z.notna()].set_index("term")
    # a: every fitted term, grouped by factor; the reference level is written once per group ("factor: level vs reference" in the table)
    tt = [t.split(": ", 1) for t in mb.term]; mb = mb.assign(fac=[a for a, _ in tt], lvl=[b.rsplit(" vs ", 1)[0] for _, b in tt], ref=[b.rsplit(" vs ", 1)[1] for _, b in tt])
    HEAD = {"species": "Species", "phase": "Time after stroke", "region": "Brain region", "sex": "Sex of the animals", "age": "Age of the animals", "platform": "Platform", "stroke_model": "Stroke model"}
    lab = lambda fac, v: {("region", "mixed"): "several regions", ("region", "svz"): "subventricular zone", ("sex", "mixed"): "both sexes"}.get((fac, v), lev(v))
    # this figure only: one colour per factor (species rows keep the species colours) and a pink-to-green scale for the brain-region estimates
    FC = {"species": INK, "phase": "#2490B8", "stroke_model": "#B4432B", "sex": "#8F3D78", "age": "#9A7B14", "platform": "#46479B", "region": "#56616D"}
    F5 = ["species", "phase", "stroke_model", "sex", "age"]; facs = sorted(dict.fromkeys(mb.fac), key=lambda f: F5.index(f) if f in F5 else len(F5) + (f == "region"))   # the blocks of Fig. 5a in its order, then the factors shown only here; brain region last, beside its map (d)
    reg = mb[mb.fac == "region"]; RV = dict(zip(reg.lvl, reg.beta_z)); lim = np.ceil(reg.beta_z.abs().max() * 10) / 10   # colour scale: symmetric, to the next 0.1 beyond the largest region estimate
    CM = LinearSegmentedColormap.from_list("s3", ["#A8327A", "#E7A6CB", "#F7F4F0", "#A8D08D", "#3B7D2A"]); heat = lambda v: CM(0.5 + v / (2 * lim))
    SIL = {"Mus musculus": ("mouse", 6), "Rattus norvegicus": ("rat", 6.5), "Macaca fascicularis": ("macaque_fascicularis", 8), "Macaca mulatta": ("macaque_mulatta", 7.5),   # silhouettes of Fig. 1 and its platform symbols
           "microarray": ("microarray", 6.5), "bulk RNA-seq": ("bulk", 7.5), "single-cell": ("singlecell", 6.5), "spatial": ("spatial", 6)}
    PIC = {"male": "male", "female": "female", "sex mixed": "both", "acute": "acute", "subacute": "subacute", "chronic": "chronic", "young": "young", "adult": "adult", "aged": "aged", "age mixed": "ages",
           "transient (MCAO / ischaemia-reperfusion)": "transient", "permanent MCAO": "permanent", "MCAO, type not stated": "mcao", "distal MCAO, permanence not stated": "distal", "photothrombotic": "photo",
           "thrombotic / thromboembolic": "clot"}
    def pic(fac, v, xy, c, **kw):   # the pictogram of one level: colour chip (brain region), silhouette or platform symbol, drawn pictogram, dashed ring (not stated); none for a level without one
        k = PIC.get(v) or PIC.get(fac + " " + v); key = v.split(" (")[0]
        if fac == "region" and v in RV: _a_pic(ax, "chip", xy, 6.5, heat(RV[v]), **kw)
        elif key in SIL: icon(ax, SIL[key][0], xy, SIL[key][1], c, **kw)
        elif k or v in ("unknown", "not stated"): _a_pic(ax, k or "not stated", xy, 6.5, c if k else MID, **kw)
    FH, XA, WA, LC = 6.69, 1.42, 2.56, 1.36; fig = plt.figure(figsize=(W, FH)); ax = fig.add_axes([XA / W, 0.5 / FH, WA / W, (FH - 0.96) / FH]); tr = ax.get_yaxis_transform(); x0 = -LC / WA; y = 0.0
    for fac in facs:
        mm = mb[mb.fac == fac]; mm = mm.assign(_k=[100 * (v in ("unknown", "not stated", "mixed")) + (LVORD.index(v) if v in LVORD else 50) for v in mm.lvl]).sort_values("_k", kind="stable"); g = FC.get(fac, INK); ref = mm.ref.iloc[0]
        ax.plot([x0, 1], [y - 0.8] * 2, transform=tr, color=LIGHT, lw=0.5, clip_on=False, zorder=-1)
        h = ax.text(x0, y, HEAD.get(fac, fac.replace("_", " ").capitalize()), transform=tr, ha="left", va="center", fontsize=6.5, fontweight="bold", color=g)
        rt = ax.annotate("reference: %s" % lab(fac, ref), xy=(1, 0.5), xycoords=h, xytext=(4, 0), textcoords="offset points", ha="left", va="center", fontsize=5.5, color=MID)
        if ref not in ("unknown", "not stated"): pic(fac, ref, (1, 0.5), col(ref) if fac == "species" else g, xycoords=rt, align=(0, 0.5), offset=(3.5, 0))
        y += 1; y0 = y
        for _, r in mm.iterrows():
            c = col(r.lvl) if fac == "species" else g; s_ = lab(fac, r.lvl); s_ = s_.replace(" (", "\n(") if len(s_) > 28 else s_; y += 0.28 * s_.count("\n")   # a long label takes two lines and a taller row
            pic(fac, r.lvl, (x0 + 0.115 / WA, y), c, xycoords=tr); ax.text(x0 + 0.265 / WA, y, s_, transform=tr, ha="left", va="center" if "\n" in s_ else "center_baseline", fontsize=5.8, linespacing=1.0)
            ax.plot([r.ci_lo, r.ci_hi], [y - 0.17] * 2, color=c, lw=1.0, solid_capstyle="round"); ax.plot(r.beta_z, y - 0.17, "o", color=c, ms=3.4)
            if r.term in ma.index:
                q = ma.loc[r.term]; ax.plot([q.ci_lo, q.ci_hi], [y + 0.2] * 2, color=_a_mix(c, 0.55), lw=0.9, solid_capstyle="round"); ax.plot(q.beta_z, y + 0.2, "o", mfc="white", mec=c, mew=0.7, ms=3.2)
            y += 1 + 0.28 * s_.count("\n")
        for v in (-0.4, -0.2, 0.2, 0.4): ax.plot([v, v], [y0 - 0.55, y - 0.45], color=LIGHT, lw=0.4, zorder=-1)
        y += 0.6
    zero(ax); ax.set_xlim(-0.6, 0.6); ax.set_ylim(y - 1.1, -0.9); ax.set_yticks([]); ax.spines["left"].set_visible(False)
    ax.set_xlabel("Change in agreement with human (Fisher z, 95% CI)\nall fitted terms; intervals cut at 0.6")
    for s_, ha, dx in (("$\\leftarrow$ less like human", "right", -5), ("more like human $\\rightarrow$", "left", 5)):
        ax.annotate(s_, (0, 1), xycoords=("data", "axes fraction"), xytext=(dx, 3), textcoords="offset points", ha=ha, va="bottom", fontsize=5.5, color=MID)
    ax.legend(handles=[Line2D([], [], marker="o", ls="-", lw=1.0, color=INK, ms=3.4, label="brain datasets (%d)" % int(mb.n.iloc[0])),
                       Line2D([], [], marker="o", ls="-", lw=0.9, color=MID, mfc="white", mec=INK, mew=0.7, ms=3.2, label="brain and blood datasets (%d)" % int(ma.n.iloc[0]))],
              loc="lower left", bbox_to_anchor=(x0 - 0.03, 1.0), ncol=1, handletextpad=0.4, borderaxespad=0.1, labelspacing=0.3)
    letter(ax, "a")
    # b, c: one dot per brain dataset on a shared vertical scale
    axs = []
    for i, (xcol, xl, let, logx) in enumerate([("occl_min", "Occlusion time stated in the record (minutes)", "b", False), ("n", "Samples in the comparison", "c", True)]):
        ax = fig.add_axes([4.74 / W, (FH - 1.54 - 1.72 * i) / FH, 2.38 / W, 1.12 / FH], sharey=axs[0] if axs else None); axs.append(ax); s = d[d[xcol].notna() & d.rho.notna()]
        ax.grid(axis="y", color=LIGHT, lw=0.4); ax.set_axisbelow(True)
        ax.scatter(s[xcol], s.rho, s=13, c=[col(x) for x in s.species], linewidths=0.35, edgecolors="white", alpha=0.9); zero(ax, False)
        if logx: ax.set_xscale("log"); ax.set_xticks([4, 8, 16, 32]); ax.set_xticklabels(["4", "8", "16", "32"]); ax.minorticks_off()
        ax.set_xlabel("%s\n(%d brain datasets)" % (xl, len(s))); ax.set_ylabel("Agreement with\nhuman brain (r)"); letter(ax, let)
    for k, (g_, key, hp) in enumerate((("Mus", "mouse", 6.5), ("Rattus", "rat", 7), ("Macaca", "macaque_mulatta", 9))):   # species key with the silhouettes of Fig. 1
        xx = (0.16, 0.5, 0.77)[k]; icon(axs[0], key, (xx - 0.02, 1.1), hp, SP[g_][1], xycoords="axes fraction", align=(1, 0.5)); axs[0].text(xx, 1.1, SP[g_][0], transform=axs[0].transAxes, va="center", fontsize=6)
    # d: the brain-region estimates of a (brain datasets) as colours on a drawn brain; 1 unit = 0.56 in
    ax = fig.add_axes([4.3 / W, 0.05 / FH, 2.85 / W, 2.78 / FH]); _a_brain(ax, lambda k: heat(RV[k]) if k in RV else None, lambda k: lab("region", k))
    ax.imshow(np.linspace(0, 1, 256)[None], cmap=CM, extent=(-1.0, 1.0, -3.52, -3.4), aspect="auto", zorder=1); ax.add_patch(Rectangle((-1.0, -3.52), 2.0, 0.12, fill=False, ec="#5B6672", lw=0.35, zorder=2))
    for x, s_ in ((-1.0, num("%.1f", -lim)), (0.0, "0"), (1.0, num("%.1f", lim))): ax.text(x, -3.6, s_, ha="center", va="top", fontsize=5.5); ax.plot([x, x], [-3.52, -3.57], color="#5B6672", lw=0.35)
    ax.text(0, -3.34, "Change in agreement with human (Fisher z; brain datasets)", ha="center", va="bottom", fontsize=5.6)
    for x, ha, s_ in ((-1.12, "right", "less like human"), (1.12, "left", "more like human")): ax.text(x, -3.46, s_, ha=ha, va="center_baseline", fontsize=5.5, color=MID)
    for y_, s_ in ((0.86, "Side stated  (cross-section, infarct in the left half)"), (-1.0, "Side not stated  (side view, front to the left)")): ax.text(-2.5, y_, s_, ha="left", va="bottom", fontsize=5.5, color=MID)
    ax.set_aspect("equal"); ax.set_xlim(-2.545, 2.545); ax.set_ylim(-3.86, 1.105); ax.set_title("Brain-region estimates drawn on the brain", color=FC["region"], x=0.07, pad=2); letter(ax, "d")
    save(fig, root, "FigS3_meta_regression")


def _b_cell(ax, kind, c):
    """pictogram of one brain cell class, drawn here from tapered ribbons and ellipses (no outside artwork) in a box of -1..1: the cell in its
    class colour with a darker rim and nucleus, structures that are not part of the cell (axon, capillary) in grey; one line weight for all six"""
    from matplotlib.patches import Polygon
    rgb = np.array(matplotlib.colors.to_rgb(c)); dk = tuple(0.62 * rgb); GREY, GRIM, RIM = "#E3E7EB", "#A9B1BB", 0.5
    ax.set(xlim=(-1.08, 1.08), ylim=(-1.08, 1.08), aspect="equal"); ax.axis("off")
    D = lambda a, r=1.0: r * np.array([np.cos(np.deg2rad(a)), np.sin(np.deg2rad(a))])
    def poly(xy, fc=c, rim=dk, z=2):   # every rim lies under every body of the same layer, so touching parts merge into one outlined shape
        if rim: ax.add_patch(Polygon(xy, fc=rim, ec=rim, lw=2 * RIM, joinstyle="round", zorder=z - 1))
        ax.add_patch(Polygon(xy, fc=fc, ec="none", zorder=z))
    def curve(P, n=8):   # smooth line through the points (Catmull-Rom)
        P = np.asarray(P, float); Q = np.vstack([2 * P[0] - P[1], P, 2 * P[-1] - P[-2]]); t = np.linspace(0, 1, n, endpoint=False)[:, None]
        return np.vstack([0.5 * (2 * Q[i + 1] + (Q[i + 2] - Q[i]) * t + (2 * Q[i] - 5 * Q[i + 1] + 4 * Q[i + 2] - Q[i + 3]) * t ** 2 + (3 * Q[i + 1] - Q[i] - 3 * Q[i + 2] + Q[i + 3]) * t ** 3) for i in range(len(P) - 1)] + [P[-1:]])
    def arm(P, w0, w1=0.04, **kw):   # a process: a ribbon along the points that tapers from width w0 to w1
        C = curve(P); d = np.gradient(C, axis=0); nrm = np.c_[-d[:, 1], d[:, 0]] / np.hypot(d[:, 0], d[:, 1])[:, None] * np.linspace(w0, w1, len(C))[:, None] / 2
        poly(np.vstack([C + nrm, (C - nrm)[::-1]]), **kw)
    def blob(xy, w, h, a=0, **kw):   # ellipse
        t = np.linspace(0, 2 * np.pi, 40, endpoint=False); poly(np.asarray(xy) + np.outer(np.cos(t), D(a, w / 2)) + np.outer(np.sin(t), D(a + 90, h / 2)), **kw)
    def soma(xy, w, h, a=0): blob(xy, w, h, a); blob(xy, w * 0.54, h * 0.54, a, fc=dk, rim=None, z=3)
    if kind == "myeloid":   # microglia: small cell body, thin kinked processes with side branches
        for i, a in enumerate((20, 80, 140, 200, 260, 320)):
            s = 1 if i % 2 else -1; p1, p2 = D(a + 11 * s, 0.4), D(a - 8 * s, 0.7)
            arm([D(a, 0.1), p1, p2, D(a + 4 * s, 0.98)], 0.14); arm([p1, p1 + D(a + 44 * s, 0.3)], 0.08); arm([p2, p2 + D(a - 46 * s, 0.26)], 0.07)
        soma((0, 0), 0.48, 0.4, 20)
    elif kind == "endothelial":   # a vessel segment, cut open at one end, lined by flat cells
        C = curve([(-0.82, -0.5), (-0.36, -0.36), (0.14, -0.02), (0.68, 0.42)], 12); d = np.gradient(C, axis=0); T_ = d / np.hypot(d[:, 0], d[:, 1])[:, None]; N_ = np.c_[-T_[:, 1], T_[:, 0]]; H = 0.33
        ang = lambda i: np.rad2deg(np.arctan2(T_[i, 1], T_[i, 0]))
        blob(C[0], 0.22, 2 * H, ang(0)); poly(np.vstack([C + N_ * H, (C - N_ * H)[::-1]]))
        for i, s in ((5, -1), (18, 1), (30, -1)): blob(C[i] + N_[i] * 0.12 * s, 0.27, 0.11, ang(i), fc=dk, rim=None, z=3)
        for i, s in ((12, 1), (24, -1)):   # cell borders
            u = np.linspace(-1, 1, 9)[:, None]; ax.plot(*(C[i] + N_[i] * H * u + T_[i] * s * (0.1 * u + 0.05 * np.sin(np.pi * u))).T, color=dk, lw=0.45, zorder=3, solid_capstyle="round")
        blob(C[-1], 0.3, 2 * H, ang(-1), z=5); blob(C[-1], 0.17, 2 * H - 0.2, ang(-1), fc=dk, rim=None, z=6)
    elif kind == "astrocyte":   # star of thick tapering processes that fork; one ends as an end-foot on a capillary
        arm([(0.26, -0.98), (0.98, -0.42)], 0.2, 0.2, fc=GREY, rim=GRIM, z=0)
        for i, a in enumerate((12, 62, 110, 160, 208, 256)):
            s = 1 if i % 2 else -1; p1 = D(a + 5 * s, 0.56)
            arm([D(a, 0.1), p1, D(a - 6 * s, 1.0)], 0.3); arm([p1, p1 + D(a + 38 * s, 0.36)], 0.11)
        arm([D(308, 0.1), (0.3, -0.3), (0.47, -0.52)], 0.3, 0.12); blob((0.5, -0.57), 0.5, 0.16, 38)
        soma((0, 0), 0.5, 0.46, 10)
    elif kind == "neuronal":   # cell body with forked dendrites and one long axon ending in terminals
        S = np.array([-0.3, 0.3])
        for a, L, s in ((95, 0.7, 1), (38, 0.62, -1), (150, 0.64, 1), (208, 0.56, -1), (262, 0.44, 1)):
            p1 = S + D(a + 6 * s, L * 0.58); arm([S + D(a, 0.1), p1, S + D(a - 6 * s, L)], 0.17); arm([p1, p1 + D(a + 40 * s, L * 0.44)], 0.08)
        E = np.array([0.62, -0.66]); arm([S + D(-45, 0.12), (0.02, -0.1), (0.32, -0.52), E], 0.1, 0.07)
        for a in (42, 0, -45): arm([E, E + D(a, 0.28)], 0.07, 0.05); blob(E + D(a, 0.31), 0.13, 0.13)
        soma(S, 0.5, 0.46, 30)
    elif kind == "oligodendrocyte":   # cell body whose processes each wrap a myelin segment around an axon
        t = np.linspace(-np.pi / 2, np.pi / 2, 12)
        for y in (0.72, -0.72):
            arm([(-1.02, y), (1.02, y)], 0.08, 0.08, fc=GREY, rim=GRIM, z=0)
            for x in (-0.5, 0.5):
                arm([D(np.rad2deg(np.arctan2(y, x)), 0.12), (x * 0.62, y * 0.42), (x * 0.9, y - np.sign(y) * 0.1)], 0.11, 0.06)
                poly(np.vstack([np.c_[x + 0.28 + 0.14 * np.cos(t), y + 0.14 * np.sin(t)], np.c_[x - 0.28 - 0.14 * np.cos(t), y - 0.14 * np.sin(t)]]), z=5)
        soma((0, 0), 0.5, 0.46)
    else:   # oligodendrocyte precursor: small bipolar cell with a few forked processes
        for a, s in ((58, 1), (236, -1)):
            p = D(a, 0.6); arm([D(a, 0.1), D(a + 8 * s, 0.34), p], 0.14, 0.08); arm([p, p + D(a + 32, 0.36)], 0.08); arm([p, p + D(a - 30, 0.34)], 0.08); arm([D(a, 0.36), D(a, 0.36) + D(a + 66 * s, 0.24)], 0.06)
        arm([D(150, 0.1), D(146, 0.5)], 0.09)
        soma((0, 0), 0.48, 0.38, 58)


def s4(root):   # cell-type signal change: one row per cell type (with its pictogram), one lane per species, one dot per comparison, all on one axis
    import figs_p1; from figs_p1 import icon, CTC; figs_p1.ROOT = root
    import matplotlib.patheffects as pe
    from matplotlib.scale import SymmetricalLogTransform
    o = os.path.join(root, "meta_out"); E = T(o, "DECONV_SPV_EFFECTS").assign(gen=lambda t: [genus(x) for x in t.species]); DMm = T(o, "DECONV_META").assign(gen=lambda t: [genus(x) for x in t.species])
    cts = [c for c in CTO if c in set(E.cell_type)]; order = ["Mus", "Rattus", "Macaca", "Homo"]; keys = ("mouse", "rat", "macaque_mulatta", "human")   # same cell order as Fig 3d-f
    V = {(ct, gen): E.g[(E.cell_type == ct) & (E.gen == gen)].dropna().to_numpy() for ct in cts for gen in order}
    same = all(len({len(V[ct, gen]) for ct in cts}) == 1 for gen in order)   # the same comparisons in every row: their number is written once, in the species key
    DOT, XA, GAP, TOP, IC, XC = 2.0, 1.3, 5.0, 0.25, 39.0, 0.6   # dot diameter (pt); left edge of the axes (in); space between rows (pt); top margin (in); cell pictogram (pt) and its centre (in)
    WA = W - XA - (0.06 if same else 0.27)   # width of the axes (in)
    lo, hi = min(v.min() for v in V.values() if len(v)) * 1.25, max(v.max() for v in V.values() if len(v)) * 1.3
    f = lambda v: SymmetricalLogTransform(10, 5, 1).transform_non_affine(np.atleast_1d(np.asarray(v, float))); pt = lambda v: (f(v) - f(lo)) / (f(hi) - f(lo)) * WA * 72
    O = {k: _c_swarm(pt(v), DOT * 1.02) for k, v in V.items()}   # sideways offsets in points: the vertical axis of each row is in points
    hl = {gen: max(8.0, 2 * max(np.abs(O[ct, gen]).max() if len(O[ct, gen]) else 0 for ct in cts) + DOT + 2) for gen in order}; RH = sum(hl.values()) + 1.0 * (len(order) - 1)   # lane heights (pt), the same in every row
    FH = TOP + (len(cts) * RH + (len(cts) - 1) * GAP) / 72 + 0.42; fig = plt.figure(figsize=(W, FH)); ticks = [t for t in (-30, -10, -5, -2, 0, 2, 5, 10, 30, 100) if lo <= t <= hi]
    for i, ct in enumerate(cts):
        top = TOP + i * (RH + GAP) / 72; ax = fig.add_axes([XA / W, 1 - (top + RH / 72) / FH, WA / W, RH / 72 / FH]); tr = ax.get_yaxis_transform(); y = 0.0
        ax.set_xscale("symlog", linthresh=5); ax.set_xlim(lo, hi); ax.set_ylim(RH, 0)
        for gen, key, hp in zip(order, keys, (6, 6.5, 7.5, 8)):
            h = hl[gen]; yc = y + h / 2; v = V[ct, gen]
            ax.axhspan(y, y + h, color=SP[gen][1], alpha=0.09, lw=0, zorder=-2)
            ax.scatter(v, yc + O[ct, gen], s=DOT ** 2, color=SP[gen][1], alpha=0.85, linewidths=0, zorder=3)
            pm = DMm[(DMm.cell_type == ct) & (DMm.phase == "all") & (DMm.gen == gen) & DMm.ci_lo.notna()]
            if len(pm): ax.fill_betweenx([y, y + h], 0, pm.pooled_g.iloc[0], color=SP[gen][1], alpha=0.2, lw=0, zorder=-1.5)   # from no change to the pooled estimate
            if len(pm): ax.plot([pm.pooled_g.iloc[0]] * 2, [y + 1.2, y + h - 1.2], color=INK, lw=1.4, solid_capstyle="round", zorder=4, path_effects=[pe.withStroke(linewidth=2.8, foreground="white")])
            icon(ax, key, (-0.16 / WA, yc), min(hp, h - 0.5), SP[gen][1], xycoords=tr, align=(0.5, 0.5))
            if not same: ax.text(1 + 0.05 / WA, yc, "%d" % len(v), transform=tr, ha="left", va="center", fontsize=5, color=MID)
            y += h + 1.0
        for t in ticks: ax.axvline(t, color="white" if t else MID, lw=0.5, zorder=-1 if t else 0)
        y0 = (RH - IC - 9) / 2   # the pictogram with the cell name under it, centred on the row
        _b_cell(fig.add_axes([(XC - IC / 144) / W, 1 - (top + (y0 + IC) / 72) / FH, IC / 72 / W, IC / 72 / FH]), ct, CTC[ct])
        ax.text((XC - XA) / WA, y0 + IC + 2, CTN[ct], transform=tr, ha="center", va="top", fontsize=6.5, fontweight="bold")
        ax.text((0.03 - XA) / WA, 0, "abcdef"[i], transform=tr, ha="left", va="top", fontsize=8, fontweight="bold")
        ax.set_yticks([]); ax.set_xticks(ticks); ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: num("%g", v))); ax.minorticks_off()
        for s_ in ("left", "bottom"): ax.spines[s_].set_visible(False)
        ax.tick_params(axis="x", length=0, labelbottom=False)
    ax.spines["bottom"].set_visible(True); ax.spines["bottom"].set_position(("outward", 2)); ax.tick_params(axis="x", length=2.5, labelbottom=True)
    ax.set_xlabel("Change after stroke (Hedges g, symmetric log scale)")
    for s_, x, ha in (("$\\leftarrow$ lower after stroke", 0, "left"), ("higher after stroke $\\rightarrow$", 1, "right")):   # directions, at the two ends of the axis
        ax.annotate(s_, (x, 0.5), xycoords=("axes fraction", ax.xaxis.label), ha=ha, va="center", fontsize=5.5, color=MID)
    yk = 1 - 0.11 / FH; t = None   # one key line above the rows: species (silhouette, name, comparisons) on the left, marks on the right
    for gen, key, hp in zip(order, keys, (8, 8.5, 10.5, 11.5)):
        wi = hp * figs_p1._ICON[key].shape[1] / figs_p1._ICON[key].shape[0] + 3   # width of the silhouette and the space after it (pt)
        t = ax.annotate(SP[gen][0], (1, 0.5) if t else (0.03 / W, yk), xycoords=t or fig.transFigure, xytext=(wi + (11 if t else 0), 0), textcoords="offset points", ha="left", va="center", fontsize=6)
        icon(ax, key, (0, 0.5), hp, SP[gen][1], xycoords=t, align=(1, 0.5), offset=(-3, 0))
        if same: t = ax.annotate("n = %d" % len(V[cts[0], gen]), (1, 0.5), xycoords=t, xytext=(3, 0), textcoords="offset points", ha="left", va="center", fontsize=5.5, color=MID)
    fig.legend(handles=[Line2D([], [], marker="o", ls="", color=MID, ms=DOT, label="one comparison"), Line2D([], [], marker="|", ls="", color=INK, ms=7, mew=1.4, label="pooled estimate"),
                        Patch(facecolor=MID, alpha=0.4, lw=0, label="zero to pooled estimate")],
               loc="center right", bbox_to_anchor=((XA + WA) / W, yk), ncol=3, handletextpad=0.3, columnspacing=1.0, borderaxespad=0, borderpad=0, handlelength=1.0)
    save(fig, root, "FigS4_cell_type_signal")


def s5(root):   # marker-gene agreement as a grid: columns = marker-panel size, rows = species x time after stroke
    import figs_p1 as F
    from matplotlib.patches import Rectangle
    F.ROOT = root; o = os.path.join(root, "meta_out"); H = T(o, "H1_SECONDARY").copy()
    H["sp"] = [parts(a)[0] for a in H.animal]; H["ph"] = [parts(a)[2] for a in H.animal]; h = H[H.boot_lo.notna()]
    sizes = sorted(h.panel_top_n.unique()); loo = "loo_human_min" in H.columns; rows = []; y = 0.0   # rows: (height, species, phase; None = the species line)
    for sp in sorted(h.sp.unique(), key=SPO.index):
        rows.append((y, sp, None)); y += 1
        for ph in [p for p in PH if (h.ph[h.sp == sp] == p).any()]: rows.append((y, sp, ph)); y += 1
        y += 0.6
    ICON = {"Mus": ("mouse", 8.5), "Rattus": ("rat", 8.5), "Macaca": ("macaque_fascicularis", 11.5)}
    NEU, IMM = F.CTC["neuronal"], F.CTC["myeloid"]   # the cell-class colours of Figs 3 and 4 mark the two sides of zero
    def tint(c, a): return tuple(1 - a * (1 - np.array(matplotlib.colors.to_rgb(c))))
    xl = (np.nanmin([h.boot_lo.min(), h.loo_human_min.min() if loo else np.nan]) - 0.08, np.nanmax([h.boot_hi.max(), h.loo_human_max.max() if loo else np.nan]) + 0.08)
    L0, CW, GAP, TOP, RH = 1.72, 1.68, 0.13, 0.42, 0.2; AH = RH * (y - 0.6 + 1.75); fh = TOP + AH + 0.66; fig = plt.figure(figsize=(W, fh))
    for j, n in enumerate(sizes):
        ax = fig.add_axes([(L0 + j * (CW + GAP)) / W, 1 - (TOP + AH) / fh, CW / W, AH / fh]); tr = ax.get_yaxis_transform()
        for yy, sp, ph in rows:
            q = H[(H.sp == sp) & (H.panel_top_n == n)]; c = col(sp)
            if ph is None:   # the species line: silhouette and name on the left, the number of marker genes above each block
                ys = [a for a, s_, p_ in rows if s_ == sp and p_]; y0, y1 = min(ys) - 0.5, max(ys) + 0.5; est = q.boot_lo.notna().any()
                if j == 0:
                    F.icon(ax, ICON[genus(sp)][0], ((0.3 - L0) / CW, yy), ICON[genus(sp)][1], c, xycoords=tr)
                    ax.text((0.52 - L0) / CW, yy, name(sp), transform=tr, ha="left", va="center", fontsize=6.5, fontweight="bold")
                if len(q):
                    assert q.n_myeloid.nunique() == 1 and q.n_neuronal.nunique() == 1, "gene counts differ within a block: write them per row"
                    ax.text(0.5, yy + 0.08, "%d immune, %d neuron genes" % (q.n_myeloid.iloc[0], q.n_neuronal.iloc[0]), transform=tr, ha="center", va="center", fontsize=5.5, color="#5B6672")
                if est:
                    ax.add_patch(Rectangle((xl[0], y0), -xl[0], y1 - y0, facecolor=tint(NEU, 0.1), lw=0, zorder=-2, gid="bg")); ax.add_patch(Rectangle((0, y0), xl[1], y1 - y0, facecolor=tint(IMM, 0.14), lw=0, zorder=-2, gid="bg"))
                    ax.plot([0, 0], [y0, y1], color="white", lw=1.0, zorder=-1)
                else: ax.add_patch(Rectangle((xl[0], y0), xl[1] - xl[0], y1 - y0, facecolor=BAND, lw=0, zorder=-2, gid="bg"))
                continue
            if j == 0: ax.text((0.52 - L0) / CW, yy, phase(ph), transform=tr, ha="left", va="center", fontsize=6)
            r = q[q.ph == ph]
            if not len(r): continue
            r = r.iloc[0]
            if not np.isfinite(r.boot_lo): ax.text(0.5, yy, str(r.verdict).split(" (")[0], transform=tr, ha="center", va="center", fontsize=5.5, color=MID, style="italic"); continue
            if loo and np.isfinite(r.loo_human_min): ax.plot([r.loo_human_min, r.loo_human_max], [yy + 0.3] * 2, color=MID, lw=2.2, alpha=0.5, solid_capstyle="butt")
            ax.plot([r.boot_lo, r.boot_hi], [yy, yy], color=c, lw=1.2, solid_capstyle="round"); ax.plot(r.delta, yy, "o", color=c, mec="white", mew=0.5, ms=4.8)
        ax.text(0.5, -2.35, "Top %d markers" % n, transform=tr, ha="center", va="center", fontsize=7, fontweight="bold")
        ax.text(0.01, -1.3, "\u2190 neuron genes\nagree more", transform=tr, ha="left", va="center", fontsize=5.2, color=NEU, linespacing=1.0)
        ax.text(0.99, -1.3, "immune genes\nagree more \u2192", transform=tr, ha="right", va="center", fontsize=5.2, color="#A84F84", linespacing=1.0)
        ax.set_xlim(xl); ax.set_ylim(y - 0.6 - 0.35, -2.1); ax.set_yticks([]); ax.spines["left"].set_visible(False); ax.xaxis.set_major_locator(matplotlib.ticker.MultipleLocator(0.5))
        if j == len(sizes) // 2: ax.set_xlabel("Immune minus neuron marker genes: difference in agreement with human brain (r)")
    fig.legend(handles=[Line2D([], [], marker="o", color=MID, mec="white", mew=0.5, ms=4.6, lw=1.2, label="difference and bootstrap interval"),
                        Line2D([], [], color=MID, lw=2.2, alpha=0.5, solid_capstyle="butt", label="range when one human dataset is left out")],
               loc="lower center", bbox_to_anchor=((L0 + 1.5 * CW + GAP) / W, 0.0), ncol=2, columnspacing=1.6, handletextpad=0.4, handlelength=1.8)
    save(fig, root, "FigS5_marker_gene_agreement")


def _c6_ax(fig, x, top, w, h):
    """a panel in millimetres: x from the left edge of the figure, top from its top edge; inside, 1 unit = 1 mm and y points up"""
    Wm, Hm = fig.get_figwidth() * 25.4, fig.get_figheight() * 25.4
    ax = fig.add_axes([x / Wm, 1 - (top + h) / Hm, w / Wm, h / Hm]); ax.set_xlim(0, w); ax.set_ylim(0, h); ax.axis("off"); return ax


def _c6_dots(ax, cx, top, n, style, u=2.0, rows=5, d=1.62):
    """n datasets, one dot each, filled column by column (5 per column) and centred on cx; style = (face, edge or None, right-half colour or None)"""
    from matplotlib.patches import Circle, Wedge
    fc, ec, half = style; x0 = cx - (-(-n // rows)) * u / 2 + u / 2
    for i in range(n):
        xy = (x0 + (i // rows) * u, top - u / 2 - (i % rows) * u)
        if ec: ax.add_patch(Circle(xy, d / 2 - 0.09, fc=fc, ec=ec, lw=0.5))
        else: ax.add_patch(Circle(xy, d / 2, fc=fc, lw=0))
        if half: ax.add_patch(Wedge(xy, d / 2, -90, 90, fc=half, lw=0))


def _c6_glyph(ax, kind, cx, cy, cm, cf, cn):
    """column-head symbols drawn here: male, female, both sexes, not stated (?), not classified (barred ring)"""
    from matplotlib.patches import Circle, Arc
    kw = dict(lw=1.0, solid_capstyle="round", solid_joinstyle="round"); a = 2 ** -0.5
    def arrow(x, y, r, L, c):   # ring at (x, y): shaft to the upper right with an open head
        tx, ty = x + r * a + L, y + r * a + L; ax.plot([x + r * a, tx], [y + r * a, ty], color=c, **kw); ax.plot([tx - 0.75 * L, tx, tx], [ty, ty, ty - 0.75 * L], color=c, **kw)
    def cross(x, y, r, L, c):   # stem below the ring with a bar
        ax.plot([x, x], [y - r, y - r - L], color=c, **kw); ax.plot([x - 0.48 * L, x + 0.48 * L], [y - r - 0.52 * L] * 2, color=c, **kw)
    if kind == "male only": r = 1.25; x, y = cx - 0.65, cy - 0.65; ax.add_patch(Circle((x, y), r, fc="none", ec=cm, lw=1.0)); arrow(x, y, r, 1.35, cm)
    elif kind == "female only": r = 1.25; y = cy + 0.9; ax.add_patch(Circle((cx, y), r, fc="none", ec=cf, lw=1.0)); cross(cx, y, r, 1.75, cf)
    elif kind == "both sexes":
        r = 1.15; x, y = cx - 0.5, cy + 0.25
        ax.add_patch(Arc((x, y), 2 * r, 2 * r, theta1=-45, theta2=135, ec=cm, lw=1.0)); ax.add_patch(Arc((x, y), 2 * r, 2 * r, theta1=135, theta2=315, ec=cf, lw=1.0)); arrow(x, y, r, 1.15, cm); cross(x, y, r, 1.5, cf)
    else:
        ax.add_patch(Circle((cx, cy), 1.75, fc="none", ec=cn, lw=0.9))
        if kind == "not stated": ax.text(cx, cy - 0.08, "?", ha="center", va="center", fontsize=6.5, fontweight="bold", color=cn)
        else: ax.plot([cx - 1.75 * a, cx + 1.75 * a], [cy - 1.75 * a, cy + 1.75 * a], color=cn, lw=0.9)


def _c6_model(ax, mc, cx, cy, C, S=1.2):
    """stroke-model pictogram drawn around (cx, cy), 15 x 9 mm times S: an artery (rose = blood flows, pale = no flow) and what blocks it"""
    from matplotlib.patches import Rectangle, Ellipse, Circle, Polygon, FancyBboxPatch, FancyArrowPatch
    from matplotlib.transforms import Affine2D
    s = mc.lower(); k = S * 72 / 25.4; D, WALL = 2.6, 0.26; tr = Affine2D().scale(S).translate(cx, cy) + ax.transData   # drawn in mm around (0, 0)
    kind = ("light" if "photo" in s else "clot" if "thrombo" in s else "distal" if "distal" in s else "block" if "permanent" in s else "filament" if "transient" in s
            else "filament?" if "mcao" in s else "unknown")
    def q(x, y, size=7.5): ax.text(x, y, "?", ha="center", va="center", fontsize=size * S ** 0.5, fontweight="bold", color=C["q"], transform=tr)
    def add(patch): patch.set_transform(tr); ax.add_patch(patch)
    if kind == "unknown": add(Circle((0, 0), 3.3, fc="none", ec=C["q"], lw=1.0)); q(0, -0.1, 10); return
    clip = Rectangle((-7.5, -4.6), 15, 9.2, transform=tr)
    def tube(segs):   # vessels as thick lines, all walls first and then all lumens, so that branches join open; cut flat at the box edge
        for z in (3, 3.1):
            for xs, ys, d, c, cap in segs:
                ax.plot(xs, ys, color=INK if z == 3 else c, lw=(d + (2 * WALL if z == 3 else 0)) * k, solid_capstyle=cap, solid_joinstyle="round", zorder=z, transform=tr)[0].set_clip_path(clip)
    def plug(x, y, d): add(FancyBboxPatch((x - 0.6, y - d / 2 - 0.75), 1.2, d + 1.5, boxstyle="round,pad=0,rounding_size=0.3", fc=INK, lw=0, zorder=4))
    def clot(x, y):
        for dx, dy, r in ((-0.75, 0.25, 0.85), (0.35, -0.3, 0.95), (0.15, 0.5, 0.7), (-0.35, -0.55, 0.65), (1.05, 0.35, 0.6)): add(Circle((x + dx, y + dy), r, fc=C["clot"], lw=0, zorder=4))
    if kind == "distal":   # a trunk with two branches, the far part of one branch blocked; whether for good is not stated
        tube([([-9, -2.6], [-0.3] * 2, D, C["blood"], "round"), ([-4.4, -2.6, 0.6, 9], [-0.3, -0.3, -2.6, -2.6], 1.7, C["blood"], "round"),
              ([-4.4, -2.6, 0.6, 3.9], [-0.3, -0.3, 2.0, 2.0], 1.7, C["blood"], "round"), ([3.9, 9], [2.0] * 2, 1.7, C["noflow"], "butt")])
        plug(3.9, 2.0, 1.7); q(-4.8, 3.0); return
    xb = 0.9 if kind.startswith("filament") else 0
    tube([([-9, 9], [0, 0], D, C["blood"], "butt"), ([xb, 9], [0, 0], D, C["blood"] if kind == "filament" else C["noflow"], "butt")])
    if kind.startswith("filament"):   # a filament with a coated tip pushed into the artery
        ax.plot([-9, xb], [0, 0], color=C["tool"], lw=1.1 * S, zorder=3.5, transform=tr)[0].set_clip_path(clip); add(Ellipse((xb, 0), 3.0, 2.0, fc=C["tool"], lw=0, zorder=3.6))
        if kind == "filament":   # pulled back out, and blood flows again
            add(FancyArrowPatch((4.4, 2.2), (-3.4, 2.2), connectionstyle="arc3,rad=0.5", arrowstyle="-|>", mutation_scale=5.5 * S, lw=0.9 * S, color=C["tool"], shrinkA=0, shrinkB=0, zorder=4))
            add(FancyArrowPatch((3.3, 0), (6.9, 0), arrowstyle="-|>", mutation_scale=4.5 * S, lw=0.8 * S, color=C["flow"], shrinkA=0, shrinkB=0, zorder=4))
        else: q(4.6, 3.1)
    elif kind == "block": plug(0, 0, D + 2 * WALL)
    elif kind == "light":   # a lamp, its beam and the clot that forms under it
        add(Polygon([(-0.9, 4.0), (0.9, 4.0), (2.8, 0), (-2.8, 0)], fc=C["beam"], lw=0, zorder=2.5))
        add(FancyBboxPatch((-1.4, 3.8), 2.8, 0.75, boxstyle="round,pad=0,rounding_size=0.2", fc=INK, lw=0, zorder=4)); clot(0, 0)
    else:   # a clot, and pieces of clot carried along
        clot(0, 0)
        for dx, dy, r in ((-3.4, 0.3, 0.45), (-5.2, -0.35, 0.36)): add(Circle((dx, dy), r, fc=C["clot"], lw=0, zorder=4))


def s6(root):   # who was studied, one dot per dataset: sex, age along the lifespan, and stroke model (drawn pictograms)
    import textwrap, figs_p1; from figs_p1 import icon; figs_p1.ROOT = root
    cov = pd.read_csv(os.path.join(root, "meta", "DATASET_COVARIATES.csv"), dtype=str).fillna("")
    mt = pd.read_csv(os.path.join(root, "meta", "MODEL_TYPE.csv"), dtype=str).fillna("")
    an = cov[~cov.species.str.startswith("Homo")].assign(gen=lambda t: [genus(x) for x in t.species])

    def age(x):
        b = x.split(" (")[0]
        if x.startswith("multiple groups"): return "several groups, some aged" if "aged" in x.replace("middle-aged", "") else "several groups, none aged"
        return {"young": "young", "adult": "adult", "middle-aged": "middle-aged", "aged": "aged only", "not stated": "not stated"}.get(b, "not classified")
    # colours of this figure only: indigo = the usual choice, rose = the group that is nearly missing (female, aged), grey = not stated
    IND, ROSE, NEU, NEUE, DARK, ZERO, HAIR = "#3B4A92", "#E0457B", "#E6E9EE", "#9AA3AF", "#6F7A88", "#A4ACB7", "#DDE1E7"
    PIC = dict(blood="#F4BFD1", noflow="#E9EBF0", tool=IND, flow=ROSE, clot="#9E2A5E", beam="#F6E07A", q=NEUE)
    SEX = [("male only", (IND, None, None), IND), ("female only", (ROSE, None, None), ROSE), ("both sexes", (IND, None, ROSE), IND), ("not stated", (NEU, NEUE, None), DARK)]
    STAGE = [("young", "young"), ("adult", "adult"), ("middle-aged", "middle-aged"), ("aged", "aged only")]   # stage on the lifespan axis, and the class of a dataset with that stage only
    OFF = [("not stated", (NEU, NEUE, None), DARK), ("not classified", (NEUE, None, None), DARK)]
    MULTI = [("several groups, none aged", "none aged", IND), ("several groups, some aged", "some aged", ROSE)]
    ICON = {"Mus": ("mouse", 8), "Rattus": ("rat", 8.5), "Macaca": ("macaque_mulatta", 11)}
    gens = [k for k in ("Mus", "Rattus", "Macaca") if k in set(an.gen)]; rod = [k for k in gens if k != "Macaca"]
    U, R, G, GX, LG, CG, HC, M = 1.9, 6, 10.5, 4.7, 2.6, 2.5, 3.1, 1.5   # mm: dot pitch, dots per column, species margin and its centre, gaps between lanes and columns, count line, page margin
    def count(col, cat, gg): return {g: int(((an.gen == g) & (col == cat)).sum()) for g in gg}
    def lane_h(gg, cols): return [max(HC + min(R, max(c[1][g] for c in cols)) * U, 9.8) for g in gg]
    def width(cnt, label): return max(-(-max(cnt.values()) // R) * U, max(len(w_) for w_ in label.split()) + 1.0, 7.5)
    def head(ax, x, y, label, size=6):   # column head, every line on its own baseline (y = first baseline)
        for k, line in enumerate(label.split("\n")): ax.text(x, y - 2.45 * k, line, ha="center", va="baseline", fontsize=size)

    def lanes(ax, y, gg, cols, tot, x1):
        """one lane per species: silhouette, name and number of datasets on the left; in every column the count above its dots"""
        for j, (g, hh) in enumerate(zip(gg, lane_h(gg, cols))):
            if j: ax.plot([G - 0.5, x1], [y + LG / 2] * 2, color=HAIR, lw=0.4)
            icon(ax, ICON[g][0], (GX, y - 2.3), ICON[g][1], SP[g][1]); ax.text(GX, y - 5.7, SP[g][0], ha="center", va="center", fontsize=6)
            ax.text(GX, y - 8.1, "n = %d" % tot[g], ha="center", va="center", fontsize=5.5, color=MID)
            for cx, cnt, st, tc in cols:
                n = cnt[g]; ax.text(cx, y - 1.35, str(n), ha="center", va="center", fontsize=6.5 if n else 6, fontweight="bold" if n else "normal", color=(tc or SP[g][1]) if n else ZERO)
                _c6_dots(ax, cx, y - HC, n, st or (SP[g][1], None, None), U, R)
            y -= hh + LG
        return y + LG

    # ---- numbers (as before) and sizes
    A = [(cat, count(an.sex, cat, gens), st, tc) for cat, st, tc in SEX if (an.sex == cat).any()]
    assert sum(sum(c[1].values()) for c in A) == len(an)
    x = G; colA = []
    for cat, cnt, st, tc in A: w_ = width(cnt, cat); colA.append((x + w_ / 2, cnt, st, tc)); x += w_ + CG
    WA = x - CG + 0.5; HA = 12.6 + sum(lane_h(gens, colA)) + LG * (len(gens) - 1) + 4.2

    ac = an.age_class.map(age); B = [(st, count(ac, cat, rod)) for st, cat in STAGE]; BO = [(cat, count(ac, cat, rod), st, tc) for cat, st, tc in OFF if (ac[an.gen.isin(rod)] == cat).any()]
    pitch = max(14.0, max(-(-max(c.values()) // R) for _, c in B) * U + 2.0); xs = [G + pitch * (k + 0.5) for k in range(len(B))]; colB = [(xs[k], c, (ROSE if st == "aged" else IND, None, None), ROSE if st == "aged" else IND) for k, (st, c) in enumerate(B)]
    x = G + pitch * len(B) + 5.5
    for cat, cnt, st, tc in BO: w_ = width(cnt, cat); colB.append((x + w_ / 2, cnt, st, tc)); x += w_ + CG
    WB = x - CG + 0.5; idx = {st: k for k, (st, _) in enumerate(STAGE)}; span = {}
    for g in rod:   # a dataset with several age groups: from its youngest to its oldest stage
        span[g] = []
        for cat, _, _ in MULTI:
            for v in an.age_class[(an.gen == g) & (ac == cat)]:
                try: i0, i1 = (idx[t.strip()] for t in v.split(":", 1)[1].split(" to "))
                except (KeyError, IndexError, ValueError): raise ValueError("age class %r is not 'multiple groups: <stage> to <stage>'" % v)
                span[g].append((cat, i0, i1))
        span[g].sort(key=lambda t: ([m[0] for m in MULTI].index(t[0]), t[1], -t[2]))
    assert sum(sum(c[1].values()) for c in colB) + sum(len(v) for v in span.values()) == int(an.gen.isin(rod).sum())
    SPP, GG = 1.25, 1.0   # mm between two lines, and extra between the two kinds
    def span_h(g): return max(SPP * (len(span[g]) - 1) + GG * (len({t[0] for t in span[g]}) - 1), 3.4) if span[g] else 0
    HB = 12.6 + sum(lane_h(rod, colB)) + LG * (len(rod) - 1) + 3.6 + 3.2 + sum(span_h(g) + 2.2 for g in rod if span[g])

    m = an.merge(mt[["accession", "model_class"]], on="accession", how="left").fillna({"model_class": "not stated"}); m.loc[m.model_class == "", "model_class"] = "not stated"
    order = list(m.model_class.value_counts().index); WC = W * 25.4 - 2 * M; cw = (WC - G) / len(order)
    colC = [(G + cw * (k + 0.5), {g: int(((m.model_class == mc) & (m.gen == g)).sum()) for g in gens}, None, None) for k, mc in enumerate(order)]
    assert sum(sum(c[1].values()) for c in colC) == len(m) == len(an)
    HCc = 22.1 + sum(lane_h(gens, colC)) + LG * (len(gens) - 1) + 0.5
    assert WA + WB + 4 <= WC, "panels a and b do not fit side by side"
    HA = max(HA, HB); T1 = 5.0; T2 = T1 + HA + 8.5; fig = plt.figure(figsize=(W, (T2 + HCc + 1.0) / 25.4))

    # ---- a, sex
    ax = _c6_ax(fig, M, T1, WA, HA); h = HA; tot = {g: int((an.gen == g).sum()) for g in gens}
    for (cat, _, _, _), c in zip(A, colA): _c6_glyph(ax, cat, c[0], h - 3.0, IND, ROSE, NEUE); head(ax, c[0], h - 8.2, cat.replace(" ", "\n"))
    ax.plot([G - 0.5, WA], [h - 11.9] * 2, color=INK, lw=0.5); lanes(ax, h - 12.6, gens, colA, tot, WA)
    _c6_dots(ax, G + 0.6, 2.2 + U / 2, 1, (IND, None, None)); ax.text(G + 2.2, 2.2, "one dot = one dataset", ha="left", va="center", fontsize=6, color=MID)
    ax.set_title("Sex of the animals", loc="left", x=5.0 / WA); letter(ax, "a")

    # ---- b, age along the lifespan
    ax = _c6_ax(fig, M + WC - WB, T1, WB, HB); h = HB; yg = h - 3.0
    ax.annotate("", xy=(G + pitch * len(B) + 1.0, yg), xytext=(G + 1.5, yg), arrowprops=dict(arrowstyle="-|>", color=INK, lw=0.8, mutation_scale=6, shrinkA=0, shrinkB=0))
    for x_, (st, _) in zip(xs, B): _c6_dots(ax, x_, yg + 1.0, 1, ("white", None, None), 2.0, 1, 2.3); _c6_dots(ax, x_, yg + 1.0, 1, (ROSE if st == "aged" else IND, None, None), 2.0, 1, 1.7); head(ax, x_, h - 8.2, st)
    ax.text(G + pitch * len(B) - 0.6, yg + 1.1, "age", ha="right", va="bottom", fontsize=5.5, color=MID)
    for (cat, _, _, _), c in zip(BO, colB[len(B):]): _c6_glyph(ax, cat, c[0], yg, IND, ROSE, NEUE); head(ax, c[0], h - 8.2, cat.replace(" ", "\n"))
    ax.plot([G - 0.5, WB], [h - 11.9] * 2, color=INK, lw=0.5); y = lanes(ax, h - 12.6, rod, colB, {g: int((an.gen == g).sum()) for g in rod}, WB) - 3.6
    ax.plot([G - 0.5, WB], [y + 1.8] * 2, color=HAIR, lw=0.4); ax.text(G, y - 0.6, "datasets with several age groups: one line each, from the youngest to the oldest group", ha="left", va="center", fontsize=6, color=MID); y -= 3.2
    y0 = y
    for g in rod:
        if not span[g]: continue
        icon(ax, ICON[g][0], (GX, y - span_h(g) / 2), ICON[g][1], SP[g][1]); yy = y; prev = None; lab = {}
        for cat, i0, i1 in span[g]:
            if prev and cat != prev: yy -= GG
            ax.plot([xs[i0], xs[i1]], [yy, yy], color="#8F98C6", lw=0.8, solid_capstyle="butt", zorder=0.5)
            for i in (i0, i1): _c6_dots(ax, xs[i], yy + 0.55, 1, (ROSE if STAGE[i][0] == "aged" else IND, None, None), 1.1, 1, 1.1)
            lab.setdefault(cat, []).append(yy); prev = cat; yy -= SPP
        yl = None
        for cat, short, c in MULTI:
            if cat not in lab: continue
            yl = np.mean(lab[cat]) if yl is None else min(np.mean(lab[cat]), yl - 2.4)
            ax.text(xs[-1] + 5.2, yl, str(len(lab[cat])), ha="right", va="center", fontsize=6.5, fontweight="bold", color=c); ax.text(xs[-1] + 6.0, yl, short, ha="left", va="center", fontsize=6, color=c)
        y -= span_h(g) + 2.2
    for x_ in xs: ax.plot([x_, x_], [y0 + 1.0, y + 1.2], color=HAIR, lw=0.4, zorder=0)
    ax.set_title("Age of the animals (rodents)", loc="left", x=5.0 / WB); letter(ax, "b")

    # ---- c, stroke model
    ax = _c6_ax(fig, M, T2, WC, HCc); h = HCc
    for mc, c in zip(order, colC):
        _c6_model(ax, mc, c[0], h - 5.8, PIC); head(ax, c[0], h - 13.7, "\n".join(textwrap.wrap(mc.replace("other (vasoconstrictor, L-NIO)", "vasoconstrictor (L-NIO)"), 22)))
        ax.text(c[0], h - 19.4, "n = %d" % sum(c[1].values()), ha="center", va="center", fontsize=6.5, fontweight="bold")
    ax.plot([G - 0.5, WC], [h - 21.4] * 2, color=INK, lw=0.5); lanes(ax, h - 22.1, gens, colC, {g: int((m.gen == g).sum()) for g in gens}, WC)
    ax.set_title("Stroke model as stated in the record", loc="left", x=5.0 / WC); letter(ax, "c")
    save(fig, root, "FigS6_who_was_studied")


def s8(root):   # study flow: records -> datasets -> comparisons (PRISMA 2020 style) and where every analysed comparison goes
    from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Rectangle
    K = pd.read_csv(os.path.join(root, "figures", "STUDY-FLOW-COUNTS.csv")).set_index("stage")["count"].astype(int)
    ex = [("Another disease or no stroke model", "other_disease"), ("In vitro only", "in_vitro"), ("No usable comparator or < 2 samples per group", "no_comparator"),
          ("Tissue other than brain or blood", "tissue"), ("Global or neonatal ischaemia, hypoperfusion, heat stroke", "global_neonatal"),
          ("Haemorrhagic stroke, SAH or venous thrombosis", "haemorrhagic"), ("Another organism", "other_organism"), ("SuperSeries or copy of another record", "superseries"),
          ("Data not public (not released or controlled access)", "not_released"), ("Not mRNA expression data", "not_transcriptomic"), ("Other reasons (Supplementary Table S11)", "other")]
    nex = sum(K["excluded_" + k] for _, k in ex); later_no = K.not_screened_first - K.later_eligible - K.later_unresolved
    # the record counts must add up before anything is drawn
    assert K.records_databases == K.records_databases_geo + K.records_databases_arrayexpress and K.records_mining == K.records_mining_geo + K.records_mining_other
    assert K.records_screened_first + K.not_screened_first + K.duplicates == K.records_databases + K.records_mining
    assert K.not_screened_first == K.not_screened_mining_geo + K.not_screened_mining_other + K.not_screened_arrayexpress
    assert nex + K.records_eligible == K.records_screened_first and K.eligible_transcriptomic + K.eligible_other_layers == K.records_eligible
    A = pd.read_csv(os.path.join(root, "meta", "ANALYSIS_SET.csv")); A = A[A.tissue_class.isin(["brain", "blood"])]
    DE = pd.read_csv(os.path.join(root, "de", "DE_INDEX.csv")); DE = DE[DE.status == "ok"]
    Q = pd.read_csv(os.path.join(root, "qc", "QC_LOG.csv")); rv = set(Q.contrast[Q.check == "review_exclusion"])
    UC = pd.read_csv(os.path.join(root, "meta_out", "USED_CONTRASTS.csv"))
    gone = set(A.contrast_id) - set(DE.contrast)
    assert gone == rv and set(DE.contrast) <= set(A.contrast_id), "removed comparisons differ from the review log"
    assert set(UC.contrast) <= set(DE.contrast)
    nA, cA, cR, dR, nD, cD = A.accession.nunique(), len(A), len(gone), A[A.contrast_id.isin(gone)].accession.nunique(), DE.accession.nunique(), len(DE)
    assert cA - cR == cD
    D = DE.assign(sp=[genus(x) for x in DE.species], tissue=DE.contrast.map(A.set_index("contrast_id").tissue_class),
                  ph=DE.contrast.map(A.set_index("contrast_id").phase).replace({"unknown": "not stated"}), pool=np.where(DE.contrast.isin(set(UC.contrast)), "pooled", "not pooled"))
    byg = D.groupby("sp").size(); dsg = D.groupby("sp").accession.nunique()
    print("S8: %d datasets/%d comparisons valid -> %d comparisons from %d datasets removed -> %d datasets/%d comparisons; by genus %s; datasets %s; pooled %d"
          % (nA, cA, cR, dR, nD, cD, byg.to_dict(), dsg.to_dict(), int((D.pool == "pooled").sum())), flush=True)

    import figs_p1; from figs_p1 import icon; figs_p1.ROOT = root
    import matplotlib.patheffects as pe
    H, HA = 6.3, 4.27; fig = plt.figure(figsize=(W, H)); ax = fig.add_axes([0, 1 - HA / H, 1, HA / H]); ax.set_xlim(0, W); ax.set_ylim(HA, 0); ax.axis("off")
    SL, HAIR, ARW = ["#EEF2F6", "#E3E9F0", "#D6DFE9", "#C7D2DF"], "#C3CCD6", "#5B7083"   # the path to the analysed set darkens step by step; side boxes are white
    def box(x, y, w, lines, fc="white", ec=HAIR, ls="-", align="center", tc=INK):
        """lines: (text, size, bold, colour or None); text = (left, right[, share]) is a table row, with a pale bar of that share of the row; returns (x, y, w, h)"""
        h = 0.07 + sum(sz * 1.28 / 72 for _, sz, _, _ in lines) + 0.05
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=0.05", fc=fc, ec=ec, lw=0.6, ls=ls, zorder=2))
        yy = y + 0.075
        for t, sz, b, c in lines:
            if isinstance(t, tuple):
                if len(t) > 2: ax.add_patch(Rectangle((x + 0.05, yy - 0.012), (w - 0.1) * t[2], sz * 1.28 / 72 - 0.012, fc=SL[1], ec="none", zorder=2.5))
                ax.text(x + 0.08, yy, t[0], fontsize=sz, va="top", ha="left", color=c or tc, zorder=3); ax.text(x + w - 0.08, yy, t[1], fontsize=sz, va="top", ha="right", color=c or tc, fontweight="bold", zorder=3)
            else:
                ax.text(x + (w / 2 if align == "center" else 0.08), yy, t, fontsize=sz, va="top", ha=align, fontweight="bold" if b else "normal", color=c or tc, zorder=3)
            yy += sz * 1.28 / 72
        return x, y, w, h
    def arrow(p, q, label=None, side="right", rad=0.0):
        ax.add_patch(FancyArrowPatch(p, q, arrowstyle="-|>", mutation_scale=5.5, lw=0.7, color=ARW, shrinkA=0, shrinkB=0, connectionstyle="arc3,rad=%g" % rad, zorder=1))
        if label: ax.text((p[0] + q[0]) / 2 + (0.05 if side == "right" else -0.05), (p[1] + q[1]) / 2, label, fontsize=5.5, color=MID, va="center", ha="left" if side == "right" else "right", style="italic")
    f = lambda v: format(int(v), ",")
    xL, xM, xR, wL, wM, wR = 0.42, 2.6, 4.84, 1.86, 2.0, 2.3
    # stage tabs
    for (y0, y1, lab), fc in zip(((0.04, 0.62, "Identification"), (0.74, 2.12, "Screening"), (2.24, 2.83, "Eligibility"), (2.95, 4.23, "Included")), ("#DCE3EA", "#C5D0DB", "#A9B8C8", ARW)):
        ax.add_patch(FancyBboxPatch((0.06, y0), 0.2, y1 - y0, boxstyle="round,pad=0,rounding_size=0.05", fc=fc, ec="none"))
        ax.text(0.16, (y0 + y1) / 2, lab, rotation=90, ha="center", va="center", fontsize=6, fontweight="bold", color="white" if fc == ARW else INK)
    I = box(xL, 0.04, xM + wM - xL, [("Records identified: %s" % f(K.records_databases + K.records_mining), 8, True, None),
                                     ("Database searches: %s (GEO %s, ArrayExpress %s)" % (f(K.records_databases), f(K.records_databases_geo), f(K.records_databases_arrayexpress)), 6, False, None),
                                     ("Full-text mining of %s stroke papers: %s accessions (GEO %s, other archives %s)" % (f(K.papers_mined), f(K.records_mining), f(K.records_mining_geo), f(K.records_mining_other)), 6, False, None), ("%d accessions found by both routes counted once" % K.duplicates, 5.5, False, ARW)], fc=SL[0], ec="none")
    S1 = box(xM, 0.78, wM, [("Records screened", 6.5, False, None), (f(K.records_screened_first), 9, True, None), ("title, summary and sample labels", 5.5, False, ARW)], fc=SL[1], ec="none")
    exs = sorted(ex[:-1], key=lambda e: -K["excluded_" + e[1]]) + ex[-1:]; mx = max(K["excluded_" + k] for _, k in ex)   # largest group first, "other reasons" last
    X1 = box(xR, 0.78, wR, [("Records excluded: %s" % f(nex), 6.5, True, None)] + [((r, f(K["excluded_" + k]), K["excluded_" + k] / mx), 5.5, False, None) for r, k in exs])
    # the records screened in the second pass: one calm dashed box with every count of the two former boxes
    S2 = box(xL, 0.78, wL, [("Second screening pass", 6.5, True, None), ("6 Dec 2026, title and summary", 5.5, False, MID),
                            (("Records not screened at first", f(K.not_screened_first)), 5.5, False, None),
                            ("  from the papers: GEO %s, other archives %s" % (f(K.not_screened_mining_geo), f(K.not_screened_mining_other)), 5.5, False, MID),
                            ("  from the search: ArrayExpress %s" % f(K.not_screened_arrayexpress), 5.5, False, MID),
                            (("Not eligible", f(later_no)), 5.5, False, None), (("  incl. copies of records already screened", f(K.later_copies)), 5.5, False, MID),
                            (("Could not be resolved from the record", f(K.later_unresolved)), 5.5, False, None), (("Eligible, outside GEO", f(K.later_eligible)), 5.5, False, None)],
             ec=MID, ls=(0, (3, 2)), align="left")
    E1 = box(xM, 2.28, wM, [("Records eligible", 6.5, False, None), (f(K.records_eligible), 9, True, None), ("%s transcriptomic" % f(K.eligible_transcriptomic), 5.5, False, ARW)], fc=SL[2], ec="none")
    X2 = box(xR, 2.28, wR, [("Other molecular layers: %s" % f(K.eligible_other_layers), 6.5, True, None), ("kept for a later analysis", 5.5, False, MID)])
    E2 = box(xL, 2.28, wL, [("Eligible but not analysed", 6.5, False, None), (f(K.nongeo_eligible_not_analysed_first + K.later_eligible), 9, True, None),
                            ("datasets held only outside GEO:", 5.5, False, MID), ("%d at first, %d in the second pass" % (K.nongeo_eligible_not_analysed_first, K.later_eligible), 5.5, False, MID),
                            ("all mouse or rat; %d unresolved" % K.first_unresolved, 5.5, False, MID),
                            ("+ %d human blood dataset: sensitivity analysis" % K.eligible_human_sensitivity, 5.5, False, MID)])
    N1 = box(xM, 3.0, wM, [("GEO datasets with a valid comparison", 6.5, False, None), ("%s datasets, %s comparisons" % (f(nA), f(cA)), 8, True, None),
                           ("stroke vs control, \u2265 2 samples per group", 5.5, False, ARW)], fc=SL[3], ec="none")
    X3 = box(xR, 3.0, wR, [("Removed at quality review", 6.5, True, None), ("%s comparisons from %s datasets" % (f(cR), f(dR)), 6, False, None),
                           ("arm labels, sample identity, expression values", 5.5, False, MID)])
    N2 = box(xM, 3.7, wM, [("Analysed", 6.5, False, "white"), ("%s datasets, %s comparisons" % (f(nD), f(cD)), 8, True, "white"),
                           (" · ".join("%s %d" % (SP[g][0].lower(), byg[g]) for g in ("Mus", "Rattus", "Macaca", "Homo")), 5.5, False, "white")], fc=INK, ec=INK)
    cx = lambda b: b[0] + b[2] / 2; bot = lambda b: b[1] + b[3]; mid = lambda b: b[1] + b[3] / 2
    arrow((cx(S1), bot(I)), (cx(S1), S1[1])); arrow((cx(S2), bot(I)), (cx(S2), S2[1]))
    arrow((xM + wM, mid(S1)), (xR, mid(S1)))
    arrow((cx(S1), bot(S1)), (cx(S1), E1[1])); arrow((xM + wM, mid(E1)), (xR, mid(E1)))
    arrow((xM, mid(E1)), (xL + wL, mid(E1))); arrow((cx(S2), bot(S2)), (cx(S2), E2[1]))
    arrow((cx(E1), bot(E1)), (cx(E1), N1[1]), "sample-level check of each comparison")
    arrow((xM + wM, mid(N1)), (xR, mid(N1))); arrow((cx(N1), bot(N1)), (cx(N1), N2[1]))
    ax.add_patch(FancyBboxPatch((xL, 3.93), 0.3, 0.13, boxstyle="round,pad=0,rounding_size=0.03", fc="white", ec=MID, lw=0.6, ls=(0, (3, 2))))
    ax.text(xL + 0.38, 3.995, "records screened in the second pass", fontsize=5.5, color=MID, va="center")
    letter(ax, "a")

    # b: alluvial of the analysed comparisons; ribbon width = comparisons, ribbon colour = time after stroke; species colours on the species bars
    bx = fig.add_axes([0.0, 0.0, 1.0, (H - HA - 0.24) / H]); bx.axis("off")
    COLS = [("sp", "Species"), ("tissue", "Tissue"), ("ph", "Time after stroke"), ("pool", "Pooled profile")]
    ORD = {"sp": ["Mus", "Rattus", "Macaca", "Homo"], "tissue": ["brain", "blood"], "ph": ["acute", "subacute", "chronic", "not stated"], "pool": ["pooled", "not pooled"]}
    PHC = {"acute": "#EE8DAE", "subacute": "#BF4A93", "chronic": "#5A2675", "not stated": "#DDE1E6"}   # pink to plum with time, pale grey = not stated; not species colours; apart by lightness (colour-blind safe)
    PHD = {"acute": "#D45F8C", "subacute": "#972F74", "chronic": "#3A1650", "not stated": "#A9B2BD"}   # the same four, darker, for the bars
    gap, bw = 7.0, 0.09; xs = [1.42, 3.12, 4.6, 5.95]; tot = len(D)
    Y = {}
    for c, _ in COLS:
        nodes = [n for n in ORD[c] if (D[c] == n).any()]; hgt = sum((D[c] == n).sum() for n in nodes) + gap * (len(nodes) - 1); y = (tot + gap * 3 - hgt) / 2
        for n in nodes: Y[c, n] = [y, y + (D[c] == n).sum()]; y = Y[c, n][1] + gap
    pho = ORD["ph"]
    for k in range(len(COLS) - 1):
        a, b = COLS[k][0], COLS[k + 1][0]; fl = D.groupby(list(dict.fromkeys([a, b, "ph"]))).size().reset_index(name="n")
        fl["ka"] = [ORD[a].index(v) for v in fl[a]]; fl["kb"] = [ORD[b].index(v) for v in fl[b]]; fl["ks"] = [pho.index(v) for v in fl.ph]
        offa = {n: Y[a, n][0] for n in ORD[a] if (a, n) in Y}; offb = {n: Y[b, n][0] for n in ORD[b] if (b, n) in Y}; seg = {}
        for _, r in fl.sort_values(["ka", "kb", "ks"]).iterrows(): seg[r[a], r[b], r.ph] = [offa[r[a]], 0, 0]; offa[r[a]] += r.n
        for _, r in fl.sort_values(["kb", "ka", "ks"]).iterrows(): seg[r[a], r[b], r.ph][1] = offb[r[b]]; offb[r[b]] += r.n
        for _, r in fl.sort_values("n", ascending=False).iterrows():   # small ribbons drawn last, on top
            ya, yb, _ = seg[r[a], r[b], r.ph]; x0, x1 = xs[k] + bw / 2, xs[k + 1] - bw / 2; t = np.linspace(0, 1, 40); s_ = (1 - np.cos(np.pi * t)) / 2
            bx.fill_between(x0 + (x1 - x0) * t, ya + (yb - ya) * s_, ya + r.n + (yb - ya) * s_, fc=PHC[r.ph], ec="white", lw=0.4)
    halo = [pe.withStroke(linewidth=2.2, foreground="white", alpha=0.9)]
    for k, (c, head) in enumerate(COLS):
        hd = bx.text(xs[k] - bw / 2, -9, head, ha="left", va="bottom", fontsize=6.5, fontweight="bold")
        if c == "ph": bx.annotate("= ribbon colour", xy=(1, 0), xycoords=hd, xytext=(3, 0), textcoords="offset points", ha="left", va="bottom", fontsize=5.5, color=MID)
        for n in ORD[c]:
            if (c, n) not in Y: continue
            y0, y1 = Y[c, n]; sub = D[D[c] == n]; bx.add_patch(Rectangle((xs[k] - bw / 2, y0), bw, y1 - y0, fc=SP[n][1] if c == "sp" else PHD[n] if c == "ph" else INK, ec="none"))
            nm = {"Mus": "Mouse", "Rattus": "Rat", "Macaca": "Macaque", "Homo": "Human", "pooled": "In a pooled profile", "not pooled": "Not pooled"}.get(n, n.capitalize())
            lab = "%s %d" % (nm, len(sub)) + (" (%d datasets)" % sub.accession.nunique() if c in ("sp", "tissue") else "")
            if c == "sp":   # species: silhouette and label left of the bar, outside the ribbons
                key, hp = {"Mus": ("mouse", 6.5), "Rattus": ("rat", 7), "Macaca": ("macaque_mulatta", 7.5), "Homo": ("human", 8.5)}[n]
                icon(bx, key, (xs[k] - bw / 2 - 0.05, (y0 + y1) / 2), hp, SP[n][1], align=(1, 0.5)); bx.text(xs[k] - bw / 2 - 0.3, (y0 + y1) / 2, lab, ha="right", va="center", fontsize=5.8)
            else: bx.text(xs[k] + bw / 2 + 0.04, (y0 + y1) / 2, lab, ha="left", va="center", fontsize=5.8, zorder=5, path_effects=halo if k < len(COLS) - 1 else None)
    bx.set_xlim(0, W); bx.set_ylim(tot + gap * 3 + 2, -10)
    bx.text(xs[-1] - bw / 2, Y["pool", "not pooled"][1] + 4, "a larger comparison of the same\ndataset was used in that stratum", ha="left", va="top", fontsize=5.5, color=MID)
    letter(bx, "b")
    save(fig, root, "FigS8_study_flow")


def s9(root):   # the core genes in detail (panels moved out of main Fig. 3)
    o = os.path.join(root, "meta_out"); G = T(o, "CORE_GENES_brain"); GF = T(o, "GENE_FOREST")
    fig = plt.figure(figsize=(W, 3.0)); gs = fig.add_gridspec(1, 2, width_ratios=[1.0, 2.25], wspace=0.3, bottom=0.2, top=0.8, left=0.09, right=0.98)
    ax = fig.add_subplot(gs[0, 0]); p_core_scatter(ax, G); letter(ax, "a")
    letter(p_examples(fig, gs[0, 1], G, GF), "b")
    save(fig, root, "FigS9_core_gene_detail")


if __name__ == "__main__":
    setup()
    for n in (sys.argv[2:] or ["2", "3", "4", "5", "6", "8", "9"]):
        {"2": s2, "3": s3, "4": s4, "5": s5, "6": s6, "8": s8, "9": s9}[n](sys.argv[1])
