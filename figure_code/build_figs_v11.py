"""Paper 1, main figures 1-6, version 11 (redesign after the professor's review, 13 Dec 2026).

    uv run --no-project --with matplotlib --with pandas --with numpy --with scipy python build_figs_v11.py <root> <outdir> [--amend3 DIR] [--only 1 2 ...]

<root> is the analysis folder (meta_out/, explore6/, meta/, de/DE_INDEX.csv, figures/icons_phylopic/). Nothing is written into <root>.
Writes <outdir>/Fig1..Fig6 (.pdf vector, .png 300 dpi, 180 mm wide), Fig1a_workflow (.pdf/.png, the illustration alone) and NUMBERS-CHECK.tsv
(every number written in a figure, with the table cell it was read from).
Every number drawn is read at run time from the result tables. The only typed-in inputs are in fig1_inputs.json next to this script
(search and screening counts of Fig 1a, TimeTree ages of Fig 1b). --amend3 points to the Amendment 3 outputs (A3_BOOTSTRAP.csv); default
<root>/amend3_out; without it the measured correlations in Fig 2d are drawn without an interval.
Helper modules next to this file: figs_p1.py and figs_explore6_p1.py (unchanged copies of the pipeline scripts: palette, layout check, the panels
that did not change), fig1a_workflow.py (the SVG illustration and the headless-Chromium renderer), nature.mplstyle.
Marker rule in all figures: filled = the interval excludes the reference line, open = the interval includes it, short bar = a measured value
for which no interval exists. Null results are drawn with the same ink as positive ones."""
import argparse, contextlib, io, json, os, re, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import figs_p1 as B
import figs_explore6_p1 as X
import fig1a_workflow as WF
from figs_p1 import (plt, np, pd, stats, matplotlib, Line2D, Patch, LinearSegmentedColormap, SP, INK, MID, LIGHT, BAND, UP, DOWN, CTO, CTN, CTC, SPO, PH, RUN, LVORD,
                     T, pooled, genus, col, parts, name, lev, phase, letter, num, zero, icon, order_key)
from matplotlib.patches import Rectangle, Polygon, FancyBboxPatch, PathPatch
from matplotlib.path import Path

W = 180 / 25.4                      # every figure is exactly 180 mm wide
MAXH = 225.0                        # mm
BRAINC, BLOODC = "#5B7083", UP      # brain has its own colour; blood is the red of the blood symbol, everywhere
ALPHA = 0.05                        # significance level of the one-sided permutation tests (registered)
OUT, A3 = None, None
NUMS, ISSUES, SIZES, MINFONT = [], {}, {}, {}


def V(fig, what, value, source):
    """log a number that is written in a figure together with the table cell it comes from; returns the value"""
    NUMS.append((fig, what, value, source)); return value


def fc(v): return format(int(v), ",")
def ink_text(s): return "#4A5663"


def save(fig, nm, width=W, write=True):
    """panel letters, layout check (text on text, text on marks, size), then PDF (vector) and PNG (300 dpi); returns the saved box"""
    fig.set_dpi(300); place_letters(fig); buf = io.StringIO()
    with contextlib.redirect_stdout(buf): box = B.check_layout(fig, nm, width)
    msg = buf.getvalue(); print(msg, end="", flush=True); ISSUES[nm] = int(re.search(r"(\d+) issue", msg).group(1)); SIZES[nm] = (width * 25.4, box.height * 25.4)
    from matplotlib.text import Text
    MINFONT[nm] = min(t.get_fontsize() for t in fig.findobj(Text) if t.get_visible() and t.get_text().strip())
    if write:
        fig.savefig(os.path.join(OUT, nm + ".pdf"), bbox_inches=box); fig.savefig(os.path.join(OUT, nm + ".png"), dpi=300, bbox_inches=box); plt.close(fig); print("wrote", nm, flush=True)
    return box


def place_letters(fig):
    """as figs_p1.place_letters, but the letter's top is level with the top of the panel title (titles here have up to three lines)"""
    L = fig.__dict__.get("_letters", [])
    if not L: return
    fig.canvas.draw(); r = fig.canvas.get_renderer(); inv = fig.dpi_scale_trans.inverted(); P_ = []
    for ax, s in L:   # a title made with title(): starts 0.17 in right of the panel's left edge, on the letter's line
        t = ax._left_title
        if t.get_text() and getattr(ax, "_title_auto", False):
            t.set_visible(False); b0 = ax.get_tightbbox(r).transformed(inv); t.set_visible(True); p_ = ax.get_position(); t.set_x(((b0.x0 + 0.17) / fig.get_figwidth() - p_.x0) / p_.width)
    fig.canvas.draw()
    for ax, s in L:
        b = ax.get_tightbbox(r).transformed(inv); x, y = b.x0, b.y1 + 9.5 / 72
        tt = [t for t in (ax._left_title, ax.title) if t.get_visible() and t.get_text()]
        if tt:
            tb = tt[0].get_window_extent(r).transformed(inv)
            if tb.y1 >= b.y1 - 2 / 72 and tb.x0 - x >= 0.13: y = tb.y1 + 0.6 / 72
        P_.append([x, y])
    P_ = np.array(P_)
    for k, tol, f in ((1, 0.3, np.max), (0, 0.25, np.min)):   # rows share the highest top, columns the leftmost edge
        o = np.argsort(P_[:, k]); grp = [[o[0]]]
        for i in o[1:]:
            (grp[-1].append(i) if P_[i, k] - P_[grp[-1][-1], k] < tol else grp.append([i]))
        for g in grp: P_[g, k] = f(P_[g, k])
    for (ax, s), (x, y) in zip(L, P_):
        fig.text(x / fig.get_figwidth(), y / fig.get_figheight(), s, fontsize=8, fontweight="bold", va="top", ha="left", color=INK)


def ax_in(fig, x, y, w, h, **kw):
    """axes placed in inches from the top-left corner of the figure"""
    fw, fh = fig.get_size_inches(); return fig.add_axes([x / fw, 1 - (y + h) / fh, w / fw, h / fh], **kw)


def title(ax, s, **kw):
    """the panel's plain-language finding; save() moves it to the panel's left edge, next to the letter (unless x is given)"""
    ax._title_auto = "x" not in kw; ax.set_title(s, loc="left", fontweight="bold", fontsize=7, pad=kw.pop("pad", 4), linespacing=1.05, **kw)


def mark(ax, x, y, c, sig, marker="o", ms=4.4, **kw):
    """the marker rule: filled when the interval excludes the reference, open when it includes it"""
    ax.plot(x, y, marker, mfc=c if sig else "white", mec=c, mew=0.9, ms=ms, zorder=kw.pop("zorder", 4), **kw)


def vbar(ax, x, y, c, h=0.28, lw=1.7):
    """a measured value without an interval: a short upright bar (neither filled nor open)"""
    ax.plot([x, x], [y - h, y + h], color=c, lw=lw, solid_capstyle="butt", zorder=4)


def rule_legend(ax_or_fig, items=("sig", "ns", "bar"), ref="0", **kw):
    lab = {"sig": "interval excludes %s" % ref, "ns": "interval includes %s" % ref, "bar": "measured value, no interval"}
    h = {"sig": Line2D([], [], marker="o", ls="-", lw=1.0, color=MID, mfc=MID, mec=MID, ms=4.2), "ns": Line2D([], [], marker="o", ls="-", lw=1.0, color=MID, mfc="white", mec=MID, mew=0.9, ms=4.2),
         "bar": Line2D([], [], marker="|", ls="", color=MID, ms=6, mew=1.7)}
    return ax_or_fig.legend(handles=[h[k] for k in items], labels=[lab[k] for k in items], handletextpad=0.4, **kw)


# ================================================================== Fig 1
SEXR = [("male only", "male only"), ("female only", "female only"), ("both sexes", "both sexes"), ("not stated", "not stated")]
AGER = [(k, k) for k, _ in B.AGEC]
PLATR = [("microarray", "microarray", "microarray"), ("bulk RNA-seq", "bulk RNA-seq", "bulk"), ("single-cell", "single-cell", "singlecell"), ("spatial", "spatial", "spatial")]
IPD = 0.0042    # inches of bar per dataset, the same in panels d, e and f


def barmatrix(ax, fig_nm, rows, cols, cnt, src, lab_in, ttl, icons=None, bold=()):
    """rows = categories, columns = species: one rounded tile per cell, its colour strength = number of datasets, EVERY count written in it, zero included (1 data unit = 1 column or row)"""
    wi = ax.get_position().width * ax.figure.get_figwidth(); cw = (wi - lab_in) / len(cols); top = max(int(cnt.get((r_[0], g), 0)) for r_ in rows for g in cols); key = {"Mus": ("mouse", 7), "Rattus": ("rat", 7.5), "Macaca": ("macaque_mulatta", 10), "Homo": ("human", 14)}
    for j, g in enumerate(cols):
        icon(ax, key[g][0], (j + 0.5, -1.0), key[g][1], SP[g][1])
        for i, r_ in enumerate(rows):
            v = int(cnt.get((r_[0], g), 0)); V(fig_nm, "%s, %s" % (r_[1], SP[g][0]), v, src); a = 0 if v == 0 else 0.16 + 0.84 * (v / top) ** 0.6
            ax.add_patch(FancyBboxPatch((j + 0.09, i - 0.36), 0.82, 0.72, boxstyle="round,pad=0,rounding_size=0.16", mutation_aspect=cw / ax._rp, facecolor=B._b_mix(SP[g][1], a) if v else "#F3F5F7", edgecolor="none"))
            ax.text(j + 0.5, i, str(v), va="center", ha="center", fontsize=6.5 if v else 6, fontweight="bold" if v else "normal", color="white" if a > 0.78 else INK if v else MID, gid="inmark")
    for i, r_ in enumerate(rows):
        ax.text(-(0.25 if icons else 0.05) / cw, i, r_[1], ha="right", va="center", fontsize=6.3, fontweight="bold" if r_[0] in bold else "normal")
        if icons: icon(ax, icons[i][0], (-0.12 / cw, i), 9.5, icons[i][1])
    ax.set_xlim(-lab_in / cw, len(cols)); ax.set_ylim(len(rows) - 0.5, -1.75); ax.set_xticks([]); ax.set_yticks([])
    for sp_ in ax.spines.values(): sp_.set_visible(False)
    title(ax, ttl)


def fig1(root):
    IN = json.load(open(os.path.join(HERE, "fig1_inputs.json"), encoding="utf-8")); TT = IN["timetree_mya"]
    K = {"papers_mined": IN["papers_mined"], **{k: int(v) for k, v in json.load(open(os.path.join(root, "flow", "FLOW.json"))).items() if isinstance(v, (int, float))}}
    DE = pd.read_csv(os.path.join(root, "de", "DE_INDEX.csv")); DE = DE[DE.status == "ok"]
    A0 = pd.read_csv(os.path.join(root, "meta", "ANALYSIS_SET.csv")); A0 = A0[A0.tissue_class.isin(["brain", "blood"])]; A = A0.set_index("contrast_id")
    DE = DE.assign(tc=DE.contrast.map(A.tissue_class), platform=DE.contrast.map(A.platform), gen=[genus(x) for x in DE.species], phase=DE.contrast.map(A.phase)); DE = DE[DE.tc.isin(["brain", "blood"])]
    UC = T(os.path.join(root, "meta_out"), "USED_CONTRASTS"); npool = int(DE.contrast.isin(set(UC.contrast)).sum())
    cov = pd.read_csv(os.path.join(root, "meta", "DATASET_COVARIATES.csv"), dtype=str).fillna(""); an = cov[~cov.species.str.startswith("Homo")].assign(gen=lambda t: [genus(x) for x in t.species])
    nd, nc, nd0, nc0 = DE.accession.nunique(), len(DE), A0.accession.nunique(), len(A0)
    CS = T(os.path.join(root, "meta_out"), "CORE_SUMMARY").set_index("tissue").loc["brain"]; C = T(os.path.join(root, "meta_out"), "CONCORDANCE").set_index("animal")
    plat = DE.platform.map(lambda x: "bulk RNA-seq" if str(x).startswith("bulk RNA-seq") else str(x)); DE = DE.assign(plat=plat)

    # ---------- a: numbers of the workflow, with their arithmetic checked
    src_f = "flow/FLOW.json"; n = dict(K); n["found"] = K["records_databases"] + K["records_mining"]; n["not_eligible"] = K["excluded"]; n["eligible"] = K["unique"] - K["excluded"]
    nd0, nc0 = K["with_comparison"], K["analysed_comparisons"] + K["removed_comparisons"]; n["not_analysed"] = n["eligible"] - nd0
    assert n["unique"] == n["found"] - K["duplicates"] and nd == K["analysed_datasets"] and nc == K["analysed_comparisons"] and nd0 - nd == K["removed_datasets"], (nd, nc, K)
    n.update(valid_datasets=nd0, datasets=nd, comparisons=nc, quality_removed=nd0 - nd, pooled=npool,
             brain={g: int(DE[(DE.gen == g) & (DE.tc == "brain")].accession.nunique()) for g in SP}, blood={g: int(DE[(DE.gen == g) & (DE.tc == "blood")].accession.nunique()) for g in SP},
             platform={k: int(DE[DE.plat == k].accession.nunique()) for k in DE.plat.unique()},
             core_pct=float(CS.prop_same_sign_in_human) * 100, core_n=int(CS.of_those_measured_in_human),
             r_mouse=float(C.loc["Mus_musculus|brain|all", "raw_spearman"]), r_rat=float(C.loc["Rattus_norvegicus|brain|all", "raw_spearman"]), k_human=int(C.loc["Mus_musculus|brain|all", "k_human"]))
    for k in ("records_databases", "records_mining", "papers_mined", "duplicates"): V("Fig1a", k, n[k], src_f)
    for k, s in (("found", "databases + mining"), ("unique", "found - duplicates"), ("eligible", "unique - excluded"), ("not_eligible", "excluded"),
                 ("not_analysed", "eligible - datasets with a comparison")): V("Fig1a", k, n[k], src_f + ": " + s)
    V("Fig1a", "datasets with a comparison", nd0, "flow/FLOW.json with_comparison"); V("Fig1a", "datasets passed quality", nd, "de/DE_INDEX.csv status ok, unique accession")
    V("Fig1a", "removed at quality review (datasets)", nd0 - nd, "flow/FLOW.json removed_datasets"); V("Fig1a", "comparisons analysed", nc, "de/DE_INDEX.csv status ok, rows")
    for g in SP: V("Fig1a", "datasets brain / blood, %s" % SP[g][0], "%d / %d" % (n["brain"][g], n["blood"][g]), "de/DE_INDEX.csv x ANALYSIS_SET tissue_class")
    for k, v in n["platform"].items(): V("Fig1a", "datasets, %s" % k, v, "ANALYSIS_SET platform of analysed comparisons, unique accession")
    V("Fig1a", "robust rodent genes, same way in human (%)", n["core_pct"], "meta_out/CORE_SUMMARY.csv brain prop_same_sign_in_human"); V("Fig1a", "robust rodent genes measured in human", n["core_n"], "CORE_SUMMARY of_those_measured_in_human")
    V("Fig1a", "r mouse, rat vs human brain", "%.3f, %.3f" % (n["r_mouse"], n["r_rat"]), "meta_out/CONCORDANCE.csv raw_spearman, all phases"); V("Fig1a", "human brain datasets", n["k_human"], "CONCORDANCE k_human")
    assert sum(n["brain"].values()) >= DE[DE.tc == "brain"].accession.nunique() and n["k_human"] == n["brain"]["Homo"], "human brain datasets differ between DE_INDEX and CONCORDANCE"
    print("fig1 counts: valid datasets %d (%d comparisons) -> analysed datasets %d, comparisons %d (pooled %d), brain %s, blood %s, platform %s" % (nd0, nc0, nd, nc, npool, n["brain"], n["blood"], n["platform"]), flush=True)
    idir = os.path.join(root, "figures", "icons_phylopic"); svg_a, Ha = WF.build(n, idir); svg_a = svg_a.replace("<svg ", '<svg id="wf" ', 1)

    # ---------- b-f in matplotlib
    fig = plt.figure(figsize=(W, 4.42))
    # b: ONE panel - tree, time axis, tips and the dataset counts share the rows and one frame
    TW, NW, CW, BX, BY, BH = 1.5, 1.33, 1.22, 0.05, 0.26, 2.02; x_left = TT["root"] + 27; mya_in = x_left / TW
    ax = ax_in(fig, BX, BY, TW + NW, BH); axc = ax_in(fig, BX + TW + NW, BY, CW, BH)
    tips = [("Homo", "human", "Human", 0, 30), ("Macaca", "macaque_mulatta", "Macaque\nM. mulatta", 1, 20), ("Macaca", "macaque_fascicularis", "Macaque\nM. fascicularis", 2, 23), ("Rattus", "rat", "Rat", 3, 14), ("Mus", "mouse", "Mouse", 4, 12)]
    def branch(x0, x1, y, c=INK): ax.plot([x0, x1], [y, y], color=c, lw=1.6, solid_capstyle="round")
    ym_, yp, yr = 1.5, 0.75, 3.5; yroot = (yp + yr) / 2
    branch(TT["macaque"], 0, 1, SP["Macaca"][1]); branch(TT["macaque"], 0, 2, SP["Macaca"][1]); ax.plot([TT["macaque"]] * 2, [1, 2], color=SP["Macaca"][1], lw=1.6, solid_capstyle="round")
    branch(TT["primate"], TT["macaque"], ym_, SP["Macaca"][1]); branch(TT["primate"], 0, 0, SP["Homo"][1]); ax.plot([TT["primate"]] * 2, [0, ym_], color=INK, lw=1.6, solid_capstyle="round")
    branch(TT["rodent"], 0, 3, SP["Rattus"][1]); branch(TT["rodent"], 0, 4, SP["Mus"][1]); ax.plot([TT["rodent"]] * 2, [3, 4], color=INK, lw=1.6, solid_capstyle="round")
    branch(TT["root"], TT["primate"], yp); branch(TT["root"], TT["rodent"], yr); ax.plot([TT["root"]] * 2, [yp, yr], color=INK, lw=1.6, solid_capstyle="round"); branch(TT["root"] + 5, TT["root"], yroot)
    for xx, yy in ((TT["root"], yroot), (TT["primate"], yp), (TT["rodent"], yr), (TT["macaque"], ym_)):
        ax.plot(xx, yy, "o", color="white", mec=INK, mew=1.0, ms=4.4, zorder=5); ax.text(xx + 3.4, yy - 0.2, "%.0f Mya" % V("Fig1b", "split age (Mya)", xx, "fig1_inputs.json timetree_mya"), fontsize=6, ha="right", va="bottom", color=INK)
    for g_, key, lab, y_, hp in tips:
        icon(ax, key, (-3.5, y_), hp, SP[g_][1], align=(0, 0.5)); lab = lab.split("\n")
        ax.annotate(lab[0], (-3.5, y_), xytext=(40, 3.2 if len(lab) > 1 else 0), textcoords="offset points", ha="left", va="center", fontsize=6, color=SP[g_][1], fontweight="bold", annotation_clip=False)
        if len(lab) > 1: ax.annotate(lab[1], (-3.5, y_), xytext=(40, -3.6), textcoords="offset points", ha="left", va="center", fontsize=6, color=SP[g_][1], style="italic", annotation_clip=False)
    YL = (4.62, -1.22)
    ax.set_xlim(x_left, x_left - mya_in * (TW + NW)); ax.set_ylim(*YL); ax.set_yticks([]); ax.set_xticks([80, 60, 40, 20, 0]); ax.set_xlabel("Time since the species split (million years ago)", loc="left")
    for xv in (80, 60, 40, 20): ax.plot([xv, xv], [4.62, -0.62], color=LIGHT, lw=0.5, ls=(0, (1, 2)), zorder=-2)
    ax.plot(x_left - 4, -0.92, "o", color="white", mec=INK, mew=0.9, ms=3.8); ax.text(x_left - 8, -0.92, "last common ancestor, with its age", va="center", fontsize=6, color=ink_text(0))
    cnt = DE.assign(tip=[("Macaque\nM. %s" % str(x).split(" ")[1]) if g == "Macaca" else SP[g][0] for x, g in zip(DE.species, DE.gen)])
    mx = cnt.groupby(["tip", "tc"]).accession.nunique().max()
    for g, key, tip, y, hp in tips:
        for off, tc, c in ((-0.19, "brain", BRAINC), (0.19, "blood", BLOODC)):
            v = int(cnt[(cnt.tip == tip) & (cnt.tc == tc)].accession.nunique()); V("Fig1b", "datasets %s, %s" % (tc, tip.replace("\n", " ")), v, "de/DE_INDEX.csv status ok x ANALYSIS_SET tissue_class, unique accession")
            axc.barh(y + off, v, height=0.34, color=c, edgecolor="none"); axc.text(v + mx * 0.025, y + off, str(v), va="center", fontsize=6, color=INK)
    axc.set_ylim(*YL); axc.set_yticks([]); axc.set_xlim(0, mx * 1.3); axc.set_xlabel("Datasets analysed"); axc.spines["left"].set_color(MID)
    for xf, key, txt, c in ((0.07, "brain", "brain", BRAINC), (0.52, "blood", "blood", BLOODC)):
        icon(axc, key, (xf, -0.92), 8.5, c, xycoords=axc.get_yaxis_transform(), align=(0, 0.5)); axc.text(xf + 0.15, -0.92, txt, transform=axc.get_yaxis_transform(), va="center", fontsize=6, color=c, fontweight="bold")
    for a_ in (ax, axc):
        for y_ in (0, 2, 4): a_.axhspan(y_ - 0.5, y_ + 0.5, color=BAND, zorder=-3, lw=0)
        a_.spines["left"].set_visible(a_ is axc)
    p0, p1 = ax.get_position(), axc.get_position()
    fig.add_artist(Rectangle((p0.x0, p0.y0), p1.x1 - p0.x0, p0.height, transform=fig.transFigure, fill=False, ec=INK, lw=0.6))   # the common frame of the panel
    letter(ax, "b")

    # c: comparisons by species, tissue and time after stroke (unchanged; the symbols use the brain and blood colours)
    ax = ax_in(fig, 4.9, 0.42, 2.14, 1.62); rows = ["Homo", "Macaca", "Rattus", "Mus"]; phs = ["acute", "subacute", "chronic", "unknown"]; mxc = DE.groupby(["gen", "tc", "phase"]).size().max()
    grow = (0.9 * ax.get_position().width * W * 72 / 10.5) ** 2 - 42
    for bi, tc in enumerate(("brain", "blood")):
        for pi, ph in enumerate(phs):
            x = bi * 4.7 + pi
            for ri, g in enumerate(rows):
                v = int(((DE.gen == g) & (DE.tc == tc) & (DE.phase == ph)).sum()); V("Fig1c", "comparisons %s %s %s" % (SP[g][0], tc, ph), v, "de/DE_INDEX.csv rows; phase from ANALYSIS_SET")
                if v: ax.scatter(x, ri, s=42 + grow * v / mxc, color=SP[g][1], alpha=0.95 if tc == "brain" else 0.45, linewidths=0); ax.text(x, ri, str(v), ha="center", va="center", fontsize=6, gid="inmark", color="white" if (tc == "brain" and (g == "Homo" or v / mxc > 0.1)) else INK)
                else: ax.text(x, ri, "0", ha="center", va="center", fontsize=6, color=MID)
        icon(ax, tc, (bi * 4.7 + 0.7, -1.0), 11, BRAINC if tc == "brain" else BLOODC); ax.text(bi * 4.7 + 1.6, -1.0, tc.capitalize(), ha="left", va="center", fontsize=6.5, fontweight="bold", color=BRAINC if tc == "brain" else BLOODC)
    for ri, (g, key, hp) in enumerate((("Homo", "human", 17), ("Macaca", "macaque_mulatta", 11), ("Rattus", "rat", 8.5), ("Mus", "mouse", 8))): icon(ax, key, (-1.35, ri), hp, SP[g][1])
    ax.set_xticks([bi * 4.7 + pi for bi in range(2) for pi in range(4)]); ax.set_xticklabels(["acute", "subacute", "chronic", "not stated"] * 2, fontsize=6, rotation=35, ha="right", rotation_mode="anchor")
    ax.set_yticks(range(4)); ax.set_yticklabels([SP[g][0] for g in rows]); ax.set_ylim(3.6, -0.75); ax.set_xlim(-2.1, 8.4); ax.tick_params(length=0); ax.tick_params(axis="y", pad=2)
    for sname in ("left", "bottom"): ax.spines[sname].set_visible(False)
    ax.set_xlabel("Time after stroke (number = comparisons)"); letter(ax, "c")

    # d, e, f: every count written; one bar scale in the three panels
    agec = an.age_class.map(B.age_cat); rod = an.gen.isin(["Mus", "Rattus"]); RY, RP = 3.06, 0.178   # top of the row (in), row pitch (in)
    AGER_ = [q for q in AGER if any(((agec == q[0]) & (an.gen == g)).any() for g in ("Mus", "Rattus"))]   # an age class without a dataset gets no row
    def mat(x, wlab, wcols, rows): a_ = ax_in(fig, x, RY, wlab + wcols, RP * (len(rows) + 1.25)); a_._rp = RP; return a_
    ax = mat(0.05, 0.62, 1.35, SEXR); cntd = {(s_, g): int(((an.sex == s_) & (an.gen == g)).sum()) for s_, _ in SEXR for g in ("Mus", "Rattus", "Macaca")}
    assert sum(cntd.values()) == len(an), "sex categories do not cover every animal dataset: %s" % sorted(set(an.sex))
    barmatrix(ax, "Fig1d", SEXR, ["Mus", "Rattus", "Macaca"], cntd, "meta/DATASET_COVARIATES.csv sex x species", 0.62, bold=("female only",),
              ttl="Sex: %d of %d animal datasets\nused females only" % (V("Fig1d", "female-only datasets", int((an.sex == "female only").sum()), "DATASET_COVARIATES sex"), V("Fig1d", "animal datasets", len(an), "DATASET_COVARIATES rows, not human")))
    letter(ax, "d")
    ax = mat(2.3, 1.16, 0.9, AGER_); cnte = {(s_, g): int(((agec == s_) & (an.gen == g)).sum()) for s_, _ in AGER for g in ("Mus", "Rattus")}
    assert sum(cnte.values()) == int(rod.sum()), "age categories do not cover every rodent dataset"
    barmatrix(ax, "Fig1e", AGER_, ["Mus", "Rattus"], cnte, "meta/DATASET_COVARIATES.csv age_class (grouped as figs_p1.age_cat) x species", 1.16, bold=("several groups, some aged", "aged only"),
              ttl="Age: %d of %d rodent datasets\nincluded aged animals" % (V("Fig1e", "datasets with aged animals", int((rod & agec.isin(["aged only", "several groups, some aged"])).sum()), "DATASET_COVARIATES age_class"), V("Fig1e", "rodent datasets", int(rod.sum()), "DATASET_COVARIATES rows, mouse or rat")))
    letter(ax, "e")
    ds = DE.drop_duplicates(["accession", "plat"]); cols = ["Mus", "Rattus", "Macaca", "Homo"]
    ax = mat(4.6, 0.82, 1.64, PLATR); cntf = {(k, g): int(((ds.plat == k) & (ds.gen == g)).sum()) for k, _, _ in PLATR for g in cols}
    assert sum(cntf.values()) == len(ds), "a platform outside the four classes: %s" % sorted(set(ds.plat))
    barmatrix(ax, "Fig1f", PLATR, cols, cntf, "ANALYSIS_SET platform of analysed comparisons, unique accession x species", 0.82, icons=[(sym, pc) for (_, _, sym), (_, pc) in zip(PLATR, B._a_PLAT)],
              ttl="Measurement platform:\ndatasets by species")
    letter(ax, "f")
    box = save(fig, "Fig1bf", write=False)

    # ---------- compose a (SVG) + b-f (matplotlib SVG) on one page; Chromium writes the vector PDF and the 300 dpi PNG
    with plt.rc_context({"svg.fonttype": "none"}):
        s = io.StringIO(); fig.savefig(s, format="svg", bbox_inches=box); plt.close(fig)
    svg_b = s.getvalue(); svg_b = svg_b[svg_b.index("<svg"):]; Hb = box.height * 25.4
    svg_b = re.sub(r'<svg[^>]*?width="[^"]*"\s+height="[^"]*"', lambda m: re.sub(r'width="[^"]*"\s+height="[^"]*"', 'width="180mm" height="%.2fmm"' % Hb, m.group(0)), svg_b, count=1)
    import tempfile, shutil; tmp = tempfile.mkdtemp(prefix="_fig1_", dir=OUT)  # own scratch folder, removed below
    pa = os.path.join(tmp, "Fig1a.html"); open(pa, "w", encoding="utf-8").write(WF.page([svg_a], Ha, check=True))
    ISSUES["Fig1a"] = len(WF.check(pa)); WF.render(pa, Ha, pdf=os.path.join(OUT, "Fig1a_workflow.pdf"), png=os.path.join(OUT, "Fig1a_workflow.png"))
    GAP = 1.5; Htot = Ha + GAP + Hb; p1 = os.path.join(tmp, "Fig1.html")
    open(p1, "w", encoding="utf-8").write(WF.page([svg_a, '<div style="height:%.2fmm"></div>' % GAP, svg_b], Htot))
    WF.render(p1, Htot, pdf=os.path.join(OUT, "Fig1.pdf"), png=os.path.join(OUT, "Fig1.png")); SIZES["Fig1"] = (180.0, Htot); ISSUES["Fig1"] = ISSUES.pop("Fig1bf") + ISSUES.pop("Fig1a"); SIZES.pop("Fig1bf")
    shutil.rmtree(tmp)
    print("wrote Fig1 (a: %.1f mm + b-f: %.1f mm = %.1f mm high) and Fig1a_workflow" % (Ha, Hb, Htot), flush=True)


# ================================================================== Fig 2
def a3_boot(C):
    """Amendment 3 dataset-bootstrap intervals of the measured mouse and rat correlations. Used only when they belong to THIS run
    (their full-data value equals the one in CONCORDANCE); otherwise the measured value is drawn without an interval."""
    f = os.path.join(A3 or "", "A3_BOOTSTRAP.csv"); out = {}
    if not (A3 and os.path.exists(f)): print("fig2: no A3_BOOTSTRAP.csv (--amend3): the measured correlations are drawn without an interval", flush=True); return out
    Bt = pd.read_csv(f, index_col=0)
    for key, st in (("mouse_measured", "Mus_musculus|brain|all"), ("rat_measured", "Rattus_norvegicus|brain|all")):
        r = C[C.animal == st].iloc[0]
        if key in Bt.index and abs(Bt.loc[key, "full_data"] - r.raw_spearman) < 0.005: out[st] = (float(Bt.loc[key, "boot_lo"]), float(Bt.loc[key, "boot_hi"]))
        else: print("fig2: WARNING %s in %s is from another run (CONCORDANCE has %.3f): its interval is NOT drawn" % (key, f, r.raw_spearman), flush=True)
    return out


def fig2(root):
    o = os.path.join(root, "meta_out"); C = T(o, "CONCORDANCE"); src = "meta_out/CONCORDANCE.csv"
    fig = plt.figure(figsize=(W, 7.6)); hum = pooled(o, "Homo_sapiens__brain__all"); Y1, H1 = 0.6, 1.6
    for i, sp in enumerate(("Mus_musculus", "Rattus_norvegicus")):
        ax = ax_in(fig, 0.56 + 2.3 * i, Y1, 1.6, H1); an = pooled(o, sp + "__brain__all")
        j = an.index.intersection(hum.index); x, y = an.loc[j, "log2fc"].to_numpy(float), hum.loc[j, "log2fc"].to_numpy(float)
        ok = np.isfinite(x) & np.isfinite(y); x, y = x[ok], y[ok]
        row = C[(C.animal == sp + "|brain|all") & (C.human == "Homo_sapiens|brain|all")].iloc[0]
        # self-check: the cloud drawn here is the gene set behind the number printed on it
        assert abs(stats.spearmanr(x, y)[0] - row.raw_spearman) < 0.005 and len(x) == int(row.n_genes), (sp, len(x), row.n_genes)
        # axes cover the central 99.5% of genes on each side; the few outside are left out of the drawing (not piled on the edge)
        (x0, x1), (y0, y1) = np.quantile(x, [0.0025, 0.9975]), np.quantile(y, [0.0025, 0.9975]); k = (x >= x0) & (x <= x1) & (y >= y0) & (y <= y1)
        ax.hexbin(x[k], y[k], gridsize=58, extent=(x0, x1, y0, y1), bins="log", linewidths=0, mincnt=1, rasterized=True, cmap=LinearSegmentedColormap.from_list("d", ["#E6E9ED", col(sp), "#1B1F24"]))
        ax.set_xlim(x0, x1); ax.set_ylim(y0, y1); print("fig2 %s: %.1f%% of %d genes inside the axes" % (sp, k.mean() * 100, len(x)), flush=True); zero(ax); zero(ax, False)
        same = V("Fig2" + "ab"[i], "genes moving the same way (%)", float(np.mean(np.sign(x) == np.sign(y)) * 100), "pooled/%s and Homo_sapiens__brain__all log2fc signs" % sp)
        title(ax, "%s and human brain: r = %.2f;\n%.0f%% of genes move the same way" % (name(sp), V("Fig2" + "ab"[i], "r", row.raw_spearman, src + " raw_spearman (recomputed from the pooled profiles: equal)"), same))
        ax.set_xlabel("%s brain (%d datasets), pooled\nlog$_2$ fold change; %s genes" % (name(sp), V("Fig2" + "ab"[i], "animal datasets", int(row.k_animal), src + " k_animal"), fc(V("Fig2" + "ab"[i], "genes", int(row.n_genes), src + " n_genes"))))
        ax.set_ylabel("Human brain (%d datasets)\npooled log$_2$ fold change" % row.k_human); letter(ax, "ab"[i])
        icon(ax, "mouse" if sp.startswith("Mus") else "rat", (0.97, 0.04), 11, col(sp), xycoords="axes fraction", align=(1, 0)); icon(ax, "human", (0.97, 0.97), 22, SP["Homo"][1], xycoords="axes fraction", align=(1, 1))

    # c: what three datasets can reach. The human diamond is open when it lies inside the central 95% of the animal draws
    ax = ax_in(fig, 5.56, Y1, 1.02, H1); Bm = T(o, "BENCHMARK_MATCHED_SIZE"); D = T(o, "BENCHMARK_DRAWS"); labs = []; n_in = 0; tr = ax.get_yaxis_transform()
    for k, (_, r) in enumerate(Bm.iterrows()):
        c = col(r.drawn_species); dr = D.rho[D.benchmark == r.benchmark].dropna().to_numpy(); obs = r.observed_human_vs_reference
        assert abs(np.mean(dr < obs) * 100 - r.observed_percentile_in_draws) < 1.0 and abs(np.quantile(dr, 0.025) - r.p2_5) < 0.01, "BENCHMARK_MATCHED_SIZE and BENCHMARK_DRAWS disagree: %s" % r.benchmark
        for b in ax.violinplot(dr, positions=[k], orientation="horizontal", widths=0.8, showextrema=False)["bodies"]: b.set_facecolor(c); b.set_alpha(0.4); b.set_edgecolor("none")
        ax.plot([r.p2_5, r.p97_5], [k, k], color=c, lw=1.3, solid_capstyle="butt"); ax.plot([r["median"]] * 2, [k - 0.22, k + 0.22], color=c, lw=1.3, zorder=-1)
        inside = bool(r.p2_5 <= obs <= r.p97_5); n_in += inside; mark(ax, obs, k, SP["Homo"][1], not inside, marker="D", ms=4.4, zorder=6)
        ax.text(1.05, k, num("%.1f", V("Fig2c", "percentile of the human value", r.observed_percentile_in_draws, "meta_out/BENCHMARK_MATCHED_SIZE.csv observed_percentile_in_draws (recomputed from BENCHMARK_DRAWS: equal)")), transform=tr, va="center", fontsize=6)
        a, b_ = name(r.drawn_species).lower(), name(r.reference).lower(); labs.append("%d %s vs\n%s" % (r.k_drawn, a, "the other %s" % a if a == b_ else "all %s" % b_))
    ax.text(1.05, -0.62, "percentile", transform=tr, va="center", fontsize=6, color=ink_text(0)); ax.set_yticks(range(len(Bm))); ax.set_yticklabels(labs, fontsize=6); ax.set_ylim(len(Bm) - 0.5, -0.9)
    ax.set_xlabel("Agreement (Spearman r) that\n%d datasets reach" % int(Bm.k_drawn.iloc[0]))
    title(ax, "The %d human datasets: inside the range of\n%d animal datasets in %d of %d comparisons" % (int(C[C.animal == "Mus_musculus|brain|all"].k_human.iloc[0]), int(Bm.k_drawn.iloc[0]), V("Fig2c", "human value inside the 95% range (comparisons)", n_in, "BENCHMARK_MATCHED_SIZE p2_5 <= observed <= p97_5"), len(Bm)))
    ax.legend(handles=[Line2D([], [], marker="D", ls="", mfc="white", mec=INK, mew=0.9, ms=4.2), Line2D([], [], marker="D", ls="", color=INK, ms=4.2), Patch(facecolor=MID, alpha=0.4)],
              labels=["human, inside the 95% range", "human, outside it", "%s random sets of %d animal datasets\n(line: 95%% of sets; bar: median)" % (fc(Bm.draws.iloc[0]), int(Bm.k_drawn.iloc[0]))],
              loc="upper left", bbox_to_anchor=(-0.62, -0.3), handletextpad=0.5, borderaxespad=0, labelspacing=0.35)
    letter(ax, "c")

    # d: every stratum against human. Measured value = bar (no interval) or circle with the dataset-bootstrap interval; corrected value = diamond with the jackknife interval
    Y2, HD = 3.5, 3.3; ax = ax_in(fig, 1.5, Y2, 1.72, HD); tr = ax.get_yaxis_transform(); boot = a3_boot(C)
    C2 = C.assign(key=[order_key(a) for a in C.animal]).sort_values("key").reset_index(drop=True); y, ticks, labs, heads = 0.0, [], [], []; ncor = n0 = n1 = 0
    for tissue, head in (("brain", "Brain (animal vs human datasets)"), ("blood", "Blood, same time phase")):
        ticks.append(y); labs.append(head); heads.append(True); y0 = y; y += 1
        for _, r in C2[[parts(a)[1] == tissue for a in C2.animal]].iterrows():
            sp, _, ph = parts(r.animal); c = col(sp); cor = str(r.metric).startswith("noise-corrected") and np.isfinite(r.estimate) and np.isfinite(r.ci_lo); ym = y - 0.2 if cor else y
            if r.animal in boot:
                lo, hi = boot[r.animal]; ax.plot([lo, hi], [ym, ym], color=c, lw=1.2, solid_capstyle="butt"); mark(ax, r.raw_spearman, ym, c, not (lo <= 0 <= hi), ms=4.0)
                V("Fig2d", "measured r, bootstrap interval, %s" % r.animal, "%.2f (%.2f to %.2f)" % (r.raw_spearman, lo, hi), "A3_BOOTSTRAP.csv boot_lo, boot_hi; CONCORDANCE raw_spearman")
            elif np.isfinite(r.raw_spearman): vbar(ax, r.raw_spearman, ym, c, h=0.2 if cor else 0.3)
            if cor:
                lo, hi = float(r.ci_lo), float(r.ci_hi); sig = not (lo <= 0 <= hi); ncor += 1; n0 += not sig; n1 += hi > 1; yc = y + 0.2
                ax.plot([max(lo, -1), min(hi, 1)], [yc, yc], color=c, lw=0.9, solid_capstyle="butt"); mark(ax, float(np.clip(r.estimate, -1, 1)), yc, c, sig, marker="D", ms=3.7)
                for lim, m_, xx in ((hi > 1, ">", 1.0), (lo < -1, "<", -1.0)):
                    if lim: ax.plot(xx, yc, m_, color=c, ms=3.2, mew=0, clip_on=False, zorder=5)
                ax.text(1.05, y, num("%.2f (%.2f to %.2f)", r.estimate, lo, hi), transform=tr, va="center", fontsize=5.8, color=ink_text(0))
                V("Fig2d", "corrected r (95%% CI), %s" % r.animal, "%.2f (%.2f to %.2f)" % (r.estimate, lo, hi), src + " estimate, ci_lo, ci_hi")
            ticks.append(y); labs.append("%s, %s (%d vs %d)" % (SP[genus(sp)][0] if genus(sp) != "Macaca" else "M. " + sp.split("_")[1], phase(ph), r.k_animal, r.k_human)); heads.append(False); y += 1
        if tissue == "brain": ax.axhspan(y0 + 0.5, y - 0.5, color=BAND, zorder=-3, lw=0)
        y += 0.5
    ax.text(1.05, 0, "corrected r (95% CI)", transform=tr, va="center", fontsize=6, fontweight="bold")
    zero(ax); ax.set_xlim(-1.08, 1.08); ax.set_ylim(y - 1, -0.7); ax.set_yticks(ticks); ax.set_yticklabels(labs, fontsize=6); B.bold_heads(ax, heads); ax.set_xlabel("Agreement with human (Spearman r)")
    title(ax, "Corrected agreement (the registered primary outcome):\n%s and %d of %d run past 1" % ("every one of the %d intervals includes 0" % ncor if n0 == ncor else "%d of %d intervals include 0" % (n0, ncor), n1, ncor))
    V("Fig2d", "corrected intervals that include 0 / pass 1 / all", "%d / %d / %d" % (n0, n1, ncor), src + " ci_lo, ci_hi of the noise-corrected rows")
    hs = [(Line2D([], [], marker="|", ls="", color=MID, ms=6.5, mew=1.7), "measured r, no interval")]
    if boot: hs.append((Line2D([], [], marker="o", ls="-", lw=1.2, color=MID, ms=4.0), "measured r, bootstrap interval excludes 0"))
    hs += [(Line2D([], [], marker="D", ls="-", lw=0.9, color=MID, mfc="white", mec=MID, mew=0.9, ms=3.7), "corrected r, interval includes 0"), (Line2D([], [], marker="D", ls="-", lw=0.9, color=MID, ms=3.7), "corrected r, interval excludes 0"),
           (Line2D([], [], marker=">", ls="", color=MID, ms=3.4, mew=0), "interval continues past 1 (not a possible r)")]
    ax.legend(handles=[h for h, _ in hs], labels=[l for _, l in hs], loc="upper left", bbox_to_anchor=(-0.8, -0.115), ncol=2, columnspacing=1.2, handletextpad=0.5, borderaxespad=0, labelspacing=0.35)
    letter(ax, "d")

    # e: how repeatable each pooled profile is; a bar is filled when the reliability reaches the minimum that the noise correction needs
    ax = ax_in(fig, 5.42, Y2, 1.32, 1.6); thr = re.search(r"reliability < ([0-9.]+)", " ".join(C.metric.astype(str))); thr = float(thr.group(1)) if thr else 0.1
    R = pd.concat([C[["animal", "rel_animal"]].set_axis(["s", "rel"], axis=1), C[["human", "rel_human"]].set_axis(["s", "rel"], axis=1)]).dropna()
    R = R.groupby("s", as_index=False).rel.median()   # the reliability of a stratum differs slightly with the gene overlap
    R = R.assign(key=[order_key(s_) for s_ in R.s]).sort_values("key").reset_index(drop=True)
    for k, r in R.iterrows():
        c = col(parts(r.s)[0]); ax.barh(k, r.rel, height=0.6, color=c if r.rel >= thr else "white", edgecolor=c, linewidth=0.8)
        ax.text(max(r.rel, thr + 0.02) + 0.03, k, num("%.2f", V("Fig2e", "reliability %s" % r.s, r.rel, src + " rel_animal / rel_human (median over rows)")), va="center", fontsize=6)
    ax.axvline(thr, color=INK, lw=0.6, ls=(0, (3, 2)), zorder=3); ax.set_yticks(range(len(R))); ax.set_yticklabels(["%s %s, %s" % (name(parts(s_)[0]), parts(s_)[1], phase(parts(s_)[2])) for s_ in R.s], fontsize=6)
    ax.set_ylim(len(R) - 0.5, -0.5); ax.set_xlim(min(0, R.rel.min() - 0.03), 1.14); ax.set_xticks([0, 0.5, 1]); ax.tick_params(axis="y", length=0)
    ax.set_xlabel("Split-half reliability (dashed line: %g, the minimum\nfor the noise correction; open bar = below it)" % thr, loc="right")
    rb = R[[parts(s_)[1] == "brain" for s_ in R.s]]; hb = float(rb.rel[rb.s.str.startswith("Homo")].iloc[0]); ab_ = rb.rel[~rb.s.str.startswith("Homo")]
    title(ax, "Human brain profile is %s repeatable %s\nanimal brain profile (%.2f vs %.2f to %.2f)" % ((("less", "than any") if hb < ab_.min() else ("more", "than any") if hb > ab_.max() else ("as", "as an")) + (hb, ab_.min(), ab_.max())))
    letter(ax, "e")

    # f: sensitivity analyses; measured values without an interval, so drawn as bars
    S = T(o, "SENS_SUMMARY"); S = S[S.animal.str.contains("brain") & S.raw_spearman.notna()]; runs = [r for r in RUN if r in set(S.run)]
    ax = ax_in(fig, 5.42, Y2 + 2.58, 1.32, 0.115 * len(runs))
    for _, r in S[S.run == "meta_out"].iterrows(): ax.axvline(r.raw_spearman, color=col(r.animal), lw=0.6, alpha=0.5, zorder=0)
    for k, run in enumerate(runs):
        for _, r in S[S.run == run].iterrows(): vbar(ax, r.raw_spearman, k, col(r.animal), h=0.32)
    ax.set_yticks(range(len(runs))); ax.set_yticklabels([RUN[r] for r in runs], fontsize=6); ax.set_ylim(len(runs) - 0.5, -0.5); ax.set_xlim(min(0, S.raw_spearman.min() - 0.03), 0.5); ax.tick_params(axis="y", length=0)
    if S.raw_spearman.min() < 0: zero(ax)
    ax.set_xlabel("Measured agreement with\nhuman brain (Spearman r)", loc="right")
    title(ax, "The measured agreement %s in every\nre-analysis (%.2f to %.2f)" % ("stays positive" if S.raw_spearman.min() > 0 else "does not stay positive",
          V("Fig2f", "lowest r over the sensitivity analyses", S.raw_spearman.min(), "meta_out/SENS_SUMMARY.csv raw_spearman, brain rows"), V("Fig2f", "highest r", S.raw_spearman.max(), "SENS_SUMMARY raw_spearman")))
    letter(ax, "f")
    fig.legend(handles=[Patch(facecolor=SP[k][1], label=SP[k][0]) for k in ("Mus", "Rattus", "Macaca", "Homo")], loc="upper left", bbox_to_anchor=(0.56 / W, 1 - (Y1 + H1 + 0.62) / fig.get_figheight()), ncol=4, handletextpad=0.4, columnspacing=1.4,
               handlelength=0.9, title="colour = species (panels c to f)", alignment="left", borderaxespad=0)
    save(fig, "Fig2")


# ================================================================== Fig 3
FLOWC = dict(same="#17616B", opp="#5B7083", na="#C3CAD2", start="#3E4C59")   # same direction, opposite direction (same visual weight), no value, starting set


def p_flow(ax, S):
    """a: rodent genes -> checked in human brain -> checked in macaque brain, left to right; the height of every block and band is its number of genes"""
    src = "meta_out/CORE_SUMMARY.csv brain "; n0, nm, core = int(S.rodent_significant_same_sign), int(S.of_those_measured_in_human), int(S.core); opp, nomeas = nm - core, n0 - nm
    m_same, m_opp, m_no = int(S.four_species), int(S.three_species_macaque_discordant), int(S.three_species_not_in_macaque)
    assert m_same + m_opp + m_no == core and abs(core / nm - S.prop_same_sign_in_human) < 1e-6 and nomeas >= 0, "CORE_SUMMARY: the counts of the flow do not add up"
    gap, bw, X_ = 0.05 * n0, 0.085, (0.0, 1.0, 2.2)
    def block(x, y0, h, c): ax.add_patch(Rectangle((x - bw / 2, y0), bw, h, facecolor=c, edgecolor="none", zorder=3))
    def band(x0, a0, a1, x1, b0, b1, c):
        xa, xb = x0 + bw / 2, x1 - bw / 2; xm = (xa + xb) / 2
        ax.add_patch(PathPatch(Path([(xa, a0), (xm, a0), (xm, b0), (xb, b0), (xb, b1), (xm, b1), (xm, a1), (xa, a1), (xa, a0)],
                                    [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4, Path.LINETO, Path.CURVE4, Path.CURVE4, Path.CURVE4, Path.CLOSEPOLY]), facecolor=c, alpha=0.3, edgecolor="none", zorder=1))
    def stack(xp, x, parts_, a):   # blocks of one column, and the bands that feed them from the previous column starting at height a
        y, out = 0.0, []
        for v, c in parts_:
            block(x, y, v, c); band(xp, a, a + v, x, y, y + v, c); out.append((y, v)); y += v + gap; a += v
        return out
    block(X_[0], 0, n0, FLOWC["start"])
    c1 = stack(X_[0], X_[1], ((core, FLOWC["same"]), (opp, FLOWC["opp"]), (nomeas, FLOWC["na"])), 0.0)
    c2 = stack(X_[1], X_[2], ((m_same, FLOWC["same"]), (m_opp, FLOWC["opp"]), (m_no, FLOWC["na"])), c1[0][0])
    ch = float(S.perm_null_mean); ax.plot([X_[1] - bw / 2 - 0.035, X_[1] + bw / 2 + 0.035], [ch, ch], color="white", lw=1.4, zorder=4); ax.plot([X_[1] - bw / 2 - 0.035, X_[1] + bw / 2 + 0.035], [ch, ch], color=INK, lw=0.8, ls=(0, (2, 1.4)), zorder=5)
    def lab(x, y, nbold, rest, sub=None):
        ax.text(x, y, fc(nbold), fontsize=7.5, fontweight="bold", va="center", ha="left"); ax.annotate(rest, (x, y), xytext=(4.3 * len(fc(nbold)) + 2.5, 0), textcoords="offset points", fontsize=6, va="center", ha="left")
        if sub: ax.annotate(sub, (x, y), xytext=(0, -6.2), textcoords="offset points", fontsize=6, va="top", ha="left", linespacing=1.15, color=ink_text(0))
    xr = bw / 2 + 0.035
    ax.text(X_[0] - xr, n0 / 2, fc(V("Fig3a", "robust rodent genes", n0, src + "rodent_significant_same_sign")), fontsize=9, fontweight="bold", ha="right", va="bottom")
    ax.text(X_[0] - xr, n0 / 2 + 0.04 * n0, "genes change\nrobustly, in the\nsame direction,\nin mouse and rat", fontsize=6, ha="right", va="top", linespacing=1.15)
    lab(X_[1] + xr, c1[0][0] + 0.22 * core, V("Fig3a", "same direction in human", core, src + "core"), "same direction",
        "%.1f%% of %s measured\n(95%% CI %.1f to %.1f)\nby chance: %.1f%%\n(dashed line)" % (V("Fig3a", "share same direction (%)", S.prop_same_sign_in_human * 100, src + "prop_same_sign_in_human"), fc(V("Fig3a", "measured in human", nm, src + "of_those_measured_in_human")),
                                                                   V("Fig3a", "CI low (%)", S.binom_ci_lo * 100, src + "binom_ci_lo"), V("Fig3a", "CI high (%)", S.binom_ci_hi * 100, src + "binom_ci_hi"), V("Fig3a", "chance (%)", ch / nm * 100, src + "perm_null_mean / measured")))
    lab(X_[1] + xr, c1[1][0] + opp / 2, V("Fig3a", "opposite direction in human", opp, src + "measured - core"), "opposite direction")
    lab(X_[1] + xr, c1[2][0] + nomeas / 2, V("Fig3a", "not measured in human", nomeas, src + "rodent_significant_same_sign - measured"), "not measured in human brain")
    for (y_, v), what, key in zip(c2, ("same direction", "opposite direction", "no macaque value"), ("four_species", "three_species_macaque_discordant", "three_species_not_in_macaque")):
        lab(X_[2] + xr, y_ + v / 2, V("Fig3a", "macaque: " + what, v, src + key), what)
    yh = -0.17 * n0
    for x, txt, q, icons in ((X_[0], "Mouse and rat", "robust genes", (("mouse", "Mus", 8.5, -12), ("rat", "Rattus", 8.5, 0))), (X_[1], "Human brain", "same direction?", (("human", "Homo", 16, 0),)), (X_[2], "Macaque brain", "same direction?", (("macaque_mulatta", "Macaca", 11.5, 0),))):
        ax.annotate(txt, (x - bw / 2, yh), xytext=(0, 3.6), textcoords="offset points", fontsize=6.5, fontweight="bold", ha="left", va="center")
        ax.annotate(q, (x - bw / 2, yh), xytext=(0, -3.9), textcoords="offset points", fontsize=6, ha="left", va="center", color=ink_text(0))
        for key, g, hp, dx in icons: icon(ax, key, (x - bw / 2, yh), hp, SP[g][1], align=(1, 0.5), offset=(-3.5 + dx, 0))
    ax.set_xlim(-0.72, 3.3); ax.set_ylim(n0 + 2 * gap + 0.02 * n0, -0.29 * n0); ax.axis("off")
    ax.legend(handles=[Patch(facecolor=FLOWC[k], label=l) for k, l in (("start", "robust in mouse and rat"), ("same", "same direction as in rodents"), ("opp", "opposite direction"), ("na", "not measured"))], loc="upper left", bbox_to_anchor=(0.0, -0.055), ncol=4, fontsize=6, handlelength=0.9, handleheight=0.8, handletextpad=0.4, columnspacing=1.3, borderaxespad=0)


def p_ctsignal(ax, DM):
    dm = DM[(DM.phase == "all") & DM.ci_lo.notna()]; cts = CTO; sps = [x for x in ("Mus musculus", "Rattus norvegicus") if x in set(dm.species)]; hs = []
    for sp, off in zip(sps, (-0.17, 0.17)):
        e = dm[dm.species == sp].set_index("cell_type").reindex(cts); yy = np.arange(len(cts)) + off; c = col(sp); sig = ~((e.ci_lo <= 0) & (e.ci_hi >= 0)).to_numpy()
        ax.hlines(yy, e.ci_lo, e.ci_hi, color=c, lw=1.2); ax.scatter(e.pooled_g, yy, s=17, facecolors=[c if s_ else "white" for s_ in sig], edgecolors=c, linewidths=0.9, zorder=3)
        hs.append(Line2D([], [], marker="o", ls="-", lw=1.2, color=c, ms=4, label="%s (%d datasets)" % (name(sp), int(e.datasets.max()))))
    zero(ax); ax.set_yticks(range(len(cts))); ax.set_ylim(len(cts) - 0.5, -0.5); ax.set_xlabel("Change of cell-type signal\nafter stroke (Hedges g)")
    ax.legend(handles=hs + [Line2D([], [], marker="o", ls="-", lw=1.2, color=MID, mfc="white", mec=MID, mew=0.9, ms=4, label="interval includes 0")], loc="lower left", bbox_to_anchor=(-0.02, 1.0), handletextpad=0.4, borderaxespad=0.1)


def p_cttime(ax, DM):
    px = {"acute": 0, "subacute": 1, "chronic": 2}; CT = ["myeloid", "endothelial", "neuronal"]
    for sp, ls, mk, off in (("Mus musculus", "-", "o", -0.05), ("Rattus norvegicus", (0, (3, 2)), "s", 0.05)):
        for ct in CT:
            e = DM[(DM.species == sp) & (DM.cell_type == ct) & DM.phase.isin(list(px)) & DM.ci_lo.notna()]; e = e.assign(x=e.phase.map(px)).sort_values("x"); c = CTC[ct]
            ax.plot(e.x + off, e.pooled_g, ls=ls, color=c, lw=1.1, zorder=2); ax.vlines(e.x + off, e.ci_lo, e.ci_hi, color=c, lw=0.7, alpha=0.7)
            ax.scatter(e.x + off, e.pooled_g, s=15, marker=mk, facecolors=[c if not (lo <= 0 <= hi) else "white" for lo, hi in zip(e.ci_lo, e.ci_hi)], edgecolors=c, linewidths=0.9, zorder=3)
    zero(ax, False); ax.set_xticks([0, 1, 2]); ax.set_xticklabels(["acute", "subacute", "chronic"]); ax.set_xlim(-0.3, 2.3); ax.set_xlabel("Time after stroke"); ax.set_ylabel("Change of cell-type\nsignal (Hedges g)")
    ax.legend(handles=[Line2D([], [], color=CTC[ct], lw=1.3, label=CTN[ct]) for ct in CT] + [Line2D([], [], color=INK, lw=1.0, marker="o", ms=3.5, label="mouse"), Line2D([], [], color=INK, lw=1.0, ls=(0, (3, 2)), marker="s", ms=3.5, label="rat"),
                       Line2D([], [], color=MID, ls="", marker="o", mfc="white", mec=MID, mew=0.9, ms=3.8, label="interval includes 0")],
              loc="lower left", bbox_to_anchor=(-0.02, 1.0), ncol=2, columnspacing=0.9, handletextpad=0.3, borderaxespad=0.1, handlelength=1.5)


def fig3(root):
    o = os.path.join(root, "meta_out"); S = T(o, "CORE_SUMMARY").set_index("tissue").loc["brain"]
    G = T(o, "CORE_GENES_brain"); E = T(o, "CORE_MARKER_ENRICHMENT"); PW = T(o, "CORE_PATHWAYS"); DM = T(o, "DECONV_META")
    assert len(G) == int(S.core), "CORE_GENES_brain has %d genes, CORE_SUMMARY says %d" % (len(G), int(S.core))
    fig = plt.figure(figsize=(W, 6.9)); G0 = fig.add_gridspec(3, 1, height_ratios=[1.0, 0.42, 0.9], hspace=0.74, left=0.115, right=0.935, top=0.955, bottom=0.07)
    ax = ax_in(fig, 0.05, 0.3, 3.95, 2.1); p_flow(ax, S); letter(ax, "a")
    title(ax, "%.0f%% of the robust rodent genes move the same way in human brain" % (S.prop_same_sign_in_human * 100))
    ax = ax_in(fig, 5.35, 0.62, 1.42, 1.62); B.p_pathways(ax, PW); ax.set_title(""); ax.set_xlabel("$-$log$_{10}$ FDR (number = core\ngenes in the pathway)")
    title(ax, "Hallmark pathways among the core\ngenes that go up (exploratory)"); letter(ax, "b")
    ax = fig.add_subplot(G0[1]); B.p_heat(ax, G); letter(ax, "c")
    bt = G0[2].subgridspec(1, 2, width_ratios=[1.75, 1], wspace=0.42); de = bt[0, 0].subgridspec(1, 2, wspace=0.1)   # d and e share the cell-type axis
    ax = fig.add_subplot(de[0, 0]); B.p_markers(ax, E); letter(ax, "d")
    ax2 = fig.add_subplot(de[0, 1], sharey=ax); p_ctsignal(ax2, DM); ax2.tick_params(labelleft=False); letter(ax2, "e")
    ax = fig.add_subplot(bt[0, 1]); p_cttime(ax, DM); letter(ax, "f")
    save(fig, "Fig3")


# ================================================================== Fig 4
def p_circle(ax, lax, G, cell):
    """as figs_p1.p_circle, but the rings START at 12 o'clock: there the rings run horizontally, and each ring's name is written on the ring's own line,
    right-aligned against the ring's first gene (same baseline, same angle); the opening is to the upper left"""
    from matplotlib.colors import ListedColormap
    fig = ax.figure; p = ax.get_position(); R = min(p.width * fig.get_figwidth(), p.height * fig.get_figheight()) * 36; u = R / 92.0   # radius of the axes in points
    up = G[G.direction == "up"].sort_values("mouse_log2fc", ascending=False); dn = G[G.direction == "down"].sort_values("mouse_log2fc")
    gap = int(0.012 * len(G)); top = int(0.25 * len(G)); N = len(G) + top + gap
    top0 = int(0.16 * len(G)); N0 = len(G) + top0 + gap                             # the gene names are chosen on the layout of the earlier versions, so the same genes stay named
    blocks = [(0, top0 // 2, up, UP), (len(up) + gap, top0 // 2 + len(up) + gap, dn, DOWN)]   # (first slot, first slot for the choice of names, genes, colour); clockwise from 12 o'clock
    ax.set_theta_zero_location("N"); ax.set_theta_direction(-1); ax.set_axis_off(); ax.set_ylim(0, R)
    hole, pitch, thick = 33.0 * u, 12.8 * u, 11.5 * u; rc0 = hole + 4 * pitch + 0.2 * u; rc1 = rc0 + 3.2 * u     # four species rings, then the thin cell-type ring
    cm = plt.get_cmap("RdBu_r").copy(); cm.set_bad("#E6E9ED")
    rings = [("mouse_log2fc", "Mouse", "mouse", 7.2 * u, "Mus"), ("rat_log2fc", "Rat", "rat", 6.8 * u, "Rattus"), ("macaque_log2fc", "Macaque", "macaque_mulatta", 9.2 * u, "Macaca"), ("human_log2fc", "Human", "human", 10.4 * u, "Homo")]
    keys = CTO; cmc = ListedColormap([CTC[k] for k in keys]); cmc.set_bad("#F3F5F7"); im = None
    for s0, s0n, Bk, c in blocks:
        th = 2 * np.pi * (s0 + np.arange(len(Bk) + 1)) / N
        for k, ring in enumerate(rings):
            im = ax.pcolormesh(th, [hole + k * pitch, hole + k * pitch + thick], np.ma.masked_invalid(Bk[ring[0]].to_numpy(float))[None, :], cmap=cm, vmin=-2, vmax=2, shading="flat", rasterized=True)
        v = np.array([keys.index(cell[g]) if cell.get(g) in keys else np.nan for g in Bk.gene.str.upper()], float)
        ax.pcolormesh(th, [rc0, rc1], np.ma.masked_invalid(v)[None, :], cmap=cmc, vmin=-0.5, vmax=len(keys) - 0.5, shading="flat", rasterized=True)
        ax.plot(np.linspace(th[0], th[-1], 240), np.full(240, hole - 2.8 * u), color=c, lw=1.1, solid_capstyle="butt")   # red arc = up half, blue arc = down half (as the counts in the centre)
        cand = Bk.assign(slot=np.arange(len(Bk)))[(Bk.tier == "four species") & (Bk.human_supported.astype(str) == "True")].sort_values("human_p"); used = []
        for _, r in cand.iterrows():
            d0 = 360 * (s0n + r.slot + 0.5) / N0
            if all(abs(d0 - u_) >= 3.4 for u_ in used) and len(used) < 18:
                used.append(d0); deg = 360 * (s0 + r.slot + 0.5) / N; t = np.deg2rad(deg); ax.plot([t, t], [rc1 + 0.7, rc1 + 3.2], color=MID, lw=0.4)
                ax.text(t, rc1 + 4.4, r.gene, rotation=(90 - deg) if deg <= 180 else (270 - deg), rotation_mode="anchor", ha="left" if deg <= 180 else "right", va="center", fontsize=6, style="italic", color=INK)
    for k, (_, lab_, key, hp, gen) in enumerate(rings):   # ring names: each on its own ring's line, flush against the ring's first gene
        rm = hole + k * pitch + thick / 2; icon(ax, key, (0, rm), hp, SP[gen][1], align=(1, 0.5), offset=(-33, 0))
        ax.annotate(lab_, (0, rm), xytext=(-3.5, 0), textcoords="offset points", ha="right", va="center", fontsize=6, fontweight="bold", color=SP[gen][1])
    ax.annotate("cell type", (0, (rc0 + rc1) / 2), xytext=(-3.5, 0), textcoords="offset points", ha="right", va="center", fontsize=6, color=ink_text(0))
    for txt, dy, kw in ((fc(V("Fig4a", "core genes", len(G), "meta_out/CORE_GENES_brain.csv rows")), 12.0, dict(fontsize=9, fontweight="bold")), ("core genes", 3.6, dict(fontsize=6)),
                        ("%s up" % fc(V("Fig4a", "core genes up", len(up), "CORE_GENES_brain direction")), -8.0, dict(fontsize=6, fontweight="bold", color=UP)), ("%s down" % fc(V("Fig4a", "core genes down", len(dn), "CORE_GENES_brain direction")), -15.6, dict(fontsize=6, fontweight="bold", color=DOWN))):
        ax.annotate(txt, (0, 0), xytext=(0, dy), textcoords="offset points", ha="center", va="center", **kw)
    ax.plot([np.arctan2(-10, -2.6), np.arctan2(10, -2.6)], [np.hypot(10, 2.6)] * 2, color=LIGHT, lw=0.6)
    lax.set_axis_off(); cax = lax.inset_axes([0.0, 0.62, 0.36, 0.115]); cb = lax.figure.colorbar(im, cax=cax, orientation="horizontal"); cb.outline.set_visible(False)
    cb.ax.tick_params(labelsize=6, length=1.5); cb.set_label("pooled log$_2$ fold change (cut at 2)", fontsize=6, labelpad=3, loc="left"); cb.ax.xaxis.set_label_position("top")
    lax.legend(handles=[Patch(facecolor=CTC[k], label=CTN[k]) for k in keys] + [Patch(facecolor="#E6E9ED", label="not measured")], loc="upper right", bbox_to_anchor=(1.0, 1.0), ncol=2, fontsize=5.8,
               columnspacing=0.9, handletextpad=0.3, handlelength=0.9, title="outer ring: marker gene of", title_fontsize=6, borderaxespad=0, alignment="left")


def p_cells(ax, E):
    TT = X.rd(E, "C_SC_TOP_CELL_TYPE.csv", index_col=0).rename(index=X.SHORT).sort_values("core up", ascending=False); y = np.arange(len(TT))
    ax.hlines(y, TT.min(axis=1), TT.max(axis=1), color=LIGHT, lw=1.0, zorder=1)
    for x_, y_ in zip(TT["all expressed genes"], y): ax.plot([x_, x_], [y_ - 0.3, y_ + 0.3], color=INK, lw=1.3, zorder=3)
    for c_, c in (("core down", DOWN), ("core up", UP)): ax.scatter(TT[c_], y, s=16, zorder=4, color=c, linewidths=0)
    ax.set_yticks(y); ax.set_yticklabels(TT.index, fontsize=5.8); ax.set_ylim(len(TT) - 0.5, -0.5); ax.set_xlim(0, None)
    ax.set_xlabel("Genes most highly expressed in the cell type (%)"); ax.set_title("Cells that make the core genes (exploratory)")
    ax.legend(handles=[Line2D([], [], marker="o", ls="", color=UP, ms=4, label="core genes up"), Line2D([], [], marker="o", ls="", color=DOWN, ms=4, label="core genes down"),
                       Line2D([], [], marker="|", ls="", color=INK, ms=6, mew=1.3, label="all expressed genes")], loc="upper right", bbox_to_anchor=(1.0, 1.0), handletextpad=0.2, borderaxespad=0.2)


def fig4(root):
    o = os.path.join(root, "meta_out"); G = T(o, "CORE_GENES_brain"); E = os.path.join(root, "explore6")
    mk = pd.read_csv(os.path.join(root, "meta", "MARKERS_McKenzie2018_BRETIGEA103_all.tsv"), sep="\t")
    gcol = [c for c in mk.columns if c.lower().startswith(("marker", "gene", "symbol"))][0]; ccol = [c for c in mk.columns if c.lower().startswith("cell")][0]
    short = {"mic": "myeloid", "end": "endothelial", "ast": "astrocyte", "neu": "neuronal", "oli": "oligodendrocyte", "opc": "opc"}
    cell = {str(g).upper(): short.get(str(c).lower()[:3], str(c).lower()) for g, c in zip(mk[gcol], mk[ccol])}
    fig = plt.figure(figsize=(W, 6.8)); G0 = fig.add_gridspec(2, 2, width_ratios=[1.12, 1.0], height_ratios=[1.62, 0.9], hspace=0.34, wspace=0.42, left=0.0, right=0.89, top=0.97, bottom=0.07)
    p = G0[0, 0].get_position(fig); S_ = 2.56; sw, sh = S_ / W, S_ / fig.get_figheight(); cx = 0.2215   # the circular map: rings in a 2.56 in square, gene names around it, colour keys below
    ax = fig.add_axes([cx - sw / 2, p.y1 - sh, sw, sh], projection="polar"); lax = fig.add_axes([cx - 0.2, p.y1 - sh - 0.14, 0.4, 0.078])
    p_circle(ax, lax, G, cell); letter(ax, "a")
    rt = G0[0, 1].subgridspec(2, 1, height_ratios=[1.18, 1.0], hspace=0.56)   # b has 13 rows of names: a little more height than c
    ax = fig.add_subplot(rt[0, 0]); X.p_tf(ax, E); letter(ax, "b")
    ax.legend(handles=[Line2D([], [], marker="o", ls="", color=SP[k][1], ms=4, label=SP[k][0]) for k in ("Mus", "Rattus", "Homo")], loc="lower right", bbox_to_anchor=(1.0, 0.0), ncol=3, handletextpad=0.2, columnspacing=1.2, borderaxespad=0.3)
    ax = fig.add_subplot(rt[1, 0]); X.p_progeny(ax, E); letter(ax, "c")
    bt = G0[1, :].subgridspec(1, 4, width_ratios=[0.34, 1.05, 0.3, 1], wspace=0.0)   # spacers hold the tick labels
    ax = fig.add_subplot(bt[0, 1]); p_cells(ax, E); letter(ax, "d")
    ax = fig.add_subplot(bt[0, 3]); X.p_decomp(ax, E); letter(ax, "e")
    save(fig, "Fig4")


# ================================================================== Fig 5
VERD = {"supported": ("#17616B", "white"), "interpretable": ("#17616B", "white"), "not supported": ("#5B7083", "white"), "not testable": ("#8A94A0", "white"), "not interpretable": ("#8A94A0", "white"),
        "partly testable": ("#8A94A0", "white"), "exploratory": ("white", INK)}   # every verdict is a solid block of the same size: a null result is not printed fainter than a positive one


def p_metareg(ax, M, d):
    """one coloured block per factor: marker area = number of datasets, estimate and interval written at the right"""
    m = M[(M.model == "brain") & M.beta_z.notna()]; y = 0.0; ticks, labs = [], []; nsig = ntot = 0; tr = ax.get_yaxis_transform()
    assert len(d) == int(m.n.iloc[0]), "the datasets of the meta-regression (%d) are not those of DATASET_CONCORDANCE (%d)" % (int(m.n.iloc[0]), len(d))
    def n_of(cov, lv): return int((d[cov].astype(str) == lv).sum())
    def nm(cov, lv): return "both sexes" if cov == "sex" and lv == "mixed" else lev(lv)
    ax.text(1.06, -1.15, "difference (95% CI)", transform=tr, fontsize=6, color=ink_text(0), va="center")
    for cov, ttl in [("species", "Species"), ("phase", "Time after stroke"), ("stroke_model", "Stroke model"), ("sex", "Sex"), ("age", "Age")]:
        mm = m[m.term.str.startswith(cov + ": ")]
        if not len(mm): continue
        mm = mm.assign(_k=[LVORD.index(t.split(": ", 1)[1].rsplit(" vs ", 1)[0]) if t.split(": ", 1)[1].rsplit(" vs ", 1)[0] in LVORD else 50 for t in mm.term]).sort_values("_k", kind="stable"); ref = mm.term.iloc[0].rsplit(" vs ", 1)[1]; gc = B._b_GRP[cov]
        ax.add_patch(FancyBboxPatch((-1.14, y - 0.55), 2.96, len(mm) + 1.0, transform=tr, boxstyle="round,pad=0,rounding_size=0.03", mutation_aspect=8, facecolor=B._b_mix(gc, 0.09), edgecolor="none", clip_on=False, zorder=-5)); ax.add_patch(Rectangle((-1.14, y - 0.55), 0.022, len(mm) + 1.0, transform=tr, facecolor=gc, edgecolor="none", clip_on=False, zorder=-4))
        hd = ax.text(-1.08, y, ttl, transform=tr, fontsize=7, fontweight="bold", color=gc, va="center"); ax.annotate("vs %s (%d)" % (nm(cov, ref), n_of(cov, ref)), (1, 0.5), xycoords=hd, xytext=(4, 0), textcoords="offset points", fontsize=6, color=ink_text(0), va="center"); ax.plot([0, 0], [y + 0.5, y + len(mm) + 0.4], color=MID, lw=0.7, zorder=1); y += 1
        for _, r in mm.iterrows():
            lv = r.term.split(": ", 1)[1].rsplit(" vs ", 1)[0]; c = col(lv) if cov == "species" else gc; sig = not (r.ci_lo <= 0 <= r.ci_hi); nsig += sig; ntot += 1; n_ = n_of(cov, lv)
            ax.plot([r.ci_lo, r.ci_hi], [y, y], color=c, lw=2.6, alpha=0.32, solid_capstyle="round"); ax.scatter(r.beta_z, y, s=14 + 3.6 * n_ ** 0.75, facecolor=c if sig else "white", edgecolor=c, linewidths=1.2, zorder=4); ticks.append(y); labs.append("%s (%d)" % (nm(cov, lv), n_))
            ax.text(1.06, y, num("%+.2f (%.2f to %.2f)", r.beta_z, r.ci_lo, r.ci_hi), transform=tr, fontsize=6, va="center", fontweight="bold" if sig else "normal"); y += 1
        y += 0.55
    lim = max(0.4, 1.06 * float(np.nanmax(np.abs(m[m.term.str.split(":").str[0].isin(["species", "phase", "stroke_model", "sex", "age"])][["ci_lo", "ci_hi"]].to_numpy()))))
    ax.set_xlim(-lim, lim); ax.set_ylim(y - 0.75, -0.75); ax.set_yticks(ticks); ax.set_yticklabels(labs, fontsize=6.3); ax.tick_params(axis="y", length=0); ax.spines["left"].set_visible(False)
    ax.set_xlabel("Lower agreement  ←  with human brain  →  higher agreement\n(change in Fisher z)")
    title(ax, "Study factors and agreement with human brain")
    V("Fig5a", "factor levels whose interval excludes 0 / all", "%d / %d" % (nsig, ntot), "meta_out/METAREG.csv model brain, ci_lo, ci_hi of species, phase, stroke_model, sex, age"); V("Fig5a", "datasets", len(d), "METAREG n = DATASET_CONCORDANCE brain, one row per accession")


def p_models(ax, d):
    """rain cloud per stroke model: half violin (density), box (quartiles, white dot = median) and one dot per dataset"""
    rng = np.random.default_rng(1); med = d.groupby("stroke_model").rho.median().sort_values(ascending=False); order = list(med.index); tr = ax.get_yaxis_transform(); pal = LinearSegmentedColormap.from_list("m", ["#1F6F78", "#6FA8A0", "#B9C9A8", "#E3B778", "#C9705A"])
    xs = np.linspace(d.rho.min() - 0.25, d.rho.max() + 0.25, 300)
    for k, mc in enumerate(order):
        v = d[d.stroke_model == mc]; q = v.rho.dropna().to_numpy(); c = pal(k / max(1, len(order) - 1))
        if len(q) >= 5: den = stats.gaussian_kde(q)(xs); den = den / den.max() * 0.42; ax.fill_between(xs, k - 0.06 - den, k - 0.06, where=den > 0.008, color=c, alpha=0.55, lw=0, zorder=1)
        ax.scatter(q, k + 0.22 + rng.uniform(-0.09, 0.09, len(q)), s=8, c=[col(x) for x in v[v.rho.notna()].species], linewidths=0.25, edgecolors="white", zorder=3)
        ax.plot(np.percentile(q, [25, 75]), [k, k], color=c, lw=4.2, solid_capstyle="round", zorder=2); ax.scatter(np.median(q), k, s=13, facecolor="white", edgecolor=INK, linewidths=0.8, zorder=4)
        ax.text(1.03, k, num("%.2f", V("Fig5b", "median r, %s" % lev(mc), med[mc], "meta_out/DATASET_CONCORDANCE.csv brain, one row per accession, median rho by stroke_model")), transform=tr, va="center", fontsize=6.5, fontweight="bold")
    ax.text(1.03, -0.72, "median", transform=tr, va="center", fontsize=6, color=ink_text(0))
    zero(ax); ax.set_yticks(range(len(order))); ax.set_yticklabels(["%s (%d)" % (lev(mc), (d.stroke_model == mc).sum()) for mc in order], fontsize=6.3); ax.set_ylim(len(order) - 0.45, -0.75); ax.tick_params(axis="y", length=0); ax.spines["left"].set_visible(False)
    ax.set_xlabel("Agreement of each dataset with human brain (r)")
    ax.legend(handles=[Line2D([], [], marker="o", ls="", color=SP[g][1], ms=3.8, label=SP[g][0].lower()) for g in ("Mus", "Rattus", "Macaca")], loc="upper left", bbox_to_anchor=(-0.02, -0.115), ncol=3, handletextpad=0.1, columnspacing=0.9, borderaxespad=0)
    title(ax, "Agreement by stroke model")


def p_phase(ax, P):
    for xx in (0, 1): ax.axvline(xx, color=LIGHT, lw=0.5, zorder=-1)
    for k, r in P.iterrows():
        c = col(r.tested); sig = not (r.ci_lo <= 0 <= r.ci_hi); pt = (1, r.mean_rho_matched)
        ax.plot([0, 1], [r.mean_rho_mismatched, r.mean_rho_matched], color=c, lw=1.8, solid_capstyle="round", zorder=2); mark(ax, 1, r.mean_rho_matched, c, sig, ms=4.6)
        ax.annotate("%s (%d datasets)" % (name(r.tested), r.k_tested), pt, xytext=(6, 3.6), textcoords="offset points", ha="left", va="center", fontsize=6, fontweight="bold", color=c)
        ax.annotate(num("%+.2f (%.2f to %.2f)", r.mean_diff_z, r.ci_lo, r.ci_hi), pt, xytext=(6, -3.8), textcoords="offset points", ha="left", va="center", fontsize=6)
        V("Fig5c", "same minus different phase, %s" % name(r.tested), "%+.2f (%.2f to %.2f)" % (r.mean_diff_z, r.ci_lo, r.ci_hi), "meta_out/PHASE_MATCH_RODENT.csv mean_diff_z, ci_lo, ci_hi")
    ax.set_xlim(-0.35, 1.25); ax.set_ylim(P.mean_rho_mismatched.min() - 0.035, P.mean_rho_matched.max() + 0.04); ax.set_xticks([0, 1]); ax.set_xticklabels(["different\nphase", "same\nphase"], fontsize=6)
    ax.tick_params(axis="x", length=0); ax.set_ylabel("Agreement between\nmouse and rat (r)")
    up = bool((P.ci_lo > 0).all())
    title(ax, "Mouse and rat agree better at the\nsame time after stroke" if up else "Time after stroke and agreement\nbetween mouse and rat")


def p_h1(ax, H):
    h = H[H.boot_lo.notna() & H.animal.astype(str).str.endswith("all") & (H.panel_top_n == 50)]; h = h.assign(_k=[SPO.index(parts(a)[0]) for a in h.animal]).sort_values("_k").reset_index(drop=True); tr = ax.get_yaxis_transform()
    for k, r in h.iterrows():
        ax.plot([r.rho_neuronal, r.rho_myeloid], [k, k], color=MID, lw=0.8, zorder=1); vbar(ax, r.rho_myeloid, k, CTC["myeloid"], h=0.3, lw=2.4); vbar(ax, r.rho_neuronal, k, CTC["neuronal"], h=0.3, lw=2.4)
        sig = not (r.boot_lo <= 0 <= r.boot_hi); ax.plot(1.09, k, "o", transform=tr, mfc=INK if sig else "white", mec=INK, mew=0.9, ms=4.0, clip_on=False)
        ax.text(1.2, k, num("%+.2f (%.2f to %.2f)", r.delta, r.boot_lo, r.boot_hi), transform=tr, va="center", fontsize=6)
        V("Fig5d", "myeloid minus neuronal, %s" % r.animal, "%+.2f (%.2f to %.2f)" % (r.delta, r.boot_lo, r.boot_hi), "meta_out/H1_SECONDARY.csv delta, boot_lo, boot_hi (top 50 markers, all phases)")
    ax.text(1.04, -0.85, "difference (95% interval)", transform=tr, va="center", fontsize=6, color=ink_text(0), style="italic")
    zero(ax); ax.set_yticks(range(len(h))); ax.set_yticklabels([SP[genus(a)][0] + ("" if ro == "confirmatory" else "*") for a, ro in zip(h.animal, h.role)], fontsize=6); ax.set_ylim(len(h) - 0.5, -1.3); ax.tick_params(axis="y", length=0)
    for t, a in zip(ax.get_yticklabels(), h.animal): t.set_color(col(a)); t.set_fontweight("bold")
    ax.set_xlabel("Agreement with human (r)")
    ax.legend(handles=[Line2D([], [], marker="|", ls="", color=CTC["myeloid"], ms=7, mew=2.4, label="myeloid marker genes"), Line2D([], [], marker="|", ls="", color=CTC["neuronal"], ms=7, mew=2.4, label="neuronal marker genes")],
              loc="upper left", bbox_to_anchor=(-0.3, -0.42), ncol=2, handletextpad=0.2, columnspacing=1.0, borderaxespad=0, title="* descriptive only (not a registered test)" if (h.role != "confirmatory").any() else None, alignment="left")
    conf = h[h.role == "confirmatory"]; ns = int((conf.boot_lo > 0).sum())
    title(ax, "Immune and neuronal genes:\nagreement with human"); V("Fig5d", "rodent intervals above 0 / all", "%d / %d" % (ns, len(conf)), "H1_SECONDARY")


def fig5(root):
    o = os.path.join(root, "meta_out"); M = T(o, "METAREG"); DC = T(o, "DATASET_CONCORDANCE"); P = T(o, "PHASE_MATCH_RODENT").reset_index(drop=True); H = T(o, "H1_SECONDARY")
    d = DC[DC.tissue == "brain"].sort_values(["n", "contrast"], ascending=[False, True]).drop_duplicates("accession")   # = metareg_p1.one_per_dataset
    fig = plt.figure(figsize=(W, 8.2))
    ax = ax_in(fig, 1.5, 0.4, 1.2, 5.0); p_metareg(ax, M, d); letter(ax, "a")
    ax = ax_in(fig, 5.0, 0.4, 1.62, 4.75); p_models(ax, d); letter(ax, "b")
    ax = ax_in(fig, 0.72, 6.5, 1.35, 1.2); p_phase(ax, P); letter(ax, "c")
    ax = ax_in(fig, 4.35, 6.5, 1.4, 0.95); p_h1(ax, H); letter(ax, "d")
    save(fig, "Fig5")


# ================================================================== Fig 6
DIRC = [("up", "up in both", B._b_D[0]), ("down", "down in both", B._b_D[1]), ("opp", "opposite directions", B._b_D[2]), ("na", "not measured in both", "#E4E8EC")]
TCLASS = [("GABA-A receptors", "GABR"), ("Phosphodiesterases, adenosine receptors", "PDE|ADORA"), ("Tubulin", "TUB"), ("Calcium channels", "CACNA"), ("Glutamate receptors", "GRI"), ("Guanylate cyclase (nitric oxide)", "GUCY"), ("Opioid receptors", "OPR"),
          ("Growth factor and hormone receptors", "EPOR|LHCGR|CSF3R|FGFR"), ("Metabolic targets", "ABCC8|KCNJ11|GLP1R|INSR|HMGCR"), ("Serotonin system", "SLC6A4|HTR"), ("Other proteins", "ICAM1|PPIA|NR3C2")]   # target class from the gene symbol


def p_drugmap(ax, F, TG, SC):
    """b: the failed agents grouped by what they act on; one bar per target class, length = number of target genes, colour = direction in mouse and human brain"""
    t = TG.set_index("gene"); order = [k for k, _, _ in DIRC]
    def kind(g):
        x, y = (t.loc[g, "Mus_musculus_log2fc"], t.loc[g, "Homo_sapiens_log2fc"]) if g in t.index else (np.nan, np.nan)
        return "na" if not (np.isfinite(x) and np.isfinite(y)) else "opp" if np.sign(x) != np.sign(y) else "up" if y > 0 else "down"
    Q = F[(F.label_status == "agreed") & (F.targets_db_union != "") & F.label_final.isin(["no_benefit", "harm"])]; ag = {re.split(r" \(| / ", a)[0]: {g for g in x.split(";") if g} for a, x in zip(Q.agent, Q.targets_db_union)}; allf = set().union(*ag.values())
    rows = [(n_, sorted(g for g in allf if re.match(rx, g)), rx) for n_, rx in TCLASS]; assert sorted(g for _, gs, _ in rows for g in gs) == sorted(allf), "a target gene without a class: %s" % (allf - {g for _, gs, _ in rows for g in gs})
    rows = [x for x in rows if x[1]]; rows = sorted(rows[:-1], key=lambda x: -len(x[1])) + rows[-1:]; short = {"basic fibroblast growth factor": "bFGF", "ntx™ 265: rhcg then repo": "NTx-265", "statins, early vs delayed": "statins", "glyceryl trinitrate": "glyceryl trinitrate"}; top = max(len(x[1]) for x in rows)
    for y, (n_, gs, rx) in enumerate(rows):
        who = sorted({short.get(a.lower(), a) for a, x in ag.items() if x & set(gs)}, key=str.lower); ax.text(-0.35, y - 0.17, n_, ha="right", va="center", fontsize=6.5, fontweight="bold"); ax.text(-0.35, y + 0.21, ", ".join(who), ha="right", va="center", fontsize=6, color=ink_text(0)); x0 = 0
        ks = [kind(g) for g in gs]
        for k, l, c in DIRC:
            v = ks.count(k)
            if v: ax.barh(y, v, left=x0, height=0.5, color=c, edgecolor="white", linewidth=0.8); ax.text(x0 + v / 2, y, str(v), ha="center", va="center", fontsize=6, color=INK if k == "na" else "white", gid="inmark"); x0 += v
        V("Fig6b", "%s: up / down / opposite / not measured" % n_, "%d / %d / %d / %d" % tuple(ks.count(k) for k in order), "meta/H4_FINAL.csv targets x meta_out/H4_TARGET_GENES.csv signs")
    ax.set_ylim(len(rows) - 0.4, -0.6); ax.set_xlim(0, top * 1.04); ax.set_yticks([]); ax.spines["left"].set_visible(False); ax.set_xlabel("Number of target genes")
    ax.legend(handles=[Patch(facecolor=c, label=l) for _, l, c in DIRC], loc="lower right", bbox_to_anchor=(1.0, 0.03), ncol=1, handlelength=0.9, handleheight=0.8, handletextpad=0.4, borderaxespad=0, title="Change after stroke in\nmouse and human brain", alignment="left")
    prim = SC[SC.primary_display.astype(str) == "True"].set_index("animal").loc["Mus_musculus__brain__all"]; kk = [kind(g) for g in allf]; meas = sum(k != "na" for k in kk); same = sum(k in ("up", "down") for k in kk)
    assert len(Q) == int(prim.n_agents_with_targets) and len(allf) == int(prim.n_targets_listed) and meas == int(prim.n_in_set), "the agents and targets drawn are not those of the primary H4 definition in H4_SPEC"
    q = t.reindex(sorted(allf))[["Mus_musculus_log2fc", "Homo_sapiens_log2fc"]].dropna(); assert abs(stats.spearmanr(q.iloc[:, 0], q.iloc[:, 1])[0] - prim.spearman_in_set) < 0.005, "the target genes drawn do not give the r of H4_SPEC"
    title(ax, "What the %d failed drugs act on, and how their\ntarget genes change (%d of %d: same direction)" % (V("Fig6b", "failed agents with a database target", len(Q), "H4_FINAL"), V("Fig6b", "same direction in mouse and human", same, "H4_TARGET_GENES"), V("Fig6b", "measured in mouse and human", meas, "H4_TARGET_GENES")))


def fig6(root):
    o = os.path.join(root, "meta_out"); SC = T(o, "H4_SPEC"); ND = T(o, "H4_NULL_DRAWS"); TG = T(o, "H4_TARGET_GENES"); DC = T(o, "DATASET_CONCORDANCE")
    F = pd.read_csv(os.path.join(root, "meta", "H4_FINAL.csv"), dtype=str).fillna(""); AN = ["Mus_musculus__brain__all", "Rattus_norvegicus__brain__all"]; _b_D, _b_mix, _b_ink = B._b_D, B._b_mix, B._b_ink
    fig = plt.figure(figsize=(W, 7.75))

    # a: trial outcomes
    ax = ax_in(fig, 1.2, 0.58, 0.72, 1.0); cnts = F.label_final.value_counts(); assert set(cnts.index) <= {k for k, _, _ in B.OUTC}, "an outcome label without a colour: %s" % sorted(set(cnts.index))
    for k, (key, lab, c) in enumerate(B.OUTC):
        v = int(cnts.get(key, 0)); ax.barh(k, v, color=c, height=0.66); ax.text(v + 1.5, k, str(V("Fig6a", "agents: " + lab, v, "meta/H4_FINAL.csv label_final")), va="center", fontsize=6)
    ax.set_yticks(range(len(B.OUTC))); ax.set_yticklabels([lab for _, lab, _ in B.OUTC], fontsize=6); ax.set_ylim(len(B.OUTC) - 0.5, -0.5); ax.set_xlim(0, max(cnts) * 1.3)
    ax.set_xlabel("Agents"); ax.spines["left"].set_visible(False); ax.tick_params(axis="y", length=0)
    title(ax, "%d agents tested in patients:\n%d failed (no benefit or harm)" % (V("Fig6a", "agents", len(F), "H4_FINAL rows"), V("Fig6a", "failed agents", int(F.label_final.isin(["no_benefit", "harm"]).sum()), "H4_FINAL label_final"))); letter(ax, "a")

    # b: the drug-target map
    ax = ax_in(fig, 4.75, 0.58, 2.25, 3.35); p_drugmap(ax, F, TG, SC); letter(ax, "b")

    # c: the registered test, primary definition: targets against random gene sets of the same size
    prim = SC[SC.primary_display.astype(str) == "True"].set_index("animal"); axc = None; nd = int(ND.groupby("animal").size().iloc[0])
    for i, k in enumerate(AN):
        ax = ax_in(fig, 0.3, 2.72 + 0.72 * i, 1.62, 0.64, sharex=axc); axc = axc or ax; r = prim.loc[k]; c = col(k)
        hv, _, _ = ax.hist(ND.rho[ND.animal == k], bins=40, color=LIGHT, edgecolor="none"); ax.axvline(r.spearman_in_set, color=c, lw=1.6)
        ax.set_yticks([]); ax.spines["left"].set_visible(False); ax.set_ylim(0, hv.max() * 3.0)   # head room so the text stays clear of the bars
        ax.text(0.02, 0.97, name(parts(k)[0]), transform=ax.transAxes, va="top", fontsize=6.5, fontweight="bold", color=c)
        ax.text(0.02, 0.77, num("targets r = %.2f\nrandom sets %.2f\np (lower) = %.2f", V("Fig6c", "targets r, %s" % name(parts(k)[0]), r.spearman_in_set, "meta_out/H4_SPEC.csv primary definition spearman_in_set"),
                                V("Fig6c", "random sets, mean r", r.null_mean, "H4_SPEC null_mean"), V("Fig6c", "one-sided p", r.p_lower, "H4_SPEC p_lower")), transform=ax.transAxes, va="top", fontsize=6, linespacing=1.2)
        if i == 0:
            plt.setp(ax.get_xticklabels(), visible=False); letter(ax, "c"); less = int((prim.p_lower < ALPHA).sum())
            title(ax, "Do targets of failed agents agree\nless than random genes (H4)?\n%s" % ("No, in neither rodent" if less == 0 else "Yes, in %d of %d rodents" % (less, len(prim))))
        else: ax.set_xlabel("Agreement with human brain (r)\nof the target genes (line) and of\n%s random gene sets (grey)" % fc(nd), loc="left")

    # d: the same test under every definition of the drug list, as the place of the targets among the random sets (percentile); H4 predicts the far left
    YB = 5.05; ax = ax_in(fig, 1.92, YB, 0.86, 2.1); specs = list(dict.fromkeys(SC.spec)); labs = []; nsup = 0; nfail = 0
    ax.axvspan(0, ALPHA * 100, color="#F3C9C0", zorder=-2, lw=0)
    for k, sp in enumerate(specs):
        descr = sp.startswith("positive"); sup = False; yk = k + (0.45 if descr else 0); pc = []
        for a in AN: r = SC[(SC.spec == sp) & (SC.animal == a)].iloc[0]; pc.append(float(r.p_lower) * 100); sup |= bool(r.p_lower < ALPHA); V("Fig6d", "percentile, %s, %s" % (sp[:50], name(parts(a)[0])), round(pc[-1], 1), "meta_out/H4_SPEC.csv p_lower x 100")
        ax.plot([0, 100], [yk, yk], color="#E9EDF0", lw=7, solid_capstyle="round", zorder=0)
        for a, p_, dy in zip(AN, pc, (-0.14, 0.14)): ax.scatter(p_, yk + dy, s=22, color=col(a), edgecolors="white", linewidths=0.7, zorder=3)
        labs.append("%s (%d)" % (B.H4SHORT[k] if k < len(B.H4SHORT) else sp, int(SC[SC.spec == sp].n_in_set.max())))
        if not descr: nsup += sup; nfail += 1
    yy = [k + (0.45 if sp.startswith("positive") else 0) for k, sp in enumerate(specs)]
    ax.set_yticks(yy); ax.set_yticklabels(labs, fontsize=6); ax.set_ylim(max(yy) + 0.6, -0.6); ax.tick_params(axis="y", length=0); ax.spines["left"].set_visible(False); ax.set_xlim(-4, 104); ax.set_xticks([0, 50, 100])
    ax.set_xlabel("Rank of the drug targets among random\ngene sets (percentile of r); red: where\nH4 predicts them (below %g)" % (ALPHA * 100), loc="right")
    ax.legend(handles=[Line2D([], [], marker="o", ls="", color=col(a), ms=4.4, label=name(parts(a)[0]).lower()) for a in AN], loc="upper left", bbox_to_anchor=(-1.75, -0.06), ncol=1, handletextpad=0.1, borderaxespad=0)
    title(ax, "Same result in every definition\nof the drug list" if nsup == 0 else "Drug targets in %d definitions:\n%d support H4" % (nfail, nsup)); V("Fig6d", "definitions that support H4 / all", "%d / %d" % (nsup, nfail), "H4_SPEC p_lower < %g in mouse or rat" % ALPHA); letter(ax, "d")

    # e: every target gene, mouse against human
    ax = ax_in(fig, 3.52, YB, 1.48, 2.1); x, y = TG.Mus_musculus_log2fc, TG.Homo_sapiens_log2fc; fl = (TG.outcome_class == "failed") & x.notna() & y.notna()
    lx, ly = float(np.nanmax(np.abs(x[fl]))) * 1.12, float(np.nanmax(np.abs(y[fl]))) * 1.15; conc = np.sign(x) == np.sign(y)
    cats = [("failed agent, up in both", fl & conc & (y > 0), _b_D[0]), ("failed agent, down in both", fl & conc & ~(y > 0), _b_D[1]), ("failed agent, opposite directions", fl & ~conc, _b_D[2])]
    ax.fill_between([0, lx], 0, ly, color=_b_mix(_b_D[0], 0.09), zorder=-1, lw=0); ax.fill_between([-lx, 0], -ly, 0, color=_b_mix(_b_D[1], 0.09), zorder=-1, lw=0); ax.scatter(x[~fl], y[~fl], s=7, color=LIGHT, linewidths=0)
    for _, k_, c_ in cats[::-1]: ax.scatter(x[k_], y[k_], s=12, color=c_, linewidths=0.3, edgecolors="white", alpha=0.9)
    zero(ax); zero(ax, False); ax.set_xlim(-lx, lx); ax.set_ylim(-ly, ly); same = int((np.sign(x[fl]) == np.sign(y[fl])).sum())
    lab = TG[fl].assign(a=lambda q: q.Mus_musculus_log2fc.abs()).sort_values("a", ascending=False).head(9)   # the 9 failed-agent targets with the largest mouse change
    POS = {"ITGAM": (4, -6, "left"), "TUBA1C": (0, -8, "center"), "TUBB6": (4, 5, "right"), "ICAM1": (2, 4, "right")}   # labels of rising genes sit next to their point (points: x, y offset); default: above
    for r_ in lab[lab.Mus_musculus_log2fc > 0].itertuples(): o_ = POS.get(r_.gene, (0, 4, "center")); ax.annotate(r_.gene, (r_.Mus_musculus_log2fc, r_.Homo_sapiens_log2fc), xytext=o_[:2], textcoords="offset points", ha=o_[2], fontsize=6, style="italic", color=INK)
    for side, xt, ha, st in ((lab.Mus_musculus_log2fc < 0, -0.96 * lx, "left", None),):
        q = lab[side]; B.column_labels(ax, q[["Mus_musculus_log2fc", "Homo_sapiens_log2fc"]].to_numpy(float), list(q.gene), xt, ha, start=st, fontsize=6, style="italic", color=INK)
    ax.set_xlabel("Mouse brain, pooled log$_2$ fold change"); ax.set_ylabel("Human brain, pooled log$_2$ fold change")
    ax.legend(handles=[Line2D([], [], marker="o", ls="", color=c_, ms=3.8, label=l_) for l_, _, c_ in cats] + [Line2D([], [], marker="o", ls="", color=LIGHT, ms=3.6, label="another tested agent")],
              loc="upper left", bbox_to_anchor=(-0.22, -0.2), ncol=2, columnspacing=0.8, handletextpad=0.2, borderaxespad=0, labelspacing=0.3)
    title(ax, "%d of %d targets of failed\nagents move the same way\nin mouse and human brain" % (V("Fig6e", "targets of failed agents, same direction", same, "meta_out/H4_TARGET_GENES.csv outcome_class failed, signs of mouse and human log2fc"), V("Fig6e", "targets of failed agents, measured", int(fl.sum()), "H4_TARGET_GENES"))); letter(ax, "e")

    # f: model and time
    ax = ax_in(fig, 6.02, YB, 1.02, 1.9); b = DC[DC.tissue == "brain"].sort_values(["n", "contrast"], ascending=[False, True]).drop_duplicates(["accession", "phase"])
    cols = ["acute", "subacute", "chronic", "unknown"]; med = b.pivot_table(index="stroke_model", columns="phase", values="rho", aggfunc="median").reindex(columns=cols)
    cnt = b.pivot_table(index="stroke_model", columns="phase", values="rho", aggfunc="count").reindex(columns=cols).fillna(0)
    order = list(cnt.sum(axis=1).sort_values(ascending=False).index); med, cnt = med.loc[order], cnt.loc[order]
    cm = LinearSegmentedColormap.from_list("b_rose_plum", B._b_E); cm.set_bad("white"); im = ax.imshow(np.ma.masked_invalid(med.to_numpy(float)), cmap=cm, vmin=0, vmax=0.4, aspect="auto")
    for i in range(len(order)):
        for j in range(len(cols)):
            n_ = int(cnt.iloc[i, j])
            if n_: v = med.iloc[i, j]; ax.text(j, i, num("%.2f\n(%d)", v, n_), ha="center", va="center", fontsize=6, linespacing=1.2, color=_b_ink(cm(min(max(v / 0.4, 0.0), 1.0))), alpha=1.0, gid="inmark")
    ax.set_xticks(range(len(cols))); ax.set_xticklabels(["acute", "subacute", "chronic", "not stated"], fontsize=6, rotation=35, ha="right", rotation_mode="anchor"); ax.set_yticks(range(len(order))); ax.set_yticklabels([lev(m).replace("other (vasoconstrictor, L-NIO)", "vasoconstrictor (L-NIO)") for m in order], fontsize=6)
    ax.set_xticks(np.arange(-0.5, len(cols), 1), minor=True); ax.set_yticks(np.arange(-0.5, len(order), 1), minor=True); ax.grid(which="minor", color="white", lw=1.8); ax.tick_params(which="both", length=0)
    for sname in ax.spines.values(): sname.set_visible(False)
    ax.set_xlabel("Time after stroke (cell: median r,\nnumber of datasets)", loc="right"); cax = ax.inset_axes([0.0, -0.42, 1.0, 0.03]); cb = fig.colorbar(im, cax=cax, orientation="horizontal", ticks=[0, 0.2, 0.4]); cb.outline.set_visible(False)
    cb.ax.tick_params(labelsize=6, length=1.5, pad=1.5); cb.set_label("median agreement with human brain (r)", fontsize=6, labelpad=2, loc="right")
    big = med.where(cnt >= 3).to_numpy(float)
    title(ax, num("Stroke model and time:\nmedian r %.2f to %.2f\n(cells with 3 or more datasets)", V("Fig6f", "lowest median r, cells with >= 3 datasets", np.nanmin(big), "meta_out/DATASET_CONCORDANCE.csv brain, one row per accession and phase"), V("Fig6f", "highest median r", np.nanmax(big), "DATASET_CONCORDANCE"))); letter(ax, "f")
    save(fig, "Fig6")


FIGS = {"1": fig1, "2": fig2, "3": fig3, "4": fig4, "5": fig5, "6": fig6}


def main():
    global OUT, A3
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0]); ap.add_argument("root"); ap.add_argument("outdir"); ap.add_argument("--amend3", default=None); ap.add_argument("--only", nargs="*", default=None)
    a = ap.parse_args(); OUT = os.path.abspath(a.outdir); os.makedirs(OUT, exist_ok=True); root = os.path.abspath(a.root)
    assert not os.path.commonpath([OUT, root]) == root, "outdir must not be inside the analysis root (nothing is written there)"
    A3 = a.amend3 or os.path.join(root, "amend3_out"); A3 = A3 if os.path.isdir(A3) else None
    B.setup(); B.ROOT = root
    for k in (a.only or sorted(FIGS)): FIGS[k](root)
    pd.DataFrame(NUMS, columns=["figure", "what", "value_drawn", "source"]).to_csv(os.path.join(OUT, "NUMBERS-CHECK.tsv" if not a.only else "NUMBERS-CHECK-partial.tsv"), sep="\t", index=False)
    print("\nsummary (figure: width x height mm, layout issues)")
    for k in sorted(SIZES):
        w, h = SIZES[k]; print("  %-8s %.0f x %.1f mm  %s  issues %d  smallest text %.1f pt" % (k, w, h, "ok" if h <= MAXH and w <= 180.01 else "TOO LARGE", ISSUES.get(k, 0), MINFONT.get(k, MINFONT.get(k + "bf", float("nan")))))
    bad = [k for k in SIZES if SIZES[k][1] > MAXH or ISSUES.get(k, 0)]
    print("numbers logged: %d -> NUMBERS-CHECK.tsv%s" % (len(NUMS), "" if not bad else "   CHECK: " + ", ".join(bad)))


if __name__ == "__main__":
    main()
