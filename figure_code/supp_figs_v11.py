"""Paper 1, the ten supplementary figures from one result folder.   python supp_figs_v11.py <root> <out>
S1 quality control, S2-S6 figs_supp_p1.py, S7 figs_explore6_p1.py, S8 study flow (this file), S9 = core genes + network and cells (two earlier figures joined), S10 Amendment 3 (figs_amend3_p1.py)"""
import os, sys, json
import numpy as np, pandas as pd
sys.path.insert(0, os.path.abspath(sys.argv[1])); import figs_supp_p1 as SUP; from figs_supp_p1 import *


def s8(root):   # study flow: records -> datasets -> comparisons (PRISMA 2020 style) and where every analysed comparison goes
    from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Rectangle
    K = json.load(open(os.path.join(root, "flow", "FLOW.json")))
    A = pd.read_csv(os.path.join(root, "meta", "ANALYSIS_SET.csv")); A = A[A.tissue_class.isin(["brain", "blood"])]
    DE = pd.read_csv(os.path.join(root, "de", "DE_INDEX.csv")); DE = DE[DE.status == "ok"]
    UC = pd.read_csv(os.path.join(root, "meta_out", "USED_CONTRASTS.csv"))
    nD, cD = DE.accession.nunique(), len(DE); assert (nD, cD) == (K["analysed_datasets"], K["analysed_comparisons"]), "FLOW.json and DE_INDEX.csv differ"
    D = DE.assign(sp=[genus(x) for x in DE.species], tissue=DE.contrast.map(A.set_index("contrast_id").tissue_class),
                  ph=DE.contrast.map(A.set_index("contrast_id").phase).replace({"unknown": "not stated"}), pool=np.where(DE.contrast.isin(set(UC.contrast)), "pooled", "not pooled"))
    byg = D.groupby("sp").size(); dsg = D.groupby("sp").accession.nunique()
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
    SH = {"another disease": "Another disease or no stroke model", "no usable": "No usable comparator or < 2 samples per group", "in vitro": "In vitro only", "tissue other": "Tissue other than brain or blood", "data that were": "Not mRNA expression data",
          "haemorrhagic": "Haemorrhagic stroke, SAH or venous thrombosis", "global": "Global or neonatal ischaemia, hypoperfusion", "another organism": "Another organism", "SuperSeries": "SuperSeries or copy of another record", "other (see": "Other reasons (Supplementary Table S11)", "data not": "Data not public"}
    ex = sorted(((next(v for k, v in SH.items() if r.startswith(k)), n) for r, n in K["reasons"].items()), key=lambda t: (t[0].startswith("Other"), -t[1])); assert sum(n for _, n in ex) == K["excluded"]; mx = max(n for _, n in ex)
    el = K["unique"] - K["excluded"]; assert el == K["other_layers"] + K["not_analysed"] + K["sensitivity_only"] + K["unresolved"] + K["with_comparison"] and K["with_comparison"] - K["removed_datasets"] == nD
    I = box(xL, 0.04, xM + wM - xL, [("Records identified: %s" % f(K["records_databases"] + K["records_mining"]), 8, True, None), ("Database searches: %s (GEO 922, ArrayExpress 65)" % f(K["records_databases"]), 6, False, None),
                                     ("Full-text mining of 5,009 stroke papers: %s accessions (GEO 616, other archives 241)" % f(K["records_mining"]), 6, False, None), ("%d accessions found by both routes counted once" % K["duplicates"], 6, False, MID)], fc=SL[0], ec="none")
    S1 = box(xM, 0.95, wM, [("Records screened", 6.5, False, None), (f(K["unique"]), 9, True, None), ("title, summary and sample labels", 5.5, False, ARW)], fc=SL[1], ec="none")
    X1 = box(xR, 0.78, wR, [("Records excluded: %s" % f(K["excluded"]), 6.5, True, None)] + [((r, f(n), n / mx), 5.5, False, None) for r, n in ex])
    S2 = box(xL, 0.95, wL, [("Second screening, blinded", 6.5, True, None), ("by another author", 5.5, False, MID), (("Records screened again", f(K["second_screened"])), 5.5, False, None), (("Disagreements and unsure cases re-read", f(K["open_cases"])), 5.5, False, None),
                            (("Datasets added by the checks", f(K["added_by_checks"])), 5.5, False, None)], ec=MID, ls=(0, (3, 2)), align="left")
    E1 = box(xM, 2.28, wM, [("Records eligible", 6.5, False, None), (f(el), 9, True, None), ("%s transcriptomic" % f(el - K["other_layers"]), 5.5, False, ARW)], fc=SL[2], ec="none")
    X2 = box(xR, 2.28, wR, [("Other molecular layers: %s" % f(K["other_layers"]), 6.5, True, None), ("kept for a later analysis", 5.5, False, MID)])
    E2 = box(xL, 2.28, wL, [("Eligible but not analysed", 6.5, False, None), (f(K["not_analysed"]), 9, True, None), ("%d with raw reads only (Table S17)" % K["not_analysed_data"]["raw reads"], 5.5, False, MID), ("+ %d records unresolved" % K["unresolved"], 5.5, False, MID), ("+ %d human blood dataset: sensitivity analysis" % K["sensitivity_only"], 5.5, False, MID)])
    N1 = box(xM, 3.0, wM, [("With a valid comparison", 6.5, False, None), ("%s datasets, %s comparisons" % (f(K["with_comparison"]), f(K["analysed_comparisons"] + K["removed_comparisons"])), 8, True, None), ("stroke vs control, \u2265 2 samples per group", 5.5, False, ARW)], fc=SL[3], ec="none")
    X3 = box(xR, 3.0, wR, [("Removed at quality review", 6.5, True, None), ("%s comparisons (%s whole datasets)" % (f(K["removed_comparisons"]), f(K["removed_datasets"])), 6, False, None), ("group labels, sample identity, expression values", 5.5, False, MID)])
    N2 = box(xM, 3.7, wM, [("Analysed", 6.5, False, "white"), ("%s datasets, %s comparisons" % (f(nD), f(cD)), 8, True, "white"), (" \u00b7 ".join("%s %d" % (SP[g][0].lower(), byg[g]) for g in ("Mus", "Rattus", "Macaca", "Homo")), 5.5, False, "white")], fc=INK, ec=INK)
    cx = lambda b: b[0] + b[2] / 2; bot = lambda b: b[1] + b[3]; mid = lambda b: b[1] + b[3] / 2
    arrow((cx(S1), bot(I)), (cx(S1), S1[1])); arrow((xM, mid(S1)), (xL + wL, mid(S1)))
    arrow((xM + wM, mid(S1)), (xR, mid(S1)))
    arrow((cx(S1), bot(S1)), (cx(S1), E1[1])); arrow((xM + wM, mid(E1)), (xR, mid(E1)))
    arrow((xM, mid(E1)), (xL + wL, mid(E1)))
    arrow((cx(E1), bot(E1)), (cx(E1), N1[1]), "sample-level check of each comparison")
    arrow((xM + wM, mid(N1)), (xR, mid(N1))); arrow((cx(N1), bot(N1)), (cx(N1), N2[1]))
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



def main():
    import subprocess, shutil, importlib, figs_p1; from PIL import Image
    root, out = map(os.path.abspath, sys.argv[1:3]); os.makedirs(out, exist_ok=True); F = os.path.join(root, "figures"); figs_p1.ROOT = root; setup()
    for k, fn in (("2", SUP.s2), ("3", SUP.s3), ("4", SUP.s4), ("5", SUP.s5), ("6", SUP.s6), ("8", s8), ("9", SUP.s9)): fn(root)
    X6 = importlib.import_module("figs_explore6_p1"); X6.s7(root); let = X6.letter; X6.letter = lambda ax, s: let(ax, {"a": "c", "b": "d", "c": "e"}[s]); X6.s10(root)   # panels a-c of the old Fig. S10 become c-e of S9
    here = os.path.dirname(os.path.abspath(__file__)); A3 = os.path.join(root, "amend3_out")
    subprocess.run([sys.executable, os.path.join(here, "figs_amend3_p1.py"), os.path.join(root, "val_seeds", "orig"), A3, root], check=True, env=dict(os.environ, PYTHONPATH=root))
    subprocess.run(["Rscript", os.path.join(root, "fig1_overview.R"), root], check=True)
    for n, src in {"1": "ExtData_Fig1_quality_control", "2": "FigS2_sensitivity", "3": "FigS3_meta_regression", "4": "FigS4_cell_type_signal", "5": "FigS5_marker_gene_agreement", "6": "FigS6_who_was_studied", "7": "FigS7_exploratory_checks", "8": "FigS8_study_flow", "10": "FigS11_amendment3"}.items():
        for e in ("pdf", "png"): shutil.copy(os.path.join(F, "%s.%s" % (src, e)), os.path.join(out, "FigS%s.%s" % (n, e)))
    a, b = (Image.open(os.path.join(F, f + ".png")).convert("RGB") for f in ("FigS9_core_gene_detail", "FigS10_drivers_detail")); w = max(a.width, b.width); im = Image.new("RGB", (w, a.height + b.height + 60), "white"); im.paste(a, (0, 0)); im.paste(b, (0, a.height + 60))
    im.save(os.path.join(out, "FigS9.png"), dpi=(300, 300)); im.save(os.path.join(out, "FigS9.pdf"), resolution=300); print("SUPP_FIGS_DONE")


if __name__ == "__main__": main()
