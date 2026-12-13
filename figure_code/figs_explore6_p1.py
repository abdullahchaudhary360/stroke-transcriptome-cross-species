"""Paper 1 - figures of the EXPLORATORY analyses added after internal review (6 Dec 2026), drawn only from <root>/explore6.
Panels b-e of main Fig. 4 are drawn here and placed by figs_p1.fig4.   python figs_explore6_p1.py <root> [S7 S10]
->  <root>/figures/FigS7_exploratory_checks and FigS10_drivers_detail (.pdf, .png). Same palette, fonts and layout check as figs_p1."""
import os, sys
import numpy as np, pandas as pd
from figs_p1 import plt, Line2D, Patch, SP, INK, MID, LIGHT, BAND, UP, DOWN, W, CTC, CTN, setup, letter, save, zero

SPK = {"mouse": "Mus", "rat": "Rattus", "human": "Homo", "macaque (M. fascicularis)": "Macaca"}
C = lambda k: SP[SPK[k]][1]
rd = lambda E, f, **k: pd.read_csv(os.path.join(E, f), **k)
SHORT = {"Activated myeloid (Cd14+ Lilrb4a+)": "activated myeloid", "MHC-II+ antigen-presenting": "MHC-II+ antigen-presenting", "Macrophage/monocyte": "macrophage/monocyte",
         "Pericyte/SMC": "pericyte/smooth muscle", "Choroid plexus": "choroid plexus", "Neutrophil": "neutrophil", "Microglia": "microglia", "Endothelial": "endothelial",
         "Oligodendrocyte": "oligodendrocyte", "Astrocyte": "astrocyte", "Border-associated macrophage": "border-associated macrophage", "Ependymal": "ependymal",
         "Erythrocyte": "erythrocyte", "Fibroblast": "fibroblast", "Lymphocyte (low confidence)": "lymphocyte (low confidence)", "Other (Npy+ Fabp7+)": "other (Npy+ Fabp7+)"}


# ---------------- panels of main Fig. 4 (exploratory)
def p_tf(ax, E):
    S = rd(E, "B_TF_SHARED_RODENT.csv", index_col=0); top = pd.concat([S.head(10), S.tail(3)])
    y = np.r_[np.arange(10), np.arange(3) + 10.8]
    for sp, off in (("mouse", -0.22), ("rat", 0.0), ("human", 0.22)):
        ax.hlines(y + off, 0, top[sp], color=C(sp), lw=0.6, alpha=0.5); ax.scatter(top[sp], y + off, s=11, color=C(sp), linewidths=0, zorder=3)
    zero(ax); ax.set_yticks(y); ax.set_yticklabels(top.index, fontsize=5.8); ax.set_ylim(y[-1] + 0.6, -0.6)
    ax.set_xlabel("Activity of the regulator (t; CollecTRI)"); ax.set_title("Regulators active in both rodents (exploratory)")


def p_progeny(ax, E):
    PS = rd(E, "B_PROGENY_BY_STRATUM.csv"); n = PS.groupby("stratum").n_datasets.max()
    cols = [("Mus_musculus|brain|acute", "acute"), ("Mus_musculus|brain|subacute", "subacute"), ("Mus_musculus|brain|chronic", "chronic"),
            ("Rattus_norvegicus|brain|acute", "acute"), ("Rattus_norvegicus|brain|subacute", "subacute"), ("Homo_sapiens|brain|all", "all")]
    M = PS.pivot(index="pathway", columns="stratum", values="mean_t").reindex(columns=[c for c, _ in cols])
    M = M.loc[M.abs().max(axis=1).sort_values(ascending=False).index]; v = np.nanmax(np.abs(M.to_numpy()))
    im = ax.imshow(M.to_numpy(), cmap="RdBu_r", vmin=-v, vmax=v, aspect="auto"); ax.set_yticks(range(len(M))); ax.set_yticklabels(M.index, fontsize=5.5)
    ax.set_xticks(range(len(cols))); ax.set_xticklabels(["%s (%d)" % (lab, n.get(c, 0)) for c, lab in cols], rotation=40, ha="right", fontsize=5.5)
    ax.set_xticks(np.arange(-0.5, len(cols), 1), minor=True); ax.set_yticks(np.arange(-0.5, len(M), 1), minor=True); ax.grid(which="minor", color="white", lw=0.6); ax.tick_params(which="both", length=0)
    for s in ax.spines.values(): s.set_visible(False)
    for x0, x1, gen in ((0, 2, "Mus"), (3, 4, "Rattus"), (5, 5, "Homo")):   # species of the columns, in the species colours
        ax.plot([x0 - 0.42, x1 + 0.42], [-0.85, -0.85], color=SP[gen][1], lw=2.2, clip_on=False, solid_capstyle="butt")
        ax.text((x0 + x1) / 2, -1.1, SP[gen][0], ha="center", va="bottom", fontsize=5.8, color=SP[gen][1], fontweight="bold", clip_on=False)
    cax = ax.inset_axes([1.03, 0.0, 0.03, 1.0]); cb = ax.figure.colorbar(im, cax=cax); cb.outline.set_visible(False); cb.ax.tick_params(labelsize=5, length=1.5)
    cb.set_label("mean t inside datasets", fontsize=5.5); ax.set_title("Pathway activity over time (exploratory)", pad=16)


def p_cells(ax, E):
    TT = rd(E, "C_SC_TOP_CELL_TYPE.csv", index_col=0).rename(index=SHORT).sort_values("core up", ascending=False); y = np.arange(len(TT))
    ax.hlines(y, TT.min(axis=1), TT.max(axis=1), color=LIGHT, lw=1.0, zorder=1)
    for c_, kw in (("all expressed genes", dict(facecolors="white", edgecolors=MID, linewidths=0.8)), ("core down", dict(color=DOWN, linewidths=0)), ("core up", dict(color=UP, linewidths=0))):
        ax.scatter(TT[c_], y, s=16, zorder=3, **kw)
    ax.set_yticks(y); ax.set_yticklabels(TT.index, fontsize=5.8); ax.set_ylim(len(TT) - 0.5, -0.5); ax.set_xlim(0, None)
    ax.set_xlabel("Genes most highly expressed in the cell type (%)"); ax.set_title("Cells that make the core genes (exploratory)")
    ax.legend(handles=[Line2D([], [], marker="o", ls="", color=UP, ms=4, label="core genes up"), Line2D([], [], marker="o", ls="", color=DOWN, ms=4, label="core genes down"),
                       Line2D([], [], marker="o", ls="", mfc="white", mec=MID, ms=4, label="all expressed genes")], loc="upper right", bbox_to_anchor=(1.0, 1.0), handletextpad=0.2, borderaxespad=0.2)


def p_decomp(ax, E):
    D = rd(E, "C_SC_CORE_DECOMPOSITION.csv", index_col=0)
    for d_, c in (("up", UP), ("down", DOWN)):
        x_ = D[D.direction == d_]; ax.scatter(x_.composition_log2fc, x_.within_type_log2fc, s=3, alpha=0.5, color=c, linewidths=0, rasterized=True)
    zero(ax); zero(ax, False); ax.set_xlabel("Change from the cell mix (log$_2$)"); ax.set_ylabel("Change inside cell types (log$_2$)")
    ax.set_title("Cell mix or change inside cells? (exploratory)")   # colours as in panel d


# ---------------- Supplementary Fig. S10: further exploratory panels (moved out of the main figure)
def s10(root):
    E = os.path.join(root, "explore6"); fig = plt.figure(figsize=(W, 2.75)); gs = fig.add_gridspec(1, 3, width_ratios=[0.8, 1.15, 1.0], wspace=0.55, bottom=0.3, top=0.88)
    ax = fig.add_subplot(gs[0, 0]); HB = rd(E, "B_STRING_HUBS.csv")
    h = pd.concat([HB[HB.direction == "up"].head(8), HB[HB.direction == "down"].head(8)]); yy = np.r_[np.arange(8), np.arange(8) + 9]
    ax.barh(yy, h.degree, color=np.where(h.direction == "up", UP, DOWN), height=0.7)
    dt = h.drug_target_of.notna().to_numpy(); ax.scatter(h.degree[dt] + 2.5, yy[dt], s=10, marker="o", facecolors=INK, linewidths=0)
    ax.set_yticks(yy); ax.set_yticklabels(h.gene, fontsize=5.5, style="italic"); ax.set_ylim(yy[-1] + 0.6, -0.6); ax.set_xlim(0, h.degree.max() * 1.18)
    ax.set_xlabel("Partners in the core network"); ax.set_title("Hub proteins (exploratory)")
    ax.legend(handles=[Patch(color=UP, label="core genes up"), Patch(color=DOWN, label="core genes down"), Line2D([], [], marker="o", ls="", color=INK, ms=3, label="target of a tested agent")],
              loc="upper center", bbox_to_anchor=(0.45, -0.3), handlelength=0.9, handletextpad=0.3, borderaxespad=0.2); letter(ax, "a")   # below the axis, clear of the bars
    ax = fig.add_subplot(gs[0, 1]); M = rd(E, "C_SC_COMPOSITION_SUMMARY.csv", index_col=0).rename(index=SHORT).sort_values("MCAO_pct", ascending=False).head(10)
    x = np.arange(len(M)); ax.bar(x - 0.2, M.sham_pct, 0.4, color=LIGHT, label="sham"); ax.bar(x + 0.2, M.MCAO_pct, 0.4, color=INK, label="MCAO, 24 h")
    ax.set_xticks(x); ax.set_xticklabels(M.index, rotation=45, ha="right", fontsize=5.5); ax.set_ylabel("Cells in mouse brain, single cell (%)"); ax.set_title("Cell mix after stroke (exploratory)")
    ax.legend(loc="upper right", handlelength=0.9, handletextpad=0.3); letter(ax, "b")
    ax = fig.add_subplot(gs[0, 2]); G = rd(E, "C_SC_EIGHT_GENES_DECOMPOSITION.csv", index_col=0).dropna()
    x = np.arange(len(G)); ax.bar(x - 0.2, G.composition_log2fc, 0.4, color=MID, label="from the cell mix"); ax.bar(x + 0.2, G.within_type_log2fc, 0.4, color=INK, label="inside cell types")
    zero(ax, False); ax.set_xticks(x); ax.set_xticklabels(G.index, rotation=45, ha="right", style="italic"); ax.set_ylabel("log$_2$ change, MCAO vs sham")
    ax.set_title("Genes from earlier reports (exploratory)"); ax.legend(loc="upper right", handlelength=0.9, handletextpad=0.3); letter(ax, "c")
    save(fig, root, "FigS10_drivers_detail")


# ---------------- Supplementary Fig. S7: checks
def s7(root):
    E = os.path.join(root, "explore6"); fig = plt.figure(figsize=(W, 5.6)); gs = fig.add_gridspec(2, 3, hspace=0.78, wspace=0.55, top=0.95, bottom=0.14)
    ax = fig.add_subplot(gs[0, 0]); PW = rd(E, "A_PAIRWISE_WITHIN_SPECIES.csv"); data = [PW[PW.species == s].rho.to_numpy() for s in ("mouse", "rat", "human")]
    bp = ax.boxplot(data[:2], positions=[0, 1], widths=0.5, showfliers=False, patch_artist=True, medianprops=dict(color=INK, lw=1.1), whiskerprops=dict(color=MID, lw=0.6),
                    capprops=dict(visible=False), boxprops=dict(edgecolor=MID, lw=0.6))
    for b, s in zip(bp["boxes"], ("mouse", "rat")): b.set_facecolor(C(s)); b.set_alpha(0.75)
    ax.scatter(np.full(len(data[2]), 2), data[2], color=C("human"), s=12, zorder=3, linewidths=0); zero(ax, False)
    ax.set_xticks([0, 1, 2]); ax.set_xticklabels(["mouse\n%d pairs" % len(data[0]), "rat\n%d pairs" % len(data[1]), "human\n%d pairs" % len(data[2])])
    ax.set_ylabel("Agreement between two datasets (r)"); ax.set_title("Single datasets agree weakly\nin every species"); letter(ax, "a")
    ax = fig.add_subplot(gs[0, 1]); DR = rd(E, "A_SUBSET_DRAWS.csv"); d3 = DR[DR.kind.str.fullmatch(r"\d+ datasets")]; nk = int(d3.k.iloc[0]); wd = {3: "Three", 4: "Four"}.get(nk, str(nk)); SA = rd(E, "A_SUBSET_SUMMARY.csv", index_col=0)
    hv, _, _ = ax.hist(d3.reliability.dropna(), bins=25, color=C("mouse"), alpha=0.75); hr = SA.human_reliability_same_method.iloc[0]
    ax.axvline(hr, color=C("human"), lw=1.2); ax.set_ylim(0, hv.max() * 1.45)
    ax.text(hr + 0.02, hv.max() * 1.4, "human\n(%d datasets)" % nk, color=C("human"), fontsize=5.8, va="top")
    ax.set_xlabel("Reliability of a %d-dataset\nmouse profile" % nk); ax.set_ylabel("Random draws"); ax.set_title("%s datasets give\na noisy profile" % wd); letter(ax, "b")
    ax = fig.add_subplot(gs[0, 2]); MB = rd(E, "B_MODEL_DATASET_LEVEL.csv"); MB = MB[~MB.model.str.contains("minus") & (MB.n_datasets >= 3)]
    ORD = ["permanent", "transient", "photothrombotic", "other/not stated"]
    for i, (sp, lab) in enumerate([("Mus musculus", "mouse"), ("Rattus norvegicus", "rat")]):
        m = MB[MB.species == sp].set_index("model").reindex(ORD).dropna(subset=["mean_rho"]); x = np.array([ORD.index(k) for k in m.index]) + (i - 0.5) * 0.3
        ax.errorbar(x, m.mean_rho, yerr=[m.mean_rho - m.lo, m.hi - m.mean_rho], fmt="o", color=C(lab), label=lab, ms=3, lw=0.9, capsize=0)
        for xi, n in zip(x, m.n_datasets): ax.text(xi, 0.012, str(int(n)), ha="center", va="bottom", fontsize=5, color=C(lab))
    ax.set_xticks(range(len(ORD))); ax.set_xticklabels(ORD, rotation=35, ha="right"); ax.set_ylim(min(0, MB.lo.min() - 0.02), np.ceil((MB.hi.max() + 0.09) * 20) / 20); ax.set_xlim(-0.5, len(ORD) - 0.5)
    ax.set_ylabel("Mean agreement of a dataset\nwith human (r)"); ax.legend(loc="upper right", ncol=2, handletextpad=0.2, columnspacing=0.8)
    ax.set_title("Stroke model (numbers: datasets)"); letter(ax, "c")
    ax = fig.add_subplot(gs[1, 0]); TR = rd(E, "C_TRAJECTORIES.csv")
    cm_ = sorted(TR.set[TR.set.str.startswith("Cell markers")].unique()); find = lambda key: next((x for x in cm_ if key in x.lower()), "none")
    sets = [("Hallmark: Inflammatory Response", "#8E2C1F", "-"), ("Hallmark: TNF-alpha Signaling via NF-kB", "#C8463D", "-"), ("Hallmark: Epithelial Mesenchymal Transition", "#E8998D", "-"),
            (find("neur"), CTC["neuronal"], (0, (3, 1.5))), (find("oligo"), CTC["oligodendrocyte"], (0, (3, 1.5))), (find("myel"), CTC["myeloid"], (0, (3, 1.5)))]
    for s_, c, ls in sets:
        t = TR[(TR.set == s_) & TR.profile.str.startswith("mouse")].set_index("profile").reindex(["mouse acute", "mouse subacute", "mouse chronic"])
        if t.mean_log2fc.notna().any(): ax.plot(range(3), t.mean_log2fc, ls=ls, marker="o", color=c, ms=3, lw=1.0, label=s_.split(": ")[1].replace("Signaling via", "via") + (" markers" if s_.startswith("Cell") else ""))
    zero(ax, False); ax.set_xticks(range(3)); ax.set_xticklabels(["acute\n< 3 d", "subacute\n3–14 d", "chronic\n> 14 d"]); ax.set_ylabel("Mean log$_2$ change of the set")
    ax.legend(fontsize=5, loc="upper center", bbox_to_anchor=(0.5, -0.32), ncol=2, handlelength=1.6, columnspacing=0.8); ax.set_title("Mouse brain over time"); letter(ax, "d")
    ax = fig.add_subplot(gs[1, 1]); RA = rd(E, "D_REACTIVE_ASTROCYTES.csv"); prof = ["mouse all", "rat all", "human brain"]; x = np.arange(3); w = 0.25
    for i, (st, c) in enumerate([("pan-reactive", INK), ("A1 (neurotoxic)", MID), ("A2 (protective)", LIGHT)]):
        ax.bar(x + (i - 1) * w, RA[RA.set == st].set_index("profile").reindex(prof).mean_log2fc, w, label=st, color=c)
    zero(ax, False); ax.set_xticks(x); ax.set_xticklabels(["mouse", "rat", "human"]); ax.set_ylabel("Mean log$_2$ change")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=2, fontsize=5, handlelength=0.9, columnspacing=0.8); ax.set_title("Reactive astrocyte genes"); letter(ax, "e")
    ax = fig.add_subplot(gs[1, 2]); TE = rd(E, "E_DRUG_TARGET_SUMMARY.csv").set_index("outcome_class")
    order = [o for o in ["failed", "positive", "other", "all genes (background)"] if o in TE.index]; x = np.arange(len(order))
    ax.bar(x - 0.2, TE.loc[order, "pct_changed_any_rodent"], 0.4, label="changed in a rodent", color=LIGHT); ax.bar(x + 0.2, TE.loc[order, "pct_rodent_robust"], 0.4, label="robust in both rodents", color=INK)
    for xi, o in zip(x, order):
        v = TE.loc[o, "pct_robust_with_human_same_sign"]
        if np.isfinite(v): ax.text(xi, max(TE.loc[o, "pct_rodent_robust"], TE.loc[o, "pct_changed_any_rodent"]) + 3, "%.0f%%\nsame in\nhuman" % v, ha="center", va="bottom", fontsize=5, linespacing=1.0)
    ax.set_xticks(x); ax.set_xticklabels(["%s\n(n = %d)" % ("all genes" if o.startswith("all") else o + " agents", int(TE.loc[o, "n_targets"])) for o in order], fontsize=5.2, rotation=30, ha="right")
    ax.set_ylim(0, 112); ax.set_yticks([0, 25, 50, 75, 100]); ax.set_ylabel("Target genes (%)")
    ax.legend(fontsize=5, loc="upper center", bbox_to_anchor=(0.5, -0.42), ncol=1, handlelength=0.9); ax.set_title("Drug target genes"); letter(ax, "f")
    save(fig, root, "FigS7_exploratory_checks")


if __name__ == "__main__":
    import figs_p1; setup(); figs_p1.ROOT = sys.argv[1]
    for n in (sys.argv[2:] or ["S7", "S10"]):
        {"S7": s7, "S10": s10}[n](sys.argv[1])
