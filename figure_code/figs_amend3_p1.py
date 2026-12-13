"""Paper 1 - Supplementary Fig. S11: the registered Amendment 3 checks (OSF kmj4n, approved 9 Dec 2026), drawn only from p1_amend3.py outputs.
python figs_amend3_p1.py <amend3_out> <bootstrap_out> <root>   ->  <root>/figures/FigS11_amendment3 (.pdf, .png). Same palette, fonts and layout check as figs_p1.
a held-out validation vs matched random genes (BOX 4 (1), BOX 5); b core agreement across FDR thresholds (BOX 6 (d));
c dataset bootstrap of measured and noise-corrected rodent-human correlations (BOX 6 (a)); d core vs all-gene agreement (BOX 6 (c))."""
import os, sys
import numpy as np, pandas as pd
from figs_p1 import plt, Line2D, SP, INK, MID, LIGHT, W, UP, DOWN, setup, letter, save, num
CORE, BASE, BASE_L = UP, DOWN, "#BBD0E8"  # core/robust genes red, random or all genes blue (house palette)

A, BO, ROOT = sys.argv[1:4]
V = pd.read_csv(os.path.join(A, "A3_VALIDATION.csv"), index_col=0)["value"]
NULL = np.load(os.path.join(A, "A3_VALIDATION_NULL.npy")) * 100
T = pd.read_csv(os.path.join(A, "A3_THRESHOLDS.csv"))
S = pd.read_csv(os.path.join(BO, "A3_BOOTSTRAP.csv"), index_col=0)
D = pd.read_csv(os.path.join(BO, "A3_BOOTSTRAP_DRAWS.csv.gz"))
assert len(D) == 10000
MOUSE, RAT = SP["Mus"][1], SP["Rattus"][1]

setup()
fig, ax = plt.subplots(2, 2, figsize=(W, 4.7), gridspec_kw=dict(hspace=0.62, wspace=0.42))

# a: held-out validation
a = ax[0, 0]; obs, lo, hi = (float(V[k]) * 100 for k in ("primary_same_sign_both_validation", "ci_lo", "ci_hi")); p975 = float(V["matched_null_p97_5"]) * 100
a.hist(NULL, bins=30, color=BASE_L, edgecolor="white", lw=0.3)
a.axvline(p975, color=BASE, lw=0.8, ls=(0, (3, 2))); top = a.get_ylim()[1]
a.text(p975 + 0.2, top * 0.97, "random genes,\n97.5th pct %.1f%%" % p975, ha="left", va="top", fontsize=5.5, color=BASE)
y = top * 0.45; a.plot([lo, hi], [y, y], color=CORE, lw=1.4, solid_capstyle="butt"); a.plot(obs, y, "o", color=CORE, ms=4.5)
a.text(obs, y + top * 0.06, "robust genes %.1f%%\n95%% CI %.1f–%.1f" % (obs, lo, hi), ha="right", va="bottom", fontsize=5.5, color=CORE)
a.set_xlim(min(NULL.min(), lo) - 1, max(hi, p975) + 3); a.set_xlabel("Same sign in both validation species (%)"); a.set_ylabel("Matched random sets (count)")
a.set_title("Held-out validation: registered rule %smet" % ("" if lo > p975 else "not ")); letter(a, "a")

# b: thresholds
b = ax[0, 1]; x = np.arange(len(T)); pr, l_, h_ = (T[c].to_numpy() * 100 for c in ("proportion", "ci_lo", "ci_hi"))
b.axhline(T.all_gene_proportion.iloc[0] * 100, color=BASE, lw=0.8, ls=(0, (3, 2)))
b.text(x[-1] + 0.3, T.all_gene_proportion.iloc[0] * 100 + 0.6, "all genes %.1f%%" % (T.all_gene_proportion.iloc[0] * 100), ha="right", va="bottom", fontsize=5.5, color=BASE)
b.vlines(x, l_, h_, color=CORE, lw=1.2); b.plot(x, pr, "o", color=CORE, ms=4.5)
for xi, p, n in zip(x, pr, T.measured_in_human): b.text(xi + 0.09, p, "%.1f%%\n(n = %s)" % (p, f"{n:,}"), va="center", fontsize=5.5)
b.set_xticks(x); b.set_xticklabels(["FDR %.2f" % f for f in T.fdr_threshold]); b.set_xlim(-0.4, x[-1] + 0.6); b.set_ylim(T.all_gene_proportion.iloc[0] * 100 - 5, h_.max() + 4)
b.set_ylabel("Core genes, same sign in human (%)"); b.set_title("Gene-selection threshold"); letter(b, "b")

# c: bootstrap of correlations (draws as a light strip; dot = full data; bar = 95% percentile interval)
c = ax[1, 0]; rows = [("mouse_measured", "mouse, measured", MOUSE), ("mouse_corrected", "mouse, noise-corrected", MOUSE),
                      ("rat_measured", "rat, measured", RAT), ("rat_corrected", "rat, noise-corrected", RAT)]
rng = np.random.default_rng(1)
for i, (k, lab, col) in enumerate(rows):
    d = D[k].dropna().to_numpy(); sub = rng.choice(d, 1500, replace=False)
    c.scatter(sub, i + rng.uniform(-0.28, 0.28, len(sub)), s=1.2, color=col, alpha=0.18, linewidths=0, rasterized=True)
    c.plot([S.loc[k, "boot_lo"], S.loc[k, "boot_hi"]], [i, i], color=INK, lw=1.0, solid_capstyle="butt")
    c.plot(S.loc[k, "full_data"], i, "o", color="white", mec=INK, mew=1.0, ms=4.2, zorder=4)
c.set_yticks(range(len(rows))); c.set_yticklabels([r[1] for r in rows]); c.set_ylim(len(rows) - 0.5, -0.5); c.set_xlim(0, 1)
c.set_xlabel("Spearman correlation with human brain"); c.set_title("Dataset bootstrap of rodent–human correlation")
c.legend(handles=[Line2D([], [], marker="o", ls="", color="white", mec=INK, ms=4, label="all datasets"), Line2D([], [], color=INK, lw=1.0, label="95% interval")],
         loc="upper right", frameon=False, fontsize=5.5); letter(c, "c")

# d: core vs all-gene agreement
e = ax[1, 1]; rows = [("core_share", "core genes", CORE), ("all_gene_share", "all genes", BASE), ("core_minus_all", "difference", INK)]
for i, (k, lab, col) in enumerate(rows):
    f, l_, h_ = (S.loc[k, q] * 100 for q in ("full_data", "boot_lo", "boot_hi"))
    e.plot([l_, h_], [i, i], color=col, lw=1.4, solid_capstyle="butt"); e.plot(f, i, "o", color=col, ms=4.8)
    e.text(h_ + 1.5, i, num("%.1f (%.1f to %.1f)", f, l_, h_), va="center", fontsize=5.5, color=col)
e.set_yticks(range(len(rows))); e.set_yticklabels([r[1] for r in rows]); e.set_ylim(len(rows) - 0.5, -0.5); e.set_xlim(0, 100)
e.set_xlabel("Mouse and human, same sign (%; difference in points)"); e.set_title("Core-gene agreement, dataset bootstrap"); letter(e, "d")

save(fig, ROOT, "FigS11_amendment3")
