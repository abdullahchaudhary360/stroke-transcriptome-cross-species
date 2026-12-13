"""Paper 1 - analyses added by OSF Amendment 1 (osf.io/kmj4n, submitted and approved 2026-12-01T00:28 UTC).
Nothing here was run on real data before that time.

  h1    secondary test of H1 (amendment: Statistical models C, Inference criteria)
  core  cross-species core gene set (amendment: Exploratory analysis 4)

Usage:  python amend1_p1.py research-data h1|core|all
        python amend1_p1.py --selftest
Reads:  meta_out/pooled/*.tsv.gz (the registered pooled random-effects profiles, genes pooled from >= 2 datasets),
        meta_out/USED_CONTRASTS.csv, genemap/LONG.tsv.gz, meta/MARKERS_McKenzie2018_BRETIGEA103_all.tsv
Writes: meta_out/H1_SECONDARY.csv, H1_SECONDARY_LOO.csv, CORE_GENES_<tissue>.csv, CORE_SUMMARY.csv
"""
import os, sys, glob
import numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import p1_meta as M

SEED, B = 20261201, 10000
CONFIRMATORY = ("Mus_musculus__brain__all", "Rattus_norvegicus__brain__all")


def sp(a, b):
    return stats.spearmanr(a, b).statistic


def panels(mk, n):
    """top n genes per cell type (table is ranked by specificity); a gene listed for more than one class is dropped."""
    top = mk[mk["rank"] <= n]
    top = top[~top.gene.isin(top.gene[top.gene.duplicated(keep=False)])]
    return {c: list(g.gene) for c, g in top.groupby("cell_class")}


def delta_test(x, y, lab, seed=SEED, nb=B):
    """x, y: animal and human pooled log2FC of the panel genes present on both sides; lab: True = myeloid, False = neuronal.
    delta = Spearman(myeloid genes) - Spearman(neuronal genes); gene bootstrap within panel; label-permutation null."""
    x, y, lab = np.asarray(x, float), np.asarray(y, float), np.asarray(lab, bool)
    xm, ym, xn, yn = x[lab], y[lab], x[~lab], y[~lab]
    obs = sp(xm, ym) - sp(xn, yn)
    rng = np.random.default_rng(seed)
    boot = np.empty(nb)
    for i in range(nb):
        a, b = rng.integers(0, len(xm), len(xm)), rng.integers(0, len(xn), len(xn))
        boot[i] = sp(xm[a], ym[a]) - sp(xn[b], yn[b])
    null = np.empty(nb)
    for i in range(nb):
        p = rng.permutation(lab)
        null[i] = sp(x[p], y[p]) - sp(x[~p], y[~p])
    return dict(delta=obs, rho_myeloid=sp(xm, ym), rho_neuronal=sp(xn, yn),
                boot_lo=float(np.nanpercentile(boot, 2.5)), boot_hi=float(np.nanpercentile(boot, 97.5)),
                perm_p=float((1 + (null >= obs).sum()) / (1 + nb)), n_myeloid=int(lab.sum()), n_neuronal=int((~lab).sum()))


def holm2(p):
    """Holm adjustment for exactly the two confirmatory comparisons (NaN stays NaN)."""
    p = np.asarray(p, float); out = np.full(len(p), np.nan); ok = np.where(np.isfinite(p))[0]
    o = ok[np.argsort(p[ok])]; run = 0.0
    for r, i in enumerate(o):
        run = max(run, min(1.0, p[i] * (len(o) - r))); out[i] = run
    return out


def long_subset(root, contrasts, genes):
    """rows of LONG.tsv.gz for the given contrasts and genes (chunked: the file is large)."""
    keep = []
    for ch in pd.read_csv(os.path.join(root, "genemap", "LONG.tsv.gz"), sep="\t", usecols=["contrast", "gene_human", "log2fc", "se"], chunksize=2_000_000):
        keep.append(ch[ch.contrast.isin(contrasts) & ch.gene_human.isin(genes)])
    return pd.concat(keep).rename(columns={"gene_human": "gene"})


def pooled(root, key):
    return pd.read_csv(os.path.join(root, "meta_out", "pooled", key + ".tsv.gz"), sep="\t", index_col=0)


def h1(root):
    O = os.path.join(root, "meta_out")
    mk = pd.read_csv(os.path.join(root, "meta", "MARKERS_McKenzie2018_BRETIGEA103_all.tsv"), sep="\t")
    hum = pooled(root, "Homo_sapiens__brain__all")
    keys = sorted(os.path.basename(f)[:-7] for f in glob.glob(os.path.join(O, "pooled", "*__brain__*.tsv.gz")) if not os.path.basename(f).startswith("Homo"))
    rows = []
    for n in (50, 25, 100):
        pn = panels(mk, n)
        for key in keys:
            a = pooled(root, key)
            gm = [g for g in pn["myeloid"] if g in a.index and g in hum.index]
            gn = [g for g in pn["neuronal"] if g in a.index and g in hum.index]
            base = dict(animal=key, human="Homo_sapiens__brain__all", panel_top_n=n, role="confirmatory" if (key in CONFIRMATORY and n == 50) else
                        ("sensitivity (panel size)" if key in CONFIRMATORY else "descriptive"), n_myeloid=len(gm), n_neuronal=len(gn))
            if len(gm) < 20 or len(gn) < 20:
                rows.append(dict(base, verdict="not estimable (a panel has fewer than 20 genes on both sides)")); continue
            g = gm + gn
            rows.append(dict(base, **delta_test(a.loc[g, "log2fc"], hum.loc[g, "log2fc"], [True] * len(gm) + [False] * len(gn))))
            print(key, n, {k: (round(v, 4) if isinstance(v, float) else v) for k, v in rows[-1].items() if k in ("delta", "boot_lo", "boot_hi", "perm_p")}, flush=True)
    t = pd.DataFrame(rows)
    for n in (50, 25, 100):  # Holm over the two confirmatory comparisons, within panel size
        i = t.index[(t.panel_top_n == n) & t.animal.isin(CONFIRMATORY)]
        t.loc[i, "perm_p_holm"] = holm2(t.loc[i, "perm_p"].to_numpy(float)) if "perm_p" in t else np.nan

    # leave-one-dataset-out, primary panel (top 50), confirmatory comparisons. Per-gene pooling is independent across
    # genes, so pooling only the panel genes reproduces the registered pooled values exactly (asserted below).
    U = pd.read_csv(os.path.join(O, "USED_CONTRASTS.csv")); pn = panels(mk, 50); G = set(pn["myeloid"]) | set(pn["neuronal"])
    need = {k: U[U.stratum == k.replace("__", "|")] for k in CONFIRMATORY + ("Homo_sapiens__brain__all",)}
    Lg = long_subset(root, set(pd.concat(need.values()).contrast), G)
    def frame(k):
        d = Lg[Lg.contrast.isin(need[k].contrast)].copy(); d["dataset"] = d.contrast.map(dict(zip(need[k].contrast, need[k].accession)))
        return d[["dataset", "gene", "log2fc", "se"]]
    fh = frame("Homo_sapiens__brain__all"); loo = []
    chk = M.meta_by_gene(fh).log2fc; g0 = chk.index.intersection(hum.index)
    assert len(g0) >= 40 and np.allclose(chk.loc[g0], hum.loc[g0, "log2fc"], atol=1e-9), "LOO pooling does not reproduce the registered human pooled profile"
    def delta(pa, ph):
        gm = [g for g in pn["myeloid"] if g in pa.index and g in ph.index]; gn = [g for g in pn["neuronal"] if g in pa.index and g in ph.index]
        if len(gm) < 20 or len(gn) < 20: return np.nan, len(gm), len(gn)
        return sp(pa.loc[gm], ph.loc[gm]) - sp(pa.loc[gn], ph.loc[gn]), len(gm), len(gn)
    for key in CONFIRMATORY:
        fa = frame(key); pa = M.meta_by_gene(fa).log2fc; af = pooled(root, key); g1 = pa.index.intersection(af.index)
        assert np.allclose(pa.loc[g1], af.loc[g1, "log2fc"], atol=1e-9), "LOO pooling does not reproduce the registered animal pooled profile: " + key
        for d in sorted(fh.dataset.unique()):
            v, a_, b_ = delta(pa, M.meta_by_gene(fh[fh.dataset != d]).log2fc); loo.append(dict(animal=key, left_out_side="human", left_out=d, delta=v, n_myeloid=a_, n_neuronal=b_))
        for d in sorted(fa.dataset.unique()):
            v, a_, b_ = delta(M.meta_by_gene(fa[fa.dataset != d]).log2fc, chk); loo.append(dict(animal=key, left_out_side="animal", left_out=d, delta=v, n_myeloid=a_, n_neuronal=b_))
    lo = pd.DataFrame(loo); lo.to_csv(os.path.join(O, "H1_SECONDARY_LOO.csv"), index=False)
    for key in CONFIRMATORY:
        i = t.index[(t.animal == key) & (t.panel_top_n == 50)]
        if not len(i) or "delta" not in t or not np.isfinite(t.loc[i[0], "delta"]): continue
        hh = lo[(lo.animal == key) & (lo.left_out_side == "human")].delta; aa = lo[(lo.animal == key) & (lo.left_out_side == "animal")].delta
        t.loc[i, "loo_human_min"] = hh.min(); t.loc[i, "loo_human_max"] = hh.max(); t.loc[i, "loo_human_all_estimable"] = bool(hh.notna().all())
        t.loc[i, "loo_animal_min"] = aa.min(); t.loc[i, "loo_animal_max"] = aa.max()
        r = t.loc[i[0]]
        t.loc[i, "verdict"] = ("supported" if (r.boot_lo > 0 and r.perm_p_holm < 0.05 and hh.notna().all() and hh.min() > 0) else
                               "contradicted" if r.boot_hi < 0 else "inconclusive")
    t.to_csv(os.path.join(O, "H1_SECONDARY.csv"), index=False)
    print(t[t.role == "confirmatory"].to_string(), flush=True); print("H1_SECONDARY_DONE")


def macaque_profile(root, tissue):
    """all macaque datasets of the tissue (both macaque species; one contrast per dataset as in the registered strata),
    pooled with the registered method where a gene is in >= 2 datasets; a gene in one dataset keeps that value."""
    U = pd.read_csv(os.path.join(root, "meta_out", "USED_CONTRASTS.csv"))
    u = U[U.stratum.str.startswith("Macaca") & U.stratum.str.endswith("|%s|all" % tissue)]
    if u.empty: return None, 0
    keep = []
    for ch in pd.read_csv(os.path.join(root, "genemap", "LONG.tsv.gz"), sep="\t", usecols=["contrast", "gene_human", "log2fc", "se"], chunksize=2_000_000):
        keep.append(ch[ch.contrast.isin(set(u.contrast))])
    d = pd.concat(keep).rename(columns={"gene_human": "gene"}); d["dataset"] = d.contrast.map(dict(zip(u.contrast, u.accession)))
    if d.dataset.nunique() == 1: return d.groupby("gene").log2fc.mean(), 1
    multi = M.meta_by_gene(d[["dataset", "gene", "log2fc", "se"]]).log2fc
    single = d[~d.gene.isin(multi.index)].groupby("gene").log2fc.mean()
    return pd.concat([multi, single]), int(d.dataset.nunique())


def core_table(mouse, rat, human, mac, seed=SEED, nb=B):
    """the amendment's rule. mouse/rat/human: pooled tables (log2fc, fdr, p, k); mac: Series of log2FC or None."""
    g = mouse.index.intersection(rat.index)
    sm, sr = np.sign(mouse.loc[g, "log2fc"]), np.sign(rat.loc[g, "log2fc"])
    i = g[((mouse.loc[g, "fdr"] < 0.05) & (rat.loc[g, "fdr"] < 0.05) & (sm == sr) & (sm != 0)).to_numpy()]
    ih = i.intersection(human.index); same = (np.sign(human.loc[ih, "log2fc"]) == np.sign(mouse.loc[ih, "log2fc"])).to_numpy()
    core = ih[same]
    rng = np.random.default_rng(seed); hs = np.sign(human["log2fc"].to_numpy()); pos = human.index.get_indexer(ih); ms = np.sign(mouse.loc[ih, "log2fc"].to_numpy())
    null = np.array([(hs[rng.permutation(len(hs))[pos]] == ms).sum() for _ in range(nb)]) if len(ih) else np.array([0])
    t = pd.DataFrame(dict(direction=np.where(mouse.loc[core, "log2fc"] > 0, "up", "down"), mouse_log2fc=mouse.loc[core, "log2fc"], mouse_fdr=mouse.loc[core, "fdr"], mouse_k=mouse.loc[core, "k"],
                          rat_log2fc=rat.loc[core, "log2fc"], rat_fdr=rat.loc[core, "fdr"], rat_k=rat.loc[core, "k"],
                          human_log2fc=human.loc[core, "log2fc"], human_p=human.loc[core, "p"], human_k=human.loc[core, "k"]), index=core)
    t["macaque_log2fc"] = mac.reindex(core) if mac is not None else np.nan
    t["tier"] = np.where(t.macaque_log2fc.isna(), "three species (not measured in macaque)",
                         np.where(np.sign(t.macaque_log2fc) == np.sign(t.mouse_log2fc), "four species", "three species, macaque discordant"))
    t["human_supported"] = t.human_p < 0.05
    bt = stats.binomtest(int(same.sum()), len(ih), 0.5) if len(ih) else None
    s = dict(rodent_significant_same_sign=len(i), of_those_measured_in_human=len(ih), core=len(core),
             prop_same_sign_in_human=float(same.mean()) if len(ih) else np.nan,
             binom_p_two_sided=bt.pvalue if bt else np.nan, binom_ci_lo=bt.proportion_ci().low if bt else np.nan, binom_ci_hi=bt.proportion_ci().high if bt else np.nan,
             perm_null_mean=float(null.mean()) if len(ih) else np.nan,   # no rodent-significant gene -> nothing to test (a p-value here would be an artefact)
             perm_p_more_than_chance=float((1 + (null >= len(core)).sum()) / (1 + nb)) if len(ih) else np.nan,
             four_species=int((t.tier == "four species").sum()), three_species_macaque_discordant=int((t.tier == "three species, macaque discordant").sum()),
             three_species_not_in_macaque=int(t.tier.str.contains("not measured").sum()), human_supported_core=int(t.human_supported.sum()),
             core_up=int((t.direction == "up").sum()), core_down=int((t.direction == "down").sum()))
    return t.sort_values("mouse_fdr"), s


def core(root):
    O = os.path.join(root, "meta_out"); out = []
    for tissue in ("brain", "blood"):
        mac, kmac = macaque_profile(root, tissue)
        t, s = core_table(pooled(root, "Mus_musculus__%s__all" % tissue), pooled(root, "Rattus_norvegicus__%s__all" % tissue), pooled(root, "Homo_sapiens__%s__all" % tissue), mac)
        t.to_csv(os.path.join(O, "CORE_GENES_%s.csv" % tissue), index_label="gene"); out.append(dict(tissue=tissue, macaque_datasets=kmac, **s))
        print(tissue, s, flush=True)
    pd.DataFrame(out).to_csv(os.path.join(O, "CORE_SUMMARY.csv"), index=False); print("CORE_DONE")


def selftest():
    rng = np.random.default_rng(1)
    # 1. delta test: myeloid genes truly concordant, neuronal not -> detected; no difference -> not detected
    xm = rng.normal(size=45); ym = 0.9 * xm + rng.normal(scale=0.4, size=45); xn = rng.normal(size=45); yn = rng.normal(size=45)
    r = delta_test(np.r_[xm, xn], np.r_[ym, yn], [True] * 45 + [False] * 45, nb=1000)
    assert r["delta"] > 0.5 and r["boot_lo"] > 0 and r["perm_p"] < 0.01, r
    yn2 = 0.9 * xn + rng.normal(scale=0.4, size=45); r0 = delta_test(np.r_[xm, xn], np.r_[ym, yn2], [True] * 45 + [False] * 45, nb=1000)
    assert r0["boot_lo"] < 0 < r0["boot_hi"] and r0["perm_p"] > 0.05, r0
    assert np.allclose(holm2([0.01, 0.04]), [0.02, 0.04]) and np.allclose(holm2([0.04, 0.01]), [0.04, 0.02]) and np.isnan(holm2([np.nan, 0.03])[0])
    mk = pd.DataFrame(dict(cell_class=["myeloid"] * 3 + ["neuronal"] * 3, gene=["A", "B", "C", "C", "D", "E"], rank=[1, 2, 3, 1, 2, 3]))
    assert panels(mk, 3) == {"myeloid": ["A", "B"], "neuronal": ["D", "E"]} and panels(mk, 2)["myeloid"] == ["A", "B"]  # shared gene C dropped only when both list it
    print("1. delta test detects a planted difference, not a null one; Holm and panel de-duplication correct")
    # 2. core rule: 200 genes significant and same-sign in both rodents; human agrees on the first 150 only
    n = 2000; genes = ["g%d" % i for i in range(n)]
    def tab(l2, fdr): return pd.DataFrame(dict(log2fc=l2, fdr=fdr, p=fdr / 5, k=3), index=genes)
    l2 = rng.normal(size=n); l2[:200] = np.abs(l2[:200]) + 0.5; fdr = np.r_[np.full(200, 0.001), np.full(n - 200, 0.5)]
    hl = rng.normal(size=n); hl[:150] = np.abs(hl[:150]) + 0.1; hl[150:200] = -np.abs(hl[150:200]) - 0.1
    mac = pd.Series(np.r_[np.ones(100), -np.ones(50)], index=genes[:100] + genes[100:150])
    t, s = core_table(tab(l2, fdr), tab(l2 * 0.8, fdr), tab(hl, np.full(n, 0.2)), mac, nb=500)
    assert s["rodent_significant_same_sign"] == 200 and s["core"] == 150 and s["four_species"] == 100 and s["three_species_macaque_discordant"] == 50, s
    assert s["perm_p_more_than_chance"] < 0.01 and abs(s["prop_same_sign_in_human"] - 0.75) < 1e-9 and set(t.direction) == {"up"}, s
    t0, s0 = core_table(tab(l2, np.full(n, 0.5)), tab(l2, np.full(n, 0.5)), tab(hl, np.full(n, 0.2)), mac, nb=50)
    assert s0["core"] == 0 and len(t0) == 0 and s0["perm_p_more_than_chance"] != s0["perm_p_more_than_chance"], s0   # empty set: NaN, not a p-value
    print("2. core rule recovers the planted set (150 of 200), tiers and chance reference correct; an empty rodent set gives no p-value")
    print("SELF-TEST PASSED")


if __name__ == "__main__":
    if "--selftest" in sys.argv: selftest()
    else:
        what = sys.argv[2] if len(sys.argv) > 2 else "all"
        if what in ("core", "all"): core(sys.argv[1])
        if what in ("h1", "all"): h1(sys.argv[1])
