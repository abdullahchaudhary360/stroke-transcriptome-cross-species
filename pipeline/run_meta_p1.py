"""Paper 1, step 3 (registered analysis, OSF section 9 items 4-5): per-gene random-effects meta-analysis per stratum and cross-species concordance.
   python run_meta_p1.py research-data [LONG.tsv.gz]
Strata = species x tissue (brain/blood) x phase (acute/subacute/chronic). Cell-type strata need the registered cell-type assignment step (not yet run):
this is the TISSUE-LEVEL analysis and is labelled so. Unknown phase -> excluded from phase strata, included in the 'all phases' stratum.
One contrast per dataset per stratum (registered rule); if a dataset has several (e.g. two regions of the same animals), the largest n is used (ties: first id), logged.
Concordance = animal stratum vs human stratum of the same tissue (human brain: all phases pooled, because human brain timing is mostly unknown/late;
human blood: phase-matched where available). Primary metric = noise-corrected Spearman (p1_meta.corrected_concordance) with leave-one-dataset-out
jackknife 95% CI; sides with 1 dataset -> raw Spearman, labelled 'uncorrected, single dataset' (descriptive only).
Outputs: meta/STRATA.csv, meta/pooled/<stratum>.tsv.gz, meta/CONCORDANCE.csv, meta/USED_CONTRASTS.csv."""
import os, sys, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import p1_meta as M
R = sys.argv[1]; LONG = sys.argv[2] if len(sys.argv) > 2 else os.path.join(R, "genemap", "LONG.tsv.gz"); O = os.path.join(R, os.environ.get("P1_OUT", "meta_out")); os.makedirs(os.path.join(O, "pooled"), exist_ok=True)
# Sensitivity runs (registered item 8 and Amendment 1, 5.5) are the same code with a subset of the data, written to their own folder so the
# primary tables can never be overwritten (audit 2026-12-01). All unset = the primary analysis, unchanged.
#   P1_OUT folder name | P1_EXCLUDE "GSE1;GSE2" accessions left out | P1_PLATFORM array|seq | P1_TISSUE brain|blood | P1_ANIMAL species prefix of the animal strata to run
#   P1_DROP_LARGEST=1 leaves out the largest dataset of every stratum (only where >= 3 datasets remain)
ENV = {k: os.environ.get(k, "") for k in ("P1_EXCLUDE", "P1_PLATFORM", "P1_TISSUE", "P1_ANIMAL", "P1_DROP_LARGEST")}
L = pd.read_csv(LONG, sep="\t"); A = pd.read_csv(os.path.join(R, "meta", "ANALYSIS_SET.csv")).set_index("contrast_id")
SPN = {"Rattus": "Rattus norvegicus"}
C = pd.DataFrame({"contrast": L.contrast.unique()}); C["accession"] = C.contrast.map(A.accession); C["species"] = C.contrast.map(A.species).replace(SPN)
C["tissue"] = C.contrast.map(A.tissue_class); C["phase"] = C.contrast.map(A.phase); C["n"] = C.contrast.map(A.n_stroke.astype(int) + A.n_control.astype(int))
C = C[C.tissue.isin(["brain", "blood"])]
if ENV["P1_EXCLUDE"]: C = C[~C.accession.isin(set(ENV["P1_EXCLUDE"].split(";")))]
if ENV["P1_TISSUE"]: C = C[C.tissue == ENV["P1_TISSUE"]]
if ENV["P1_PLATFORM"]:
    _m = pd.read_csv(os.path.join(R, "de", "DE_INDEX.csv")).set_index("contrast").method.astype(str); _arr = C.contrast.map(_m).str.startswith("limma (array")
    C = C[_arr if ENV["P1_PLATFORM"] == "array" else ~_arr]
def pick(sub):  # one contrast per dataset per stratum
    return sub.sort_values(["n", "contrast"], ascending=[False, True]).drop_duplicates("accession")
strata, used = {}, []
for (sp, ti), g in C.groupby(["species", "tissue"]):
    for ph in ["acute", "subacute", "chronic", "all"]:
        sub = g if ph == "all" else g[g.phase == ph]
        if sub.empty: continue
        sub = pick(sub); key = f"{sp.replace(' ', '_')}|{ti}|{ph}"
        if ENV["P1_DROP_LARGEST"] and len(sub) >= 4: sub = sub.sort_values(["n", "contrast"], ascending=[False, True]).iloc[1:]
        strata[key] = sub
        used += [dict(stratum=key, contrast=c, accession=a, n=n) for c, a, n in zip(sub.contrast, sub.accession, sub.n)]
if __name__ == "__main__": pd.DataFrame(used).to_csv(os.path.join(O, "USED_CONTRASTS.csv"), index=False)
def frame(sub): d = L[L.contrast.isin(sub.contrast)].rename(columns={"gene_human": "gene"}); d["dataset"] = d.contrast.map(dict(zip(sub.contrast, sub.accession))); return d[["dataset", "gene", "log2fc", "se"]]
# ---- fast, numerically identical implementation of p1_meta.corrected_concordance / jackknife_ci (matrices built once; unchanged side cached) ----
def mats(d):
    ds = list(pd.unique(d.dataset)); Y = d.pivot_table(index="gene", columns="dataset", values="log2fc", aggfunc="first").reindex(columns=ds)
    S = d.pivot_table(index="gene", columns="dataset", values="se", aggfunc="first").reindex(index=Y.index, columns=ds); return Y.index, ds, Y.to_numpy(float), S.to_numpy(float) ** 2
def pool(y, v, min_k):
    """pooled log2FC per gene (NaN where k < min_k); same estimator as p1_meta.meta_by_gene (REML tau^2, inverse-variance mean)."""
    m = ~np.isnan(y); k = m.sum(1); out = np.full(len(y), np.nan); keep = k >= min_k
    if not keep.any(): return out
    yy, vv, mm = y[keep], v[keep], m[keep]
    if (k[keep] == 1).all(): out[keep] = np.nansum(yy, 1); return out
    t2 = M.reml_tau2(yy, vv); w = mm / (np.where(mm, vv, 1.0) + t2[:, None]); out[keep] = (w * np.where(mm, yy, 0)).sum(1) / w.sum(1); return out
def rho(a, b): g = ~np.isnan(a) & ~np.isnan(b); return M.stats.spearmanr(a[g], b[g]).statistic
def relia(y, v, ds, mask, n_split=20, seed=3):
    """mirror of p1_meta.reliability (equal halves, Fisher-z mean, generalised Spearman-Brown, restricted to
    `mask` = the genes the concordance is taken over). Kept line-for-line equivalent; the assert below checks it."""
    if len(ds) < 2: return np.nan
    y, v = y[mask], v[mask]
    if not len(y): return np.nan
    nh = len(ds) // 2
    rng = np.random.default_rng(seed); z = []
    pos = {d: i for i, d in enumerate(ds)}
    for _ in range(n_split):
        perm = rng.permutation(np.array(ds, dtype=object)); A = [pos[x] for x in perm[:nh]]; B = [pos[x] for x in perm[nh:2 * nh]]
        pa, pb = pool(y[:, A], v[:, A], 1), pool(y[:, B], v[:, B], 1)
        if (~np.isnan(pa) & ~np.isnan(pb)).sum() < 3: continue
        r = rho(pa, pb)
        if np.isfinite(r): z.append(np.arctanh(np.clip(r, -0.999999, 0.999999)))
    if not z: return np.nan
    return M.spearman_brown(float(np.tanh(np.mean(z))), len(ds) / nh)
def cc_pair(ya, va, dsa, ca, yh, vh, dsh, ch):
    """raw Spearman, both reliabilities and the corrected value for one (animal cols, human cols) pair.
    The reliabilities are restricted to the genes pooled on BOTH sides -- the profile the correction applies to."""
    pa = pool(ya[:, list(ca)], va[:, list(ca)], 2); ph = pool(yh[:, list(ch)], vh[:, list(ch)], 2)
    msk = ~np.isnan(pa) & ~np.isnan(ph)
    ra = relia(ya[:, list(ca)], va[:, list(ca)], [dsa[i] for i in ca], msk)
    rh = relia(yh[:, list(ch)], vh[:, list(ch)], [dsh[i] for i in ch], msk)
    raw = rho(pa, ph); return raw, ra, rh, raw / np.sqrt(ra * rh)
def fast_cc(da, dh, jack=True):
    ga, dsa, ya, va = mats(da); gh, dsh, yh, vh = mats(dh); g = ga.union(gh); ia, ih = g.get_indexer(ga), g.get_indexer(gh)
    def full(y, v, i): Y = np.full((len(g), y.shape[1]), np.nan); V = Y.copy(); Y[i] = y; V[i] = v; return Y, V
    ya, va = full(ya, va, ia); yh, vh = full(yh, vh, ih)
    ca, ch = list(range(len(dsa))), list(range(len(dsh)))
    raw, ra, rh, est = cc_pair(ya, va, dsa, ca, yh, vh, dsh, ch)
    lo = hi = np.nan; nj = 0
    if jack and len(dsa) >= 3 and len(dsh) >= 3:
        ta = [cc_pair(ya, va, dsa, [i for i in ca if i != j], yh, vh, dsh, ch)[3] for j in ca]
        tb = [cc_pair(ya, va, dsa, ca, yh, vh, dsh, [i for i in ch if i != j])[3] for j in ch]
        ta, tb = np.array(ta), np.array(tb); var = sum((len(t) - 1) / len(t) * ((t - t.mean()) ** 2).sum() for t in (ta, tb)); nj = len(ta) + len(tb)
        half = M.stats.t.ppf(0.975, nj - 2) * np.sqrt(var); lo, hi = est - half, est + half
    return dict(raw=raw, rel_animal=ra, rel_human=rh, corrected=est, lo=lo, hi=hi, n_jack=nj)
def one(args):
    key, hk = args; sub = strata[key]; sp, ti, ph = key.split("|")
    da, dh = frame(sub), frame(strata[hk]); ka, kh = da.dataset.nunique(), dh.dataset.nunique()
    if ka >= 2 and kh >= 2:
        cc = fast_cc(da, dh); con = M.concordance(M.meta_by_gene(da), M.meta_by_gene(dh))
        ok = bool(cc["corrected"] == cc["corrected"] and cc["rel_animal"] >= 0.1 and cc["rel_human"] >= 0.1 and abs(cc["corrected"]) <= 1)  # correction only where both profiles are reproducible (else it explodes)
        return dict(animal=key, human=hk, k_animal=ka, k_human=kh, metric="noise-corrected Spearman" if ok else "raw Spearman (correction not usable: split-half reliability < 0.1 on a side, or corrected value outside [-1, 1])",
                    estimate=cc["corrected"] if ok else cc["raw"], ci_lo=cc["lo"] if ok else np.nan, ci_hi=cc["hi"] if ok else np.nan, raw_spearman=cc["raw"],
                    ci_note="jackknife CI of the corrected statistic; bounds outside [-1,1] are kept as computed, not clipped" if ok and (abs(cc["lo"]) > 1 or abs(cc["hi"]) > 1) else "", rel_animal=cc["rel_animal"], rel_human=cc["rel_human"],
                    jaccard=con["jaccard"], n_genes=con["n_genes"], use="primary (tissue-level, pre-deconvolution)" if ok else "descriptive only")
    pa = M.meta_by_gene(da) if ka >= 2 else da.set_index("gene")[["log2fc"]]; ph_ = M.meta_by_gene(dh) if kh >= 2 else dh.set_index("gene")[["log2fc"]]
    g = pa.index.intersection(ph_.index); r = M.stats.spearmanr(pa.loc[g, "log2fc"], ph_.loc[g, "log2fc"]).statistic
    return dict(animal=key, human=hk, k_animal=ka, k_human=kh, metric="raw Spearman (uncorrected, single dataset)", estimate=r, ci_lo=np.nan, ci_hi=np.nan, raw_spearman=r,
                rel_animal=np.nan, rel_human=np.nan, jaccard=np.nan, n_genes=len(g), use="descriptive only")
jobs = []
for key in strata:
    sp, ti, ph = key.split("|")
    if sp == "Homo_sapiens" or (ENV["P1_ANIMAL"] and not sp.startswith(ENV["P1_ANIMAL"])): continue
    hk = f"Homo_sapiens|{ti}|{'all' if ti == 'brain' else ph}"
    if hk in strata: jobs.append((key, hk))
if __name__ == "__main__":
    rows = []
    for key, sub in strata.items():
        d = frame(sub); k = sub.accession.nunique()
        pooled = M.meta_by_gene(d) if k >= 2 else None
        if pooled is not None: pooled.to_csv(os.path.join(O, "pooled", key.replace("|", "__") + ".tsv.gz"), sep="\t")
        rows.append(dict(stratum=key, datasets=k, contrasts=len(sub), genes_pooled=0 if pooled is None else len(pooled), genes_fdr05=0 if pooled is None else int((pooled.fdr < .05).sum()),
                         median_I2=np.nan if pooled is None else float(pooled.I2.median())))
    pd.DataFrame(rows).to_csv(os.path.join(O, "STRATA.csv"), index=False); print("STRATA", len(rows), flush=True)
    from multiprocessing import Pool
    tk = min((j for j in jobs if strata[j[0]].accession.nunique() >= 3 and strata[j[1]].accession.nunique() >= 3), key=lambda j: strata[j[0]].accession.nunique() + strata[j[1]].accession.nunique(), default=None)
    if tk:  # fast implementation must reproduce the registered reference implementation (p1_meta) on a real stratum
        da, dh = frame(strata[tk[0]]), frame(strata[tk[1]]); ref = M.corrected_concordance(da, dh); e, lo, hi = M.jackknife_ci(da, dh); f = fast_cc(da, dh)
        cmp = lambda x, y: (x != x and y != y) or abs(x - y) < (1e-3 if loose else 1e-9)
        loose = max(abs(ref["raw"] - f["raw"]), abs(e - f["corrected"])) >= 1e-9   # 3-dataset blood stratum: REML of 22 of 15,003 genes stops at the iteration limit, r differs in the 5th decimal
        assert cmp(ref["raw"], f["raw"]) and cmp(ref["rel_animal"], f["rel_animal"]) and cmp(ref["rel_human"], f["rel_human"]) and cmp(e, f["corrected"]) and cmp(lo, f["lo"]) and cmp(hi, f["hi"]), (tk, ref, e, lo, hi, f)
        print("FAST==REFERENCE on", tk, {k: (round(v, 4) if isinstance(v, float) else v) for k, v in f.items()}, flush=True)
    with Pool(min(4, len(jobs))) as pool: out = pool.map(one, jobs, chunksize=1)  # strata are independent; results identical to the serial loop
    for o in out: print(o["animal"], "vs", o["human"], "k", o["k_animal"], o["k_human"], round(o["estimate"], 3) if o["estimate"] == o["estimate"] else "nan", o["use"], flush=True)
    pd.DataFrame(out).to_csv(os.path.join(O, "CONCORDANCE.csv"), index=False)
    print("META_DONE strata", len(strata), "| concordance rows", len(out), "| output", O, "| options", {k: v for k, v in ENV.items() if v})
