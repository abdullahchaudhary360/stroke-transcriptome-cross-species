"""Paper 1 - exploratory analyses 1 and 2 of OSF Amendment 1 (osf.io/kmj4n, approved 2026-12-01T00:28 UTC).

  bench   matched-size benchmark: how well can k_h datasets agree at all? (k_h = number of human brain datasets)
  phase   phase matching between rodents (the registered H3 statistic, mouse <-> rat)

Usage:  python amend1b_p1.py research-data bench|phase|all
        python amend1b_p1.py --selftest
Reuses the registered strata and matrices of run_meta_p1 (one contrast per dataset per stratum).
Writes meta_out/BENCHMARK_MATCHED_SIZE.csv, BENCHMARK_DRAWS.csv, PHASE_MATCH_RODENT.csv, PHASE_MATCH_RODENT_PAIRS.csv
"""
import os, sys
import numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import p1_meta as M

SEED, DRAWS = 20261201, 1000
PHASES = ("acute", "subacute", "chronic")


def pool(y, v, min_k=2):
    """pooled log2FC per gene, NaN where fewer than min_k datasets: the estimator of run_meta_p1.pool / p1_meta.meta_by_gene
    (REML tau^2, inverse-variance mean). main() asserts it equals run_meta_p1.pool on a real stratum."""
    m = ~np.isnan(y); k = m.sum(1); out = np.full(len(y), np.nan); keep = k >= min_k
    if not keep.any(): return out
    yy, vv, mm = y[keep], v[keep], m[keep]
    if (k[keep] == 1).all(): out[keep] = np.nansum(yy, 1); return out
    t2 = M.reml_tau2(yy, vv); w = mm / (np.where(mm, vv, 1.0) + t2[:, None]); out[keep] = (w * np.where(mm, yy, 0)).sum(1) / w.sum(1); return out


def rho(a, b):
    g = ~np.isnan(a) & ~np.isnan(b)
    return stats.spearmanr(a[g], b[g]).statistic if g.sum() >= 3 else np.nan


def z(r):
    return np.arctanh(np.clip(r, -0.999999, 0.999999))


# ---------------------------------------------------------------- 1. matched-size benchmark

def bench_draws(y, v, k, other=None, draws=DRAWS, seed=SEED):
    """k datasets drawn without replacement and pooled; raw Spearman (a) with the pooled rest of the same species and
    (b) with `other` (a pooled profile of another species on the same gene rows), if given."""
    rng = np.random.default_rng(seed); n = y.shape[1]; out = []
    for _ in range(draws):
        idx = rng.choice(n, k, replace=False); rest = np.setdiff1d(np.arange(n), idx)
        p = pool(y[:, idx], v[:, idx])
        out.append((rho(p, pool(y[:, rest], v[:, rest])), rho(p, other) if other is not None else np.nan))
    return np.array(out)


def bench(R, out_dir):
    hk = "Homo_sapiens|brain|all"; kh = R.strata[hk].accession.nunique()
    S = {}
    for sp in ("Mus_musculus", "Rattus_norvegicus", "Homo_sapiens"):
        g, ds, y, v = R.mats(R.frame(R.strata[sp + "|brain|all"])); S[sp] = (pd.Index(g), ds, y, v)
    allg = S["Mus_musculus"][0].union(S["Rattus_norvegicus"][0]).union(S["Homo_sapiens"][0])
    def full(sp):
        g, ds, y, v = S[sp]; i = allg.get_indexer(g); Y = np.full((len(allg), y.shape[1]), np.nan); V = Y.copy(); Y[i] = y; V[i] = v; return Y, V
    F = {sp: full(sp) for sp in S}; P = {sp: pool(*F[sp]) for sp in S}
    assert np.allclose(np.nan_to_num(P["Homo_sapiens"]), np.nan_to_num(R.pool(*F["Homo_sapiens"], 2))), "pool() differs from run_meta_p1.pool"
    rows, draws = [], []
    for sp, osp in (("Mus_musculus", "Rattus_norvegicus"), ("Rattus_norvegicus", "Mus_musculus")):
        d = bench_draws(*F[sp], kh, other=P[osp]); obs = rho(P["Homo_sapiens"], P[sp])
        for name, col, ref in (("within-species ceiling: %d %s datasets vs the pooled rest of %s" % (kh, sp, sp), 0, sp),
                               ("between rodents: %d %s datasets vs pooled %s" % (kh, sp, osp), 1, osp)):
            x = d[:, col]; x = x[np.isfinite(x)]
            o = obs if col == 0 else rho(P["Homo_sapiens"], P[osp])
            rows.append(dict(benchmark=name, drawn_species=sp, reference=ref, k_drawn=kh, datasets_available=F[sp][0].shape[1], draws=len(x),
                             median=float(np.median(x)), p2_5=float(np.percentile(x, 2.5)), p97_5=float(np.percentile(x, 97.5)),
                             observed_human_vs_reference=o, observed_percentile_in_draws=float((x <= o).mean() * 100), observed_over_median=o / float(np.median(x))))
            draws += [dict(benchmark=name, rho=float(t)) for t in x]
        print(sp, {r["benchmark"][:26]: (round(r["median"], 3), round(r["observed_human_vs_reference"], 3)) for r in rows[-2:]}, flush=True)
    pd.DataFrame(rows).to_csv(os.path.join(out_dir, "BENCHMARK_MATCHED_SIZE.csv"), index=False)
    pd.DataFrame(draws).to_csv(os.path.join(out_dir, "BENCHMARK_DRAWS.csv"), index=False); print("BENCH_DONE")


# ---------------------------------------------------------------- 2. phase matching between rodents

def phase_match(A, Bm):
    """A: {phase: DataFrame genes x datasets (log2FC)} of the species whose datasets are tested.
    Bm: {phase: (gene index, datasets, y, v)} of the reference species (only phases with >= 2 datasets).
    Returns the per-dataset table and the summary with a two-sample leave-one-dataset-out jackknife CI
    (datasets of A and datasets of the reference; a dataset is left out of every phase it appears in)."""
    refs = sorted(Bm)
    def pooled_refs(drop=None):
        out = {}
        for q in refs:
            g, ds, y, v = Bm[q]; keep = [i for i, d in enumerate(ds) if d != drop]
            out[q] = pd.Series(pool(y[:, keep], v[:, keep]), index=g) if len(keep) >= 2 else None
        return out
    def pairs(P):
        rows = []
        for p in refs:
            if p not in A or P[p] is None: continue
            others = [q for q in refs if q != p and P[q] is not None]
            if not others: continue
            g = A[p].index
            for d in A[p].columns:
                x = A[p][d].to_numpy(float)
                rm = rho(x, P[p].reindex(g).to_numpy(float)); mis = [rho(x, P[q].reindex(g).to_numpy(float)) for q in others]
                mis = [t for t in mis if t == t]
                if rm == rm and mis: rows.append(dict(dataset=d, phase=p, rho_matched=rm, rho_mismatched=float(np.mean(mis)), diff_z=z(rm) - z(float(np.mean(mis)))))
        return pd.DataFrame(rows)
    t = pairs(pooled_refs())
    nph = t.groupby("phase").dataset.nunique() if len(t) else pd.Series(dtype=int)
    if (nph >= 3).sum() < 2:
        return t, dict(verdict="not testable (tested datasets are not spread over two phases with a reference: %s)" % dict(nph), k=len(t))
    est = float(t.diff_z.mean())
    ta = np.array([t[t.dataset != d].diff_z.mean() for d in sorted(t.dataset.unique())])
    bd = sorted({d for q in refs for d in Bm[q][1]})
    tb = np.array([pairs(pooled_refs(drop=d)).diff_z.mean() for d in bd])
    var = sum((len(x) - 1) / len(x) * ((x - x.mean()) ** 2).sum() for x in (ta, tb))
    half = stats.t.ppf(0.975, len(ta) + len(tb) - 2) * np.sqrt(var)
    return t, dict(k_tested=int(t.dataset.nunique()), k_reference=len(bd), rows=len(t), per_phase=str(dict(nph)), mean_diff_z=est, ci_lo=est - half, ci_hi=est + half,
                   mean_rho_matched=float(t.rho_matched.mean()), mean_rho_mismatched=float(t.rho_mismatched.mean()),
                   verdict="matched > mismatched (CI excludes 0)" if est - half > 0 else "mismatched > matched (CI excludes 0)" if est + half < 0 else "no difference shown (CI includes 0)")


def phase(R, out_dir):
    def mats(sp):
        out = {}
        for p in PHASES:
            key = "%s|brain|%s" % (sp, p)
            if key in R.strata: g, ds, y, v = R.mats(R.frame(R.strata[key])); out[p] = (pd.Index(g), ds, y, v)
        return out
    summ, allp = [], []
    for a, b in (("Mus_musculus", "Rattus_norvegicus"), ("Rattus_norvegicus", "Mus_musculus")):
        ma, mb = mats(a), mats(b)
        A = {p: pd.DataFrame(y, index=g, columns=ds) for p, (g, ds, y, v) in ma.items()}
        Bm = {p: x for p, x in mb.items() if len(x[1]) >= 2}
        t, s = phase_match(A, Bm)
        summ.append(dict(tested=a, reference=b, reference_phases=",".join(sorted(Bm)), **s)); allp.append(t.assign(tested=a, reference=b))
        print(a, "vs", b, s, flush=True)
    pd.DataFrame(summ).to_csv(os.path.join(out_dir, "PHASE_MATCH_RODENT.csv"), index=False)
    pd.concat(allp).to_csv(os.path.join(out_dir, "PHASE_MATCH_RODENT_PAIRS.csv"), index=False); print("PHASE_DONE")


# ---------------------------------------------------------------- self-test

def selftest():
    rng = np.random.default_rng(3); G = 1500; genes = pd.Index(["g%d" % i for i in range(G)])
    prof = {p: rng.normal(size=G) for p in PHASES}   # each phase has its own true profile
    def sim(p, n, effect, tag):
        ds = ["%s_%s%d" % (tag, p[:2], i) for i in range(n)]
        y = np.column_stack([(prof[p] if effect else prof["acute"]) * 0.8 + rng.normal(scale=0.8, size=G) for _ in range(n)]); return genes, ds, y, np.full((G, n), 0.64)
    for effect, want in ((True, "matched > mismatched (CI excludes 0)"), (False, "no difference shown (CI includes 0)")):
        Bm = {p: sim(p, 5, effect, "B") for p in PHASES}
        A = {p: pd.DataFrame(sim(p, 4, effect, "A")[2], index=genes, columns=["A_%s%d" % (p[:2], i) for i in range(4)]) for p in PHASES}
        t, s = phase_match(A, Bm); assert s["verdict"] == want, (effect, s)
    A1 = {"acute": A["acute"]}; t, s = phase_match(A1, Bm); assert s["verdict"].startswith("not testable"), s   # no crossover -> refused
    print("1. phase matching: planted phase effect detected, no effect -> CI includes 0, single-phase data refused")
    g, ds, y, v = sim("acute", 30, True, "S"); d3 = bench_draws(y, v, 3, draws=60)[:, 0]; d10 = bench_draws(y, v, 10, draws=60)[:, 0]
    assert 0 < np.median(d3) < np.median(d10) < 1, (np.median(d3), np.median(d10))   # fewer datasets -> lower ceiling
    assert np.allclose(pool(y[:, :4], v[:, :4]), M.meta_by_gene(pd.DataFrame(dict(dataset=np.repeat(ds[:4], G), gene=np.tile(genes, 4), log2fc=y[:, :4].T.ravel(), se=0.8))).log2fc.reindex(genes).to_numpy())
    print("2. benchmark: 3 datasets agree less with the rest than 10 do (median %.2f < %.2f); pool() equals p1_meta.meta_by_gene" % (np.median(d3), np.median(d10)))
    print("SELF-TEST PASSED")


if __name__ == "__main__":
    if "--selftest" in sys.argv: selftest()
    else:
        root = sys.argv[1]; what = sys.argv[2] if len(sys.argv) > 2 else "all"
        sys.argv = [sys.argv[0], root]   # run_meta_p1 reads argv[2] as the LONG file
        import run_meta_p1 as R
        out = os.path.join(root, "meta_out")
        if what in ("bench", "all"): bench(R, out)
        if what in ("phase", "all"): phase(R, out)
