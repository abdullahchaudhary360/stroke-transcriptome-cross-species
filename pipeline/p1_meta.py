# /// script
# requires-python = ">=3.11"
# dependencies = ["numpy>=1.26", "pandas>=2.1", "scipy>=1.11"]
# ///
"""Paper 1 core statistics (pre-registered plan, OSF draft section 9):
  1. per-gene random-effects meta-analysis of log2FC across datasets inside one stratum (REML tau^2, Hartung-Knapp CI, 95% PI, BH-FDR)
  2. cross-species concordance = Spearman(pooled animal log2FC, pooled human log2FC) over shared genes, plus Jaccard of
     significant same-direction genes; primary = noise-corrected (disattenuated) Spearman, 95% CI by leave-one-dataset-out jackknife
     (dataset bootstrap kept only for comparison: it biases this statistic, see selftest)
  3. H4 drug-target test: concordance inside a fixed gene set vs 10,000 random gene sets of equal size (one-sided, lower)
Input (long table, one row per dataset x gene): dataset, side ("animal"/"human"), gene (human orthologue), log2fc, se.
Run the self-test on simulated data:  uv run p1_meta.py --selftest
"""
import sys
import numpy as np
import pandas as pd
from scipy import stats


def reml_tau2(y, v, iters=100, tol=1e-10):
    """REML tau^2 for many genes at once. y, v: (genes x datasets) arrays with NaN for missing. Fisher scoring, tau^2 >= 0."""
    if y.shape[0] == 0: return np.zeros(0)
    m = ~np.isnan(y)
    y0, v0 = np.where(m, y, 0.0), np.where(m, v, 1.0)
    w = m / v0
    mu = (w * y0).sum(1) / w.sum(1)
    k = m.sum(1)  # ddof=1 is undefined for k<2, and nanvar warns on such a slice; those genes start at tau^2=0
    s2 = np.zeros(len(y)); multi = k > 1
    if multi.any(): s2[multi] = np.nanvar(np.where(m[multi], y[multi], np.nan), axis=1, ddof=1)
    tau2 = np.maximum(0.0, s2 - np.nanmean(np.where(m, v, np.nan), axis=1))  # moment start
    tau2 = np.nan_to_num(tau2)
    for _ in range(iters):
        w = m / (v0 + tau2[:, None])
        sw = w.sum(1)
        mu = (w * y0).sum(1) / sw
        r2 = m * (y0 - mu[:, None]) ** 2
        # REML score and information (Viechtbauer 2005, eq. for RE model with intercept only)
        score = 0.5 * ((w ** 2 * r2).sum(1) - w.sum(1) + (w ** 2).sum(1) / sw)
        info = 0.5 * ((w ** 2).sum(1) - 2 * (w ** 3).sum(1) / sw + ((w ** 2).sum(1) / sw) ** 2)
        new = np.maximum(0.0, tau2 + score / np.maximum(info, 1e-12))
        if np.nanmax(np.abs(new - tau2)) < tol: tau2 = new; break
        tau2 = new
    return tau2



# --- rerun 13 Dec 2026: same REML estimator, but each gene stops at its own convergence (speed only; checked against the original in code/check_reml.py) ---
_reml_tau2_original = reml_tau2
def reml_tau2(y, v, iters=100, tol=1e-10):
    if y.shape[0] == 0: return np.zeros(0)
    m = ~np.isnan(y); y0, v0 = np.where(m, y, 0.0), np.where(m, v, 1.0); k = m.sum(1); s2 = np.zeros(len(y)); multi = k > 1
    if multi.any(): s2[multi] = np.nanvar(np.where(m[multi], y[multi], np.nan), axis=1, ddof=1)
    tau2 = np.nan_to_num(np.maximum(0.0, s2 - np.nanmean(np.where(m, v, np.nan), axis=1))); act = np.where(multi)[0]
    for _ in range(iters):
        if not len(act): break
        mm, yy, vv, t2 = m[act], y0[act], v0[act], tau2[act]; w = mm / (vv + t2[:, None]); sw = w.sum(1); mu = (w * yy).sum(1) / sw; r2 = mm * (yy - mu[:, None]) ** 2; w2 = (w ** 2).sum(1)
        score = 0.5 * ((w ** 2 * r2).sum(1) - sw + w2 / sw); info = 0.5 * (w2 - 2 * (w ** 3).sum(1) / sw + (w2 / sw) ** 2)
        new = np.maximum(0.0, t2 + score / np.maximum(info, 1e-12)); tau2[act] = new; act = act[np.abs(new - t2) >= tol]
    return tau2


def meta_by_gene(df, min_k=2):
    """df: dataset, gene, log2fc, se (one side/stratum). Returns per-gene pooled estimate with HK CI, PI, I2, FDR.
    min_k=1 lets single-dataset genes pass through unchanged (used only inside split-half reliability)."""
    Y = df.pivot_table(index="gene", columns="dataset", values="log2fc", aggfunc="first")
    S = df.pivot_table(index="gene", columns="dataset", values="se", aggfunc="first").reindex_like(Y)
    y, v = Y.to_numpy(float), S.to_numpy(float) ** 2
    m = ~np.isnan(y); k = m.sum(1)
    keep = k >= min_k  # a pooled estimate needs >= 2 datasets; single-dataset genes are reported but not pooled
    y, v, m, k, genes = y[keep], v[keep], m[keep], k[keep], Y.index[keep]
    if min_k == 1 and (k == 1).all():
        mu = np.nansum(y, 1); se = np.sqrt(np.nansum(np.where(m, v, 0), 1))
        return pd.DataFrame(dict(gene=genes, k=k, log2fc=mu, se=se)).set_index("gene")
    tau2 = reml_tau2(y, v)
    np.seterr(divide="ignore", invalid="ignore")
    w = m / (np.where(m, v, 1.0) + tau2[:, None]); sw = w.sum(1)
    mu = (w * np.where(m, y, 0)).sum(1) / sw
    q_hk = (w * np.where(m, (y - mu[:, None]) ** 2, 0)).sum(1) / (k - 1)
    se_hk = np.sqrt(q_hk / sw)
    t = stats.t.ppf(0.975, k - 1)
    p = 2 * stats.t.sf(np.abs(mu / se_hk), k - 1)
    w_fe = m / np.where(m, v, 1.0)
    mu_fe = (w_fe * np.where(m, y, 0)).sum(1) / w_fe.sum(1)
    Q = (w_fe * np.where(m, (y - mu_fe[:, None]) ** 2, 0)).sum(1)
    I2 = np.where(Q > 0, np.maximum(0, (Q - (k - 1)) / Q), 0.0)
    tpi = stats.t.ppf(0.975, np.maximum(k - 2, 1))
    out = pd.DataFrame(dict(gene=genes, k=k, log2fc=mu, se=se_hk, ci_lo=mu - t * se_hk, ci_hi=mu + t * se_hk,
                            pi_lo=mu - tpi * np.sqrt(tau2 + se_hk ** 2), pi_hi=mu + tpi * np.sqrt(tau2 + se_hk ** 2),
                            tau2=tau2, I2=I2, p=p))
    out["fdr"] = bh(out.p.to_numpy())
    return out.set_index("gene")


def bh(p):
    """Benjamini-Hochberg over the non-missing p-values (NaN p -> NaN q; a NaN must not propagate to other genes: bug fixed 2026-11-17)."""
    p = np.asarray(p, float); q = np.full(len(p), np.nan); ok = np.isfinite(p); x = p[ok]; n = len(x)
    if n:
        o = np.argsort(x); r = np.empty(n); r[o] = np.minimum.accumulate((x[o] * n / np.arange(1, n + 1))[::-1])[::-1]; q[ok] = np.minimum(r, 1)
    return q


def concordance(a, h, fdr=0.05):
    """a, h: meta_by_gene outputs (animal, human). Spearman over shared genes + Jaccard of significant same-direction genes."""
    g = a.index.intersection(h.index)
    rho = stats.spearmanr(a.loc[g, "log2fc"], h.loc[g, "log2fc"]).statistic
    sa = {(x, np.sign(a.at[x, "log2fc"])) for x in g if a.at[x, "fdr"] < fdr}
    sh = {(x, np.sign(h.at[x, "log2fc"])) for x in g if h.at[x, "fdr"] < fdr}
    jac = len(sa & sh) / len(sa | sh) if (sa | sh) else np.nan
    return dict(n_genes=len(g), spearman=rho, jaccard=jac, n_sig_animal=len(sa), n_sig_human=len(sh))


def spearman_brown(r, ratio):
    """Generalised Spearman-Brown: reliability of a profile `ratio` times as long as the one measured.
    ratio=2 is the textbook 2r/(1+r). r <= 0 means the halves do not agree at all -> not estimable."""
    if not np.isfinite(r) or r <= 0: return np.nan
    return float(ratio * r / (1 + (ratio - 1) * r))


def reliability(df, n_split=20, seed=3, genes=None):
    """Split-half reliability of the pooled log2FC profile that enters the concordance.
    Splits DATASETS into two EQUAL halves, pools each half, Spearman between halves (averaged on Fisher-z),
    then Spearman-Brown extrapolated from half length to the full k datasets. Needs >= 2 datasets.

    Three bugs fixed 2026-11-25, all of which biased reliability downward:
      - with odd k the halves were len(k)//2 vs the rest (k=3 -> 1 vs 2). Unequal halves break the
        Spearman-Brown assumption, and the hard-coded factor 2 extrapolated to the wrong length.
        One dataset is now left out of each split so the halves are the same length, and the
        extrapolation uses the real ratio k/half.
      - the split correlations were averaged arithmetically instead of on Fisher-z.
      - the reliability was computed over genes present in >= 1 dataset, while the concordance it
        corrects is computed over genes pooled from >= 2 datasets on both sides. `genes` restricts it
        to that same gene set, so the correction refers to the profile it is applied to."""
    ds = df.dataset.unique()
    if len(ds) < 2: return np.nan
    if genes is not None:
        df = df[df.gene.isin(genes)]
        if df.empty: return np.nan
    half = len(ds) // 2
    rng = np.random.default_rng(seed); z = []
    for _ in range(n_split):
        perm = rng.permutation(ds); A, B = perm[:half], perm[half:2 * half]
        pa = meta_by_gene(df[df.dataset.isin(A)], min_k=1)
        pb = meta_by_gene(df[df.dataset.isin(B)], min_k=1)
        g = pa.index.intersection(pb.index)
        if len(g) < 3: continue
        r = stats.spearmanr(pa.loc[g, "log2fc"], pb.loc[g, "log2fc"]).statistic
        if np.isfinite(r): z.append(np.arctanh(np.clip(r, -0.999999, 0.999999)))
    if not z: return np.nan
    return spearman_brown(float(np.tanh(np.mean(z))), len(ds) / half)


def corrected_concordance(df_a, df_h):
    """PRIMARY metric proposal: noise-corrected (disattenuated) Spearman = raw / sqrt(rel_animal * rel_human).
    Removes the dependence of raw concordance on how many / how noisy the datasets are (needed for H2: mouse has far more data than primates)."""
    pa, ph = meta_by_gene(df_a), meta_by_gene(df_h)
    shared = pa.index.intersection(ph.index)      # the genes the Spearman is actually taken over
    raw = concordance(pa, ph)["spearman"]
    ra, rh = reliability(df_a, genes=shared), reliability(df_h, genes=shared)
    return dict(raw=raw, rel_animal=ra, rel_human=rh, corrected=raw / np.sqrt(ra * rh))


def jackknife_ci(df_a, df_h, stat="corrected"):
    """Leave-one-DATASET-out jackknife 95% CI (two-sample / stratified form: variance = sum over sides of (n_s-1)/n_s * sum (theta_i - mean_s)^2;
    t quantile with n_a + n_h - 2 df). Needs >= 3 datasets on BOTH sides (the statistic needs >= 2 per side after deletion); otherwise not estimable (NaN)."""
    full = corrected_concordance(df_a, df_h)[stat]; da, dh = df_a.dataset.unique(), df_h.dataset.unique()
    if len(da) < 3 or len(dh) < 3: return full, np.nan, np.nan
    ta = np.array([corrected_concordance(df_a[df_a.dataset != d], df_h)[stat] for d in da]); th = np.array([corrected_concordance(df_a, df_h[df_h.dataset != d])[stat] for d in dh])
    var = sum((len(t) - 1) / len(t) * ((t - t.mean()) ** 2).sum() for t in (ta, th)); half = stats.t.ppf(0.975, len(ta) + len(th) - 2) * np.sqrt(var)
    return full, full - half, full + half


def bootstrap_ci(df_a, df_h, B=200, seed=1):
    """Resample datasets (with replacement) inside each side; recompute pooled estimates and Spearman."""
    rng = np.random.default_rng(seed); da, dh = df_a.dataset.unique(), df_h.dataset.unique(); vals = []
    for _ in range(B):
        pick = lambda df, ds: pd.concat([df[df.dataset == d].assign(dataset=f"{d}#{i}") for i, d in enumerate(rng.choice(ds, len(ds)))])
        vals.append(concordance(meta_by_gene(pick(df_a, da)), meta_by_gene(pick(df_h, dh)))["spearman"])
    return np.nanpercentile(vals, [2.5, 97.5])


def geneset_test(a, h, geneset, n_perm=10000, seed=2, return_null=False):
    """H4: is concordance inside the drug-target set LOWER than in random sets of the same size? one-sided permutation p."""
    g = a.index.intersection(h.index); s = [x for x in geneset if x in g]
    if len(s) < 10: return dict(n_in_set=len(s), note="fewer than 10 measured targets: report descriptively only")
    x, y = a.loc[g, "log2fc"].rank().to_numpy(), h.loc[g, "log2fc"].rank().to_numpy(); pos = {k: i for i, k in enumerate(g)}
    obs = stats.spearmanr(x[[pos[k] for k in s]], y[[pos[k] for k in s]]).statistic
    rng = np.random.default_rng(seed)
    null = np.array([stats.spearmanr(x[i], y[i]).statistic for i in (rng.choice(len(g), len(s), replace=False) for _ in range(n_perm))])
    out = dict(n_in_set=len(s), spearman_in_set=obs, null_mean=null.mean(), p_lower=(1 + (null <= obs).sum()) / (1 + n_perm),
               null_p2_5=float(np.quantile(null, 0.025)), null_p97_5=float(np.quantile(null, 0.975)), p_higher=(1 + (null >= obs).sum()) / (1 + n_perm))
    return (out, null) if return_null else out   # same seed and draws as before: only extra descriptive fields were added (2026-12-01)


def simulate(n_genes=3000, n_animal=6, n_human=4, slope=0.6, tau=0.3, seed=0, target_slope=None, targets=None):
    rng = np.random.default_rng(seed)
    truth_h = rng.normal(0, 1, n_genes) * (rng.random(n_genes) < 0.3)   # 30% of genes respond in humans
    truth_a = slope * truth_h + rng.normal(0, 0.5, n_genes) * (rng.random(n_genes) < 0.3)
    genes = np.array([f"G{i}" for i in range(n_genes)])
    if targets is not None and target_slope is not None:  # drug targets: animal response unrelated to human (planted discordance)
        idx = np.isin(genes, targets); truth_a[idx] = target_slope * truth_h[idx] + rng.normal(0, 1, idx.sum())
    rows = []
    for side, truth, n in (("animal", truth_a, n_animal), ("human", truth_h, n_human)):
        for d in range(n):
            se = rng.uniform(0.15, 0.5, n_genes)
            est = truth + rng.normal(0, tau, n_genes) + rng.normal(0, se)
            obs = rng.random(n_genes) < 0.9  # each dataset misses ~10% of genes
            rows.append(pd.DataFrame(dict(dataset=f"{side}{d}", side=side, gene=genes[obs], log2fc=est[obs], se=se[obs])))
    return pd.concat(rows), truth_a, truth_h, genes


def selftest():
    from scipy.optimize import minimize_scalar
    # 1. REML matches direct maximisation of the restricted likelihood for random genes
    rng = np.random.default_rng(5); y = rng.normal(0, 1, (5, 7)); v = rng.uniform(0.05, 0.5, (5, 7)); y[0, 3] = np.nan
    t_fast = reml_tau2(y, v)
    for i in range(5):
        yi, vi = y[i][~np.isnan(y[i])], v[i][~np.isnan(y[i])]
        def nll(t):
            w = 1 / (vi + t); mu = (w * yi).sum() / w.sum()
            return 0.5 * (np.log(vi + t).sum() + np.log(w.sum()) + (w * (yi - mu) ** 2).sum())
        t_ref = minimize_scalar(nll, bounds=(0, 50), method="bounded", options=dict(xatol=1e-10)).x
        assert abs(t_fast[i] - t_ref) < 1e-4, (i, t_fast[i], t_ref)
    print("1. REML tau^2 matches direct likelihood maximisation (5/5 genes)")
    # 2. coverage of HK 95% CI for the pooled human effect (should be close to 95%)
    df, ta, th, genes = simulate(seed=11)
    h = meta_by_gene(df[df.side == "human"]); cover = ((h.ci_lo <= th[h.index.str[1:].astype(int)]) & (th[h.index.str[1:].astype(int)] <= h.ci_hi)).mean()
    assert 0.92 < cover < 0.98, cover
    print(f"2. Hartung-Knapp 95% CI coverage of the true human effect: {cover:.3f}")
    # 3. concordance: raw Spearman is attenuated by noise and depends on the number of datasets; the corrected metric is not
    a = meta_by_gene(df[df.side == "animal"]); c = concordance(a, h)
    true_rho = stats.spearmanr(ta, th).statistic
    lo, hi = bootstrap_ci(df[df.side == "animal"], df[df.side == "human"], B=60)
    print(f"3a. raw Spearman {c['spearman']:.3f} vs noise-free truth {true_rho:.3f}; dataset-bootstrap CI {lo:.3f}-{hi:.3f} "
          f"({'misses' if not lo < c['spearman'] < hi else 'covers'} its own estimate -> bootstrap rejected)")
    res = {}
    for na in (2, 6, 20):
        dfx, ta2, th2, _ = simulate(seed=21, n_animal=na, n_human=3)
        cc = corrected_concordance(dfx[dfx.side == "animal"], dfx[dfx.side == "human"]); res[na] = cc
        print(f"3b. {na:2d} animal vs 3 human datasets: raw {cc['raw']:.3f}  corrected {cc['corrected']:.3f}  (truth {stats.spearmanr(ta2, th2).statistic:.3f})")
    assert res[20]["raw"] - res[2]["raw"] > 0.05, "raw metric should depend on dataset count"
    assert abs(res[20]["corrected"] - res[2]["corrected"]) < abs(res[20]["raw"] - res[2]["raw"]), "correction should reduce that dependence"
    est, jlo, jhi = jackknife_ci(df[df.side == "animal"], df[df.side == "human"])
    print(f"3c. corrected {est:.3f}, leave-one-dataset-out 95% CI {jlo:.3f} to {jhi:.3f} (truth {true_rho:.3f})")
    # 4. H4 permutation test: detects planted discordance, stays calm when there is none (false-positive check)
    tg = [f"G{i}" for i in range(0, 3000, 25)]  # 120 "drug targets"
    df2, *_ = simulate(seed=12, targets=tg, target_slope=0.0)
    r_pos = geneset_test(meta_by_gene(df2[df2.side == "animal"]), meta_by_gene(df2[df2.side == "human"]), tg, n_perm=2000)
    r_null = geneset_test(a, h, tg, n_perm=2000)
    print(f"4. drug-target test: planted discordance p={r_pos['p_lower']:.4f}; no discordance p={r_null['p_lower']:.3f}")
    assert r_pos["p_lower"] < 0.01 and r_null["p_lower"] > 0.05
    # 5. type-I error of the gene-level test when nothing changes (should be ~5% nominal, FDR ~0 hits)
    df0 = df[df.side == "human"].copy(); df0["log2fc"] = rng.normal(0, df0.se.to_numpy() + 0.0)
    h0 = meta_by_gene(df0); print(f"5. null data: {100*(h0.p<0.05).mean():.1f}% of genes p<0.05, {(h0.fdr<0.05).sum()} genes FDR<0.05")
    assert (h0.p < 0.05).mean() < 0.08
    print("SELF-TEST PASSED")


if __name__ == "__main__":
    if "--selftest" in sys.argv: selftest()
    else: print(__doc__)
