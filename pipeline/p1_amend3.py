"""Paper 1 - analyses added by OSF Amendment 3 (osf.io/kmj4n; submitted 9 Dec 2026, approved 2026-12-09 05:39:06 UTC).
Nothing here was run on real data before that time. Pooling = the registered method (p1_meta.meta_by_gene: REML, Hartung-Knapp, BH).

Usage:  python p1_amend3.py ROOT JOB [--workers 3]
  ROOT  folder with genemap/LONG.tsv.gz, meta_out/USED_CONTRASTS.csv, meta_out/H4_TARGET_GENES.csv, meta_out/METAREG.csv,
        GEO_RELEASE_DATES.csv (accession, species, geo_public_date)
  JOB   check | validate | macaque | thresholds | holm | h4matched | boot_core | boot_corr | all_fast
Writes: ROOT/amend3_out/*.csv
"""
import os, sys, json, time
import numpy as np, pandas as pd
from scipy import stats
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import p1_meta as M

SEED, B = 20261209, 10000
ROOT = sys.argv[1] if len(sys.argv) > 1 else '.'
OUT = os.path.join(ROOT, 'amend3_out'); os.makedirs(OUT, exist_ok=True)
STRATA = {'mouse': 'Mus_musculus|brain|all', 'rat': 'Rattus_norvegicus|brain|all', 'human': 'Homo_sapiens|brain|all'}


# ---------- data ----------
def load():
    U = pd.read_csv(os.path.join(ROOT, 'meta_out', 'USED_CONTRASTS.csv'))
    want = U[U.stratum.isin(STRATA.values()) | (U.stratum.str.startswith('Macaca') & U.stratum.str.endswith('|brain|all'))]
    L = pd.read_csv(os.path.join(ROOT, 'genemap', 'LONG.tsv.gz'), sep='\t', usecols=['contrast', 'gene_human', 'log2fc', 'se'])
    L = L[L.contrast.isin(set(want.contrast))].rename(columns={'gene_human': 'gene'})
    out = {}
    for sp, st in STRATA.items():
        u = U[U.stratum == st]
        d = L[L.contrast.isin(set(u.contrast))].copy(); d['dataset'] = d.contrast.map(dict(zip(u.contrast, u.accession)))
        out[sp] = d[['dataset', 'gene', 'log2fc', 'se']]
    um = want[want.stratum.str.startswith('Macaca')]
    d = L[L.contrast.isin(set(um.contrast))].copy(); d['dataset'] = d.contrast.map(dict(zip(um.contrast, um.accession)))
    out['macaque'] = d[['dataset', 'gene', 'log2fc', 'se']]
    return out


def mats(df, genes=None):
    """genes x datasets matrices of log2FC and variance (first value per dataset and gene, as meta_by_gene)."""
    Y = df.pivot_table(index='gene', columns='dataset', values='log2fc', aggfunc='first')
    S = df.pivot_table(index='gene', columns='dataset', values='se', aggfunc='first').reindex_like(Y)
    if genes is not None: Y, S = Y.reindex(genes), S.reindex(genes)
    return Y.index, list(Y.columns), Y.to_numpy(float), S.to_numpy(float) ** 2


def reml_fast(y, v, iters=100, tol=1e-10):
    """M.reml_tau2 with the same start and Fisher scoring, but each gene stops once its own step is < tol
    (M stops all genes when the largest step is < tol). Differences are below tol; check() compares to M."""
    m = ~np.isnan(y); y0, v0 = np.where(m, y, 0.0), np.where(m, v, 1.0); k = m.sum(1)
    s2 = np.zeros(len(y)); multi = k > 1
    if multi.any(): s2[multi] = np.nanvar(np.where(m[multi], y[multi], np.nan), axis=1, ddof=1)
    tau2 = np.nan_to_num(np.maximum(0.0, s2 - np.nanmean(np.where(m, v, np.nan), axis=1)))
    act = np.where(k > 1)[0]  # one dataset: score is exactly 0, tau2 stays 0
    for _ in range(iters):
        if not len(act): break
        mm, yy, vv, t2 = m[act], y0[act], v0[act], tau2[act]
        w = mm / (vv + t2[:, None]); sw = w.sum(1); mu = (w * yy).sum(1) / sw; r2 = mm * (yy - mu[:, None]) ** 2
        w2 = (w ** 2).sum(1)
        score = 0.5 * ((w ** 2 * r2).sum(1) - sw + w2 / sw); info = 0.5 * (w2 - 2 * (w ** 3).sum(1) / sw + (w2 / sw) ** 2)
        new = np.maximum(0.0, t2 + score / np.maximum(info, 1e-12)); tau2[act] = new
        act = act[np.abs(new - t2) >= tol]
    return tau2


def pool_mat(y, v, min_k=2):
    """meta_by_gene on matrices (same formulas): returns mu, p, k with NaN where k < min_k."""
    m = ~np.isnan(y); k = m.sum(1); mu = np.full(len(y), np.nan); p = np.full(len(y), np.nan)
    keep = k >= min_k
    if keep.any():
        yy, vv, mm, kk = y[keep], v[keep], m[keep], k[keep]
        tau2 = reml_fast(yy, vv)
        with np.errstate(divide='ignore', invalid='ignore'):
            w = mm / (np.where(mm, vv, 1.0) + tau2[:, None]); sw = w.sum(1)
            mu_k = (w * np.where(mm, yy, 0)).sum(1) / sw
            q = (w * np.where(mm, (yy - mu_k[:, None]) ** 2, 0)).sum(1) / (kk - 1)
            se = np.sqrt(q / sw)
            p_k = 2 * stats.t.sf(np.abs(mu_k / se), kk - 1)
        mu[keep], p[keep] = mu_k, p_k
    return mu, p, k


def fdr_of(p):
    return M.bh(p)


# ---------- split ----------
def split():
    D = pd.read_csv(os.path.join(ROOT, 'GEO_RELEASE_DATES.csv'))
    D['date'] = pd.to_datetime(D.geo_public_date)
    U = pd.read_csv(os.path.join(ROOT, 'meta_out', 'USED_CONTRASTS.csv'))
    res = {}
    for sp in ('mouse', 'rat'):
        acc = U[U.stratum == STRATA[sp]].accession.unique()
        d = D[D.accession.isin(acc)].drop_duplicates('accession').sort_values(['date', 'accession'])  # ties broken by accession
        assert len(d) == len(acc), (sp, len(d), len(acc))
        n = len(d) * 2 // 3
        res[sp] = dict(discovery=list(d.accession[:n]), validation=list(d.accession[n:]),
                       cut_last_discovery=str(d.date.iloc[n - 1].date()), first_validation=str(d.date.iloc[n].date()))
    json.dump(res, open(os.path.join(OUT, 'SPLIT.json'), 'w'), indent=1)
    return res


# ---------- held-out validation (primary) ----------
def discovery_robust(data, sp_split, fdr=0.05):
    pm = M.meta_by_gene(data['mouse'][data['mouse'].dataset.isin(sp_split['mouse']['discovery'])])
    pr = M.meta_by_gene(data['rat'][data['rat'].dataset.isin(sp_split['rat']['discovery'])])
    g = pm.index.intersection(pr.index)
    sm, sr = np.sign(pm.loc[g, 'log2fc']), np.sign(pr.loc[g, 'log2fc'])
    rob = g[((pm.loc[g, 'fdr'] < fdr) & (pr.loc[g, 'fdr'] < fdr) & (sm == sr) & (sm != 0)).to_numpy()]
    return pm, pr, rob


def val_stat(sign_disc, mu_m, mu_r, idx):
    """share of genes idx whose pooled validation estimate has the discovery sign in both mouse and rat."""
    a, b, s = mu_m[idx], mu_r[idx], sign_disc[idx]
    ok = np.isfinite(a) & np.isfinite(b)
    return float(((np.sign(a) == s) & (np.sign(b) == s))[ok].mean()), int(ok.sum())


def _init(*a):
    global VM, VMv, VR, VRv, SIGN, IDX
    VM, VMv, VR, VRv, SIGN, IDX = a


def _boot_val(args):
    seed, n = args
    rng = np.random.default_rng(seed); out = []
    for _ in range(n):
        im = rng.integers(0, VM.shape[1], VM.shape[1]); ir = rng.integers(0, VR.shape[1], VR.shape[1])
        mu_m, _, _ = pool_mat(VM[:, im], VMv[:, im]); mu_r, _, _ = pool_mat(VR[:, ir], VRv[:, ir])
        out.append(val_stat(SIGN, mu_m, mu_r, IDX)[0])
    return out


def validate(workers=3):
    global VM, VMv, VR, VRv, SIGN, IDX
    data = load(); sp = split()
    pm, pr, rob = discovery_robust(data, sp)
    genes = pm.index.intersection(pr.index)
    _, _, VM, VMv = mats(data['mouse'][data['mouse'].dataset.isin(sp['mouse']['validation'])], genes)
    _, _, VR, VRv = mats(data['rat'][data['rat'].dataset.isin(sp['rat']['validation'])], genes)
    mu_m, _, k_m = pool_mat(VM, VMv); mu_r, _, k_r = pool_mat(VR, VRv)
    FULL = (VM, VMv, VR, VRv)
    SIGN = np.sign(pm.loc[genes, 'log2fc'].to_numpy())
    isrob = genes.isin(rob)
    both = np.isfinite(mu_m) & np.isfinite(mu_r)
    IDX = np.where(isrob & both)[0]
    obs, n_rob = val_stat(SIGN, mu_m, mu_r, IDX)
    all_idx = np.where(both & (SIGN != 0))[0]
    allp, n_all = val_stat(SIGN, mu_m, mu_r, all_idx)
    # matched null (BOX 5): non-robust genes, same decile of discovery |log2FC| (mean of mouse and rat) and
    # same quintile of number of contributing discovery datasets (mouse k + rat k); sign from the discovery mouse profile
    lfc = (np.abs(pm.loc[genes, 'log2fc'].to_numpy()) + np.abs(pr.loc[genes, 'log2fc'].to_numpy())) / 2
    kd = pm.loc[genes, 'k'].to_numpy() + pr.loc[genes, 'k'].to_numpy()
    pool_idx = np.where(~isrob & both & (SIGN != 0))[0]
    dec = pd.qcut(lfc, 10, labels=False, duplicates='drop'); quin = pd.qcut(kd, 5, labels=False, duplicates='drop')
    cell = dec * 10 + quin
    rng = np.random.default_rng(SEED)
    by = {c: pool_idx[cell[pool_idx] == c] for c in np.unique(cell[pool_idx])}
    need = pd.Series(cell[IDX]).value_counts()
    short = {int(c): (int(n), len(by.get(c, []))) for c, n in need.items() if len(by.get(c, [])) < n}  # cells drawn with replacement
    null = []
    for _ in range(B):
        pick = np.concatenate([rng.choice(by[c], n, replace=len(by[c]) < n) for c, n in need.items() if len(by.get(c, []))])
        null.append(val_stat(SIGN, mu_m, mu_r, pick)[0])
    null = np.array(null); thr = float(np.quantile(null, 0.975))
    # dataset bootstrap of the validation sets
    VM, VMv, VR, VRv = (x[IDX] for x in FULL); SIGN_full, SIGN = SIGN, SIGN[IDX]; IDX_full, IDX = IDX, np.arange(len(IDX))
    assert abs(val_stat(SIGN, *pool_mat(VM, VMv)[:1], pool_mat(VR, VRv)[0], IDX)[0] - obs) < 1e-12
    t0 = time.time(); per = B // workers
    with Pool(workers, _init, (VM, VMv, VR, VRv, SIGN, IDX)) as P: boot = sum(P.map(_boot_val, [(SEED + i, per + (B - per * workers if i == 0 else 0)) for i in range(workers)]), [])
    lo, hi = np.percentile(boot, [2.5, 97.5])
    # secondary
    rho = {}
    for s, mu, V in (('mouse', mu_m, None), ('rat', mu_r, None)):
        disc = (pm if s == 'mouse' else pr).loc[genes, 'log2fc'].to_numpy(); ok = np.isfinite(mu) & np.isfinite(disc)
        rho[s] = float(stats.spearmanr(disc[ok], mu[ok]).statistic)
    ph = M.meta_by_gene(data['human'])
    hr = rob.intersection(ph.index)
    hum = float((np.sign(ph.loc[hr, 'log2fc']) == np.sign(pm.loc[hr, 'log2fc'])).mean())
    res = dict(n_discovery_mouse=len(sp['mouse']['discovery']), n_validation_mouse=len(sp['mouse']['validation']),
               n_discovery_rat=len(sp['rat']['discovery']), n_validation_rat=len(sp['rat']['validation']),
               robust_genes_discovery=len(rob), robust_genes_measured_in_both_validation=n_rob,
               primary_same_sign_both_validation=obs, ci_lo=float(lo), ci_hi=float(hi), bootstrap_resamples=len(boot),
               all_gene_proportion=allp, all_genes_n=n_all, matched_null_p97_5=thr, matched_null_mean=float(null.mean()),
               decision='replicated' if lo > thr else 'not replicated', null_cells_drawn_with_replacement=json.dumps(short),
               spearman_discovery_vs_validation_mouse=rho['mouse'], spearman_discovery_vs_validation_rat=rho['rat'],
               discovery_robust_genes_measured_in_human=len(hr), same_sign_in_human=hum,
               bootstrap_seconds=round(time.time() - t0), seed=SEED)
    pd.Series(res).to_csv(os.path.join(OUT, 'A3_VALIDATION.csv'), header=['value'])
    np.save(os.path.join(OUT, 'A3_VALIDATION_BOOT.npy'), np.array(boot)); np.save(os.path.join(OUT, 'A3_VALIDATION_NULL.npy'), null)
    print(json.dumps(res, indent=1))


# ---------- quick self-check: pool_mat == meta_by_gene ----------
def check():
    data = load(); d = data['rat']
    ref = M.meta_by_gene(d)
    idx, _, y, v = mats(d); mu, p, k = pool_mat(y, v)
    s = pd.Series(mu, index=idx).dropna()
    assert np.allclose(s.reindex(ref.index).to_numpy(), ref.log2fc.to_numpy(), atol=1e-8)
    assert np.allclose(pd.Series(p, index=idx).reindex(ref.index).to_numpy(), ref.p.to_numpy(), atol=1e-8, equal_nan=True)
    t0 = time.time(); _, _, y, v = mats(data['mouse']); pool_mat(y, v)
    print('check ok: pool_mat matches meta_by_gene; mouse pooling takes %.2f s' % (time.time() - t0))


# ---------- the other Amendment 3 analyses ----------
def P(sp):
    f = {'mouse': 'Mus_musculus', 'rat': 'Rattus_norvegicus', 'human': 'Homo_sapiens'}[sp]
    return pd.read_csv(os.path.join(ROOT, 'meta_out', 'pooled', f + '__brain__all.tsv.gz'), sep='\t', index_col=0)


def robust(m, r, thr=0.05):
    g = m.index.intersection(r.index); sm, sr = np.sign(m.loc[g, 'log2fc']), np.sign(r.loc[g, 'log2fc'])
    return g[((m.loc[g, 'fdr'] < thr) & (r.loc[g, 'fdr'] < thr) & (sm == sr) & (sm != 0)).to_numpy()]


def thresholds():
    """BOX 6 (d): core agreement at FDR 0.01 / 0.05 / 0.10 (0.05 must reproduce 3,386 / 3,339 / 2,534)."""
    m, r, h = P('mouse'), P('rat'), P('human'); rows = []
    gall = m.index.intersection(h.index); allp = float((np.sign(m.loc[gall, 'log2fc']) == np.sign(h.loc[gall, 'log2fc'])).mean())
    for thr in (0.01, 0.05, 0.10):
        i = robust(m, r, thr); ih = i.intersection(h.index)
        same = int((np.sign(h.loc[ih, 'log2fc']) == np.sign(m.loc[ih, 'log2fc'])).sum()); bt = stats.binomtest(same, len(ih), allp)
        ci = stats.binomtest(same, len(ih)).proportion_ci()
        rows.append(dict(fdr_threshold=thr, robust_rodent_genes=len(i), measured_in_human=len(ih), same_sign_in_human=same,
                         proportion=same / len(ih), ci_lo=ci.low, ci_hi=ci.high, all_gene_proportion=allp, p_vs_all_gene_proportion=bt.pvalue))
    d = pd.DataFrame(rows); d.to_csv(os.path.join(OUT, 'A3_THRESHOLDS.csv'), index=False)
    print(d.round(4).to_string())


def holm():
    """BOX 5: Holm across the terms of the registered brain meta-regression (intercept excluded)."""
    R = pd.read_csv(os.path.join(ROOT, 'meta_out', 'METAREG.csv')); R = R[(R.model == 'brain') & (R.term != 'intercept')].copy()
    o = np.argsort(R.p.to_numpy()); n = len(o); adj = np.empty(n); run = 0
    for rank, j in enumerate(o): run = max(run, min(1, (n - rank) * R.p.iloc[j])); adj[j] = run
    R['p_holm'] = adj; R[['term', 'beta_z', 'ci_lo', 'ci_hi', 'p', 'p_holm']].to_csv(os.path.join(OUT, 'A3_METAREG_HOLM.csv'), index=False)
    print(R[['term', 'p', 'p_holm']].round(4).to_string(index=False))


def macaque():
    """BOX 4 (2): core genes (rodent robust, same sign in human) measured in macaque: share with the same sign in macaque,
    vs 10,000 equal-sized random sets drawn from genes measured in macaque (sign reference = pooled mouse), one-sided."""
    import amend1_p1 as A1
    mac, nmac = A1.macaque_profile(ROOT, 'brain'); m, r, h = P('mouse'), P('rat'), P('human')
    i = robust(m, r).intersection(h.index); core = i[(np.sign(h.loc[i, 'log2fc']) == np.sign(m.loc[i, 'log2fc'])).to_numpy()]
    cm = core.intersection(mac.index); obs = float((np.sign(mac[cm]) == np.sign(m.loc[cm, 'log2fc'])).mean())
    univ = mac.index.intersection(m.index); ms, ma = np.sign(m.loc[univ, 'log2fc'].to_numpy()), np.sign(mac[univ].to_numpy())
    rng = np.random.default_rng(SEED); null = np.array([(ma[x] == ms[x]).mean() for x in (rng.choice(len(univ), len(cm), replace=False) for _ in range(B))])
    res = dict(macaque_datasets=nmac, core_genes=len(core), core_measured_in_macaque=len(cm), same_sign_in_macaque=obs,
               random_mean=float(null.mean()), random_p97_5=float(np.quantile(null, .975)), p_one_sided=float((1 + (null >= obs).sum()) / (1 + B)))
    pd.Series(res).to_csv(os.path.join(OUT, 'A3_MACAQUE_BRIDGE.csv'), header=['value']); print(json.dumps(res, indent=1))


def h4matched():
    """BOX 6 (b): H4 for every registered list definition, random sets matched on the animal profile's standard error (deciles)
    and number of contributing datasets (quintiles), next to the registered size-matched sets (H4_SPEC.csv)."""
    import h4_spec_p1 as H
    F = pd.read_csv(os.path.join(ROOT, 'meta', 'H4_FINAL.csv'), dtype=str).fillna(''); h = P('human'); rows = []
    S = pd.read_csv(os.path.join(ROOT, 'meta_out', 'H4_SPEC.csv'))
    for sp, key in (('mouse', 'Mus_musculus__brain__all'), ('rat', 'Rattus_norvegicus__brain__all')):
        a = P(sp); g = a.index.intersection(h.index)
        x, y = a.loc[g, 'log2fc'].rank().to_numpy(), h.loc[g, 'log2fc'].rank().to_numpy()
        cell = pd.qcut(a.loc[g, 'se'].to_numpy(), 10, labels=False, duplicates='drop') * 10 + pd.qcut(a.loc[g, 'k'].to_numpy(), 5, labels=False, duplicates='drop')
        for name, keep, col in H.SPECS:
            genes, _ = H.gset(F, keep, col); s = g.get_indexer([z for z in genes if z in g]); s = s[s >= 0]
            if len(s) < 10: continue
            obs = stats.spearmanr(x[s], y[s]).statistic; others = np.setdiff1d(np.arange(len(g)), s)
            by = {c: others[cell[others] == c] for c in np.unique(cell[s])}; need = pd.Series(cell[s]).value_counts()
            rng = np.random.default_rng(SEED); null = np.empty(B)
            for b in range(B):
                pick = np.concatenate([rng.choice(by[c], n, replace=len(by[c]) < n) for c, n in need.items()])
                null[b] = stats.spearmanr(x[pick], y[pick]).statistic
            reg = S[(S.spec == name) & (S.animal == key)]
            rows.append(dict(spec=name, animal=key, n_in_set=len(s), spearman_in_set=obs, matched_null_mean=null.mean(),
                             matched_p_lower=(1 + (null <= obs).sum()) / (1 + B), matched_null_p97_5=np.quantile(null, .975),
                             size_matched_null_mean=reg.null_mean.iloc[0] if len(reg) else np.nan, size_matched_p_lower=reg.p_lower.iloc[0] if len(reg) else np.nan))
    d = pd.DataFrame(rows); d.to_csv(os.path.join(OUT, 'A3_H4_MATCHED.csv'), index=False)
    print(d[['spec', 'animal', 'n_in_set', 'spearman_in_set', 'matched_null_mean', 'matched_p_lower', 'size_matched_p_lower']].round(3).to_string(index=False))


def bh_family():
    """BOX 5: Benjamini-Hochberg across the p-values of the exploratory analyses of Amendments 1 and 3."""
    o = os.path.join(ROOT, 'meta_out'); rows = []
    c = pd.read_csv(os.path.join(o, 'CORE_SUMMARY.csv')).query("tissue == 'brain'").iloc[0]
    rows += [('A1 core gene set: more same-sign than chance (permutation)', c.perm_p_more_than_chance),
             ('A1 core gene set: same-sign share vs 0.5 (binomial)', c.binom_p_two_sided)]
    for f, lab in (('CORE_MARKER_ENRICHMENT', 'A1 core marker enrichment'), ('CORE_PATHWAYS', 'A1 core pathway enrichment')):
        d = pd.read_csv(os.path.join(o, f + '.csv')); col = 'cell_type' if 'cell_type' in d else 'pathway'
        rows += [('%s: %s %s' % (lab, r.core_direction, r[col]), r.p) for _, r in d.iterrows()]
    mb = pd.read_csv(os.path.join(OUT, 'A3_MACAQUE_BRIDGE.csv'), index_col=0)['value']
    rows.append(('A3 primate bridge (permutation)', float(mb['p_one_sided'])))
    d = pd.DataFrame(rows, columns=['test', 'p']); d['p_bh'] = M.bh(d.p.to_numpy())
    d.to_csv(os.path.join(OUT, 'A3_BH_EXPLORATORY.csv'), index=False)
    print(len(d), 'p-values;', (d.p < .05).sum(), 'p<0.05 unadjusted;', (d.p_bh < .05).sum(), 'after BH')
    print(d[~d.test.str.contains('pathway')].round(6).to_string(index=False))


# ---------- BOX 6 (a) + (c): dataset bootstrap ----------
def rel_mat(y, v, rows, n_split=20, seed=3):
    """M.reliability on matrices: same splits (seed 3, equal halves, Fisher-z mean, Spearman-Brown to k/half)."""
    y, v = y[rows], v[rows]; n = y.shape[1]
    if n < 2: return np.nan
    half = n // 2; rng = np.random.default_rng(seed); z = []
    for _ in range(n_split):
        perm = rng.permutation(n); A, Bh = perm[:half], perm[half:2 * half]
        a = pool_mat(y[:, A], v[:, A], 1)[0]; b = pool_mat(y[:, Bh], v[:, Bh], 1)[0]; ok = np.isfinite(a) & np.isfinite(b)
        if ok.sum() < 3: continue
        r = stats.spearmanr(a[ok], b[ok]).statistic
        if np.isfinite(r): z.append(np.arctanh(np.clip(r, -0.999999, 0.999999)))
    return M.spearman_brown(float(np.tanh(np.mean(z))), n / half) if z else np.nan


def _stats(cols):
    """one resample: measured + corrected Spearman (mouse-human, rat-human), core and all-gene same-sign share (mouse vs human)."""
    mu = {s: pool_mat(BY[s][0][:, c], BY[s][1][:, c])[0] for s, c in cols.items()}; out = {}
    for a in ('mouse', 'rat'):
        ok = np.isfinite(mu[a]) & np.isfinite(mu['human']); raw = stats.spearmanr(mu[a][ok], mu['human'][ok]).statistic
        ra = rel_mat(BY[a][0][:, cols[a]], BY[a][1][:, cols[a]], ok); rh = rel_mat(BY['human'][0][:, cols['human']], BY['human'][1][:, cols['human']], ok)
        out[a + '_measured'] = raw; out[a + '_corrected'] = raw / np.sqrt(ra * rh) if ra > 0 and rh > 0 else np.nan
    ok = np.isfinite(mu['mouse']) & np.isfinite(mu['human']); same = np.sign(mu['mouse']) == np.sign(mu['human'])
    out['all_gene_share'] = same[ok].mean(); c = ok & CORE; out['core_share'] = same[c].mean(); out['core_minus_all'] = out['core_share'] - out['all_gene_share']
    return out


def _init_boot(by, core):
    global BY, CORE
    BY, CORE = by, core


def _boot_chunk(args):
    seed, n = args; rng = np.random.default_rng(seed)
    return [_stats({s: rng.integers(0, BY[s][0].shape[1], BY[s][0].shape[1]) for s in BY}) for _ in range(n)]


def boot(workers=3, nb=B, out='A3_BOOTSTRAP'):
    global BY, CORE
    data = load(); genes = None; BY = {}
    for s in ('mouse', 'rat', 'human'):
        order = list(data[s].dataset.unique())  # same dataset order as M.reliability
        idx, cols, y, v = mats(data[s]); j = [cols.index(d) for d in order]; BY[s] = [y[:, j], v[:, j], idx]
    allg = BY['mouse'][2].union(BY['rat'][2]).union(BY['human'][2])
    for s in BY:
        r = BY[s][2].get_indexer(allg); y = np.full((len(allg), BY[s][0].shape[1]), np.nan); v = y.copy()
        y[r >= 0] = BY[s][0][r[r >= 0]]; v[r >= 0] = BY[s][1][r[r >= 0]]; BY[s] = (y, v)
    m, r, h = P('mouse'), P('rat'), P('human'); CORE = allg.isin(robust(m, r).intersection(h.index))
    full = _stats({s: np.arange(BY[s][0].shape[1]) for s in BY}); print('full data:', {k: round(x, 4) for k, x in full.items()}, flush=True)
    t0 = time.time(); per = [nb // workers + (1 if i < nb % workers else 0) for i in range(workers)]
    with Pool(workers, _init_boot, (BY, CORE)) as Pl: res = sum(Pl.map(_boot_chunk, [(SEED + 100 + i, n) for i, n in enumerate(per)]), [])
    d = pd.DataFrame(res); d.to_csv(os.path.join(OUT, out + '_DRAWS.csv.gz'), index=False)
    s = pd.DataFrame({'full_data': pd.Series(full), 'boot_lo': d.quantile(.025), 'boot_hi': d.quantile(.975), 'boot_median': d.median(), 'n_valid': d.notna().sum()})
    s.to_csv(os.path.join(OUT, out + '.csv')); print(s.round(4).to_string()); print('seconds', round(time.time() - t0))


# ---------- POST HOC (requested by the lead author 9 Dec 2026 after seeing the registered result; not registered) ----------
def _ph_init(*a):
    global PH
    PH = a


def _ph_chunk(args):
    seed, n = args; VM, VMv, VR, VRv, SIGN, IDX, by, need = PH; rng = np.random.default_rng(seed); out = []
    for _ in range(n):
        im = rng.integers(0, VM.shape[1], VM.shape[1]); ir = rng.integers(0, VR.shape[1], VR.shape[1])
        mu_m = pool_mat(VM[:, im], VMv[:, im])[0]; mu_r = pool_mat(VR[:, ir], VRv[:, ir])[0]
        pick = np.concatenate([rng.choice(by[c], k, replace=len(by[c]) < k) for c, k in need])
        a = val_stat(SIGN, mu_m, mu_r, IDX)[0]; b = val_stat(SIGN, mu_m, mu_r, pick)[0]; out.append((a, b, a - b))
    return out


def posthoc(workers=3, nb=B):
    """Same split, genes, matching and bootstrap as validate(); the matched random set is redrawn inside every
    resample, so robust genes and random genes are compared under the same resampling. Statistic: difference."""
    data = load(); sp = split(); pm, pr, rob = discovery_robust(data, sp); genes = pm.index.intersection(pr.index)
    _, _, VM, VMv = mats(data['mouse'][data['mouse'].dataset.isin(sp['mouse']['validation'])], genes)
    _, _, VR, VRv = mats(data['rat'][data['rat'].dataset.isin(sp['rat']['validation'])], genes)
    mu_m, _, _ = pool_mat(VM, VMv); mu_r, _, _ = pool_mat(VR, VRv); SIGN = np.sign(pm.loc[genes, 'log2fc'].to_numpy())
    isrob = genes.isin(rob); both = np.isfinite(mu_m) & np.isfinite(mu_r); IDX = np.where(isrob & both)[0]
    lfc = (np.abs(pm.loc[genes, 'log2fc'].to_numpy()) + np.abs(pr.loc[genes, 'log2fc'].to_numpy())) / 2
    kd = pm.loc[genes, 'k'].to_numpy() + pr.loc[genes, 'k'].to_numpy(); pool_idx = np.where(~isrob & both & (SIGN != 0))[0]
    cell = pd.qcut(lfc, 10, labels=False, duplicates='drop') * 10 + pd.qcut(kd, 5, labels=False, duplicates='drop')
    by = {c: pool_idx[cell[pool_idx] == c] for c in np.unique(cell[pool_idx])}
    need = [(c, int(k)) for c, k in pd.Series(cell[IDX]).value_counts().items() if len(by.get(c, []))]
    per = [nb // workers + (1 if i < nb % workers else 0) for i in range(workers)]; t0 = time.time()
    with Pool(workers, _ph_init, (VM, VMv, VR, VRv, SIGN, IDX, by, need)) as Pl:
        r = np.array(sum(Pl.map(_ph_chunk, [(SEED + 500 + i, n) for i, n in enumerate(per)]), []))
    lo, hi = np.percentile(r[:, 2], [2.5, 97.5])
    res = dict(label='POST HOC, not registered', robust_share_median=float(np.median(r[:, 0])), random_share_median=float(np.median(r[:, 1])),
               difference_median=float(np.median(r[:, 2])), difference_ci_lo=float(lo), difference_ci_hi=float(hi),
               share_of_resamples_robust_above_random=float((r[:, 2] > 0).mean()), resamples=len(r), seconds=round(time.time() - t0))
    pd.DataFrame(r, columns=['robust', 'matched_random', 'difference']).to_csv(os.path.join(OUT, 'A3_POSTHOC_DRAWS.csv.gz'), index=False)
    pd.Series(res).to_csv(os.path.join(OUT, 'A3_VALIDATION_POSTHOC.csv'), header=['value']); print(json.dumps(res, indent=1))


if __name__ == '__main__':
    job = sys.argv[2]; w = int(sys.argv[sys.argv.index('--workers') + 1]) if '--workers' in sys.argv else 3
    {'check': check, 'validate': lambda: validate(w), 'thresholds': thresholds, 'holm': holm, 'macaque': macaque, 'h4matched': h4matched, 'bh': bh_family, 'posthoc': lambda: posthoc(w, int(sys.argv[sys.argv.index('--nb') + 1]) if '--nb' in sys.argv else B), 'boot': lambda: boot(w, int(sys.argv[sys.argv.index('--nb') + 1]) if '--nb' in sys.argv else B, 'A3_BOOTSTRAP' if '--nb' not in sys.argv else 'A3_BOOTSTRAP_TEST')}[job]()
