"""Paper 1, registered analysis item 6 and hypotheses H2 / H3.

Item 6 registers a meta-regression of cross-species concordance on
"species, model type, occlusion duration, phase, region, sex, age and platform".
Model type and occlusion duration are read from meta/MODEL_TYPE.csv (extracted 2026-12-01 from the GEO
series text, filled only where the record states them). Stroke model enters the main model as a seventh
term; occlusion duration is stated for too few datasets to sit in that model without dropping most of
the data, so it is fitted alone in the datasets that state it and labelled as such. Without that file
the script runs the six terms on disk and says so.

Unit of analysis: ONE ANIMAL DATASET. The concordance of a single dataset against the pooled human
profile of the same tissue is the only level at which region / sex / age / platform actually vary --
they are dataset properties, not stratum properties, and a stratum-level regression would have ~20
points for 6 covariates. This also makes H2 testable: at stratum level the macaques have k=1 and the
registered single-dataset rule makes them descriptive only, while at dataset level there are several
primate datasets.

  y_i  = Fisher z of Spearman(dataset i log2FC, pooled human log2FC), over genes shared by both
  v_i  = 1 / (n_shared_i - 3)                     (the standard variance of Fisher's z)
  model: random-effects meta-regression, REML tau^2, Knapp-Hartung t inference

H2 (registered): the primate-vs-rodent coefficient is positive -> one-sided test on that coefficient.
H3 (registered): phase-matched concordance exceeds phase-mismatched, jackknife CI excluding 0.
     Only human BLOOD has usable phase strata; human brain is pooled over all phases because the
     timing is mostly unknown, so H3 is tested in blood and reported as such.

Usage:  python metareg_p1.py research-data
        python metareg_p1.py --selftest
Output: meta_out/DATASET_CONCORDANCE.csv, meta_out/METAREG.csv, meta_out/H2_TEST.csv, meta_out/H3_TEST.csv
"""
import os, sys, glob
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import p1_meta as M
from scipy import stats

PRIMATES = ("Macaca fascicularis", "Macaca mulatta", "Macaca_fascicularis", "Macaca_mulatta")
MIN_GENES = 200          # a dataset with fewer shared genes is not a usable concordance point


# ---------------------------------------------------------------- meta-regression

def reml_metareg(y, v, X, iters=200, tol=1e-12):
    """Random-effects meta-regression by REML (Viechtbauer 2005) with Knapp-Hartung t inference.
    y (n,), v (n,) sampling variances, X (n,p) design including the intercept column.
    Returns dict(beta, se, t, p, ci_lo, ci_hi, tau2, df, qe, i2)."""
    y, v, X = np.asarray(y, float), np.asarray(v, float), np.asarray(X, float)
    n, p = X.shape
    tau2 = max(0.0, float(np.var(y, ddof=1) - np.mean(v))) if n > 1 else 0.0
    for _ in range(iters):
        w = 1.0 / (v + tau2)
        XtW = X.T * w
        A = np.linalg.pinv(XtW @ X)
        b = A @ (XtW @ y)
        r = y - X @ b
        num = float(w ** 2 @ (r ** 2 - v) + np.trace(A @ (X.T * w ** 2) @ X))
        den = float((w ** 2).sum())
        # fixed point of the REML equation, NOT an increment: tau^2 = [sum w^2 (r^2 - v) + tr(A X'W^2X)] / sum w^2
        new = max(0.0, num / den) if den > 0 else 0.0
        if abs(new - tau2) < tol:
            tau2 = new
            break
        tau2 = new
    w = 1.0 / (v + tau2)
    XtW = X.T * w
    A = np.linalg.pinv(XtW @ X)
    b = A @ (XtW @ y)
    r = y - X @ b
    df = max(n - p, 1)
    s2 = float(w @ (r ** 2)) / df                              # Knapp-Hartung scale
    cov = A * max(s2, 1e-12)
    se = np.sqrt(np.clip(np.diag(cov), 0, None))
    t = np.divide(b, se, out=np.zeros_like(b), where=se > 0)
    pv = 2 * stats.t.sf(np.abs(t), df)
    q = stats.t.ppf(0.975, df)
    wf = 1.0 / v
    Xf = X
    Af = np.linalg.pinv((Xf.T * wf) @ Xf)
    rf = y - Xf @ (Af @ ((Xf.T * wf) @ y))
    qe = float(wf @ (rf ** 2))
    i2 = max(0.0, (qe - (n - p)) / qe) if qe > 0 else 0.0
    return dict(beta=b, se=se, t=t, p=pv, ci_lo=b - q * se, ci_hi=b + q * se,
                tau2=tau2, df=df, qe=qe, i2=i2, n=n)


def design(d, terms):
    """treatment-coded design matrix for the given columns; returns (X, names). Reference level = the
    most frequent category, so coefficients read as 'relative to the commonest case'."""
    cols = [np.ones(len(d))]
    names = ["intercept"]
    for t in terms:
        s = d[t]
        if pd.api.types.is_numeric_dtype(s) and s.nunique(dropna=True) > 4:
            x = s.astype(float)
            x = x.fillna(x.mean())
            cols.append(((x - x.mean()) / (x.std(ddof=1) or 1.0)).to_numpy())
            names.append("%s (z)" % t)
            continue
        s = s.fillna("unknown").astype(str)
        if s.nunique() < 2:
            continue
        ref = s.value_counts().index[0]
        for lev in [l for l in sorted(s.unique()) if l != ref]:
            cols.append((s == lev).astype(float).to_numpy())
            names.append("%s: %s vs %s" % (t, lev, ref))
    return np.column_stack(cols), names


# ---------------------------------------------------------------- per-dataset concordance

def fisher_z(r):
    return np.arctanh(np.clip(r, -0.999999, 0.999999))


def dataset_vs_reference(d_one, ref_pooled):
    """Spearman of one dataset's log2FC against a pooled reference profile. Returns (rho, n_shared)."""
    s = d_one.groupby("gene").log2fc.mean()
    g = s.index.intersection(ref_pooled.index)
    if len(g) < MIN_GENES:
        return np.nan, len(g)
    return stats.spearmanr(s.loc[g], ref_pooled.loc[g]).statistic, len(g)


def pooled_human(L, A, tissue, phase=None):
    """pooled human log2FC profile for a tissue (optionally one phase). Returns a Series or None."""
    h = A[(A.species == "Homo sapiens") & (A.tissue_class == tissue) & A.index.isin(set(L.contrast))]
    if phase is not None:
        h = h[h.phase == phase]
    h = h.assign(n=h.n_stroke.astype(int) + h.n_control.astype(int), cid=h.index)   # one contrast per dataset, as in the
    h = h.sort_values(["n", "cid"], ascending=[False, True]).drop_duplicates("accession")  # registered strata (run_meta_p1.pick)
    ids = set(h.index)
    d = L[L.contrast.isin(ids)]
    if d.empty or d.contrast.nunique() < 2:
        return None
    d = d.rename(columns={"gene_human": "gene"}).assign(dataset=lambda x: x.contrast)
    return M.meta_by_gene(d[["dataset", "gene", "log2fc", "se"]]).log2fc


def one_per_dataset(d):
    """the unit of the meta-regression is one animal DATASET (audit 2026-12-01: contrasts of the same accession were
    entering as independent rows). Rule = run_meta_p1.pick: largest n, ties broken by contrast id."""
    return d.sort_values(["n", "contrast"], ascending=[False, True]).drop_duplicates("accession")


def full_rank(X, names):
    """drop columns that add no rank (exactly aliased terms would otherwise share an effect silently under pinv).
    Returns X, names, dropped names."""
    keep, r = [], 0
    for j in range(X.shape[1]):
        r2 = np.linalg.matrix_rank(X[:, keep + [j]])
        if r2 > r: keep.append(j); r = r2
    return X[:, keep], [names[j] for j in keep], [names[j] for j in range(X.shape[1]) if j not in keep]


def age_class(text, species):
    """rodent age class from the age string of the sample sheet. Cut-offs fixed on 2026-12-01 before any age result
    was looked at: young < 13 weeks, adult 13 weeks to < 10 months, middle-aged 10 to < 18 months, aged >= 18 months.
    Ranges use their midpoint; 'aged'/'old', 'young', 'adult' without a number map to that word. Primates and
    unparseable strings stay 'unknown' (never guessed)."""
    import re
    t = str(text or "").strip().lower()
    if not t or not str(species).startswith(("Mus", "Rattus")): return "unknown"
    m = re.search(r"(\d+(?:\.\d+)?)(?:\s*(?:-|to|–)\s*(\d+(?:\.\d+)?))?\s*-?\s*(day|d\b|week|wk|w\b|month|mo\b|m\b|year|yr)", t)
    if not m and "post natal day" in t or "postnatal day" in t or re.search(r"\bp\d+", t):
        m2 = re.search(r"(?:day|p)\s*(\d+)(?:\s*-\s*(\d+))?", t)
        if m2: lo = float(m2.group(1)); hi = float(m2.group(2) or lo); w = (lo + hi) / 2 / 7; m = None
        else: w = None
    elif m:
        lo = float(m.group(1)); hi = float(m.group(2) or lo); u = m.group(3)
        k = 1 / 7 if u.startswith("d") else 1.0 if u.startswith("w") else 4.345 if u.startswith("m") else 52.18
        w = (lo + hi) / 2 * k
    else: w = None
    if w is None:
        return "aged" if re.search(r"\b(aged|old)\b", t) and "week old" not in t and "month old" not in t else "young" if "young" in t else "adult" if "adult" in t else "unknown"
    return "young" if w < 13 else "adult" if w < 43.45 else "middle-aged" if w < 78.21 else "aged"


def curated_sex(x):
    return {"male only": "male", "female only": "female", "both sexes": "mixed"}.get(x, "unknown")


def curated_age(x):
    b = x.split(" (")[0]
    return b if b in ("young", "adult", "middle-aged", "aged") else "mixed" if x.startswith("multiple groups") else "unknown"


def sheet_covariates(root):
    """per-dataset region / sex / age / hours from the per-sample sheets.
    A field that is not unique within a dataset becomes 'mixed'; a field that is empty stays unknown
    (the protocol forbids guessing a field that is not stated)."""
    rows = []
    for f in glob.glob(os.path.join(root, "meta", "sample_sheets", "*.tsv")):
        if os.path.basename(f).startswith("._"):
            continue
        try:
            t = pd.read_csv(f, sep="\t", dtype=str)
        except Exception:
            continue
        acc = os.path.basename(f)[:-4]
        out = dict(accession=acc)
        sp = str(t["species"].dropna().iloc[0]) if "species" in t.columns and t["species"].notna().any() else ""
        for c in ("region", "sex", "age"):
            if c not in t.columns:
                out[c] = "unknown"
                continue
            vals = {str(x).strip().lower() for x in t[c].dropna() if str(x).strip()}
            if c == "age":   # free-text ages gave 29 one-off levels (audit 2026-12-01): map to classes first
                vals = {age_class(x, sp) for x in vals} - {"unknown"}
            vals = sorted(vals)
            out[c] = "unknown" if not vals else (vals[0] if len(vals) == 1 else "mixed")
        hrs = pd.to_numeric(t.get("timepoint_h"), errors="coerce").dropna() if "timepoint_h" in t.columns else pd.Series(dtype=float)
        out["hours"] = float(hrs.median()) if len(hrs) else np.nan
        rows.append(out)
    return pd.DataFrame(rows).set_index("accession") if rows else pd.DataFrame()


def build(root, long_path=None):
    L = pd.read_csv(long_path or os.path.join(root, "genemap", "LONG.tsv.gz"), sep="\t")
    A = pd.read_csv(os.path.join(root, "meta", "ANALYSIS_SET.csv")).set_index("contrast_id")
    A["species"] = A.species.replace({"Rattus": "Rattus norvegicus"})
    cov = sheet_covariates(root)
    fc = os.path.join(root, "meta", "DATASET_COVARIATES.csv")  # two-reader sex/age table (2026-12-01); when present it replaces the sample-sheet sex/age text
    cur = pd.read_csv(fc, dtype=str).fillna("").set_index("accession") if os.path.exists(fc) else pd.DataFrame()
    assert cur.index.is_unique, "DATASET_COVARIATES.csv: repeated accession"
    fm = os.path.join(root, "meta", "MODEL_TYPE.csv")  # stroke model / occlusion time as stated in GEO; absent or blank = not stated
    mt = pd.read_csv(fm).set_index("accession") if os.path.exists(fm) else pd.DataFrame(columns=["model_class", "occlusion_min"])
    refs = {t: pooled_human(L, A, t) for t in ("brain", "blood")}
    rows = []
    for cid, d in L.groupby("contrast"):
        if cid not in A.index:
            continue
        a = A.loc[cid]
        if a.species == "Homo sapiens" or a.tissue_class not in ("brain", "blood"):
            continue
        ref = refs.get(a.tissue_class)
        if ref is None:
            continue
        d = d.rename(columns={"gene_human": "gene"})
        rho, ng = dataset_vs_reference(d, ref)
        c = cov.loc[a.accession] if (len(cov) and a.accession in cov.index) else {}
        if a.accession in cur.index:
            c = dict(c, sex=curated_sex(cur.at[a.accession, "sex"]), age=curated_age(cur.at[a.accession, "age_class"]))
        rows.append(dict(contrast=cid, accession=a.accession, species=a.species,
                         primate=int(a.species in PRIMATES), tissue=a.tissue_class,
                         phase=a.phase if isinstance(a.phase, str) else "unknown",
                         platform=a.platform, n=int(a.n_stroke) + int(a.n_control),
                         region=c.get("region", "unknown"), sex=c.get("sex", "unknown"),
                         age=c.get("age", "unknown"), hours=c.get("hours", np.nan),
                         stroke_model=mt.model_class.get(a.accession, "not stated"),
                         occl_min=pd.to_numeric(mt.occlusion_min, errors="coerce").get(a.accession, np.nan),
                         rho=rho, n_genes=ng, z=fisher_z(rho) if rho == rho else np.nan,
                         v=1.0 / (ng - 3) if ng > 3 else np.nan))
    return pd.DataFrame(rows), L, A


# ---------------------------------------------------------------- H3

def h3_blood(L, A, dat):
    """phase-matched minus phase-mismatched concordance, in blood, paired within dataset.
    Jackknife (leave-one-dataset-out) CI on the mean difference; registered rule: CI must exclude 0."""
    phases = [p for p in ("acute", "subacute", "chronic")
              if pooled_human(L, A, "blood", p) is not None]
    if len(phases) < 2:
        return pd.DataFrame(), dict(note="fewer than two human blood phase strata: H3 not testable", k=0)
    refs = {p: pooled_human(L, A, "blood", p) for p in phases}
    nphase = dat[(dat.tissue == "blood") & dat.phase.isin(phases)].groupby("phase").accession.nunique()
    if (nphase >= 3).sum() < 2:   # audit 2026-12-01: without animal datasets in two phases, "matched minus mismatched"
        # is only "reference A minus reference B" for every row and says nothing about phase matching
        return pd.DataFrame(), dict(note="animal blood datasets are not spread over two phases that have a human reference "
                                         "(need >= 3 datasets in each of 2 phases; have %s): H3 not testable" % dict(nphase), k=0)
    out = []
    for _, r in dat[(dat.tissue == "blood") & dat.phase.isin(phases)].iterrows():
        d = L[L.contrast == r.contrast].rename(columns={"gene_human": "gene"})
        zm, _ = dataset_vs_reference(d, refs[r.phase])
        mism = [dataset_vs_reference(d, refs[p])[0] for p in phases if p != r.phase]
        mism = [x for x in mism if x == x]
        if zm != zm or not mism:
            continue
        out.append(dict(contrast=r.contrast, species=r.species, phase=r.phase,
                        rho_matched=zm, rho_mismatched=float(np.mean(mism)),
                        diff_z=fisher_z(zm) - fisher_z(float(np.mean(mism)))))
    t = pd.DataFrame(out)
    if len(t) < 3:
        return t, dict(note="fewer than 3 usable blood datasets: jackknife CI not estimable", k=len(t))
    x = t.diff_z.to_numpy()
    est = float(x.mean())
    th = np.array([np.delete(x, i).mean() for i in range(len(x))])
    var = (len(th) - 1) / len(th) * ((th - th.mean()) ** 2).sum()
    half = stats.t.ppf(0.975, len(th) - 1) * np.sqrt(var)
    return t, dict(k=len(x), mean_diff_z=est, ci_lo=est - half, ci_hi=est + half,
                   verdict="H3 supported (matched > mismatched, CI excludes 0)" if est - half > 0 else
                           "H3 contradicted (mismatched > matched, CI excludes 0)" if est + half < 0 else
                           "H3 not supported (CI includes 0)")


# ---------------------------------------------------------------- self-test

def selftest():
    rng = np.random.default_rng(0)
    n = 120
    d = pd.DataFrame(dict(primate=rng.integers(0, 2, n),
                          phase=rng.choice(["acute", "subacute", "chronic"], n),
                          junk=rng.choice(["a", "b"], n)))
    true_primate, true_tau = 0.40, 0.15
    v = rng.uniform(0.004, 0.02, n)
    mu = 0.30 + true_primate * d.primate + 0.0 * (d.junk == "b")
    y = mu + rng.normal(0, true_tau, n) + rng.normal(0, np.sqrt(v))
    X, names = design(d, ["primate", "junk"])
    r = reml_metareg(y, v, X)
    ip = [i for i, s in enumerate(names) if s.startswith("primate")][0]
    ij = [i for i, s in enumerate(names) if s.startswith("junk")][0]
    # design() makes the COMMONEST level the reference, so the dummy may be "1 vs 0" or "0 vs 1"
    sign = -1.0 if names[ip].startswith("primate: 0 vs") else 1.0
    got = sign * r["beta"][ip]
    lo, hi = sorted((sign * r["ci_lo"][ip], sign * r["ci_hi"][ip]))
    assert abs(got - true_primate) < 0.12, (names[ip], got, true_primate)
    assert lo > 0, "a real effect of 0.40 must be detected (%s: %.3f, CI %.3f-%.3f)" % (names[ip], got, lo, hi)
    assert r["ci_lo"][ij] < 0 < r["ci_hi"][ij], "a null covariate must not come out significant"
    assert abs(r["tau2"] - true_tau ** 2) < 0.01, (r["tau2"], true_tau ** 2)
    print("1. meta-regression recovers a planted effect %.3f (true %.2f, 95%% CI %.3f-%.3f), "
          "leaves a null covariate at %+.3f (CI %.3f-%.3f), tau^2 %.4f (true %.4f)"
          % (got, true_primate, lo, hi,
             r["beta"][ij], r["ci_lo"][ij], r["ci_hi"][ij], r["tau2"], true_tau ** 2))
    # Knapp-Hartung coverage of the intercept-only model under the null
    cov = 0
    for s in range(300):
        g = np.random.default_rng(100 + s)
        vv = g.uniform(0.004, 0.02, 25)
        yy = 0.3 + g.normal(0, 0.12, 25) + g.normal(0, np.sqrt(vv))
        rr = reml_metareg(yy, vv, np.ones((25, 1)))
        cov += int(rr["ci_lo"][0] <= 0.3 <= rr["ci_hi"][0])
    assert 0.90 < cov / 300 < 0.99, cov / 300
    print("2. Knapp-Hartung 95%% CI coverage of the true mean: %.3f (300 simulated meta-analyses)" % (cov / 300))
    # design matrix: reference level is the commonest, no dummy for it, no rank deficiency
    X2, n2 = design(pd.DataFrame(dict(phase=["acute"] * 5 + ["chronic"] * 2)), ["phase"])
    assert X2.shape[1] == 2 and n2 == ["intercept", "phase: chronic vs acute"], n2
    assert np.linalg.matrix_rank(X2) == 2
    print("3. design(): reference level = commonest, full rank, %s" % n2)
    Xa = np.column_stack([np.ones(6), [1, 1, 0, 0, 0, 0], [1, 1, 0, 0, 0, 0], [0, 1, 0, 1, 0, 1]]); Xr, nr, dr = full_rank(Xa, ["i", "a", "a_alias", "b"])
    assert nr == ["i", "a", "b"] and dr == ["a_alias"] and Xr.shape == (6, 3), (nr, dr)
    u = one_per_dataset(pd.DataFrame(dict(accession=["G1", "G1", "G2"], contrast=["G1_p2", "G1_p1", "G2_p1"], n=[8, 8, 6])))
    assert list(u.contrast) == ["G1_p1", "G2_p1"], list(u.contrast)
    ages = {"8-10 weeks": "young", "18 months": "aged", "aged": "aged", "7 months": "adult", "12 month": "middle-aged", "post natal day 21": "young",
            "8 weeks old": "young", "18-20 months old": "aged", "adult": "adult", "13-14 week old": "adult", "": "unknown", "3-4 months, body weight 340-400 g": "adult"}
    got = {a: age_class(a, "Mus musculus") for a in ages}; assert got == ages, {a: (got[a], ages[a]) for a in ages if got[a] != ages[a]}
    assert age_class("12-13 years old", "Macaca mulatta") == "unknown"
    assert [curated_sex(x) for x in ("male only", "female only", "both sexes", "not stated")] == ["male", "female", "mixed", "unknown"]
    assert [curated_age(x) for x in ("young", "adult (word only)", "aged", "multiple groups: adult to aged", "not stated",
                                     "not classified (primate or human)")] == ["young", "adult", "aged", "mixed", "unknown", "unknown"]
    print("3b. aliased column dropped and named; one contrast per dataset; age strings map to the fixed classes")
    X3, n3 = design(pd.DataFrame(dict(occl_min=[30.0, 45, 50, 60, 90, 120])), ["occl_min"])
    assert n3 == ["intercept", "occl_min (z)"] and abs(X3[:, 1].mean()) < 1e-12, n3  # a duration is a z-scored slope, never dummies
    # the REML fixed point must land where the restricted likelihood is actually maximised, otherwise the
    # whole inference is built on the wrong tau^2 (this check caught a wrong update rule on 2026-11-25)
    from scipy.optimize import minimize_scalar
    def neg_lr(t, y_, v_, X_):
        w_ = 1.0 / (v_ + t)
        XtW_ = X_.T * w_
        A_ = np.linalg.pinv(XtW_ @ X_)
        b_ = A_ @ (XtW_ @ y_)
        r_ = y_ - X_ @ b_
        sign, logdet = np.linalg.slogdet(XtW_ @ X_)
        return 0.5 * (np.log(v_ + t).sum() + logdet + float(w_ @ (r_ ** 2)))
    for s_ in range(4):
        g = np.random.default_rng(500 + s_)
        nn = 40
        vv = g.uniform(0.004, 0.02, nn)
        xx = pd.DataFrame(dict(a=g.choice(["p", "q"], nn)))
        XX, _ = design(xx, ["a"])
        yy = 0.2 + 0.3 * (xx.a == "q") + g.normal(0, 0.18, nn) + g.normal(0, np.sqrt(vv))
        yy = yy.to_numpy()
        mine = reml_metareg(yy, vv, XX)["tau2"]
        ref = minimize_scalar(neg_lr, bounds=(0, 5), args=(yy, vv, XX), method="bounded",
                              options=dict(xatol=1e-12)).x
        assert abs(mine - ref) < 1e-5, (s_, mine, ref)
    print("4. REML tau^2 matches direct maximisation of the restricted likelihood (4/4 draws)")
    print("SELF-TEST PASSED")


def main(root):
    out = os.path.join(root, "meta_out")
    os.makedirs(out, exist_ok=True)
    dat, L, A = build(root)
    dat.to_csv(os.path.join(out, "DATASET_CONCORDANCE.csv"), index=False)
    ok = dat[dat.z.notna() & dat.v.notna()].copy()
    ok["log_n"] = np.log(ok.n.astype(float))
    print("usable contrasts: %d of %d; animal datasets (accessions): %d" % (len(ok), len(dat), ok.accession.nunique()), flush=True)

    has_model = bool(ok.stroke_model.ne("not stated").any())
    TERMS = ["species", "phase", "region", "sex", "age", "platform"] + (["stroke_model"] if has_model else [])
    NOTE = "covariates: " + ", ".join(TERMS) + ". " + (
        "Stroke model as stated in GEO (meta/MODEL_TYPE.csv); occlusion duration is fitted separately (model 'brain, occlusion stated')."
        if has_model else "Model type and occlusion duration were never extracted (DEVIATIONS.md).") + (
        " Unit = one animal dataset (accession; its largest contrast). I2 is close to 1 by construction: the sampling variance of a"
        " correlation over thousands of genes is tiny next to the between-dataset variance.")
    rows = []
    for tissue, terms, label in [(t, TERMS + extra, t + suffix) for t in ("brain", "blood", "all")
                                 for extra, suffix in (([], ""), (["log_n"], " (sensitivity: + log sample size)"))]:
        sub = one_per_dataset(ok if tissue == "all" else ok[ok.tissue == tissue])
        if len(sub) < 10:
            rows.append(dict(model=label, term="(not run)", note="fewer than 10 datasets", n=len(sub)))
            continue
        X, names, dropped = full_rank(*design(sub, terms))
        rows += [dict(model=label, term=d, note="dropped: exactly aliased with other terms in these data", n=len(sub)) for d in dropped]
        if len(sub) <= X.shape[1] + 2:
            rows.append(dict(model=label, term="(not run)", note="too few datasets for %d terms" % X.shape[1], n=len(sub)))
            continue
        r = reml_metareg(sub.z.to_numpy(), sub.v.to_numpy(), X)
        for i, nm in enumerate(names):
            rows.append(dict(model=label, term=nm, beta_z=r["beta"][i], se=r["se"][i],
                             ci_lo=r["ci_lo"][i], ci_hi=r["ci_hi"][i], p=r["p"][i],
                             tau2=r["tau2"], i2=r["i2"], n=r["n"], df=r["df"],
                             note=NOTE))
        print("  %-40s n=%d  tau2=%.4f  I2=%.2f  terms=%d  dropped=%d" % (label, r["n"], r["tau2"], r["i2"], len(names), len(dropped)), flush=True)
    sub = one_per_dataset(ok[(ok.tissue == "brain") & ok.occl_min.notna()])  # registered covariate 'occlusion duration': only where GEO states it
    if len(sub) >= 10 and sub.occl_min.nunique() > 4:
        X, names = design(sub, ["occl_min"])
        r = reml_metareg(sub.z.to_numpy(), sub.v.to_numpy(), X)
        rows += [dict(model="brain, occlusion stated", term=nm, beta_z=r["beta"][i], se=r["se"][i], ci_lo=r["ci_lo"][i],
                      ci_hi=r["ci_hi"][i], p=r["p"][i], tau2=r["tau2"], i2=r["i2"], n=r["n"], df=r["df"],
                      note="occlusion duration (min, z-scored) alone; brain datasets whose GEO record states it") for i, nm in enumerate(names)]
        print("  occlusion subset n=%d  tau2=%.4f" % (r["n"], r["tau2"]), flush=True)
    else:
        rows.append(dict(model="brain, occlusion stated", term="(not run)", note="fewer than 10 datasets or 5 distinct durations", n=len(sub)))
    mr = pd.DataFrame(rows)
    mr.to_csv(os.path.join(out, "METAREG.csv"), index=False)

    # H2: primate vs rodent, adjusted for the same covariates, one-sided (registered: positive)
    h2 = []
    for tissue in ("brain", "blood", "all"):
        sub = one_per_dataset(ok if tissue == "all" else ok[ok.tissue == tissue])
        npr = int(sub.primate.sum())
        if npr < 2 or len(sub) - npr < 2:
            h2.append(dict(model=tissue, n=len(sub), n_primate=npr,
                           verdict="not testable (needs >= 2 datasets on both sides)"))
            continue
        X, names, _ = full_rank(*design(sub, ["primate", "phase", "region", "platform"]))
        r = reml_metareg(sub.z.to_numpy(), sub.v.to_numpy(), X)
        i = [j for j, s in enumerate(names) if s.startswith("primate")]
        if not i:
            h2.append(dict(model=tissue, n=len(sub), n_primate=npr, verdict="not testable (primate term dropped)"))
            continue
        i = i[0]
        b, se = r["beta"][i], r["se"][i]
        p1 = stats.t.sf(b / se, r["df"]) if se > 0 else np.nan
        h2.append(dict(model=tissue, n=len(sub), n_primate=npr, term=names[i], beta_z=b, se=se,
                       ci_lo=r["ci_lo"][i], ci_hi=r["ci_hi"][i], p_one_sided_positive=p1,
                       verdict="H2 supported (positive, CI excludes 0)" if r["ci_lo"][i] > 0 else
                               "H2 contradicted (negative, CI excludes 0)" if r["ci_hi"][i] < 0 else
                               "H2 not supported (CI includes 0)"))
    pd.DataFrame(h2).to_csv(os.path.join(out, "H2_TEST.csv"), index=False)
    print("H2:", h2[-1].get("verdict"), flush=True)

    t3, s3 = h3_blood(L, A, dat)
    if len(t3):
        t3.to_csv(os.path.join(out, "H3_PAIRS.csv"), index=False)
    pd.DataFrame([s3]).to_csv(os.path.join(out, "H3_TEST.csv"), index=False)
    print("H3:", s3.get("verdict", s3.get("note")), flush=True)
    print("METAREG_DONE")


if __name__ == "__main__":
    if "--selftest" in sys.argv:
        selftest()
    else:
        main(sys.argv[1])
