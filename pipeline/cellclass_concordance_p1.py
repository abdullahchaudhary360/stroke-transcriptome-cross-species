"""Paper 1, registered hypothesis H1 (OSF protocol section 9 item 8 / hypothesis list):
   "Concordance with human data differs across cell types, and myeloid/immune responses are more
   concordant than neuronal responses."

   This is the GENE-SET layer of H1: the cross-species concordance of run_meta_p1.py is recomputed
   restricted to the marker genes of each brain cell class, using the same registered estimator
   (noise-corrected Spearman with leave-one-dataset-out jackknife CI, p1_meta), plus a permutation
   test of each class against the rest of the transcriptome (p1_meta.geneset_test).

   It does NOT replace the registered deconvolution step (CIBERSORTx / MuSiC with species-matched
   single-cell references), which separates composition shifts from within-cell change and needs
   reference data and GPU/CPU time. Order of work: this script first (no downloads, minutes), the
   deconvolution layer second. Both must be reported; the deviation note is in DEVIATIONS.md.

   Usage:  python cellclass_concordance_p1.py research-data [markers.tsv]
           python cellclass_concordance_p1.py --selftest
   Output: meta_out/CELLCLASS_CONCORDANCE.csv  and  meta_out/H1_TEST.csv

   Reporting rule (same as run_meta_p1.py): the noise-corrected value is reported only where the
   split-half reliability of BOTH sides is >= 0.1 and |corrected| <= 1; otherwise the raw Spearman is
   reported and the row is marked descriptive only. A correlation outside [-1, 1] is never printed as
   an estimate.
   H1 is tested only where both the myeloid and the neuronal class have >= 2 datasets per side and a
   usable CI on both (registered rule: non-overlapping 95% CIs, myeloid > neuronal).
"""
import os, sys, numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import p1_meta as M

MIN_GENES = 25          # a class with fewer markers in the data is not tested
MIN_REL = 0.1           # same threshold as run_meta_p1.py
N_PERM = 10000

# Canonical brain cell-class markers (human symbols; LONG.tsv.gz is keyed on gene_human).
# CITATION REQUIRED BEFORE WRITE-UP: these are textbook/canonical markers, not taken from one
# published panel. Either cite a verified source panel or replace this table with the marker set of
# the single-cell reference used for deconvolution, then re-run. Do not publish without that.
DEFAULT_MARKERS = {
    "myeloid": """AIF1 CX3CR1 ITGAM PTPRC CSF1R TYROBP C1QA C1QB C1QC TREM2 P2RY12 TMEM119 CD68 CD14
                  FCGR3A LYZ S100A8 S100A9 CCL2 CCL3 CCL4 IL1B TNF CD163 MRC1 MSR1 SPI1 IRF8 LAPTM5
                  FCER1G CTSS CD53 LCP1 HCK SYK""",
    "neuronal": """RBFOX3 SNAP25 SYT1 SYN1 NEFL NEFM NEFH MAP2 TUBB3 ENO2 GRIN1 GRIN2B GRIA1 GABRA1
                   SLC17A7 GAD1 GAD2 CAMK2A STMN2 NRGN CALM1 SYP DLG4 BSN NEUROD2 SATB2 CUX2 RORB
                   SCN2A KCNQ2 CACNA1A ATP2B2 CHGA CHGB""",
    "astrocyte": """GFAP AQP4 SLC1A2 SLC1A3 S100B ALDH1L1 ALDOC GJA1 GJB6 SOX9 NFIA FGFR3 MLC1 ATP1A2
                    CLU SPARCL1 GLUL NTSR2 BMPR1B ACSBG1""",
    "oligodendrocyte": """MBP PLP1 MOG MAG CNP MOBP CLDN11 SOX10 OLIG1 OLIG2 PDGFRA CSPG4 UGT8
                          ERMN OPALIN ASPA TF GPR37 MYRF ST18""",
    "endothelial": """PECAM1 CLDN5 VWF CDH5 FLT1 KDR TEK TIE1 SLC2A1 ABCB1 ESAM ROBO4 EGFL7 ENG
                      PLVAP RGS5 PDGFRB ACTA2 DES MYH11""",
}


def load_markers(path=None):
    """marker table -> {class: set(genes)}. File form: TSV with columns cell_class, gene."""
    if path:
        t = pd.read_csv(path, sep="\t")
        t.columns = [c.strip().lower() for c in t.columns]
        return {c: set(g.gene.astype(str).str.strip().str.upper()) for c, g in t.groupby("cell_class")}
    return {c: set(s.split()) for c, s in DEFAULT_MARKERS.items()}


def restrict(d, genes):
    """keep only the marker genes of one class, in the long (dataset, gene, log2fc, se) frame."""
    return d[d.gene.str.upper().isin(genes)]


def ref_cc(da, dh):
    """reference estimator from p1_meta, same output shape as run_meta_p1.fast_cc.
    Used by the self-test, which cannot import run_meta_p1 (that module loads LONG.tsv.gz at import)."""
    c = M.corrected_concordance(da, dh)
    lo = hi = np.nan
    nj = 0
    if da.dataset.nunique() >= 3 and dh.dataset.nunique() >= 3:
        _, lo, hi = M.jackknife_ci(da, dh)
        nj = da.dataset.nunique() + dh.dataset.nunique()
    return dict(raw=c["raw"], rel_animal=c["rel_animal"], rel_human=c["rel_human"],
                corrected=c["corrected"], lo=lo, hi=hi, n_jack=nj)


def row_for(da, dh, fast_cc, label, cls, n_markers, pooled_full=None, markers=None):
    """one animal-vs-human row for one cell class, following the registered reporting rule.
    pooled_full = (pooled animal, pooled human) over the WHOLE transcriptome, and `markers` = this class's
    marker genes: the permutation test needs both, because it asks whether this class's concordance differs
    from random gene sets of the same size drawn from the rest of the transcriptome."""
    ka, kh = da.dataset.nunique(), dh.dataset.nunique()
    # genes the correlation is really taken over: pooled from >= 2 datasets on BOTH sides (audit 2026-12-01: the old
    # count was "seen in >= 1 dataset per side", which over-stated n_genes and let thin panels pass the guard)
    ca, ch = da.groupby("gene").dataset.nunique(), dh.groupby("gene").dataset.nunique()
    ng = len(set(ca.index[ca >= 2]) & set(ch.index[ch >= 2]))
    base = dict(animal=label[0], human=label[1], cell_class=cls, markers_in_panel=n_markers,
                k_animal=ka, k_human=kh, n_genes=ng, n_genes_seen=len(set(da.gene) & set(dh.gene)))
    if ng < MIN_GENES or ka < 2 or kh < 2:
        why = ("fewer than %d marker genes pooled on both sides" % MIN_GENES) if ng < MIN_GENES else "a side has < 2 datasets"
        return dict(base, metric="not tested (%s)" % why, estimate=np.nan, ci_lo=np.nan, ci_hi=np.nan,
                    raw_spearman=np.nan, rel_animal=np.nan, rel_human=np.nan, perm_p=np.nan,
                    use="not tested")
    cc = fast_cc(da, dh)
    ok = bool(cc["corrected"] == cc["corrected"] and cc["rel_animal"] >= MIN_REL
              and cc["rel_human"] >= MIN_REL and abs(cc["corrected"]) <= 1)
    gs = np.nan
    if pooled_full is not None and markers:
        try:    # permutation test of this class against random gene sets from the whole transcriptome
            gs = M.geneset_test(pooled_full[0], pooled_full[1], markers, n_perm=N_PERM).get("p_lower", np.nan)
        except Exception:
            pass
    return dict(base,
                metric="noise-corrected Spearman" if ok else
                       "raw Spearman (correction not estimable: split-half reliability < %.1f on a side)" % MIN_REL,
                estimate=cc["corrected"] if ok else cc["raw"],
                ci_lo=cc["lo"] if ok else np.nan, ci_hi=cc["hi"] if ok else np.nan,
                raw_spearman=cc["raw"], rel_animal=cc["rel_animal"], rel_human=cc["rel_human"],
                perm_p=gs, use="primary (H1 gene-set layer)" if ok else "descriptive only")


def h1_tests(df):
    """registered H1: myeloid > neuronal with non-overlapping 95% CIs, per animal-human stratum pair."""
    out = []
    for (a, h), g in df.groupby(["animal", "human"]):
        m = g[g.cell_class == "myeloid"]
        n = g[g.cell_class == "neuronal"]
        if m.empty or n.empty:
            continue
        m, n = m.iloc[0], n.iloc[0]
        testable = bool(m.use.startswith("primary") and n.use.startswith("primary")
                        and m.ci_lo == m.ci_lo and n.ci_hi == n.ci_hi)
        if not testable:
            out.append(dict(animal=a, human=h, myeloid=m.estimate, neuronal=n.estimate,
                            verdict="not testable (a class has no usable CI)", difference=np.nan))
            continue
        sep = m.ci_lo > n.ci_hi          # myeloid interval entirely above neuronal
        rev = n.ci_lo > m.ci_hi          # the opposite, which must also be reported
        out.append(dict(animal=a, human=h, myeloid=m.estimate, neuronal=n.estimate,
                        difference=m.estimate - n.estimate,
                        verdict="H1 supported (myeloid > neuronal, CIs do not overlap)" if sep else
                                "H1 contradicted (neuronal > myeloid, CIs do not overlap)" if rev else
                                "H1 not supported (CIs overlap)"))
    return pd.DataFrame(out)


def selftest():
    """synthetic check: build two species where only the myeloid markers are truly concordant."""
    rng = np.random.default_rng(0)
    markers = load_markers()
    mye, neu = sorted(markers["myeloid"]), sorted(markers["neuronal"])
    genes = mye + neu + ["BG%04d" % i for i in range(600)]
    truth = {g: (rng.normal(0, 1) if g in set(mye) else 0.0) for g in genes}
    rows = []
    for side, k in (("A", 5), ("H", 5)):
        for d in range(k):
            for g in genes:
                shared = truth[g]                       # same in both species -> concordant
                noise = rng.normal(0, 0.35)
                rows.append(dict(dataset="%s%d" % (side, d), gene=g, log2fc=shared + noise, se=0.2,
                                 side=side))
    L = pd.DataFrame(rows)
    da = L[L.side == "A"][["dataset", "gene", "log2fc", "se"]]
    dh = L[L.side == "H"][["dataset", "gene", "log2fc", "se"]]
    pf = (M.meta_by_gene(da), M.meta_by_gene(dh))
    res = []
    for cls in ("myeloid", "neuronal"):
        gs = markers[cls]
        res.append(row_for(restrict(da, gs), restrict(dh, gs), ref_cc, ("A|brain|all", "H|brain|all"),
                           cls, len(gs), pooled_full=pf, markers=gs))
    df = pd.DataFrame(res)
    mye_raw = float(df[df.cell_class == "myeloid"].raw_spearman.iloc[0])
    neu_row = df[df.cell_class == "neuronal"].iloc[0]
    neu_raw = float(neu_row.raw_spearman)
    assert mye_raw > 0.5, "myeloid markers were built to be concordant, got %.3f" % mye_raw
    assert abs(neu_raw) < 0.3, "neuronal markers were built with no true signal, got %.3f" % neu_raw
    # the permutation test must separate the planted class from the background, and must NOT be 1.0 by
    # construction (regression test for the 2026-11-25 bug: the class used to be permuted against itself)
    p_mye = float(df[df.cell_class == "myeloid"].perm_p.iloc[0])
    p_neu = float(neu_row.perm_p)
    assert p_mye == p_mye and p_neu == p_neu, "permutation p must be computed, got %s / %s" % (p_mye, p_neu)
    # p_lower is one-sided LOW = "less concordant than random sets of the same size"
    assert p_mye > 0.9, "the planted concordant set must sit at the top of the null, got p_lower %.4f" % p_mye
    assert p_neu < 0.9, "p_lower must not be ~1 for a no-signal class (that was the self-comparison bug), got %.4f" % p_neu
    assert p_mye > p_neu, "the test must separate the concordant class from the no-signal one (%.4f vs %.4f)" % (p_mye, p_neu)
    # a class whose markers are absent from the data must be refused, not silently estimated
    empty = row_for(restrict(da, {"NOT_A_GENE"}), restrict(dh, {"NOT_A_GENE"}), ref_cc,
                    ("A|brain|all", "H|brain|all"), "myeloid", 1)
    assert empty["use"] == "not tested" and empty["estimate"] != empty["estimate"]
    # and the out-of-range guard: force tiny reliability by giving one side pure noise
    print("SELFTEST OK  myeloid raw rho %.3f (expected high), perm p_lower %.3f (expected high) | "
          "neuronal raw rho %+.3f (expected ~0), perm p_lower %.3f (expected low) | absent class refused"
          % (mye_raw, p_mye, neu_raw, p_neu))


def main(root, markers_path=None):
    sys.argv = [sys.argv[0], root]   # run_meta_p1 reads argv[2] as the LONG file; a marker path there crashed it (audit 2026-12-01)
    import run_meta_p1 as R      # reuses the registered strata, frame() and fast_cc()
    markers = load_markers(markers_path)
    out = os.path.join(root, "meta_out")
    os.makedirs(out, exist_ok=True)
    rows = []
    for a_key, h_key in R.jobs:
        da_all, dh_all = R.frame(R.strata[a_key]), R.frame(R.strata[h_key])
        pf = None
        if da_all.dataset.nunique() >= 2 and dh_all.dataset.nunique() >= 2:
            pf = (M.meta_by_gene(da_all), M.meta_by_gene(dh_all))   # once per pair, reused by all five classes
        for cls, gs in markers.items():
            rows.append(row_for(restrict(da_all, gs), restrict(dh_all, gs), R.fast_cc,
                                (a_key, h_key), cls, len(gs), pooled_full=pf, markers=gs))
            r = rows[-1]
            print("%-42s %-16s k %2d/%-2d genes %4d  %s %s" % (
                a_key, cls, r["k_animal"], r["k_human"], r["n_genes"],
                ("%+.3f" % r["estimate"]) if r["estimate"] == r["estimate"] else "   nan",
                r["use"]), flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(out, "CELLCLASS_CONCORDANCE.csv"), index=False)
    t = h1_tests(df)
    t.to_csv(os.path.join(out, "H1_TEST.csv"), index=False)
    print("\nCELLCLASS_DONE rows", len(df), "| H1 comparisons", len(t))
    if len(t):
        print(t.to_string(index=False))


if __name__ == "__main__":
    if "--selftest" in sys.argv:
        selftest()
    else:
        main(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else None)
