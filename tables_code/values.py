"""Every result number of the Paper 1 manuscript, read from the result tables of one analysis root.
python values.py <root> [<amend3_out>]  prints them;  python values.py --check  compares the archived v10 root with the numbers printed in v10.9 (must all match)."""
import os, sys, json, math, numpy as np, pandas as pd
from scipy import stats
MM, RR, HH = "Mus_musculus", "Rattus_norvegicus", "Homo_sapiens"

def values(R, A3=None):
    A3 = A3 or os.path.join(R, "amend3_out"); V = {}; O = os.path.join(R, "meta_out"); X = os.path.join(R, "explore6")
    rd = lambda *p, **k: pd.read_csv(os.path.join(*p), **k)
    def S(**k): V.update(k)
    f = lambda d: (lambda x: f"{x:.{d}f}".replace("-0.00", "0.00") if d == 2 else f"{x:.{d}f}"); f1, f2 = f(1), f(2); n = lambda x: f"{int(x):,}"; p1 = lambda x: f1(100 * x)
    # ---- datasets
    D = rd(R, "de", "DE_INDEX.csv"); D = D[D.status == "ok"]; D["species"] = D.species.replace("Rattus", "Rattus norvegicus"); A = rd(R, "meta", "ANALYSIS_SET.csv"); U = rd(O, "USED_CONTRASTS.csv"); C = rd(R, "meta", "DATASET_COVARIATES.csv", dtype=str).fillna("")
    ac = D.groupby(["species", "tissue"]); nd = lambda s, t: D[D.species.isin([s] if isinstance(s, str) else s) & (D.tissue == t)].accession.nunique()
    sp = {"mouse": "Mus musculus", "rat": "Rattus norvegicus", "human": "Homo sapiens"}; mac = [s for s in D.species.unique() if s.startswith("Macaca")]; sp["macaque"] = mac
    for k, s in sp.items():
        for t in ("brain", "blood"):
            d = D[D.species.isin([s] if isinstance(s, str) else s) & (D.tissue == t)]; V[f"n_{k}_{t}"] = str(d.accession.nunique()); V[f"c_{k}_{t}"] = str(len(d)); V[f"s_{k}_{t}"] = n(d.n_stroke.sum()); V[f"k_{k}_{t}"] = n(d.n_control.sum()); V[f"t_{k}_{t}"] = n(d.n_stroke.sum() + d.n_control.sum())
    S(n_cmp=n(len(D)), n_ds=n(D.accession.nunique()), s_all=n(D.n_stroke.sum()), k_all=n(D.n_control.sum()), n_samples=n(D.n_stroke.sum() + D.n_control.sum()), n_rodent_brain=str(D[D.species.isin([sp["mouse"], sp["rat"]]) & (D.tissue == "brain")].accession.nunique()))
    q = A[A.contrast_id.isin(D.contrast)] if "contrast_id" in A else A
    phase = D.merge(A[["contrast_id", "phase"]].rename(columns={"phase": "aphase"}), left_on="contrast", right_on="contrast_id", how="left").aphase.fillna("unknown").str.lower()
    for k in ("acute", "subacute", "chronic"): V["ph_" + k] = str(int((phase == k).sum()))
    V["ph_none"] = str(int((~phase.isin(["acute", "subacute", "chronic"])).sum()))
    S(n_valid_ds=str(A[A.tissue_class.isin(["brain", "blood"])].accession.nunique()), n_valid_cmp=str(A[A.tissue_class.isin(["brain", "blood"])].contrast_id.nunique()), n_pooled_cmp=str(U[U.stratum.str.endswith("|all")].contrast.nunique() if False else U.contrast.nunique()))
    c = C[C.accession.isin(D.accession)]; an = c[~c.species.str.contains("Homo")]; ro = an[an.species.str.contains("Mus|Rattus")]
    S(n_animal=str(len(an)), sex_m=str((an.sex == "male only").sum()), sex_f=str((an.sex == "female only").sum()), sex_b=str((an.sex == "both sexes").sum()), n_rodent=str(len(ro)))
    V["sex_n"] = str(len(an) - sum(int(V["sex_" + x]) for x in "mfb")); ag = ro.age_class.str.contains("aged") & ~ro.age_class.str.contains("middle-aged$"); S(aged_any=str(int(ag.sum())), aged_only=str(int((ro.age_class == "aged").sum())))
    # ---- agreement
    K = rd(O, "CONCORDANCE.csv"); g = lambda s, t, h, c_: K[(K.animal == f"{s}|{t}") & (K.human == f"{HH}|{h}")].iloc[0][c_]; b = "brain|all"
    for k, s in (("m", MM), ("r", RR)):
        S(**{f"r_{k}": f2(g(s, b, b, "raw_spearman")), f"g_{k}": n(g(s, b, b, "n_genes")), f"rc_{k}": f2(g(s, b, b, "estimate")), f"rc_{k}_ci": f"{f2(g(s, b, b, 'ci_lo'))} to {f2(g(s, b, b, 'ci_hi'))}", f"rel_{k}": f2(g(s, b, b, "rel_animal")), f"rb_{k}": f2(g(s, "blood|all", "blood|all", "raw_spearman"))})
        for p in ("acute", "subacute", "chronic"):
            z = K[(K.animal == f"{s}|brain|{p}") & (K.human == f"{HH}|{b}")]; V[f"r_{k}_{p}"] = f2(z.iloc[0].raw_spearman) if len(z) else "NA"
    S(rel_h=f2(g(MM, b, b, "rel_human")), rel_hb=" to ".join(sorted({f2(g(x, "blood|all", "blood|all", "rel_human")) for x in (MM, RR)})))
    P = {s: rd(O, "pooled", f"{s}__brain__all.tsv.gz", sep="\t").set_index("gene") for s in (MM, RR, HH)}
    for k, s in (("m", MM), ("r", RR)): j = P[s].index.intersection(P[HH].index); V["same_" + k] = f"{100 * (np.sign(P[s].log2fc[j]) == np.sign(P[HH].log2fc[j])).mean():.0f}"
    B = rd(O, "BENCHMARK_MATCHED_SIZE.csv"); w = B[B.benchmark.str.startswith("within")].set_index(B[B.benchmark.str.startswith("within")].drawn_species.str.replace(" ", "_"))
    S(bm_m=f2(w.loc[MM, "median"]), bm_r=f2(w.loc[RR, "median"]), pc_m=f"{w.loc[MM, 'observed_percentile_in_draws']:g}", pc_r=f"{w.loc[RR, 'observed_percentile_in_draws']:g}")
    s_ = rd(O, "SENS_SUMMARY.csv"); s_ = s_[s_.animal.str.contains("brain")]; S(sens_lo=f2(s_.raw_spearman.min()), sens_hi=f2(s_.raw_spearman.max()))
    pa = rd(X, "A_PAIRWISE_SUMMARY.csv").set_index("species"); su = rd(X, "A_SUBSET_SUMMARY.csv").iloc[0]
    S(pair_h=f2(pa.loc["human", "50%"]), npair_h=n(pa.loc["human", "count"]), pair_m=f2(pa.loc["mouse", "50%"]), npair_m=n(pa.loc["mouse", "count"]), sub_rel=f2(su.reliability), sub_rh=f2(su.r_with_human), sub_hdl=f2(su.human_reliability_same_method))
    # ---- core genes
    q = rd(O, "CORE_SUMMARY.csv"); q = q[q.tissue == "brain"].iloc[0]; G = rd(O, "CORE_GENES_brain.csv")
    S(rob=n(q.rodent_significant_same_sign), rob_h=n(q.of_those_measured_in_human), core=n(q.core), core_up=n(q.core_up), core_dn=n(q.core_down), four=n(q.four_species), prop=p1(q.prop_same_sign_in_human), prop_ci=f"{p1(q.binom_ci_lo)} to {p1(q.binom_ci_hi)}", opp=n(q.of_those_measured_in_human - q.core), mac_opp=n(q.three_species_macaque_discordant), mac_na=n(q.three_species_not_in_macaque))
    t = rd(A3, "A3_THRESHOLDS.csv"); t = t.set_index(t.columns[0]); pr = "proportion"; S(th01=p1(t.loc[.01, pr]), th10=p1(t.loc[.1, pr]))
    z = rd(A3, "A3_MACAQUE_BRIDGE.csv"); z = z.set_index(z.columns[0])[z.columns[1]] if z.shape[1] == 2 else z.iloc[0]; V["_macaque"] = z.to_dict()
    e = rd(O, "PUBLISHED_GENES_CHECK.csv"); S(pub_n=str(len(e)), pub_core=str(int((e.in_core.astype(str) == "True").sum())), pub_names=", ".join(e[e.in_core.astype(str) == "True"].gene))
    e = rd(O, "CORE_MARKER_ENRICHMENT.csv").set_index(["core_direction", "cell_type"]); S(or_my=f1(e.loc[("up", "myeloid"), "odds_ratio"]), or_ne=f1(e.loc[("down", "neuronal"), "odds_ratio"]))
    e = rd(O, "DECONV_META.csv"); e = e[e.phase == "all"].set_index(["species", "cell_type"])
    for k, s in (("m", "Mus musculus"), ("r", "Rattus norvegicus"), ("h", "Homo sapiens")):
        for a in ("myeloid", "neuronal", "astrocyte"): x = e.loc[(s, a)]; V[f"g_{k}_{a}"] = f"{f2(x.pooled_g)} ({f2(x.ci_lo)} to {f2(x.ci_hi)})"
        V[f"dk_{k}"] = str(int(e.loc[(s, "myeloid"), "datasets"]))
    a = rd(X, "D_REACTIVE_ASTROCYTES.csv"); a = a[a.set == "pan-reactive"].set_index("profile"); V["_astro"] = {i: (int(r.n_mapped), int(r.n_up), int(r.n_up_fdr05)) for i, r in a.iterrows()}
    # ---- regulation
    T = rd(X, "B_TF_SHARED_RODENT.csv"); S(tf_n=str(len(T)), tf_same=f"{100 * (T.human_same_sign.astype(str) == 'True').mean():.0f}")
    Y = rd(X, "B_PROGENY_BY_STRATUM.csv").set_index(["stratum", "pathway"])
    for k, s in (("m", f"{MM}|brain|all"), ("r", f"{RR}|brain|all"), ("h", f"{HH}|brain|all"), ("ma", f"{MM}|brain|acute"), ("ms", f"{MM}|brain|subacute"), ("mc", f"{MM}|brain|chronic")):
        S(**{f"nf_{k}": f1(Y.loc[(s, "NFkB"), "mean_t"]), f"nfn_{k}": str(int(Y.loc[(s, "NFkB"), "n_datasets"]))}); y = Y.loc[s].sort_values("mean_t", ascending=False); V["_top3_" + k] = list(y.index[:3])
    e = rd(X, "C2_PHASE_GENE_CLASSES.csv"); u = e[(e.direction == "up") & e.acute_log2fc.notna() & (e.acute_fdr < .05) & (e.acute_log2fc >= .5)]; S(per_up=str(int((u["class"] == "persistent").sum())), per_all=str(len(u)))
    # ---- factors
    m = rd(O, "METAREG.csv"); m = m[(m.model == "brain") & (m.term != "intercept")]; S(mr_n=str(int(m.n.iloc[0])), mr_sig=str(int((m.p < .05).sum())), mr_t=str(len(m)))
    h = rd(A3, "A3_METAREG_HOLM.csv"); S(holm=f2(h.p_holm.min()))
    d = rd(O, "DATASET_CONCORDANCE.csv"); d = d[d.tissue == "brain"]; V["_models"] = {k: (len(x), f2(math.tanh(x.z.mean())), f2(x.rho.mean())) for k, x in d[d.species == sp["mouse"]].groupby("stroke_model")}
    x = rd(O, "H2_TEST.csv"); x = x[x.model == "brain"].iloc[0]; S(h2=f"{f2(x.beta_z)} ({f2(x.ci_lo)} to {f2(x.ci_hi)})", h2_n=str(int(x.n_primate)))
    x = rd(O, "H1_SECONDARY.csv"); x = x[(x.role == "confirmatory") & (x.panel_top_n == 50)].set_index("animal")
    for k, s in (("m", MM), ("r", RR)): y = x.loc[s + "__brain__all"]; V["h1_" + k] = f"{f2(y.delta)} ({f2(y.boot_lo)} to {f2(y.boot_hi)})"
    x = rd(O, "PHASE_MATCH_RODENT.csv").set_index("tested"); 
    for k, s in (("m", MM), ("r", RR)): y = x.loc[s]; V["h3_" + k] = f"{f2(y.mean_diff_z)} ({f2(y.ci_lo)} to {f2(y.ci_hi)})"; V["h3n_" + k] = str(int(y.k_tested))
    x = rd(O, "H4_SPEC.csv"); x = x[~x.spec.str.startswith("positive")]; y = x[x.primary_display.astype(str) == "True"].set_index("animal")
    for k, s in (("m", MM), ("r", RR)): z = y.loc[s + "__brain__all"]; S(**{f"h4_{k}": f2(z.spearman_in_set), f"h4n_{k}": f2(z.null_mean), f"h4p_{k}": f2(z.p_lower), f"h4k_{k}": str(int(z.n_in_set)), f"h4ph_{k}": f"{z.p_higher:.3f}"})
    S(h4_agents=str(int(y.n_agents_with_targets.iloc[0])), h4_rng=f"{f2(x.spearman_in_set.min())} to {f2(x.spearman_in_set.max())}", h4n_rng=f"{f2(x.null_mean.min())} to {f2(x.null_mean.max())}", h4p_rng=f"{f2(x.p_lower.min())} to {x.p_lower.max():.3f}")
    x = rd(A3, "A3_H4_MATCHED.csv"); x = x[~x.spec.str.startswith("positive")]; pl = "matched_p_lower"; S(h4m=f"{f2(x[pl].min())} to {x[pl].max():.3f}")
    x = rd(X, "E_DRUG_TARGET_SUMMARY.csv").set_index("outcome_class").loc["failed"]; S(dt_n=str(int(x.n_targets)), dt_rob=f"{x.pct_rodent_robust:.0f}", dt_same=f"{x.pct_robust_with_human_same_sign:.0f}")
    S(all_rob=f"{100 * q.rodent_significant_same_sign / len(P[MM].index.intersection(P[RR].index)):.0f}")
    H = rd(X, "B_STRING_HUBS.csv"); V["_hubs"] = {k: list(v.head(6).gene) for k, v in H.groupby("direction")}
    x = rd(O, "H4_TARGET_GENES.csv"); x = x[(x.outcome_class == "failed") & x.Mus_musculus_log2fc.notna() & x.Homo_sapiens_log2fc.notna()]; S(tg_n=str(len(x)), tg_same=str(int((np.sign(x.Mus_musculus_log2fc) == np.sign(x.Homo_sapiens_log2fc)).sum())))
    # ---- validation and bootstrap
    v = rd(A3, "A3_VALIDATION.csv", index_col=0).value; F = lambda c_: float(v[c_]); S(v_rob=n(F("robust_genes_discovery")), v_prop=p1(F("primary_same_sign_both_validation")), v_ci=f"{p1(F('ci_lo'))} to {p1(F('ci_hi'))}", v_null=p1(F("matched_null_mean")), v_thr=p1(F("matched_null_p97_5")), v_all=p1(F("all_gene_proportion")), v_dec=v["decision"], v_hum=p1(F("same_sign_in_human")), v_dm=v["n_discovery_mouse"], v_vm=v["n_validation_mouse"], v_dr=v["n_discovery_rat"], v_vr=v["n_validation_rat"])
    v = rd(A3, "A3_VALIDATION_POSTHOC.csv", index_col=0).value; S(v_post=f1(100 * float(v["difference_median"])), v_post_ci=f"{f1(100 * float(v['difference_ci_lo']))} to {f1(100 * float(v['difference_ci_hi']))}")
    bt = os.path.join(A3, "A3_BOOTSTRAP.csv")
    if os.path.exists(bt): V["_boot"] = {i: (round(r.full_data, 4), round(r.boot_lo, 4), round(r.boot_hi, 4)) for i, r in pd.read_csv(bt, index_col=0).iterrows()}
    x = rd(A3, "A3_BH_EXPLORATORY.csv"); V["_bh"] = (len(x), list(x.columns))
    return V

CHECK = dict(n_cmp="209", n_ds="153", n_samples="2,193", s_all="1,243", k_all="950", n_mouse_brain="94", c_mouse_brain="134", s_mouse_brain="695", k_mouse_brain="558", n_rat_brain="35", c_rat_brain="40", n_human_brain="3", c_human_brain="6", t_human_brain="106", n_human_blood="9", t_human_blood="215", n_macaque_brain="3", n_rodent_brain="128", ph_acute="95", ph_subacute="56", ph_chronic="21", ph_none="37", n_valid_ds="180", n_valid_cmp="244", n_pooled_cmp="185", n_animal="141", sex_m="66", sex_f="2", sex_b="9", sex_n="64", n_rodent="138", aged_any="11", aged_only="1",
  r_m="0.35", r_r="0.33", g_m="15,781", g_r="15,257", same_m="62", same_r="60", bm_m="0.58", bm_r="0.58", pc_m="11.5", pc_r="9", sens_lo="0.23", sens_hi="0.35", rel_m="0.92", rel_r="0.82", rel_h="0.25", rc_m="0.74", rc_r="0.73", pair_h="0.12", npair_h="3", pair_m="0.15", npair_m="4,359", sub_rel="0.31", sub_hdl="0.19", sub_rh="0.22", rb_m="-0.13", rb_r="-0.09",
  rob="3,386", rob_h="3,339", core="2,534", core_up="1,249", core_dn="1,285", four="1,735", prop="75.9", prop_ci="74.4 to 77.3", opp="805", mac_opp="582", mac_na="217", th01="79.2", th10="73.9", pub_n="15", pub_core="8", or_my="6.7", or_ne="6.3", dk_m="57", dk_r="32", tf_n="158", tf_same="49", nf_m="9.7", nf_r="9.4", nf_h="6.1", nf_ma="10.6", nf_ms="9.1", nf_mc="8.1", nfn_ma="50", nfn_ms="37", nfn_mc="14", per_up="490", per_all="613",
  mr_n="131", mr_sig="2", mr_t="36", holm="0.94", r_m_acute="0.30", r_m_subacute="0.31", r_m_chronic="0.28", r_r_acute="0.30", r_r_subacute="0.30", r_r_chronic="0.24", h2="-0.09 (-0.22 to 0.05)", h2_n="3", h1_m="-0.39 (-0.78 to 0.02)", h1_r="-0.33 (-0.72 to 0.09)", h3_m="0.10 (0.07 to 0.14)", h3_r="0.10 (0.04 to 0.15)", h3n_m="72", h4_m="0.45", h4n_m="0.35", h4p_m="0.85", h4k_m="87", h4_agents="24", h4_rng="0.45 to 0.56", h4n_rng="0.33 to 0.35", h4p_rng="0.85 to 0.998", h4m="0.72 to 0.996", dt_n="101", dt_rob="35", dt_same="86", all_rob="22", tg_n="93", tg_same="62",
  v_rob="878", v_prop="97.6", v_ci="89.9 to 97.9", v_null="90.0", v_thr="91.7", v_all="63.2", v_hum="80.3", v_post="9.5", v_post_ci="5.7 to 15.8", v_dm="62", v_vm="32", v_dr="23", v_vr="12")
if __name__ == "__main__":
    W = os.path.expanduser("~/stroke-transcriptome")
    if sys.argv[1] == "--check":
        V = values(os.path.join(os.path.dirname(os.path.abspath(__file__)), "chk_v10")); bad = {k: (V.get(k), x) for k, x in CHECK.items() if V.get(k) != x}; print(len(CHECK), "numbers checked against v10.9,", len(CHECK) - len(bad), "equal"); [print("  DIFF", k, "computed", a, "| v10.9", b) for k, (a, b) in bad.items()]
    else: V = values(sys.argv[1], *sys.argv[2:])
    if sys.argv[-1] != "--quiet" and sys.argv[1] != "--check": print(json.dumps(V, indent=1, default=str, ensure_ascii=False))
