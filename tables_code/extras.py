"""Numbers of manuscript v11 that values.py does not hold. python extras.py <root> -> dict (used by fill.py). Validation: val_seeds/orig = split fixed on 9 Dec 2026 (main), amend3_out = recalculated split."""
import os, sys, json, math, glob, numpy as np, pandas as pd; from scipy import stats
W = {0: "zero", 1: "one", 2: "two", 3: "three", 4: "four", 5: "five", 6: "six", 7: "seven", 8: "eight", 9: "nine", 10: "ten", 11: "eleven", 12: "twelve", 13: "thirteen", 14: "fourteen", 15: "fifteen", 16: "sixteen", 17: "seventeen", 18: "eighteen", 19: "nineteen", 20: "twenty"}
w = lambda n: W.get(int(n), str(n)); f1 = lambda x: f"{x:.1f}"; f2 = lambda x: f"{x:.2f}".replace("-0.00", "0.00"); P = lambda x: f1(100 * float(x)); sg = np.sign
def extras(R, V):
    O, X, A3 = (os.path.join(R, d) for d in ("meta_out", "explore6", "amend3_out")); E = {}; rd = pd.read_csv
    prof = lambda s: rd(f"{O}/pooled/{s}__brain__all.tsv.gz", sep="\t").set_index("gene"); m, r, h = (prof(s) for s in ("Mus_musculus", "Rattus_norvegicus", "Homo_sapiens"))
    # ---- marker-free agreement, gene rules
    g = rd(f"{O}/GENE_RULE_SENSITIVITY.csv").set_index(["animal", "rule"]).spearman
    E["nomark_m"], E["nomark_r"] = (f2(g[(s, "cell-type marker genes removed")]) for s in ("Mus_musculus", "Rattus_norvegicus")); E["rule_sig_m"] = f2(g[("Mus_musculus", "significant in the animal (FDR < 0.05)")])
    # ---- sensitivity analyses: lowest and highest measured correlation (arrays only, sequencing only, largest dataset left out, HCOP)
    z = [float(V["r_m"]), float(V["r_r"])]
    for d in ("sens_array", "sens_seq", "sens_nolargest"):
        c = rd(f"{R}/{d}/CONCORDANCE.csv"); c = c[(c.human == "Homo_sapiens|brain|all") & c.animal.isin(["Mus_musculus|brain|all", "Rattus_norvegicus|brain|all"])]; assert len(c) == 2, d; z += list(c.raw_spearman)
    E["sens_lo"], E["sens_hi"] = f2(min(z)), f2(max(z))
    # ---- significant human genes
    s = h[h.fdr < .05]; E["n_hsig"] = len(s); E["x_hsig_s"] = "No gene reached FDR < 0.05 in human alone" if len(s) == 0 else f"Only {len(s)} gene{'s' if len(s) > 1 else ''} reached FDR < 0.05 in human alone"
    # ---- macaque, astrocytes
    q = V["_macaque"]; E.update(mac_meas=f"{int(q['core_measured_in_macaque']):,}", mac_same=P(q["same_sign_in_macaque"]), mac_rand=P(q["random_mean"])); assert float(q["p_one_sided"]) < .00015
    E["astro_hn"], E["astro_h"] = (str(x) for x in V["_astro"]["human brain"][:2]); assert V["_astro"]["human brain"][2] == 0 and all(list(V["_astro"][k][:2]) == [12, 12] for k in ("mouse all", "rat all"))
    # ---- single cell
    d = json.load(open(f"{X}/EXPLORE6_C_SUMMARY.json")); k = next(v for v in d.values() if isinstance(v, dict) and "pct_mostly_composition" in v); E.update(sc_up_pct=f"{k['pct_mostly_composition']['up']:.0f}", sc_up_n=str(int(k["n"]["up"])), sc_dn_pct=f"{k['pct_mostly_composition']['down']:.0f}", sc_dn_n=str(int(k["n"]["down"])))
    # ---- stroke models
    b = rd(f"{X}/B_MODEL_DATASET_LEVEL.csv"); b = b[b.species == "Mus musculus"].set_index("model")
    for a, n in (("p", "permanent"), ("t", "transient"), ("ph", "photothrombotic")): E["mod_" + a] = f2(b.mean_rho[n]); E["modn_" + a] = str(int(b.n_datasets[n]))
    n = "permanent minus transient (Fisher z)"; E.update(mod_d=f2(b.mean_rho[n]), mod_dci=f"{f2(b.lo[n])} to {f2(b.hi[n])}"); assert b.lo[n] < 0 < b.hi[n]
    # ---- hubs: top tenth of the proteins of each direction by number of partners
    H = rd(f"{X}/B_STRING_HUBS.csv"); t = {a: (lambda q: (int(q.drug_target_of.notna().sum()), len(q)))(y[y.degree >= y.degree.quantile(.9)]) for a, y in H.groupby("direction")}; (a, b_), (c, d_) = t["down"], t["up"]; o, p = stats.fisher_exact([[a, b_ - a], [c, d_ - c]]); E.update(hub_dt=str(a), hub_dn=str(b_), hub_ut=str(c), hub_un=str(d_), hub_or=f1(o), hub_p=f"{p:.3f}" if p >= .001 else f"{p:.4f}")
    # ---- bootstrap
    B = rd(f"{A3}/A3_BOOTSTRAP.csv", index_col=0); ci = lambda k, fn: f"{fn(B.boot_lo[k])} to {fn(B.boot_hi[k])}"
    E.update(boot_rm=ci("mouse_measured", f2), boot_rr=ci("rat_measured", f2), boot_cm=ci("mouse_corrected", f2), boot_cr=ci("rat_corrected", f2), boot_prop=ci("core_share", P), boot_diff=P(B.full_data["core_minus_all"]), boot_diff_ci=ci("core_minus_all", P))
    # ---- validation
    v = rd(f"{R}/val_seeds/orig/A3_VALIDATION.csv", index_col=0).value; F = lambda c: float(v[c]); E.update(vo_rob=f"{int(F('robust_genes_discovery')):,}", vo_prop=P(F("primary_same_sign_both_validation")), vo_ci=f"{P(F('ci_lo'))} to {P(F('ci_hi'))}", vo_null=P(F("matched_null_mean")), vo_thr=P(F("matched_null_p97_5")), vo_all=P(F("all_gene_proportion")), vo_dm=v["n_discovery_mouse"], vo_dr=v["n_discovery_rat"], vo_vm=v["n_validation_mouse"], vo_vr=v["n_validation_rat"], vo_dec=v["decision"], vo_hum=P(F("same_sign_in_human")))
    E["vo_lo"] = P(F("ci_lo")); E["v_dec_txt"] = "met" if V["v_dec"] == "replicated" else "not met"
    z = rd(f"{R}/val_seeds/orig/A3_VALIDATION_POSTHOC.csv", index_col=0).value; E.update(vo_post=f1(100 * float(z["difference_median"])), vo_post_ci=f"{f1(100 * float(z['difference_ci_lo']))} to {f1(100 * float(z['difference_ci_hi']))}")
    # ---- without GSE56267, repeat search, proteins
    n = json.load(open(f"{R}/NO56.json")); E.update({"no56_" + k: v_ for k, v_ in n.items()})
    s = rd(f"{X}/REPEAT_SEARCH_DATASETS.csv").set_index("contrast")
    for k, c in (("a", "GSE250420_p1"), ("b", "GSE196687_p1"), ("c", "GSE337847_p1")): E["rs_" + k] = f"{s.core_pct[c]:.0f}"; E["rs_" + k + "a"] = f"{s.all_pct[c]:.0f}"
    p = rd(f"{X}/PRIDE_RESULTS.csv"); y = lambda acc, sub: p[(p.accession == acc) & p.contrast.str.contains(sub)].iloc[0]
    for k, a in (("1", y("PXD067155", "day 1 ")), ("35", y("PXD067155", "day 35")), ("24", y("PXD033938", "24 h")), ("2", y("PXD027145", "2 h"))): E["pr_" + k] = P(a.core_share); E["pr_" + k + "b"] = P(a.background_share)
    # ---- words
    for k in ("n_human_brain", "n_macaque_brain", "sex_f", "aged_only"): E[k + "_w"] = w(V[k])
    E["aged_any_s"] = w(V["aged_any"]).capitalize(); E["aged_ds"] = "dataset" if V["aged_only"] == "1" else "datasets"
    x = float(V["prop"]); E["prop_w"] = "Four fifths" if 78 <= x < 82.5 else "More than four fifths" if x < 90 else "??"
    return E
