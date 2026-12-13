"""Paper 1 - EXPLORATORY analyses added after the first author's internal review (6 Dec 2026). NOT in the registration; label so.
   python explore6_a_p1.py <root>   (root = research-data)  ->  <root>/explore6/*.csv, *.pdf
A  Why is the human signal weak? between-dataset agreement inside each species; subsets of mouse datasets the size of the
   human evidence (3 datasets, or ~106 samples): their reliability and their agreement with human and with rat.
B  Permanent vs transient MCAO: dataset-level agreement with human by model; pooled profiles per model.
C  Recovery phases (mouse acute/subacute/chronic): persistent / resolving / late genes, Hallmark sets, cell-type marker
   trajectories, human same-sign rate per class.
D  Reactive astrocytes: published pan-reactive / A1 / A2 sets (Liddelow 2017, Zamanian 2012) in each species and phase.
E  Drug targets: per target gene, rodent vs human change; targets changed at all; phase of change; positive vs failed agents."""
import os, sys, itertools
import numpy as np, pandas as pd
from scipy import stats
R = sys.argv[1]; O = os.path.join(R, "explore6"); os.makedirs(O, exist_ok=True)
MO = os.path.join(R, "meta_out"); rng = np.random.default_rng(6)
P = lambda k: pd.read_csv(os.path.join(MO, "pooled", k + ".tsv.gz"), sep="\t").set_index("gene")
U = pd.read_csv(os.path.join(MO, "USED_CONTRASTS.csv"))
L = pd.read_csv(os.path.join(R, "genemap", "LONG.tsv.gz"), sep="\t", usecols=["contrast", "gene_human", "log2fc", "se", "n_stroke", "n_control"])
L = L[np.isfinite(L.log2fc) & np.isfinite(L.se) & (L.se > 0)]
hum = P("Homo_sapiens__brain__all"); mouse = P("Mus_musculus__brain__all"); rat = P("Rattus_norvegicus__brain__all")
def rho(a, b):
    g = a.index.intersection(b.index); x, y = a.loc[g], b.loc[g]; ok = np.isfinite(x) & np.isfinite(y)
    return stats.spearmanr(x[ok], y[ok])[0] if ok.sum() > 100 else np.nan
def stratum(s):
    c = U[U.stratum == s]; d = L[L.contrast.isin(c.contrast)]
    Y = d.pivot_table(index="gene_human", columns="contrast", values="log2fc"); V = d.pivot_table(index="gene_human", columns="contrast", values="se") ** 2
    n = d.drop_duplicates("contrast").set_index("contrast").eval("n_stroke + n_control")
    return Y, V.loc[Y.index, Y.columns], n.reindex(Y.columns)
def pool(Y, V, min_k=2):
    """DerSimonian-Laird random-effects pooled log2FC per gene (vectorised; the registered REML-HK pooling gives the published values)."""
    y, v = Y.to_numpy(float), V.to_numpy(float); m = np.isfinite(y) & np.isfinite(v); k = m.sum(1)
    w = np.where(m, 1 / np.where(m, v, 1), 0); y0 = np.where(m, y, 0); sw = w.sum(1)
    with np.errstate(invalid="ignore", divide="ignore"):
        fe = (w * y0).sum(1) / sw; Q = (w * (y0 - fe[:, None]) ** 2 * m).sum(1); C = sw - (w ** 2).sum(1) / sw
        t2 = np.clip((Q - (k - 1)) / C, 0, None); t2 = np.where(k > 1, t2, 0)
        ws = np.where(m, 1 / (np.where(m, v, 1) + t2[:, None]), 0); mu = (ws * y0).sum(1) / ws.sum(1)
    mu[k < min(min_k, Y.shape[1])] = np.nan
    return pd.Series(mu, index=Y.index)
def split_half(Y, V, cols, max_splits=20):
    """Split-half reliability (Spearman-Brown) of the pooled profile from datasets `cols`."""
    cols = list(cols); k = len(cols)
    if k < 2: return np.nan
    h = k // 2; splits = [s for s in itertools.combinations(range(k), h)]
    if len(splits) > max_splits: splits = [tuple(rng.choice(k, h, replace=False)) for _ in range(max_splits)]
    r = []
    for s in splits:
        a = [cols[i] for i in s]; b = [c for c in cols if c not in a]
        r.append(rho(pool(Y[a], V[a], 1), pool(Y[b], V[b], 1)))
    r = np.nanmean(r); return 2 * r / (1 + r)
out = {}

# ---------- A. why is human weak ----------
SP = {"mouse": "Mus_musculus|brain|all", "rat": "Rattus_norvegicus|brain|all", "human": "Homo_sapiens|brain|all"}
M = {k: stratum(s) for k, s in SP.items()}
rows = []
for k, (Y, V, n) in M.items():
    # pairwise Spearman between datasets of one species
    for a, b in itertools.combinations(Y.columns, 2):
        ok = Y[a].notna() & Y[b].notna()
        if ok.sum() >= 2000: rows.append(dict(species=k, a=a, b=b, n_genes=int(ok.sum()), rho=stats.spearmanr(Y.loc[ok, a], Y.loc[ok, b])[0]))
PW = pd.DataFrame(rows); PW.to_csv(os.path.join(O, "A_PAIRWISE_WITHIN_SPECIES.csv"), index=False)
Ah = PW.groupby("species").rho.describe(percentiles=[.25, .5, .75]); Ah.to_csv(os.path.join(O, "A_PAIRWISE_SUMMARY.csv"))
hum_pairs = PW[PW.species == "human"].rho.to_numpy()
pct = {sp: float(np.mean(PW[PW.species == sp].rho.to_numpy() <= np.median(hum_pairs)) * 100) for sp in ("mouse", "rat")}
Ym, Vm, nm = M["mouse"]; Yh, Vh, nh = M["human"]
rel_h = split_half(Yh, Vh, Yh.columns)
draws = []
K = Yh.shape[1]   # as many datasets as the human profile has
for kind in ("%d datasets" % K, "human-sized sample (n>=%d)" % int(nh.sum())):
    for i in range(200):
        if kind == "%d datasets" % K: cols = list(rng.choice(Ym.columns, K, replace=False))
        else:
            order = list(rng.permutation(Ym.columns)); cols = []; tot = 0
            for c in order:
                cols.append(c); tot += nm[c]
                if tot >= nh.sum() and len(cols) >= 2: break
        p = pool(Ym[cols], Vm[cols], 1)
        draws.append(dict(kind=kind, draw=i, k=len(cols), n_samples=int(nm[cols].sum()), reliability=split_half(Ym, Vm, cols, 10),
                          r_with_human=rho(p, hum.log2fc), r_with_rat=rho(p, rat.log2fc)))
DR = pd.DataFrame(draws); DR.to_csv(os.path.join(O, "A_SUBSET_DRAWS.csv"), index=False)
SA = DR.groupby("kind")[["k", "n_samples", "reliability", "r_with_human", "r_with_rat"]].median()
SA["pct_draws_reliability_below_human"] = DR.groupby("kind").reliability.apply(lambda s: float(np.mean(s <= rel_h) * 100))
SA["human_reliability_same_method"] = rel_h; SA.to_csv(os.path.join(O, "A_SUBSET_SUMMARY.csv"))
out["A"] = dict(pairwise=Ah[["count", "50%", "25%", "75%"]].round(3).to_dict("index"), human_pair_rhos=np.round(hum_pairs, 3).tolist(),
                pct_mouse_pairs_below_human_median=round(pct["mouse"], 1), pct_rat_pairs_below_human_median=round(pct["rat"], 1),
                human_reliability=round(rel_h, 3), subsets=SA.round(3).to_dict("index"))

# ---------- B. permanent vs transient ----------
D = pd.read_csv(os.path.join(MO, "DATASET_CONCORDANCE.csv")); D = D[(D.tissue == "brain") & D.species.isin(["Mus musculus", "Rattus norvegicus"])]
grp = lambda s: "permanent" if str(s).startswith(("permanent", "distal MCAO, perm")) and "not stated" not in str(s) else ("transient" if str(s).startswith("transient") else ("photothrombotic" if "photo" in str(s) else "other/not stated"))
D["model"] = D.stroke_model.map(grp)
Dd = D.groupby(["species", "accession", "model"]).z.mean().reset_index()  # one value per dataset
def boot_mean(z, B=5000):
    z = np.asarray(z); b = rng.choice(z, (B, len(z))).mean(1); return z.mean(), *np.percentile(b, [2.5, 97.5])
rows = []
for (sp, mdl), g in Dd.groupby(["species", "model"]):
    m, lo, hi = boot_mean(g.z); rows.append(dict(species=sp, model=mdl, n_datasets=len(g), mean_rho=np.tanh(m), lo=np.tanh(lo), hi=np.tanh(hi)))
for sp, g in Dd.groupby("species"):
    p_, t_ = g[g.model == "permanent"].z.to_numpy(), g[g.model == "transient"].z.to_numpy()
    if len(p_) >= 3 and len(t_) >= 3:
        b = rng.choice(p_, (5000, len(p_))).mean(1) - rng.choice(t_, (5000, len(t_))).mean(1)
        rows.append(dict(species=sp, model="permanent minus transient (Fisher z)", n_datasets=len(p_) + len(t_), mean_rho=p_.mean() - t_.mean(),
                         lo=np.percentile(b, 2.5), hi=np.percentile(b, 97.5), p=stats.mannwhitneyu(p_, t_).pvalue))
MB = pd.DataFrame(rows); MB.to_csv(os.path.join(O, "B_MODEL_DATASET_LEVEL.csv"), index=False)
mt = pd.read_csv(os.path.join(R, "meta", "MODEL_TYPE.csv")).set_index("accession").model_class.map(grp)
cm = U[U.stratum == SP["mouse"]].assign(model=lambda d: d.accession.map(mt))
prof = {}
for mdl in ("permanent", "transient"):
    cols = [c for c in cm[cm.model == mdl].contrast if c in Ym.columns]; prof[mdl] = (pool(Ym[cols], Vm[cols]), len(cols))
diff_rows = []
pp, tp = prof["permanent"][0], prof["transient"][0]
MBp = dict(n_perm=prof["permanent"][1], n_trans=prof["transient"][1], r_perm_human=rho(pp, hum.log2fc), r_trans_human=rho(tp, hum.log2fc),
           r_perm_trans=rho(pp, tp), r_perm_rat=rho(pp, rat.log2fc), r_trans_rat=rho(tp, rat.log2fc))
pd.Series(MBp).to_csv(os.path.join(O, "B_MODEL_POOLED_PROFILES.csv"))
pd.DataFrame({"permanent": pp, "transient": tp}).dropna().assign(diff=lambda d: d.permanent - d.transient).sort_values("diff").to_csv(os.path.join(O, "B_MODEL_GENE_DIFF.csv"))
out["B"] = dict(dataset_level=MB.round(3).to_dict("records"), pooled={k: round(float(v), 3) for k, v in MBp.items()})

# ---------- C. recovery phases (mouse) ----------
gm = {l.split("\t")[0]: {x for x in l.rstrip("\n").split("\t")[2:] if x} for l in open(os.path.join(R, "meta", "MSigDB_Hallmark_2020.gmt"), encoding="utf-8")}
ph = {p: P("Mus_musculus__brain__" + p) for p in ("acute", "subacute", "chronic")}
rph = {p: P("Rattus_norvegicus__brain__" + p) for p in ("acute", "subacute")}
g = ph["acute"].index.intersection(ph["chronic"].index)
a, c = ph["acute"].loc[g], ph["chronic"].loc[g]
sig = lambda t: (t.fdr < 0.05) & np.isfinite(t.log2fc); ns = lambda t: (t.fdr > 0.25)
cls = pd.Series("other", index=g)
cls[sig(a) & sig(c) & (np.sign(a.log2fc) == np.sign(c.log2fc))] = "persistent"
cls[sig(a) & ns(c)] = "resolving (acute only)"; cls[sig(c) & ns(a)] = "late (chronic only)"
dirn = np.sign(np.where(cls.str.startswith("late"), c.log2fc, a.log2fc))
CL = pd.DataFrame({"class": cls, "direction": np.where(dirn > 0, "up", "down"), "acute_log2fc": a.log2fc, "acute_fdr": a.fdr, "chronic_log2fc": c.log2fc,
                   "chronic_fdr": c.fdr, "subacute_log2fc": ph["subacute"].log2fc.reindex(g), "human_log2fc": hum.log2fc.reindex(g), "rat_subacute_log2fc": rph["subacute"].log2fc.reindex(g)})
CL[CL["class"] != "other"].to_csv(os.path.join(O, "C_PHASE_GENE_CLASSES.csv"))
uni = set(g); rows = []
for (k_, d_), sub in CL[CL["class"] != "other"].groupby(["class", "direction"]):
    s = set(sub.index); hs = sub.human_log2fc.dropna()
    same = float(np.mean(np.sign(hs) == (1 if d_ == "up" else -1)) * 100) if len(hs) else np.nan
    rows.append(dict(kind="class", name=k_, direction=d_, n_genes=len(s), human_same_sign_pct=same, human_n=len(hs)))
    for pw, gs in gm.items():
        gs = gs & uni; ov = len(gs & s)
        if ov < 3: continue
        t = [[ov, len(s) - ov], [len(gs) - ov, len(uni) - len(gs) - len(s) + ov]]; orr, p = stats.fisher_exact(t, "greater")
        rows.append(dict(kind="hallmark", name=k_, direction=d_, pathway=pw, overlap=ov, set_size=len(gs), odds_ratio=orr, p=p))
CE = pd.DataFrame(rows); h = CE.kind == "hallmark"
CE.loc[h, "fdr"] = stats.false_discovery_control(CE.loc[h, "p"]) if h.any() else np.nan
CE.to_csv(os.path.join(O, "C_PHASE_CLASS_ENRICHMENT.csv"), index=False)
base = float(np.mean(np.sign(mouse.log2fc.reindex(hum.index)) == np.sign(hum.log2fc)) * 100)
# pathway and cell-type trajectories: mean pooled z of member genes per phase
mk = pd.read_csv(os.path.join(R, "meta", "MARKERS_McKenzie2018_BRETIGEA103_top50.tsv"), sep="\t")
sets = {**{"Hallmark: " + k: v for k, v in gm.items()}, **{"Cell markers: " + k: set(v.gene.str.upper()) for k, v in mk.groupby("cell_class")}}
tr = []
for nm_, gs in sets.items():
    for lab, t in [("mouse " + p, ph[p]) for p in ph] + [("rat " + p, rph[p]) for p in rph] + [("human (timing unknown)", hum)]:
        z = (t.log2fc / t.se).reindex(list(gs)).dropna()
        if len(z) >= 5: tr.append(dict(set=nm_, profile=lab, n_genes=len(z), mean_z=z.mean(), se=z.std(ddof=1) / np.sqrt(len(z)), mean_log2fc=t.log2fc.reindex(z.index).mean()))
TR = pd.DataFrame(tr); TR.to_csv(os.path.join(O, "C_TRAJECTORIES.csv"), index=False)
out["C"] = dict(k_datasets={p: int((U.stratum == "Mus_musculus|brain|" + p).sum()) for p in ph}, classes=CE[CE.kind == "class"].round(1).to_dict("records"),
                mouse_human_same_sign_all_genes_pct=round(base, 1),
                top_hallmark={f"{n} {d}": CE[h & (CE.name == n) & (CE.direction == d)].nsmallest(5, "p")[["pathway", "overlap", "odds_ratio", "fdr"]].round(4).values.tolist()
                              for n, d in CE[h][["name", "direction"]].drop_duplicates().values})

# ---------- D. reactive astrocytes (published sets, mouse names -> human orthologue symbols) ----------
RA = {"pan-reactive": "LCN2 STEAP4 S1PR3 TIMP1 HSPB1 CXCL10 CD44 OSMR CP SERPINA3 ASPG VIM GFAP",
      "A1 (neurotoxic)": "SERPING1 GBP2 FBLN5 UGT1A1 FKBP5 PSMB8 SRGN AMIGO2",
      "A2 (protective)": "CLCF1 TGM1 PTX3 S100A10 SPHK1 CD109 PTGS2 EMP1 SLC10A6 TM4SF1 B3GNT5 CD14"}
rows = []
for nm_, gl in RA.items():
    gl = gl.split()
    for lab, t in [("mouse all", mouse), ("rat all", rat), ("human brain", hum)] + [("mouse " + p, ph[p]) for p in ph]:
        s = t.reindex(gl).dropna(subset=["log2fc"])
        rows.append(dict(set=nm_, profile=lab, n_mapped=len(s), n_listed=len(gl), mean_log2fc=s.log2fc.mean(), n_up=int((s.log2fc > 0).sum()),
                         n_up_fdr05=int(((s.log2fc > 0) & (s.fdr < 0.05)).sum()), genes_up_fdr05=";".join(s.index[(s.log2fc > 0) & (s.fdr < 0.05)])))
RAD = pd.DataFrame(rows); RAD.to_csv(os.path.join(O, "D_REACTIVE_ASTROCYTES.csv"), index=False)
out["D"] = RAD[["set", "profile", "n_mapped", "mean_log2fc", "n_up", "n_up_fdr05"]].round(2).to_dict("records")

# ---------- E. drug targets ----------
T = pd.read_csv(os.path.join(MO, "H4_TARGET_GENES.csv"))
rob = lambda d: (d.Mus_musculus_fdr < 0.05) & (d.Rattus_norvegicus_fdr < 0.05) & (np.sign(d.Mus_musculus_log2fc) == np.sign(d.Rattus_norvegicus_log2fc))
T["rodent_robust"] = rob(T); T["human_same_sign"] = np.sign(T.Homo_sapiens_log2fc) == np.sign(T.Mus_musculus_log2fc)
T["changed_any_rodent"] = (T.Mus_musculus_fdr < 0.05) | (T.Rattus_norvegicus_fdr < 0.05)
for p in ph: T["mouse_" + p + "_fdr05"] = ph[p].fdr.reindex(T.gene).to_numpy() < 0.05
allg = mouse.index.intersection(rat.index)
bg = pd.DataFrame({"Mus_musculus_fdr": mouse.fdr.reindex(allg), "Rattus_norvegicus_fdr": rat.fdr.reindex(allg), "Mus_musculus_log2fc": mouse.log2fc.reindex(allg), "Rattus_norvegicus_log2fc": rat.log2fc.reindex(allg)})
bg_rob = float(rob(bg).mean() * 100); bg_any = float(((bg.Mus_musculus_fdr < 0.05) | (bg.Rattus_norvegicus_fdr < 0.05)).mean() * 100)
rows = []
for oc, g_ in T.groupby("outcome_class"):
    r_ = g_[g_.rodent_robust]
    rows.append(dict(outcome_class=oc, n_targets=len(g_), pct_changed_any_rodent=g_.changed_any_rodent.mean() * 100, pct_rodent_robust=g_.rodent_robust.mean() * 100,
                     n_rodent_robust=len(r_), pct_robust_with_human_same_sign=r_.human_same_sign.mean() * 100 if len(r_) else np.nan,
                     **{"pct_mouse_" + p: g_["mouse_" + p + "_fdr05"].mean() * 100 for p in ph}))
rows.append(dict(outcome_class="all genes (background)", n_targets=len(allg), pct_changed_any_rodent=bg_any, pct_rodent_robust=bg_rob,
                 **{"pct_mouse_" + p: float((ph[p].fdr < 0.05).mean() * 100) for p in ph}))
TE = pd.DataFrame(rows); TE.to_csv(os.path.join(O, "E_DRUG_TARGET_SUMMARY.csv"), index=False)
mis = T[T.rodent_robust & ~T.human_same_sign].sort_values("Mus_musculus_fdr")
mis.to_csv(os.path.join(O, "E_TARGETS_RODENT_ROBUST_HUMAN_OPPOSITE.csv"), index=False); T.to_csv(os.path.join(O, "E_DRUG_TARGETS_ANNOTATED.csv"), index=False)
out["E"] = dict(summary=TE.round(1).to_dict("records"), rodent_robust_human_opposite=mis[["gene", "agents", "outcome_class", "Mus_musculus_log2fc", "Homo_sapiens_log2fc"]].round(2).values.tolist())

import json
json.dump(out, open(os.path.join(O, "EXPLORE6_A_SUMMARY.json"), "w"), indent=1, default=float)
print(json.dumps(out, indent=1, default=float)[:20000]); print("EXPLORE6_A_END")
