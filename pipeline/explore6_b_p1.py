"""Paper 1 - EXPLORATORY (added after internal review, 6 Dec 2026; not registered). Drivers of the shared stroke response.
   python explore6_b_p1.py <root>     (env p1x: omnipath, requests; needs internet via proxy)  ->  <root>/explore6/B_*.csv
1. Transcription-factor activity: CollecTRI regulons (OmniPath) scored with a univariate linear model (the 'ulm' method of
   decoupler, re-implemented here: t-value of the slope of gene statistic ~ signed regulon weight) on pooled z = log2FC/SE.
2. Pathway activity: PROGENy (OmniPath annotations, top 500 genes per pathway by p) with the same model, per dataset and pooled.
3. Hub proteins: STRING (v12 API, human, combined score >= 700) network of the four-species core genes; degree per gene."""
import os, sys, io, json, datetime
import numpy as np, pandas as pd, requests
from scipy import stats
R = sys.argv[1]; O = os.path.join(R, "explore6"); RES = os.path.join(O, "resources"); os.makedirs(RES, exist_ok=True)
MO = os.path.join(R, "meta_out"); rng = np.random.default_rng(7)
P = lambda k: pd.read_csv(os.path.join(MO, "pooled", k + ".tsv.gz"), sep="\t").set_index("gene")
log = {"run": datetime.datetime.now().isoformat(timespec="seconds")}

# ---- networks (cached) ----
fc = os.path.join(RES, "collectri_human.csv"); fp = os.path.join(RES, "progeny_human_top500.csv")
if not os.path.exists(fc):
    import omnipath as op
    ct = op.interactions.CollecTRI.get(genesymbols=True, organism="human", loops=True)
    ct = ct[["source_genesymbol", "target_genesymbol", "is_stimulation", "is_inhibition"]].copy()
    s = ct.source_genesymbol.astype(str)
    s = np.where(s.str.startswith("COMPLEX:") & s.str.contains("JUN|FOS"), "AP1", np.where(s.str.startswith("COMPLEX:") & s.str.contains("REL|NFKB"), "NFKB", s))
    ct["source"] = s; ct["target"] = ct.target_genesymbol.astype(str); ct["weight"] = np.where(ct.is_inhibition & ~ct.is_stimulation, -1.0, 1.0)
    ct = ct[~ct.source.str.startswith("COMPLEX:")].drop_duplicates(["source", "target"])[["source", "target", "weight"]]
    ct.to_csv(fc, index=False); log["collectri_omnipath_version"] = getattr(op, "__version__", "?")
if not os.path.exists(fp):
    import omnipath as op
    a = op.requests.Annotations.get(resources="PROGENy")
    w = a.pivot_table(index=["genesymbol", "record_id"], columns="label", values="value", aggfunc="first").reset_index()
    w["weight"] = w.weight.astype(float); w["p_value"] = w.p_value.astype(float)
    w = w.sort_values("p_value").groupby("pathway").head(500).rename(columns={"pathway": "source", "genesymbol": "target"})[["source", "target", "weight", "p_value"]]
    w.to_csv(fp, index=False)
CT = pd.read_csv(fc); PG = pd.read_csv(fp)
# OmniPath gives NF-kB and AP-1 dimers as 'A_B' sources: collapse them into one NFKB and one AP1 regulon (as decoupler does)
_s = CT.source.astype(str); _cx = _s.str.contains("_")
CT["source"] = np.where(_cx & _s.str.contains("NFKB|REL"), "NFKB", np.where(_cx & _s.str.contains("JUN|FOS"), "AP1", _s))
CT = CT[~CT.source.str.contains("_")].drop_duplicates(["source", "target"])
log["collectri_edges"] = len(CT); log["collectri_tfs"] = CT.source.nunique(); log["progeny_pathways"] = sorted(PG.source.unique().tolist())

def ulm(stat, net, min_n=5):
    """t-value of slope in stat ~ 1 + w (w = signed weight, 0 for non-targets), per source; genes = those with a finite statistic."""
    stat = stat[np.isfinite(stat)]; net = net[net.target.isin(stat.index)]
    y = stat.to_numpy(); n = len(y); idx = {g: i for i, g in enumerate(stat.index)}; out = {}
    yc = y - y.mean(); syy = (yc ** 2).sum()
    for src, g in net.groupby("source"):
        if len(g) < min_n: continue
        x = np.zeros(n); x[[idx[t] for t in g.target]] = g.weight.to_numpy(); xc = x - x.mean(); sxx = (xc ** 2).sum()
        b = (xc * yc).sum() / sxx; res = syy - b * b * sxx; se = np.sqrt(res / (n - 2) / sxx); out[src] = (b / se, len(g))
    d = pd.DataFrame(out, index=["t", "n_targets"]).T; d["p"] = 2 * stats.t.sf(np.abs(d.t), n - 2); d["fdr"] = stats.false_discovery_control(d.p); return d
z = lambda t: (t.log2fc / t.se)
PROF = {"mouse": "Mus_musculus__brain__all", "rat": "Rattus_norvegicus__brain__all", "human": "Homo_sapiens__brain__all", "macaque (M. fascicularis)": "Macaca_fascicularis__brain__all",
        "mouse acute": "Mus_musculus__brain__acute", "mouse subacute": "Mus_musculus__brain__subacute", "mouse chronic": "Mus_musculus__brain__chronic",
        "rat acute": "Rattus_norvegicus__brain__acute", "rat subacute": "Rattus_norvegicus__brain__subacute"}
pooled = {k: P(v) for k, v in PROF.items()}
TF = pd.concat({k: ulm(z(t), CT) for k, t in pooled.items()}, names=["profile", "tf"]).reset_index()
TF.to_csv(os.path.join(O, "B_TF_ACTIVITY_POOLED.csv"), index=False)
W = TF.pivot(index="tf", columns="profile", values="t")
tf_cor = {f"{a} vs {b}": stats.spearmanr(W[a], W[b], nan_policy="omit")[0] for a, b in [("mouse", "rat"), ("mouse", "human"), ("rat", "human"), ("mouse", "macaque (M. fascicularis)")]}
Fq = TF.pivot(index="tf", columns="profile", values="fdr")
shared = W[(Fq["mouse"] < 0.05) & (Fq["rat"] < 0.05) & (np.sign(W["mouse"]) == np.sign(W["rat"]))].copy()
shared["human_same_sign"] = np.sign(shared["human"]) == np.sign(shared["mouse"]); shared["human_fdr"] = Fq["human"].reindex(shared.index)
shared["rodent_mean_t"] = shared[["mouse", "rat"]].mean(1); shared = shared.sort_values("rodent_mean_t", ascending=False)
shared.to_csv(os.path.join(O, "B_TF_SHARED_RODENT.csv"))
PGp = pd.concat({k: ulm(z(t), PG) for k, t in pooled.items()}, names=["profile", "pathway"]).reset_index(); PGp.to_csv(os.path.join(O, "B_PROGENY_POOLED.csv"), index=False)

# per-dataset PROGENy (brain, one contrast per dataset per stratum), then mean per species x phase with bootstrap CI
U = pd.read_csv(os.path.join(MO, "USED_CONTRASTS.csv")); U = U[U.stratum.str.contains("\\|brain\\|")]
L = pd.read_csv(os.path.join(R, "genemap", "LONG.tsv.gz"), sep="\t", usecols=["contrast", "gene_human", "log2fc", "se"])
L = L[L.contrast.isin(U.contrast) & (L.se > 0)]; L["z"] = L.log2fc / L.se
per = []
for c, g in L.groupby("contrast"):
    s = g.groupby("gene_human").z.mean(); d = ulm(s, PG); d["contrast"] = c; per.append(d.reset_index().rename(columns={"index": "pathway"}))
PD = pd.concat(per); PD.to_csv(os.path.join(O, "B_PROGENY_PER_DATASET.csv"), index=False)
rows = []
for st, g in U.groupby("stratum"):
    x = PD[PD.contrast.isin(g.contrast)]
    for pw, h in x.groupby("pathway"):
        t = h.t.to_numpy(); bt = rng.choice(t, (2000, len(t))).mean(1) if len(t) > 1 else np.array([np.nan])
        rows.append(dict(stratum=st, pathway=pw, n_datasets=len(t), mean_t=t.mean(), lo=np.nanpercentile(bt, 2.5), hi=np.nanpercentile(bt, 97.5), pct_positive=float(np.mean(t > 0) * 100)))
PS = pd.DataFrame(rows); PS.to_csv(os.path.join(O, "B_PROGENY_BY_STRATUM.csv"), index=False)

# ---- STRING hubs of the four-species core ----
CG = pd.read_csv(os.path.join(MO, "CORE_GENES_brain.csv")); four = CG[CG.tier == "four species"]
hub_rows = []; edges_all = []
for d_, g in four.groupby("direction"):
    genes = g.gene.tolist()
    r = requests.post("https://version-12-0.string-db.org/api/tsv/network", data={"identifiers": "\r".join(genes), "species": 9606, "required_score": 700, "caller_identity": "research_pipeline"}, timeout=300)
    r.raise_for_status(); e = pd.read_csv(io.StringIO(r.text), sep="\t"); e["direction"] = d_; edges_all.append(e)
    deg = pd.concat([e.preferredName_A, e.preferredName_B]).value_counts()
    for gene, k in deg.items(): hub_rows.append(dict(direction=d_, gene=gene, degree=int(k), n_core_genes=len(genes)))
pd.concat(edges_all).to_csv(os.path.join(RES, "string_v12_core4_edges.csv"), index=False)
HB = pd.DataFrame(hub_rows).sort_values(["direction", "degree"], ascending=[True, False])
T = pd.read_csv(os.path.join(MO, "H4_TARGET_GENES.csv")).set_index("gene")
HB["is_tf_shared"] = HB.gene.isin(shared.index); HB["drug_target_of"] = HB.gene.map(T.agents); HB["drug_outcome"] = HB.gene.map(T.outcome_class)
HB.to_csv(os.path.join(O, "B_STRING_HUBS.csv"), index=False)
log.update(tf_spearman=tf_cor, n_shared_rodent_tfs=len(shared), shared_tfs_human_same_sign_pct=float(shared.human_same_sign.mean() * 100),
           top_shared_tfs_up=shared.head(15)[["mouse", "rat", "human", "human_fdr"]].round(2).reset_index().values.tolist(),
           top_shared_tfs_down=shared.tail(10)[["mouse", "rat", "human", "human_fdr"]].round(2).reset_index().values.tolist(),
           progeny_pooled=PGp.pivot(index="pathway", columns="profile", values="t").round(1).to_dict(),
           string_top_hubs={d_: HB[HB.direction == d_].head(15)[["gene", "degree", "drug_target_of"]].values.tolist() for d_ in HB.direction.unique()},
           string_edges={e.direction.iloc[0]: int(len(e)) for e in edges_all if len(e)})
json.dump(log, open(os.path.join(O, "EXPLORE6_B_SUMMARY.json"), "w"), indent=1, default=str)
print(json.dumps(log, indent=1, default=str)[:15000]); print("EXPLORE6_B_END")
