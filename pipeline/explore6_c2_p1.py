"""Paper 1 - EXPLORATORY (6 Dec 2026, not registered). Recovery-phase gene classes in mouse brain, version 2.
The pooled chronic profile (14 datasets) has no gene at FDR < 0.05, so classes based on FDR in both phases are not usable
(version 1 put every acute gene in 'resolving'). Here genes significant in the acute phase (FDR < 0.05, 50 datasets) are classed
by how much of the acute change is kept in the chronic phase (point estimates; exploratory):
  persistent = chronic change same sign and >= 50% of the acute change; resolving = chronic change < 25% of acute or opposite sign;
  partial = in between. 'Late' genes = acute FDR > 0.25 and |acute log2FC| < 0.25, but chronic nominal p < 0.01 and |log2FC| >= 0.5.
   python explore6_c2_p1.py <root>  ->  explore6/C2_*.csv"""
import os, sys, json
import numpy as np, pandas as pd
from scipy import stats
R = sys.argv[1]; O = os.path.join(R, "explore6"); MO = os.path.join(R, "meta_out")
P = lambda k: pd.read_csv(os.path.join(MO, "pooled", k + ".tsv.gz"), sep="\t").set_index("gene")
a, s, c = (P("Mus_musculus__brain__" + p) for p in ("acute", "subacute", "chronic")); hum = P("Homo_sapiens__brain__all")
mouse, rat = P("Mus_musculus__brain__all"), P("Rattus_norvegicus__brain__all")
g = a.index.intersection(c.index); a, c = a.loc[g], c.loc[g]
frac = c.log2fc / a.log2fc
cls = pd.Series("other", index=g); acute_sig = (a.fdr < 0.05) & (a.log2fc.abs() >= 0.5)
cls[acute_sig & (frac >= 0.5)] = "persistent"; cls[acute_sig & (frac < 0.25)] = "resolving"; cls[acute_sig & (frac >= 0.25) & (frac < 0.5)] = "partial"
late = (a.fdr > 0.25) & (a.log2fc.abs() < 0.25) & (c.p < 0.01) & (c.log2fc.abs() >= 0.5); cls[late] = "late (chronic only)"
direction = np.where(cls == "late (chronic only)", np.sign(c.log2fc), np.sign(a.log2fc))
T = pd.DataFrame({"class": cls, "direction": np.where(direction > 0, "up", "down"), "acute_log2fc": a.log2fc, "acute_fdr": a.fdr, "subacute_log2fc": s.log2fc.reindex(g),
                  "chronic_log2fc": c.log2fc, "chronic_p": c.p, "kept_fraction": frac, "human_log2fc": hum.log2fc.reindex(g)})
T[T["class"] != "other"].to_csv(os.path.join(O, "C2_PHASE_GENE_CLASSES.csv"))
both = mouse.log2fc.reindex(hum.index).notna() & hum.log2fc.notna()
base = float(np.mean(np.sign(mouse.log2fc[both[both].index]) == np.sign(hum.log2fc[both])) * 100)
gm = {l.split("\t")[0]: {x for x in l.rstrip("\n").split("\t")[2:] if x} for l in open(os.path.join(R, "meta", "MSigDB_Hallmark_2020.gmt"), encoding="utf-8")}
uni = set(g); rows = []
for (k, d), sub in T[T["class"] != "other"].groupby(["class", "direction"]):
    hs = sub.human_log2fc.dropna(); want = 1 if d == "up" else -1
    rows.append(dict(kind="class", name=k, direction=d, n_genes=len(sub), human_n=len(hs), human_same_sign_pct=float(np.mean(np.sign(hs) == want) * 100) if len(hs) else np.nan))
    for pw, gs in gm.items():
        gs = gs & uni; ov = len(gs & set(sub.index))
        if ov < 3: continue
        orr, p = stats.fisher_exact([[ov, len(sub) - ov], [len(gs) - ov, len(uni) - len(gs) - len(sub) + ov]], "greater")
        rows.append(dict(kind="hallmark", name=k, direction=d, pathway=pw, overlap=ov, set_size=len(gs), odds_ratio=orr, p=p))
E = pd.DataFrame(rows); h = E.kind == "hallmark"; E.loc[h, "fdr"] = stats.false_discovery_control(E.loc[h, "p"]); E.to_csv(os.path.join(O, "C2_PHASE_CLASS_ENRICHMENT.csv"), index=False)
mr = stats.spearmanr(mouse.log2fc.reindex(rat.index), rat.log2fc, nan_policy="omit")[0]
out = dict(n_chronic_p05=int((c.p < 0.05).sum()), n_chronic_fdr05=int((c.fdr < 0.05).sum()), n_acute_sig=int(acute_sig.sum()), mouse_vs_rat_all_r=round(float(mr), 3),
           mouse_human_same_sign_all_genes_pct=round(base, 1), classes=E[~h].round(1).to_dict("records"),
           top_hallmark={f"{n} {d}": E[h & (E.name == n) & (E.direction == d) & (E.fdr < 0.05)].nsmallest(6, "p")[["pathway", "overlap", "odds_ratio", "fdr"]].round(4).values.tolist()
                         for n, d in E[h][["name", "direction"]].drop_duplicates().values},
           example_late_up=T[T["class"].str.startswith("late") & (T.direction == "up")].sort_values("chronic_log2fc", ascending=False).head(15).index.tolist(),
           example_persistent_up=T[(T["class"] == "persistent") & (T.direction == "up")].sort_values("chronic_log2fc", ascending=False).head(15).index.tolist())
json.dump(out, open(os.path.join(O, "EXPLORE6_C2_SUMMARY.json"), "w"), indent=1, default=float); print(json.dumps(out, indent=1, default=float)); print("EXPLORE6_C2_END")
