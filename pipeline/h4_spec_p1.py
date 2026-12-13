"""Paper 1 - registered H4 for every reasonable definition of the drug list.
   python h4_spec_p1.py <root> <H4_FINAL.csv>   ->  meta_out/H4_SPEC.csv, H4_NULL_DRAWS.csv, H4_TARGET_GENES.csv
H4 (OSF kmj4n item 7): molecular targets of neuroprotective agents that FAILED in clinical trials agree less between animal
and human brain than random gene sets of the same size (one-sided permutation test, p1_meta.geneset_test, 10,000 draws).
The open decisions about the list (which outcome labels count as failed, which target sources count) were taken after a
provisional H4 number had been seen (2026-12-01). So no single definition is privileged: every definition below is reported.
The first one is the one drawn in the figure. Outcome labels and targets: h4_reconcile_p1.py."""
import os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import p1_meta as M

FAIL = {"no_benefit", "harm"}
SPECS = [  # (name, row filter, target column)
    ("failed in trials (both readers agree); database targets", lambda r: r.label_status == "agreed" and r.label_final in FAIL, "targets_db_union"),
    ("failed (both readers agree); targets found by both readers", lambda r: r.label_status == "agreed" and r.label_final in FAIL, "targets_db_both"),
    ("failed (both readers agree); database or review-stated targets", lambda r: r.label_status == "agreed" and r.label_final in FAIL, "targets_any"),
    ("failed according to reader A; database targets", lambda r: r.label_A in FAIL, "targets_db_union"),
    ("failed according to reader B; database targets", lambda r: r.label_B in FAIL, "targets_db_union"),
    ("review wording 'failed'; review-anchored targets", lambda r: r.review_label == "failed", "targets_review"),
    ("review wording 'failed' or 'neutral'; review-anchored targets", lambda r: r.review_label in ("failed", "neutral"), "targets_review"),
    ("every agent tested; any target source", lambda r: True, "targets_any"),
    ("positive in trials (both readers agree); any target source", lambda r: r.label_status == "agreed" and r.label_final == "positive", "targets_any"),
]


def gset(F, keep, column):
    rows = F[[bool(keep(r)) for r in F.itertuples()]]
    return sorted({g for s in rows[column] for g in str(s).split(";") if g}), int((rows[column] != "").sum())


if __name__ == "__main__":
    root, path = sys.argv[1], sys.argv[2]; O = os.path.join(root, "meta_out")
    F = pd.read_csv(path, dtype=str).fillna("")
    P = lambda k: pd.read_csv(os.path.join(O, "pooled", k + ".tsv.gz"), sep="\t", index_col=0)
    hum = P("Homo_sapiens__brain__all"); AN = {k: P(k) for k in ("Mus_musculus__brain__all", "Rattus_norvegicus__brain__all")}
    res, draws = [], []
    for si, (nm, keep, column) in enumerate(SPECS):
        gs, n_agents = gset(F, keep, column)
        for k, a in AN.items():
            out = M.geneset_test(a, hum, gs, n_perm=10000, return_null=(si == 0))
            if isinstance(out, tuple):
                out, null = out; draws.append(pd.DataFrame(dict(animal=k, rho=null)))
            res.append(dict(spec=nm, primary_display=(si == 0), animal=k, n_agents_with_targets=n_agents, n_targets_listed=len(gs), **out))
            print(nm, "|", k, "|", {x: (round(v, 4) if isinstance(v, float) else v) for x, v in out.items()}, flush=True)
    pd.DataFrame(res).to_csv(os.path.join(O, "H4_SPEC.csv"), index=False)
    if draws: pd.concat(draws).to_csv(os.path.join(O, "H4_NULL_DRAWS.csv"), index=False)
    # gene-level table for the figure: every target gene of any agent, with the agents and their outcome
    rows = {}
    for r in F.itertuples():
        cls = "failed" if (r.label_status == "agreed" and r.label_final in FAIL) else "positive" if (r.label_status == "agreed" and r.label_final == "positive") else "other"
        for g in [x for x in r.targets_any.split(";") if x]:
            e = rows.setdefault(g, dict(gene=g, agents=[], classes=set(), database=False)); e["agents"].append(r.agent); e["classes"].add(cls)
            e["database"] = e["database"] or g in r.targets_db_union.split(";")
    T = pd.DataFrame([dict(gene=e["gene"], agents="; ".join(e["agents"]), n_agents=len(e["agents"]), database_supported=e["database"],
                           outcome_class="failed" if "failed" in e["classes"] else "positive" if "positive" in e["classes"] else "other",
                           also_positive="positive" in e["classes"] and "failed" in e["classes"]) for e in rows.values()])
    for k, a in list(AN.items()) + [("Homo_sapiens__brain__all", hum)]:
        T[k.split("__")[0] + "_log2fc"] = T.gene.map(a["log2fc"]); T[k.split("__")[0] + "_fdr"] = T.gene.map(a["fdr"])
    T.sort_values(["outcome_class", "gene"]).to_csv(os.path.join(O, "H4_TARGET_GENES.csv"), index=False)
    print("H4_SPEC_DONE specs", len(SPECS), "| target genes", len(T))
