"""Paper 1 - registered H4 (OSF kmj4n item 7): targets of FAILED neuroprotective drugs show lower cross-species concordance
than random gene sets of the same size. Agent list = h4/H4_AGENTS_REVIEW_ANCHORED_DRAFT.csv (fixed 2026-12-01 before any H4
number existed; review-anchored, targets only from ChEMBL / Guide to Pharmacology / the review). PROVISIONAL until a human checks the list.
Usage: python h4_p1.py research-data <agents.csv>   -> meta_out/H4_TEST.csv"""
import os, sys, csv
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import p1_meta as M
def sets(path):
    rows = list(csv.DictReader(open(path, encoding="utf-8"))); out = {"failed or neutral": set(), "all tested agents": set()}
    for r in rows:
        g = {x.strip().upper() for x in r["target_genes"].split(";") if x.strip() and "no single" not in r["target_genes"].lower()}
        if not g: continue
        out["all tested agents"] |= g
        if r["outcome_as_stated"].strip().lower().startswith(("failed", "neutral")): out["failed or neutral"] |= g
    return out
if __name__ == "__main__":
    root, ag = sys.argv[1], sys.argv[2]; P = lambda k: pd.read_csv(os.path.join(root, "meta_out", "pooled", k + ".tsv.gz"), sep="\t", index_col=0)
    hum = P("Homo_sapiens__brain__all"); res = []
    for k in ("Mus_musculus__brain__all", "Rattus_norvegicus__brain__all"):
        a = P(k)
        for name, gs in sets(ag).items():
            r = M.geneset_test(a, hum, sorted(gs), n_perm=10000); res.append(dict(animal=k, gene_set=name, n_targets_listed=len(gs), **r))
            print(k, name, r, flush=True)
    pd.DataFrame(res).to_csv(os.path.join(root, "meta_out", "H4_TEST.csv"), index=False); print("H4_DONE")
