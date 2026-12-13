"""Validation on corrected data with the split fixed in advance (9 Dec 2026).  val_split.py <root>
 orig   only the datasets of the 9 Dec split, same halves (corrected values)      cut    the same cut-off dates; added datasets placed by their release date"""
import sys, os, re, json, subprocess, pandas as pd
R = os.path.abspath(sys.argv[1]); s0 = open(R + "/p1_amend3.py").read(); S = json.load(open(os.path.expanduser("~/stroke-transcriptome/manuscript/amend3-run/amend3_out/SPLIT.json")))
G = pd.read_csv(R + "/GEO_RELEASE_DATES.csv").drop_duplicates("accession").set_index("accession").geo_public_date.pipe(pd.to_datetime); U = pd.read_csv(R + "/meta_out/USED_CONTRASTS.csv"); K = {"mouse": "Mus_musculus|brain|all", "rat": "Rattus_norvegicus|brain|all"}
def make(mode):
    out = {}
    for sp in K:
        use = set(U[U.stratum == K[sp]].accession); d, v = [x for x in S[sp]["discovery"] if x in use], [x for x in S[sp]["validation"] if x in use]
        if mode == "cut":
            c = pd.Timestamp(S[sp]["cut_last_discovery"])
            for a in sorted(use - set(d) - set(v)): (d if G[a] <= c else v).append(a); print(" ", sp, a, G[a].date(), "discovery" if G[a] <= c else "validation")
        out[sp] = dict(discovery=d, validation=v)
    return out
for mode in ("orig", "cut"):
    o = f"{R}/val_seeds/{mode}"; os.makedirs(o, exist_ok=True); s = re.sub(r"^OUT *= .*$", f"OUT = {o!r}", s0, count=1, flags=re.M)
    s = s.replace("\n# ---------- held-out validation (primary) ----------", f"\ndef split(): return {make(mode)!r}\n# ----------", 1); f = f"{R}/_val_split.py"; open(f, "w").write(s)
    subprocess.run([sys.executable, "-W", "ignore", f, R, "validate", "--workers", "3"], cwd=R, check=True, capture_output=True); v = pd.read_csv(o + "/A3_VALIDATION.csv", index_col=0).value
    print(mode, {k: v[k][:6] for k in ("n_discovery_mouse", "n_validation_mouse", "n_discovery_rat", "n_validation_rat", "robust_genes_discovery", "primary_same_sign_both_validation", "ci_lo", "matched_null_p97_5", "matched_null_mean")}, v.decision, flush=True)
os.remove(f)
