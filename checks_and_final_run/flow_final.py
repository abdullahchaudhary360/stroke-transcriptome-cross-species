"""One final decision for each of the 1,840 unique records.  python flow_final.py <rerun dir> <root>
-> <root>/flow/S11_screening_final.csv, S12_removed_final.csv, S17_eligible_not_analysed.csv, FLOW.json (numbers of Fig. 1a, Fig. S8 and the text)"""
import sys, os, json, pandas as pd
B, R = map(os.path.abspath, sys.argv[1:3]); O = os.path.join(R, "flow"); os.makedirs(O, exist_ok=True); P = os.path.join(B, "research-data", "supp_tables"); rd = lambda f: pd.read_csv(f, dtype=str).fillna("")
D = pd.read_csv(os.path.join(R, "de", "DE_INDEX.csv")); D = D[D.status == "ok"]; E, Ea = set(D.contrast), set(D.accession)
S = rd(os.path.join(P, "Table_S11_screening_decisions.csv")); A = rd(os.path.join(B, "rescreen", "agentA", "A_decisions.csv")).set_index("accession"); H = rd(os.path.join(B, "..", "p1-final", "team-tasks-2026-12-10", "TaskH_compared.csv")).set_index("accession")
S1 = rd(os.path.join(P, "Table_S1_datasets_and_comparisons.csv")); S12 = rd(os.path.join(P, "S12_removed_comparisons_quality_review.csv"))
LATE = {  # comparisons analysed in version 10 or added later and then removed; reason
 "GSE100235_p1": "every stroke rat also received hydrocortisone with adrenaline or exhaustive swimming, the sham rats did not", "GSE74052_p1": "all animals were Gpr124 flox/+ with CreER and tamoxifen (one gene copy deleted); no unmodified stroke arm", "GSE237227_p1": "all animals received doxycycline from day 3; no untreated or vehicle-treated stroke arm"}
LATE.update(json.load(open(os.path.join(B, "audit", "removed.json"))) if os.path.exists(os.path.join(B, "audit", "removed.json")) else {}); assert not set(LATE) & E, set(LATE) & E
W = pd.concat([S12[~S12.contrast.isin(E)], pd.DataFrame([dict(dataset=c.split("_")[0], contrast=c, gate="eligibility check of 13 Dec 2026", result="DROP", detail=t) for c, t in LATE.items()])]).fillna(""); W.to_csv(os.path.join(O, "S12_removed_final.csv"), index=False); gone = set(W.dataset) - Ea
NOT = {  # eligible, not analysed, beyond the 28 of version 10
 "GSE78200": "the record and the paper do not say which hemisphere is ischaemic", "PRJNA1330736": "human blood cells (5 v 5); raw reads only", "GSE247068": "MeRIP input libraries; only peak files and raw reads are public", "GSE300516": "MeRIP input libraries; raw reads only", "E-MTAB-8339": "raw reads only", "PRJNA612400": "raw reads only", "E-MTAB-6709": "raw reads only (control AAV counted as vehicle)"}
UNS = {"PRJNA1110725": "", "GSE232098": "blood cannot be separated from other organs", "GSE325816": "", "syn51873262": "record not readable without an account", "HRA003049": "record not readable without an account", "syn22760961": "", "GSE222704": "", "GSE233814": "", "GSE196737": ""}
rows = []
for r in S.itertuples():
    a = r.accession; d, why, how = r.decision, r.reason, ""
    if a in Ea: d, how = "ANALYSED", f"first decision: {r.decision}; changed after the second screening and the check of the archive record"; why = ""
    elif a in NOT: d, why, how = "ELIGIBLE, not analysed", NOT[a], f"first decision: {r.decision}" if not r.decision.startswith("ELIGIBLE, not") else ""
    elif a in UNS: d, why = "UNRESOLVED", UNS[a] or r.reason
    elif a in A.index and A.proposal[a] in ("EXCLUDE", "DUPLICATE") and not r.decision.startswith("EXCLUDE"): d, why, how = "EXCLUDE", A.protocol_rule[a], f"first decision: {r.decision}"
    rows.append(dict(accession=a, source=r.source, screened=r.screened, final_decision=d, reason_group=(r.reason_group or "data that were not mRNA transcriptomes (small RNA, circRNA, lncRNA, exosome RNA) or not expression data") if d == "EXCLUDE" else "", reason=why, change=how))
base = sorted(set(S1.accession) | set(S12.dataset)); assert len(base) == 180 and not set(base) & set(S.accession)
for a in base: rows.append(dict(accession=a, source="GEO", screened="initial screen (Nov 2026)", final_decision="ANALYSED" if a in Ea else "REMOVED at quality or eligibility review", reason_group="", reason="" if a in Ea else "; ".join(W[W.dataset == a].detail.astype(str))[:600], change=""))
T = pd.DataFrame(rows); T["second_screening"] = T.accession.map(H.second).fillna("not in the second screening (removed before; checked by a second person)"); T["record_checked_again"] = T.accession.isin(A.index).map({True: "yes", False: ""}); assert len(T) == 1840 and T.accession.is_unique and set(T[T.final_decision == "ANALYSED"].accession) == Ea, set(Ea) ^ set(T[T.final_decision == "ANALYSED"].accession)
T.sort_values(["final_decision", "accession"]).to_csv(os.path.join(O, "S11_screening_final.csv"), index=False)
N = T[T.final_decision == "ELIGIBLE, not analysed"].copy(); proc = {"OMIX001094": "processed counts (column key not documented)", "OMIX014345": "processed single-nucleus matrices", "E-MTAB-12143": "processed table (comparator type not stated)"}
N["public_data"] = [proc.get(a) or ("raw array files" if a in ("E-MTAB-3148", "E-MEXP-2547", "E-MTAB-1", "E-TABM-655", "E-MEXP-2222") else "processed table" if a == "GSE78200" else "raw reads") for a in N.accession]
N["species"] = N.accession.map(A.species).fillna(""); N[["accession", "source", "species", "public_data", "reason"]].to_csv(os.path.join(O, "S17_eligible_not_analysed.csv"), index=False)
n = T.final_decision.value_counts().to_dict(); dis = H[(H["first"] != H["second"])]; new = Ea - set(base)
F = dict(records_databases=987, records_mining=857, duplicates=4, unique=1840, excluded=n["EXCLUDE"], other_layers=sum(v for k, v in n.items() if "other molecular" in k), not_analysed=n["ELIGIBLE, not analysed"], sensitivity_only=sum(v for k, v in n.items() if "sensitivity" in k), unresolved=n["UNRESOLVED"], with_comparison=len(Ea) + len(gone), removed_datasets=len(gone), analysed_datasets=len(Ea), removed_comparisons=len(W), analysed_comparisons=len(E), added_by_checks=len(new), added_from_other_layer=int(S[S.accession.isin(new)].decision.str.contains("other molecular").sum()),
  second_screened=len(H), open_cases=len(A), not_analysed_data=N.public_data.str.split(" \\(").str[0].value_counts().to_dict(), source=T.source.value_counts().to_dict(), reasons=T[T.final_decision == "EXCLUDE"].reason_group.value_counts().to_dict())
assert F["excluded"] + F["other_layers"] + F["not_analysed"] + F["sensitivity_only"] + F["unresolved"] + F["with_comparison"] == 1840; json.dump(F, open(os.path.join(O, "FLOW.json"), "w"), indent=1); print(json.dumps(F, indent=1))
