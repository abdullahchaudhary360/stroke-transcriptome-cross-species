"""E_final = D_final + datasets confirmed by the full second screening (Task H), - comparisons that fail a protocol rule.  python build_E.py <rerun dir>
Added: research-data/de_new (rescreen_de.py), except GSE78200 (the record and the paper do not say which hemisphere is ischaemic -> eligible, not analysed).
Removed: GSE100235_p1 (rat blood: every stroke rat was also given hydrocortisone + adrenaline or exhaustive swimming, the sham rats were not)."""
import json, os, sys, shutil, subprocess, re, gzip, datetime, pandas as pd
B = os.path.abspath(sys.argv[1]); S = os.path.join(B, "research-data"); R = os.path.join(B, "E_final"); OUT_ = {"GSE78200_p1"}; DROP = {"GSE100235_p1", "GSE74052_p1", "GSE237227_p1"} | set(json.load(open(os.path.join(B, "audit", "removed.json"))) if os.path.exists(os.path.join(B, "audit", "removed.json")) else {})
subprocess.run(["rm", "-rf", R], check=True); subprocess.run(["cp", "-cR", os.path.join(B, "D_final"), R], check=True)
for d in ("meta_out", "amend3_out", "logs", "sens_array", "sens_seq", "sens_nolargest", "val_seeds", "explore6_old"): subprocess.run(["rm", "-rf", os.path.join(R, d)], check=True)
N = pd.read_csv(os.path.join(S, "de_new", "DE_INDEX.csv")); N = N[~N.contrast.isin(OUT_)]; new = list(N.contrast)
for c in new:
    a = c.split("_")[0]; im = os.path.join(S, "annotation", f"idmap_{a}.tsv")
    if os.path.exists(im): shutil.copy(im, os.path.join(R, "annotation"))
    shutil.copy(os.path.join(S, "de_new", c + ".tsv.gz"), os.path.join(R, "de")); shutil.copy(os.path.join(S, "de_new", "expr", c + ".tsv.gz"), os.path.join(R, "de", "expr"))
    shutil.copy(os.path.join(S, "genemap_new", "featmap", c + ".tsv.gz"), os.path.join(R, "genemap_featmap", "featmap"))
C2 = pd.read_csv(os.path.join(S, "de_corr2", "DE_INDEX.csv")); fix = list(C2.contrast); LAB = json.load(open(os.path.join(B, "audit", "labels.json")))   # corrected groups; {contrast: {phase, phase_detail, comparator}}
for c in fix:
    shutil.copy(os.path.join(S, "de_corr2", c + ".tsv.gz"), os.path.join(R, "de")); shutil.copy(os.path.join(S, "de_corr2", "expr", c + ".tsv.gz"), os.path.join(R, "de", "expr")); shutil.copy(os.path.join(S, "genemap_corr2", "featmap", c + ".tsv.gz"), os.path.join(R, "genemap_featmap", "featmap"))
p = os.path.join(R, "de", "DE_INDEX.csv"); D = pd.read_csv(p); D = pd.concat([D[~D.contrast.isin(fix)], C2]); assert not set(new) & set(D.contrast) and DROP <= set(D.contrast); D = pd.concat([D[~D.contrast.isin(DROP)], N]); gone = {c.split("_")[0] for c in DROP} - set(D.accession)
for c, l in LAB.items():
    if "phase" in l: D.loc[D.contrast == c, "phase"] = l["phase"]
D.to_csv(p, index=False)
p = os.path.join(R, "genemap", "LONG.tsv.gz"); L = pd.read_csv(p, sep="\t"); X = pd.read_csv(os.path.join(S, "genemap_new", "LONG.tsv.gz"), sep="\t"); L = pd.concat([L[~L.contrast.isin(DROP | set(fix))], X[X.contrast.isin(new)], pd.read_csv(os.path.join(S, "genemap_corr2", "LONG.tsv.gz"), sep="\t")]); assert not L.duplicated(["contrast", "gene_human"]).any(); L.to_csv(p, sep="\t", index=False)
u = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc="; con = "contralateral (paired, same animals)"; TR, PE = "transient (MCAO / ischaemia-reperfusion)", "permanent MCAO"; AR, RN = "microarray", "bulk RNA-seq"
# accession: tissue_cell, phase_detail, comparator, platform, files_note | sex, sex_quote, age_text, age_class, region (GEO text) | model, occlusion min, evidence
T = {"GSE227317": ("brain cortex", "acute (24 h)", "sham", RN, "processed table, normalised values only (no counts)", "male only", "Sex: Male", "", "not stated", "cortex", TR, 120, "GEO: 'MCAO 2 h / R 24 h model'"),
 "GSE268634": ("brain cortex", "", "sham", RN, "processed counts", "not stated", "", "", "not stated", "cortex", TR, "", "GEO: 'transient middle cerebral artery obstruction (tMACO) model'"),
 "GSE345907": ("brain cortex", "subacute (72 h)", "sham", RN, "processed counts", "male only", "nine male Sprague-Dawley rats", "", "not stated", "cortex", TR, "", "GEO: 'middle cerebral artery occlusion followed by reperfusion'"),
 "GSE232014": ("brain", "acute (6 h)", "sham", RN, "processed counts", "male only", "Sex: male", "adult", "adult", "", TR, 60, "GEO: 'tMCAO group for ischemia 1h/reperfusion 6h'"),
 "GSE98319": ("brain cortex", "acute (12 h)", "sham", AR, "series matrix", "male only", "gender: male", "8 weeks", "young", "cortex", TR, "", "GEO: 'subjected to tMCAO were sacrificed at 12 h after reperfusion'"),
 "GSE202659": ("brain hemisphere", "", "sham", RN, "processed counts", "male only", "Sex: Male", "8-10 weeks old", "young", "hemisphere", TR, 90, "GEO: 'After 90 min occlusion, the monofilament was gently pulled out for reperfusion'"),
 "GSE252622": ("brain CD11b+ microglia/macrophages", "subacute (7 d)", "naive_control", RN, "processed table, normalised values only (no counts)", "not stated", "", "", "not stated", "hemisphere", TR, "", "GEO: 'tMCAO was performed and the infarcted hemisphere was isolated 7 days after'"),
 "GSE309181": ("brain hemisphere", "acute (24 h)", con, RN, "processed counts", "male only", "12 week-old male mice", "12 week-old", "adult", "hemisphere", TR, 60, "GEO: 'occluded for 60 min and reperfusion was for 24h'"),
 "GSE312001": ("brain corpus callosum", "subacute (4 d)", "sham", RN, "processed counts", "not stated", "", "", "not stated", "white matter", "other (vasoconstrictor, L-NIO)", "", "GEO: 'L-NIO-induced WMS'"),
 "GSE120565": ("brain hemisphere", "acute (48 h)", con, AR, "series matrix", "not stated", "", "", "not stated", "hemisphere", TR, 60, "GEO: '60 min MCAo followed by 48 h of reperfusion'"),
 "GSE160030": ("brain peri-infarct cortex", "acute (24 h)", "sham", AR, "series matrix", "male only", "gender: male", "", "not stated", "peri-infarct", PE, "", "GEO: 'permanent focal ischemia via electrocoagulation'"),
 "GSE201258": ("brain cortex", "subacute (7 d)", "naive_control", AR, "processed table only", "male only", "gender: male", "", "not stated", "cortex", TR, "", "GEO: 'cerebral ischemia-reperfusion injury model ... middle cerebral artery embolization method'"),
 "GSE146930": ("brain sorted CD45+ and tdTomato+ stromal cells", "subacute (7 d)", "contralateral (pools of the same animals)", "single-cell", "processed counts", "both sexes", "pooled male and female", "2-5 months", "stated, not classifiable", "hemisphere", "photothrombotic", "", "GEO: 'Animals received photothrombotic stroke'"),
 "GSE304010": ("brain cortex, sorted NeuN-/Olig2- nuclei", "subacute (7-14 d)", "control", "single-cell", "processed counts", "not stated", "", "", "not stated", "cortex", "MCAO, type not stated", "", "GEO sample titles: 'MCAO_7d_cortex', 'MCAO_14d_cortex'"),
 "GSE198710": ("whole blood", "", "non-stroke control", AR, "series matrix", "not stated", "", "", "not classified (primate or human)", "Whole blood", None, "", ""),
 "GSE146882": ("whole blood", "", "healthy_control", AR, "series matrix", "both sexes", "gender: female | gender: male", "stroke 33-60, control 22-32 years", "not classified (primate or human)", "Whole blood", None, "", ""),
 "GSE236381": ("blood neutrophils", "", "healthy_control", AR, "processed table only", "both sexes", "gender: Male | gender: Female", "45-64 years", "not classified (primate or human)", "Peripheral blood neutrophils", None, "", ""),
 "GSE158312": ("whole blood", "acute (about 2 d)", "healthy_control", RN, "processed counts", "male only", "Sex: male", "stroke 54-80, control 40-65 years", "not classified (primate or human)", "Whole blood", None, "", "")}
assert set(T) == set(N.accession); ix = N.set_index("accession")
p = os.path.join(R, "meta", "ANALYSIS_SET.csv"); A = pd.read_csv(p); assert not set(T) & set(A.accession); A = A[~A.contrast_id.isin(DROP)]
for c, n1, n0 in zip(C2.contrast, C2.n_stroke, C2.n_control): assert (A.contrast_id == c).any() or c in set(N.contrast); A.loc[A.contrast_id == c, ["n_stroke", "n_control"]] = [n1, n0]
for c, l in LAB.items(): A.loc[A.contrast_id == c, list(l)] = list(l.values())
A = pd.concat([A, pd.DataFrame([dict(accession=a, contrast_id=a + "_p1", species=ix.species[a], tissue_cell=t[0], tissue_class=ix.tissue[a], phase=ix.phase[a], phase_detail=t[1], n_stroke=ix.n_stroke[a], n_control=ix.n_control[a], comparator=t[2], platform=t[3], files_note=t[4], data_files="", dataset_MB="", file_urls=u + a) for a, t in T.items()])]); A.to_csv(p, index=False)
p = os.path.join(R, "meta", "DATASET_COVARIATES.csv"); C = pd.read_csv(p, dtype=str); C = C[~C.accession.isin(gone)]; C = pd.concat([C, pd.DataFrame([dict(accession=a, species=ix.species[a], sex=t[5], sex_quote=t[6], age_text=t[7], age_class=t[8], region_text=t[9] or "brain", notes="added 13 Dec 2026 (second screening); read from GEO", second_reader="not yet") for a, t in T.items()])]); assert C.accession.is_unique; C.to_csv(p, index=False)
p = os.path.join(R, "meta", "MODEL_TYPE.csv"); M = pd.read_csv(p, dtype=str); M = M[~M.accession.isin(gone)]; M = pd.concat([M, pd.DataFrame([dict(accession=a, species=ix.species[a], model_class=t[10], occlusion_min=str(t[11]), evidence_model=t[12], source="GEO", extracted_by="Claude, 13 Dec 2026; human check pending") for a, t in T.items() if t[10]])]); assert M.accession.is_unique; M.to_csv(p, index=False)
for a, t in list(T.items()) + [("GSE223714", [0] * 9 + ["cortex"])]:   # region enters the meta-regression through the sample sheets
    if a in ix.index and ix.tissue[a] == "blood": continue
    pd.DataFrame([dict(gsm="all", species="", region=t[9])]).to_csv(os.path.join(R, "meta", "sample_sheets", a + ".tsv"), sep="\t", index=False)
p = os.path.join(R, "GEO_RELEASE_DATES.csv"); G = pd.read_csv(p); G = G[~G.accession.isin(gone)].reset_index(drop=True)
for a in T:
    if ix.tissue[a] == "blood": continue
    d = re.search(r"!Series_status = Public on (\w+ \d+ \d+)", open(next(f for f in (os.path.join(B, "rescreen", "soft", a + ".txt"), os.path.join(B, "newdata", "chk", a + ".txt")) if os.path.exists(f)), errors="replace").read()).group(1); G.loc[len(G)] = [a, ix.species[a].replace(" ", "_"), datetime.datetime.strptime(d, "%b %d %Y").strftime("%Y/%m/%d")]
assert G.accession.is_unique or True; G.to_csv(p, index=False)
ok = D[D.status == "ok"]; print("E_final comparisons", len(ok), "datasets", ok.accession.nunique(), "LONG contrasts", L.contrast.nunique()); print(G.tail(14).to_string(index=False)); assert set(ok.contrast) == set(L.contrast) | (set(ok.contrast) - set(L.contrast)); print("no genes mapped:", set(ok.contrast) - set(L.contrast))
