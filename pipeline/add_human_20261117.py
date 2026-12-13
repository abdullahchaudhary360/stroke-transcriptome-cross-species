"""2026-11-17 human data correction (HUMAN-RESCUE-2026-11-17.csv; documented deviation): adds 4 mislabelled human blood series (5 contrasts), sets recovered
phases, splits GSE162955 by onset-to-death time, restricts GSE58294 to the untreated <=3 h samples (one sample per patient). Idempotent.
   python add_human_20261117.py research-data"""
import csv, os, sys, shutil, json, pandas as pd
R = sys.argv[1]; M = os.path.join(R, "meta"); G_ = os.path.join(R, "P1-GEO")
rd = lambda p: list(csv.DictReader(open(p, encoding="utf-8")))
def wr(p, rows, cols):
    with open(p, "w", newline="", encoding="utf-8") as f: w = csv.DictWriter(f, cols, extrasaction="ignore"); w.writeheader(); w.writerows(rows)
A = rd(os.path.join(M, "ANALYSIS_SET.csv")); G = rd(os.path.join(M, "contrasts_by_phase_gsms.csv")); C = rd(os.path.join(M, "contrasts_by_phase.csv")); ca, cg, cc = list(A[0]), list(G[0]), list(C[0])
ai = {r["contrast_id"]: r for r in A}; gi = {r["contrast_id"]: r for r in G}; ci = {r["contrast_id"]: r for r in C}
NEW = {  # accession: (file, loader -> gene x GSM table, title map, [contrasts])
 "GSE140275": dict(src="GSE140275_mRNA_FPKM.txt.gz", kind="fpkm_tx", cols={"ctr_1": "GSM4158685", "ctr_2": "GSM4158686", "ctr_3": "GSM4158687", "stroke_1": "GSM4158688", "stroke_2": "GSM4158689", "stroke_3": "GSM4158690"},
   con=[("p1", "acute", "acute (within 3 d of onset; day of admission or next day)", ["GSM4158688", "GSM4158689", "GSM4158690"], ["GSM4158685", "GSM4158686", "GSM4158687"])], tissue="blood", note="processed table, normalised values only (no counts)"),
 "GSE180470": dict(src="GSE180470_Transcript_FPKM.txt.gz", kind="fpkm_tx", cols={"IS1": "GSM5463135", "IS2": "GSM5463136", "IS3": "GSM5463137", "C1": "GSM5463138", "C2": "GSM5463139", "C3": "GSM5463140"},
   con=[("p1", "unknown", "", ["GSM5463135", "GSM5463136", "GSM5463137"], ["GSM5463138", "GSM5463139", "GSM5463140"])], tissue="blood", note="processed table, normalised values only (no counts)"),
 "GSE122709": dict(src="GSE122709_all.counts.txt.gz", kind="counts", cols=dict(zip(["D1_1", "D1_2", "D1_3", "D1_4", "D1_5", "D2_1", "D2_2", "D2_3", "D2_4", "D2_6", "NC_1", "NC_3", "NC_4", "NC_5", "NC_6"], [f"GSM34837{i}" for i in range(66, 81)])),
   con=[("p1", "acute", "acute (within 24 h of onset)", [f"GSM34837{i}" for i in range(71, 76)], [f"GSM34837{i}" for i in range(76, 81)]), ("p2", "subacute", "subacute (7 d)", [f"GSM34837{i}" for i in range(66, 71)], [f"GSM34837{i}" for i in range(76, 81)])], tissue="blood", note="processed counts"),
 "GSE197829": dict(src="GSE197829_mRNA_expression_count.txt.gz", kind="counts_id", cols={"S1": "GSM5931000", "S2": "GSM5931001", "S4": "GSM5931002", "L1": "GSM5931003", "L4": "GSM5931004", "L6": "GSM5931005", "N1": "GSM5931006", "N2": "GSM5931007", "N5": "GSM5931008"},
   con=[("p1", "unknown", "", [f"GSM593100{i}" for i in range(0, 6)], [f"GSM593100{i}" for i in range(6, 9)])], tissue="blood", note="processed counts"),
}
tmpl = dict(ai["GSE202518_p1"])
ARR = {"GSE102541": [("p1", "acute", "acute (onset to admission < 6 h)", [f"GSM27404{i:02d}" for i in range(5, 11)], [f"GSM27404{i}" for i in range(11, 14)])]}
for acc, con in ARR.items():
    for sfx, ph, det, s_, k_ in con:
        cid = f"{acc}_{sfx}"
        ai[cid] = dict(tmpl, accession=acc, contrast_id=cid, species="Homo sapiens", tissue_cell="blood", tissue_class="blood", phase=ph, phase_detail=det, n_stroke=str(len(s_)), n_control=str(len(k_)), comparator="healthy_control",
                       platform="microarray", files_note="series matrix", data_files=f"{acc}_series_matrix.txt.gz", dataset_MB="", file_urls="")
        gi[cid] = dict(gi["GSE202518_p1"], accession=acc, contrast_id=cid, stroke_gsms=";".join(s_), control_gsms=";".join(k_))
        ci[cid] = dict(ci["GSE202518_p1"], accession=acc, contrast_id=cid, phase=ph, n_stroke=str(len(s_)), n_control=str(len(k_)), control_type="healthy_control")
for acc, d in NEW.items():
    src = os.path.join(G_, acc, d["src"]); out = f"{acc}_gene_table_DERIVED.tsv.gz"; t = pd.read_csv(src, sep="\t")
    if d["kind"] == "fpkm_tx": X = t.groupby("Gene_id")[list(d["cols"])].sum()          # gene FPKM = sum of its transcripts' FPKM
    elif d["kind"] == "counts": X = t.set_index(t.columns[0])[list(d["cols"])]
    else: X = t.set_index("id")[list(d["cols"])]
    X = X.rename(columns=d["cols"]); assert X.shape[1] == len(d["cols"]) and X.notna().all().all(); X.to_csv(os.path.join(G_, acc, out), sep="\t", index_label="gene")
    for sfx, ph, det, s, k in d["con"]:
        cid = f"{acc}_{sfx}"
        ai[cid] = dict(tmpl, accession=acc, contrast_id=cid, species="Homo sapiens", tissue_cell="blood", tissue_class="blood", phase=ph, phase_detail=det, n_stroke=str(len(s)), n_control=str(len(k)), comparator="healthy_control",
                       platform="bulk RNA-seq", files_note=d["note"], data_files=f"{acc}_series_matrix.txt.gz;{out}", dataset_MB="", file_urls="")
        gi[cid] = dict(gi["GSE202518_p1"], accession=acc, contrast_id=cid, stroke_gsms=";".join(s), control_gsms=";".join(k))
        ci[cid] = dict(ci["GSE202518_p1"], accession=acc, contrast_id=cid, phase=ph, n_stroke=str(len(s)), n_control=str(len(k)), control_type="healthy_control")
# sample sheets from the series matrix titles (must exist: downloaded beforehand)
import gzip
CON = {a: d["con"] for a, d in NEW.items()}; CON.update(ARR)
for acc in CON:
    f = os.path.join(G_, acc, f"{acc}_series_matrix.txt.gz"); h = {}
    for l in gzip.open(f, "rt", errors="replace"):
        p = [x.strip('"') for x in l.rstrip("\n").split("\t")]
        if p[0] in ("!Sample_title", "!Sample_geo_accession"): h[p[0]] = p[1:]
        if l.startswith("!series_matrix_table_begin"): break
    t = dict(zip(h["!Sample_geo_accession"], h["!Sample_title"])); hdr = "gsm title species group timepoint timepoint_h phase phase_osf tissue region sex age treatment genotype cell_type notes".split()
    grp = {g: "stroke" for c in CON[acc] for g in c[3]}; grp.update({g: "healthy_control" for c in CON[acc] for g in c[4]})
    with open(os.path.join(M, "sample_sheets", f"{acc}.tsv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, hdr, delimiter="\t"); w.writeheader(); [w.writerow(dict(gsm=g, title=x, species="Homo sapiens", group=grp.get(g, ""), tissue="blood")) for g, x in t.items()]
# phases recovered from the papers (verbatim quotes in HUMAN-RESCUE-2026-11-17.csv)
for cid, ph, det in [("GSE16561_p1", "acute", "acute (blood draw within 24 h of onset)"), ("GSE22255_p1", "chronic", "chronic (>= 6 months after stroke)"), ("GSE186798_p1", "chronic", "chronic (cohort entry >= 3 months post-stroke)"),
                     ("GSE186798_p2", "chronic", "chronic (cohort entry >= 3 months post-stroke)"), ("GSE186798_p3", "chronic", "chronic (cohort entry >= 3 months post-stroke)"), ("GSE58294_p1", "acute", "acute (<= 3 h, before treatment)")]:
    ai[cid]["phase"], ai[cid]["phase_detail"] = ph, det; ci[cid]["phase"] = ph
# GSE162955: split by onset-to-death time (paired by patient)
sp = {"p1": ("acute", "acute (40-62 h; patients 22, 35, 36)", ["GSM4968881", "GSM4968887", "GSM4968889"], ["GSM4968880", "GSM4968886", "GSM4968888"]),
      "p2": ("subacute", "subacute (88-100 h; patients 16, 33)", ["GSM4968879", "GSM4968885"], ["GSM4968878", "GSM4968884"])}
for sfx, (ph, det, s, k) in sp.items():
    cid = f"GSE162955_{sfx}"; ai[cid] = dict(ai["GSE162955_p1"], contrast_id=cid, phase=ph, phase_detail=det, n_stroke=str(len(s)), n_control=str(len(k)))
    gi[cid] = dict(gi["GSE162955_p1"], contrast_id=cid, stroke_gsms=";".join(s), control_gsms=";".join(k)); ci[cid] = dict(ci["GSE162955_p1"], contrast_id=cid, phase=ph, n_stroke=str(len(s)), n_control=str(len(k)))
# GSE58294: untreated <= 3 h samples only (one per patient)
sh = {r["gsm"]: r for r in csv.DictReader(open(os.path.join(M, "sample_sheets", "GSE58294.tsv"), encoding="utf-8"), delimiter="\t")}
s3 = [g for g in gi["GSE58294_p1"]["stroke_gsms"].split(";") if str(sh[g].get("timepoint_h", "")).split(".")[0] == "3"]
if len(gi["GSE58294_p1"]["stroke_gsms"].split(";")) > 23: assert len(s3) == 23, len(s3); gi["GSE58294_p1"]["stroke_gsms"] = ";".join(s3); ai["GSE58294_p1"]["n_stroke"] = "23"; ci["GSE58294_p1"]["n_stroke"] = "23"
for p, rows, cols in ((os.path.join(M, "ANALYSIS_SET.csv"), ai, ca), (os.path.join(M, "contrasts_by_phase_gsms.csv"), gi, cg), (os.path.join(M, "contrasts_by_phase.csv"), ci, cc)):
    if not os.path.exists(p + ".pre-human-20261117"): shutil.copy2(p, p + ".pre-human-20261117")
    wr(p, list(rows.values()), cols)
print("ADD_HUMAN contrasts now", len(ai), "| new:", sorted(c for c in ai if c.split("_")[0] in CON or c == "GSE162955_p2"), "| GSE58294 stroke n", ai["GSE58294_p1"]["n_stroke"])
