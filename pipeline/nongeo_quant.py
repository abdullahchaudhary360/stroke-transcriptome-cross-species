"""Non-GEO bulk RNA-seq: FASTQ -> kallisto (v0.51.1, Ensembl release-116 cDNA) -> per-run abundance, then FASTQ deleted (disk is small).
   python nongeo_quant.py research-data  [max_GB]
Queue = runs of ELIGIBLE bulk contrasts in NONGEO-SCREEN-2026-11-16.csv, smallest dataset first; datasets above max_GB (default 40) are skipped tonight.
Resumable: a run with kallisto/<run>/abundance.tsv and run_info.json is done. Every run: FASTQ md5 checked when the archive publishes one,
kallisto pseudoalignment rate recorded (QC: < 30% flagged). Single-end: -l 200 -s 30 (kallisto requirement; fragment length not reported)."""
import csv, json, os, re, subprocess, sys, time, urllib.request, hashlib
R = sys.argv[1]; MAXGB = float(sys.argv[2]) if len(sys.argv) > 2 else 40; ARCH = sys.argv[3] if len(sys.argv) > 3 else ""  # "GSA" or "ENA" -> separate parallel queues
N = os.path.join(R, "nongeo"); FQ = r"F:\fq" + ARCH; K = r"D:\tools\kallisto\kallisto\kallisto.exe"; os.makedirs(FQ, exist_ok=True); os.makedirs(os.path.join(N, "kallisto"), exist_ok=True)
IDX = {"mouse": os.path.join(R, "annotation", "cdna", "mouse_r116.idx"), "rat": os.path.join(R, "annotation", "cdna", "rat_r116.idx")}
FA = {"mouse": "Mus_musculus.GRCm39.cdna.all.fa.gz", "rat": "Rattus_norvegicus.GRCr8.cdna.all.fa.gz"}
PX = {"http": "http://127.0.0.1:7897", "https": "http://127.0.0.1:7897"}; LOG = open(os.path.join(N, f"quant_log{ARCH}.tsv"), "a", encoding="utf-8")
def log(*a): LOG.write("\t".join(map(str, (time.strftime("%H:%M:%S"),) + a)) + "\n"); LOG.flush(); print(*a, flush=True)
def get(url, proxy=True):
    op = urllib.request.build_opener(urllib.request.ProxyHandler(PX if proxy else {})); return op.open(url, timeout=120).read().decode()
def files_for(run):
    """[(url, md5 or '', bytes)] for one run: ENA API for SRR/ERR/DRR; GSA download server for CRR."""
    if run.startswith("CRR"):
        cra = RUN2CRA[run]; base = f"https://download.cncb.ac.cn/gsa/{cra}/{run}/"
        names = sorted(set(re.findall(rf'href="({run}[^"]*\.(?:fq|fastq)\.gz)"', get(base, proxy=False))))
        return [(base + n, "", 0) for n in names]
    t = get(f"https://www.ebi.ac.uk/ena/portal/api/filereport?accession={run}&result=read_run&fields=fastq_ftp,fastq_md5,fastq_bytes&format=tsv").splitlines()[1].split("\t")
    return [("https://" + u, m, int(b)) for u, m, b in zip(t[1].split(";"), t[2].split(";"), t[3].split(";")) if u]
def runinfo(out):
    """kallisto run_info.json; on Windows its 'call' line holds unescaped backslashes -> escape before parsing."""
    return json.loads(open(os.path.join(out, "run_info.json"), encoding="utf-8").read().replace("\\", "\\\\"))
def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""): h.update(b)
    return h.hexdigest()
rows = [r for r in csv.DictReader(open(os.path.join(R, "NONGEO-SCREEN-2026-11-16.csv"), encoding="utf-8")) if r["decision"] == "ELIGIBLE" and "bulk" in r["library"] and "processed" not in r["library"]]
rows = [r for r in rows if not ARCH or (ARCH == "GSA") == r["archive"].startswith("China")]
RUN2CRA, Q = {}, {}
for r in rows:
    runs = re.findall(r"\b([SDEC]RR\d+)\b", r["stroke_ids"] + ";" + r["control_ids"])
    for x in runs:
        if x.startswith("CRR"): RUN2CRA[x] = r["accession"] if r["accession"].startswith("CRA") else r["accession"]
    sp = "rat" if r["species"].startswith("rat") else "mouse"; pe = "PE" in r["library"]
    d = Q.setdefault(r["accession"], dict(gb=0.0, sp=sp, pe=pe, runs=set())); d["runs"] |= set(runs); d["gb"] += float(re.sub(r"[^\d.]", "", r["fastq_GB"]) or 0)
for sp, idx in IDX.items():
    if not os.path.exists(idx):
        log("index", sp, "building"); subprocess.run([K, "index", "-i", idx, os.path.join(R, "annotation", "cdna", FA[sp])], check=True)
for acc, d in sorted(Q.items(), key=lambda kv: kv[1]["gb"]):
    if d["gb"] > MAXGB: log(acc, "SKIP (too large tonight)", f"{d['gb']:.0f} GB"); continue
    for run in sorted(d["runs"]):
        out = os.path.join(N, "kallisto", run)
        if os.path.exists(os.path.join(out, "abundance.tsv")) and os.path.exists(os.path.join(out, "run_info.json")):
            if not os.path.exists(os.path.join(out, "LOGGED")):  # finished by an earlier pass: log QC once and free the disk
                info = runinfo(out); log(acc, run, "ok", f"{info['p_pseudoaligned']:.1f}% aligned", "(earlier pass)", "FLAG low alignment" if info["p_pseudoaligned"] < 30 else ""); open(os.path.join(out, "LOGGED"), "w").close()
                for f in os.listdir(FQ):
                    if f.startswith(run): os.remove(os.path.join(FQ, f))
            continue
        try:
            fl = files_for(run); assert fl, "no FASTQ listed"; local = []
            for u, m, b in fl:
                p = os.path.join(FQ, u.rsplit("/", 1)[1]); proxy = not u.startswith("https://download.cncb")
                subprocess.run(["curl.exe", "-s", "-S", "-L", "-C", "-", "--retry", "20", "--retry-all-errors", "--speed-limit", "5000", "--speed-time", "120"] + (["--proxy", PX["https"]] if proxy else ["--noproxy", "*"]) + ["-o", p, u], check=True)
                if m: assert md5(p) == m, f"md5 mismatch {p}"
                local.append(p)
            pe = d["pe"] and len(local) == 2
            cmd = [K, "quant", "-i", IDX[d["sp"]], "-o", out, "-t", "8"] + ([] if pe else ["--single", "-l", "200", "-s", "30"]) + sorted(local)
            subprocess.run(cmd, check=True, capture_output=True)
            info = runinfo(out); log(acc, run, "ok", f"{info['p_pseudoaligned']:.1f}% aligned", "PE" if pe else "SE", "FLAG low alignment" if info["p_pseudoaligned"] < 30 else "")
            open(os.path.join(out, "LOGGED"), "w").close()
            for p in local: os.remove(p)
        except Exception as e:
            log(acc, run, "ERROR", repr(e)[:200])
log("QUEUE_PASS_DONE")
