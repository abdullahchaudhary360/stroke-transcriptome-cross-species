"""Paper 1 - rebuild every result from the archived data, in the order the results were made (Windows PC, 1-6 Dec 2026).

usage:  python reproduce_p1.py <base> --py <p1 python> --pyx <p1x python> --rscript <Rscript> [--from STEP] [--only A,B] [--no-heavy] [--list]
  <base>/research-data   the unpacked data sets (the scripts exactly as run live in its top level)
  <base>/kit             job files, BRETIGEA tarball, MODEL_TYPE.csv (from p1_kit_logs)
Logs: <base>/repro_logs/<step>.log. Stops at the first failing step; re-start with --from <step>.
Heavy steps (hours): amend1b, sensitivity runs, compendium. explore6_b needs internet (STRING API; OmniPath tables are cached).
Starting point = the differential-expression results in research-data/de (the DE inputs are kept in de/expr; going back to
the raw GEO files is step 0, see README, and needs the 24 GB raw download)."""
import os, sys, shutil, subprocess, argparse, time

a = argparse.ArgumentParser(); a.add_argument("base"); a.add_argument("--py", required=True); a.add_argument("--pyx", required=True)
a.add_argument("--rscript", required=True); a.add_argument("--from", dest="start"); a.add_argument("--only"); a.add_argument("--no-heavy", action="store_true")
a.add_argument("--list", action="store_true"); A = a.parse_args()
B = os.path.abspath(A.base); R = os.path.join(B, "research-data"); K = os.path.join(B, "kit"); LG = os.path.join(B, "repro_logs")
j = lambda *p: os.path.join(R, *p)
PY, PX, RS = "py", "pyx", "R"

def s199819_copy():
    os.makedirs(j("de_s199819"), exist_ok=True); shutil.copyfile(j("de", "GSE199819_p1.tsv.gz.excluded"), j("de_s199819", "GSE199819_p1.tsv.gz"))

def sens(out, script="run_meta_p1.py", long=None, **env):
    return (PY, script, [R] + ([long] if long else []), dict(P1_OUT=out, **env), True)

# name: (env, script or python callable, args, extra environment, heavy)
STEPS = [
    ("qc_recompute", (PY, "qc_recompute.py", [R], {}, False)),
    ("gate3_quality", (PY, "gate3_quality.py", [R], {}, False)),
    ("sync_excluded", (PY, "sync_excluded.py", [R], {}, False)),
    ("genemap_ensembl", (RS, "genemap_p1.R", [R, "ensembl"], {}, False)),
    ("genemap_hcop", (RS, "genemap_p1.R", [R, "hcop"], {}, False)),
    ("run_meta", (PY, "run_meta_p1.py", [R], {}, False)),
    ("cellclass_panel", (PY, "cellclass_concordance_p1.py", [R, j("meta", "MARKERS_McKenzie2018_BRETIGEA103_top50.tsv")], {}, False)),
    ("metareg", (PY, "metareg_p1.py", [R], {}, False)),
    ("metafor_check", (RS, "check_meta_vs_metafor.R", [R], {}, False)),
    ("f1data", (PY, "f1data.py", [R], {}, False)),
    ("fig1_overview", (RS, "fig1_overview.R", [R], {}, False)),
    ("amend1", (PY, "amend1_p1.py", [R, "all"], {}, False)),
    ("amend1b", (PY, "amend1b_p1.py", [R, "all"], {}, True)),
    ("sens_rat_brain_without_GSE103661", sens("sens_rat_brain_without_GSE103661", P1_TISSUE="brain", P1_ANIMAL="Rattus", P1_EXCLUDE="GSE103661")),
    ("sens_rat_brain_without_GSE212732", sens("sens_rat_brain_without_GSE212732", P1_TISSUE="brain", P1_ANIMAL="Rattus", P1_EXCLUDE="GSE212732")),
    ("sens_array_only", sens("sens_array_only", P1_PLATFORM="array")),
    ("sens_sequencing_only", sens("sens_sequencing_only", P1_PLATFORM="seq")),
    ("sens_without_largest_dataset", sens("sens_without_largest_dataset", P1_DROP_LARGEST="1")),
    ("sens_hcop_orthologues", sens("sens_hcop_orthologues", long=j("genemap", "LONG_HCOP.tsv.gz"))),
    ("sens_check_blood_same", sens("sens_check_blood_same", P1_TISSUE="blood")),
    ("sens_blood_without_GSE16561", sens("sens_blood_without_GSE16561", P1_TISSUE="blood", P1_EXCLUDE="GSE16561")),
    ("s199819_copy", (PY, s199819_copy, [], {}, True)),
    ("s199819_genemap", (RS, "genemap_p1.R", [R, "ensembl", j("de_s199819"), j("genemap_s199819")], {}, True)),
    ("s199819_concat", (PY, "p1_s199819_concat_p1.py", [R], {}, True)),
    ("sens_blood_with_GSE199819", sens("sens_blood_with_GSE199819", long=j("genemap_s199819", "LONG_with199819.tsv.gz"), P1_TISSUE="blood")),
    ("sens_blood_with_EMTAB2312", (PY, "sens_emtab2312_p1.py", [R, A.rscript, A.py], {}, True)),   # added 7 Dec: downloads E-MTAB-2312 (needs internet)
    ("h4_provisional", (PY, "h4_p1.py", [R, os.path.join(K, "H4_AGENTS_REVIEW_ANCHORED_DRAFT.csv")], {}, False)),
    ("featmap", (RS, "genemap_p1_featmap.R", [R, "ensembl", j("de"), j("genemap_featmap")], {"P1_FEATMAP": "1"}, False)),
    ("deconv", (RS, "deconv_p1.R", [R, os.path.join(K, "BRETIGEA_1.0.3.tar.gz")], {}, False)),
    ("deconv_meta", (PY, "deconv_meta_p1.py", [R], {}, False)),
    ("h4_spec", (PY, "h4_spec_p1.py", [R, j("meta", "H4_FINAL.csv")], {}, False)),
    ("extra", (PY, "extra_p1.py", [R], {}, False)),
    ("explore6_a", (PY, "explore6_a_p1.py", [R], {}, False)),
    ("explore6_b", (PX, "explore6_b_p1.py", [R], {}, False)),
    ("explore6_c", (PX, "explore6_c_p1.py", [R], {}, False)),
    ("explore6_c2", (PY, "explore6_c2_p1.py", [R], {}, False)),
    ("figdata", (PY, "figdata_p1.py", [R], {}, False)),
    ("qc_figures", (RS, "qc_figures_p1.R", [R], {}, False)),
    ("figs", (PY, "figs_p1.py", [R], {}, False)),
    ("figs_supp", (PY, "figs_supp_p1.py", [R], {}, False)),
    ("figs_explore6", (PY, "figs_explore6_p1.py", [R], {}, False)),
    ("supp_tables", (PY, "supp_tables_p1.py", [R], {}, False)),
    ("supp_tables_v6", (PY, "supp_tables_v6_p1.py", [R], {}, False)),
    ("compendium", (PY, "build_compendium.py", [R], {}, True)),
]
names = [n for n, _ in STEPS]
if A.list:
    for n, (e, s, *_r) in STEPS: print(f"{n:36s} {e:4s} {s if isinstance(s, str) else s.__name__}{'   (heavy)' if _r[2] else ''}")
    sys.exit(0)
if not os.path.isdir(R): sys.exit(f"no folder {R}: unpack the data archives first (README)")
os.makedirs(LG, exist_ok=True)
for f in ("supp_tables_v6_p1.py", "p1_s199819_concat_p1.py", "sens_emtab2312_p1.py"):  # scripts written after the PC runs: copied next to the others
    src = os.path.join(os.path.dirname(os.path.abspath(__file__)), f)
    if os.path.exists(src) and not os.path.exists(j(f)): shutil.copyfile(src, j(f))
todo = names[names.index(A.start):] if A.start else names
if A.only: todo = [n for n in names if n in A.only.split(",")]
EXE = {PY: [A.py, "-s", "-W", "ignore"], PX: [A.pyx, "-s", "-W", "ignore"], RS: [A.rscript]}
for n, (e, s, args, env, heavy) in STEPS:
    if n not in todo or (heavy and A.no_heavy): continue
    t0 = time.time(); print(f"STEP {n} ...", flush=True)
    if callable(s): s(); print(f"  ok {n}"); continue
    keep = {k: os.environ.pop(k) for k in list(os.environ) if k.startswith("P1_")}  # no leftover sensitivity switches
    with open(os.path.join(LG, n + ".log"), "w", encoding="utf-8") as log:
        rc = subprocess.call(EXE[e] + [j(s)] + args, cwd=R, stdout=log, stderr=subprocess.STDOUT, env={**os.environ, "PYTHONIOENCODING": "utf-8", **env})
    os.environ.update(keep)
    print(f"  {'ok' if rc == 0 else 'FAILED rc=%d' % rc} {n} {time.time() - t0:.0f} s", flush=True)
    if rc != 0: print(f"see {os.path.join(LG, n + '.log')}; re-start with --from {n}"); sys.exit(rc)
print("REPRODUCE_END")
