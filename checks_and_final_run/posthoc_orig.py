"""Post hoc comparison (robust minus matched random genes) on the registered split of 9 Dec 2026.  posthoc_orig.py <root>  -> val_seeds/orig/A3_VALIDATION_POSTHOC.csv"""
import os, re, subprocess, sys
R = os.path.abspath(sys.argv[1]); V = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "val_split.py")).read()
exec(V.split("for mode in")[0]); s0 = open(R + "/p1_amend3.py").read(); o = f"{R}/val_seeds/orig"; s = re.sub(r"^OUT *= .*$", f"OUT = {o!r}", s0, count=1, flags=re.M)
s = s.replace("\n# ---------- held-out validation (primary) ----------", f"\ndef split(): return {make('orig')!r}\n# ----------", 1); f = f"{R}/_posthoc_orig.py"; open(f, "w").write(s)
r = subprocess.run([sys.executable, "-W", "ignore", f, R, "posthoc", "--workers", "5"], cwd=R); os.remove(f); print("POSTHOC_ORIG rc", r.returncode)
