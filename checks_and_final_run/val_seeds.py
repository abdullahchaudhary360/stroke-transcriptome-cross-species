"""Is the registered validation decision stable to the random draws?  val_seeds.py <root> <n seeds>  (same code, only SEED and the output folder change)"""
import sys, os, re, subprocess, pandas as pd
R = os.path.abspath(sys.argv[1]); s0 = open(R + "/p1_amend3.py").read(); out = []
for k in range(int(sys.argv[2])):
    seed = 1000 + 7919 * k; o = f"{R}/val_seeds/{seed}"; os.makedirs(o, exist_ok=True); s = s0.replace("SEED, B = 20261209, 10000", f"SEED, B = {seed}, 10000"); assert s != s0
    s = re.sub(r"^OUT *= .*$", f"OUT = {o!r}", s, count=1, flags=re.M); f = f"{R}/_val_seed.py"; open(f, "w").write(s)
    subprocess.run([sys.executable, "-W", "ignore", f, R, "validate", "--workers", "3"], cwd=R, check=True, capture_output=True)
    v = pd.read_csv(o + "/A3_VALIDATION.csv", index_col=0).value; out.append((seed, float(v.ci_lo), float(v.matched_null_p97_5), v.decision)); print(out[-1], flush=True)
os.remove(f)
