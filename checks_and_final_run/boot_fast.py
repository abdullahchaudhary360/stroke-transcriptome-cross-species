"""Dataset bootstrap of Amendment 3 (same estimator, same random draws as p1_amend3.py boot --workers 3), with the REML loop compiled by numba.
   uv run --no-project --python 3.12 --with numba --with pandas --with scipy python code/boot_fast.py <root> [--test]      --test: 4 resamples against the original code"""
import os, sys, time, numpy as np, pandas as pd
from multiprocessing import get_context
R = os.path.abspath(sys.argv[1]); TEST = "--test" in sys.argv; sys.argv = ["p1_amend3.py", R]; sys.path.insert(0, R); import p1_amend3 as A
import numba as nb
@nb.njit(error_model="numpy", fastmath={"contract", "reassoc", "arcp", "nsz"})
def core(y, v, min_k):
    """pooled mean per gene (rows = genes): REML by Fisher scoring, same start, step, stop rule (1e-10) and limit (100) as reml_fast"""
    G, D = y.shape; out = np.full(G, np.nan); a = np.empty(D); b = np.empty(D)
    for g in range(G):
        k = 0
        for d in range(D):
            if y[g, d] == y[g, d]: a[k] = y[g, d]; b[k] = v[g, d]; k += 1
        if k < min_k or k == 0: continue
        t = 0.0
        if k > 1:
            s = 0.0; vb = 0.0
            for i in range(k): s += a[i]; vb += b[i]
            s /= k; q = 0.0
            for i in range(k): q += (a[i] - s) ** 2
            t = max(0.0, q / (k - 1) - vb / k)
            for _ in range(100):
                sw = 0.0; sy = 0.0; w2 = 0.0; w3 = 0.0
                for i in range(k): w = 1.0 / (b[i] + t); sw += w; sy += w * a[i]; w2 += w * w; w3 += w * w * w
                mu = sy / sw; r2 = 0.0
                for i in range(k): w = 1.0 / (b[i] + t); r2 += w * w * (a[i] - mu) ** 2
                new = max(0.0, t + (0.5 * (r2 - sw + w2 / sw)) / max(0.5 * (w2 - 2 * w3 / sw + (w2 / sw) ** 2), 1e-12)); dt = abs(new - t); t = new
                if dt < 1e-10: break
        sw = 0.0; sy = 0.0
        for i in range(k): w = 1.0 / (b[i] + t); sw += w; sy += w * a[i]
        out[g] = sy / sw
    return out
slow = A.pool_mat
def fast(y, v, min_k=2): return core(np.ascontiguousarray(y), np.ascontiguousarray(v), min_k), None, None
def setup():   # as in boot()
    data = A.load(); A.BY = {}
    for s in ("mouse", "rat", "human"): order = list(data[s].dataset.unique()); idx, cols, y, v = A.mats(data[s]); j = [cols.index(d) for d in order]; A.BY[s] = [y[:, j], v[:, j], idx]
    g = A.BY["mouse"][2].union(A.BY["rat"][2]).union(A.BY["human"][2])
    for s in A.BY:
        r = A.BY[s][2].get_indexer(g); y = np.full((len(g), A.BY[s][0].shape[1]), np.nan); v = y.copy(); y[r >= 0] = A.BY[s][0][r[r >= 0]]; v[r >= 0] = A.BY[s][1][r[r >= 0]]; A.BY[s] = (y, v)
    m, r, h = A.P("mouse"), A.P("rat"), A.P("human"); A.CORE = g.isin(A.robust(m, r).intersection(h.index))
def init(): setup(); A.pool_mat = fast
def one(cols): return A._stats(cols)
if __name__ == "__main__":
    init(); n = {s: A.BY[s][0].shape[1] for s in A.BY}; full = A._stats({s: np.arange(n[s]) for s in n}); print("full", full, flush=True); D = []
    for i, c in enumerate([A.B // 3 + (1 if i < A.B % 3 else 0) for i in range(3)]): rng = np.random.default_rng(A.SEED + 100 + i); D += [{s: rng.integers(0, n[s], n[s]) for s in n} for _ in range(c)]
    if TEST:
        for c in (D[0], D[1], D[3334], D[9999]):
            t = time.time(); f = A._stats(c); t1 = time.time() - t; A.pool_mat = slow; t = time.time(); s = A._stats(c); t2 = time.time() - t; A.pool_mat = fast; print("fast %.1f s, original %.1f s, largest difference %.2e" % (t1, t2, max(abs(f[k] - s[k]) for k in s)), flush=True); assert max(abs(f[k] - s[k]) for k in s) < 1e-6
        sys.exit("TEST_OK")
    t0 = time.time(); res = []
    with get_context("spawn").Pool(7, init) as P:
        for i, x in enumerate(P.imap(one, D, chunksize=20), 1):
            res.append(x)
            if i % 500 == 0: print(i, round(time.time() - t0), "s", flush=True)
    d = pd.DataFrame(res); assert len(d) == A.B; d.to_csv(A.OUT + "/A3_BOOTSTRAP_DRAWS.csv.gz", index=False)
    s = pd.DataFrame({"full_data": pd.Series(full), "boot_lo": d.quantile(.025), "boot_hi": d.quantile(.975), "boot_median": d.median(), "n_valid": d.notna().sum()}); s.to_csv(A.OUT + "/A3_BOOTSTRAP.csv"); print(s.round(4).to_string()); print("seconds", round(time.time() - t0), "BOOT_FAST_DONE")
