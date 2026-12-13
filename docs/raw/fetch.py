#!/usr/bin/env python3
"""Resumable parallel downloader, standard library only (works on Windows/macOS/Linux).
usage: python fetch.py <list.tsv> <dest_root> [--workers 4]
list.tsv columns: url <TAB> relative/dest/path <TAB> listed_bytes (used for progress only; may be an estimate)
A file counts as done when its size equals the server's Content-Length. Re-run any time:
finished files are skipped, partial ones (*.part) resume with HTTP Range."""
import concurrent.futures as cf, os, sys, time, urllib.request

UA = {"User-Agent": "research-fetch/1.1"}

def remote_size(url):
    req = urllib.request.Request(url, method="HEAD", headers=UA)
    with urllib.request.urlopen(req, timeout=60) as r:
        n = r.headers.get("Content-Length")
        return int(n) if n else None

def get(url, dest, tries=6):
    part, err = dest + ".part", None
    for t in range(tries):
        try:
            size = remote_size(url)
            if os.path.exists(dest) and (size is None or os.path.getsize(dest) == size): return "skip"
            os.makedirs(os.path.dirname(dest), exist_ok=True)
            have = os.path.getsize(part) if os.path.exists(part) else 0
            if size is not None and have > size: have = 0  # stale partial from a changed file
            if size is None or have < size:
                req = urllib.request.Request(url, headers={**UA, **({"Range": f"bytes={have}-"} if have else {})})
                with urllib.request.urlopen(req, timeout=60) as r:
                    if have and r.status != 206: have = 0  # server ignored Range: start over
                    with open(part, "ab" if have else "wb") as f:
                        while chunk := r.read(1 << 20): f.write(chunk)
            if size is not None and os.path.getsize(part) != size:
                raise IOError(f"got {os.path.getsize(part)} of {size} bytes")
            os.replace(part, dest); return "ok"
        except Exception as e:
            err = e; time.sleep(5 * (t + 1))
    return f"FAIL {err}"

def main():
    lst, root = sys.argv[1], sys.argv[2]
    w = int(sys.argv[sys.argv.index("--workers") + 1]) if "--workers" in sys.argv else 4
    rows = [l.rstrip("\n").split("\t") for l in open(lst, encoding="utf-8") if l.strip() and not l.startswith("#")]
    total = sum(int(r[2]) for r in rows); done = 0; fails = []
    print(f"{len(rows)} files, about {total/1e9:.1f} GB -> {root}", flush=True)
    with cf.ThreadPoolExecutor(w) as ex:
        futs = {ex.submit(get, u, os.path.join(root, *p.split("/"))): (p, int(s)) for u, p, s in rows}
        for i, f in enumerate(cf.as_completed(futs), 1):
            p, s = futs[f]; r = f.result(); done += s
            if r.startswith("FAIL"): fails.append(f"{p}\t{r}")
            if i % 25 == 0 or r.startswith("FAIL") or i == len(rows):
                print(f"[{time.strftime('%H:%M:%S')}] {i}/{len(rows)} files, ~{done/1e9:.1f}/{total/1e9:.1f} GB, fails {len(fails)}  {r} {p}", flush=True)
    open(os.path.join(root, os.path.basename(lst) + ".fails.txt"), "w", encoding="utf-8").write("\n".join(fails))
    print("DONE" if not fails else f"DONE with {len(fails)} failures (re-run the same command to retry)")

if __name__ == "__main__": main()
