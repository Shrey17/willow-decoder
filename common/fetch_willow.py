"""Download Google's public Willow recordings from their original source (Zenodo record 13273331, licence CC BY 4.0).

Small samples: only the files the decoders need are fetched, with HTTP byte-range requests, into data/members/.
  python common/fetch_willow.py --circuits d3_at_q4_5_X            # one distance-3 circuit, 14 run lengths, about 32 MB
  python common/fetch_willow.py --circuits d5_at_q6_5_X --runs 10,50  # part of one distance-5 circuit
  python common/fetch_willow.py --distance 3                       # all 18 distance-3 circuits (about 0.6 GB)
  python common/fetch_willow.py --distance 5                       # all 8 distance-5 circuits
Whole archive (5.7 GB, checked against Zenodo's MD5):
  python common/fetch_willow.py --full
Files fetched per run: detection_events.b8, obs_flips_actual.b8 and, for Google's correlated matcher with its RL-optimised prior,
error_model.dem (the stored error model every decoder here uses) and obs_flips_predicted.b8 (Google's predictions, the baseline).
"""
import argparse, hashlib, json, os, sys, time, urllib.request
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import wdata  # noqa: E402

URL = "https://zenodo.org/api/records/13273331/files/google_105Q_surface_code_d3_d5_d7.zip/content"
TOTAL = 5716907033
MD5 = "21fa6ad35b395d838ebcdbc92e364a12"
PATCHES = {3: ["d3_at_q2_7", "d3_at_q4_5", "d3_at_q4_9", "d3_at_q6_11", "d3_at_q6_3", "d3_at_q6_7", "d3_at_q8_5", "d3_at_q8_9", "d3_at_q10_7"],
           5: ["d5_at_q4_7", "d5_at_q6_5", "d5_at_q6_9", "d5_at_q8_7"]}
UA = {"User-Agent": "willow-decoder-repro/1.0"}


def get_range(off, n, tries=5):
    for t in range(tries):
        try:
            req = urllib.request.Request(URL, headers={**UA, "Range": f"bytes={off}-{off + n - 1}"})
            with urllib.request.urlopen(req, timeout=120) as r:
                if r.status != 206: raise IOError(f"server ignored the byte range (HTTP {r.status})")
                data = r.read()
            if len(data) != n: raise IOError(f"short read {len(data)} of {n}")
            return data
        except Exception as e:  # network hiccup: retry with back-off
            if t == tries - 1: raise
            print("  retry after:", e, flush=True); time.sleep(2 ** t)


def remote_cd():
    cache = os.path.join(wdata.DATA, "central_directory.json")
    if os.path.exists(cache):
        return {k: tuple(v) for k, v in json.load(open(cache)).items()}
    print("reading the zip's table of contents from Zenodo (about 1.5 MB) ...", flush=True)
    cd = wdata.central_directory(get_range, TOTAL)
    os.makedirs(wdata.DATA, exist_ok=True); json.dump(cd, open(cache, "w"))
    return cd


def wanted(circuits, runs):
    out = []
    for c in circuits:
        patch, basis = c.rsplit("_", 1)
        for r in runs:
            p = wdata.PRE + wdata.path(patch, basis, r)
            out += [p + "detection_events.b8", p + "obs_flips_actual.b8",
                    p + f"decoding_results/{wdata.RL}/error_model.dem", p + f"decoding_results/{wdata.RL}/obs_flips_predicted.b8"]
    return out


def fetch_members(names):
    cd = remote_cd(); total = 0; t0 = time.time()
    for i, name in enumerate(names):
        dst = os.path.join(wdata.MEMBERS, name)
        if os.path.exists(dst): continue
        if name not in cd: raise SystemExit(f"{name} is not in the archive")
        meth, cs, us, off = cd[name]
        head = get_range(off, 30); nl = int.from_bytes(head[26:28], "little"); el = int.from_bytes(head[28:30], "little")
        data = wdata.member_bytes(lambda o, n: head if (o == off and n == 30) else get_range(o, n), (meth, cs, us, off))
        assert len(data) == us, f"size mismatch for {name}"
        os.makedirs(os.path.dirname(dst), exist_ok=True)
        with open(dst + ".tmp", "wb") as f: f.write(data)
        os.replace(dst + ".tmp", dst); total += cs
        if i % 20 == 0: print(f"  {i + 1}/{len(names)} files, {total / 1e6:.1f} MB, {time.time() - t0:.0f} s", flush=True)
    print(f"done: {len(names)} files present under {wdata.MEMBERS} ({total / 1e6:.1f} MB downloaded now)")


def fetch_full():
    os.makedirs(wdata.DATA, exist_ok=True); dst = wdata.ZIP; part = dst + ".part"
    have = os.path.getsize(part) if os.path.exists(part) else 0
    req = urllib.request.Request(URL, headers={**UA, "Range": f"bytes={have}-"})
    with urllib.request.urlopen(req, timeout=120) as r, open(part, "ab") as f:
        while True:
            b = r.read(1 << 22)
            if not b: break
            f.write(b); have += len(b)
            print(f"\r  {have / 1e9:.2f} / {TOTAL / 1e9:.2f} GB", end="", flush=True)
    print("\nchecking MD5 ...")
    h = hashlib.md5()
    with open(part, "rb") as f:
        for b in iter(lambda: f.read(1 << 24), b""): h.update(b)
    if h.hexdigest() != MD5: raise SystemExit(f"MD5 mismatch: {h.hexdigest()} (expected {MD5}); delete {part} and retry")
    os.replace(part, dst); print("ok:", dst)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--circuits", help="comma list like d3_at_q4_5_X,d5_at_q6_5_Z")
    ap.add_argument("--distance", type=int, choices=[3, 5], help="every circuit of this distance (both bases)")
    ap.add_argument("--runs", default=",".join(map(str, wdata.RUNS)), help="comma list of run lengths (cycles); default all 14")
    ap.add_argument("--full", action="store_true", help="download the whole 5.7 GB zip instead")
    a = ap.parse_args()
    if a.full: fetch_full(); sys.exit()
    circ = a.circuits.split(",") if a.circuits else [f"{p}_{b}" for p in PATCHES[a.distance] for b in "XZ"] if a.distance else None
    if not circ: ap.error("give --circuits, --distance or --full")
    fetch_members(wanted(circ, [int(x) for x in a.runs.split(",")]))
