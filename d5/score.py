"""Distance 5: logical error per cycle of the logic decoder "F" (C model d5/src/hwm2.c, which the Verilog matches bit for bit) against
Google's stored correlated matcher and PyMatching's two-pass correlated matching, on the held-out block (odd shots 0..1499 of every run).

  python d5/score.py --circuits d5_at_q6_5_X --shots 100       # small sample
  python d5/score.py --nproc 4                                 # full: 8 circuits x 14 run lengths x 1,500 = 168,000 shots

Settings "F" are read from d5/frozen.json (chosen on even shots of the 30- and 50-cycle runs only). Same fit and paired test as d3/score.py.
"""
import argparse, json, math, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "src")); sys.dont_write_bytecode = True
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "d3", "src"))
import model as M, run  # noqa: E402
import fit  # noqa: E402  (d3/src/fit.py)
from model import wdata  # noqa: E402
PATCHES = ["d5_at_q4_7", "d5_at_q6_5", "d5_at_q6_9", "d5_at_q8_7"]
NAMES = {"ours": "Logic decoder F (this work; C model = Verilog)", "google_corr": "Google correlated matching (stored predictions)",
         "pm_corr": "PyMatching 2.4 correlated matching, two passes"}


def task(a):
    circ, n, cfg = a
    import pymatching
    patch, basis = circ.rsplit("_", 1); W, C, H, KC, KMAX, P, step = cfg; out = {}; L = run.lib()
    for r in M.RUNS:
        m = M.Model(basis, r, patch); g = run.Graph(m)
        D, O, idx = M.load(basis, r, "odd", 0, n, patch=patch)
        wq = np.clip(np.round(run.weights(m, D) / step), 1, 63).astype(np.uint8)
        pr, _, _ = run.hw_decode(L, g, D[:, m.memdets].astype(np.uint8), wq, W, C, H, KC, KMAX, P)
        dem = wdata.dem(patch, basis, r); Dp = wdata.dets_packed(patch, basis, r)[idx]
        pmc = pymatching.Matching.from_detector_error_model(dem, enable_correlations=True).decode_batch(Dp, bit_packed_shots=True, enable_correlations=True)[:, 0].astype(np.uint8)
        gp = wdata.pred(patch, basis, r, wdata.RL)[idx]
        out[r] = {"idx": idx, "ours": pr != O, "google_corr": gp != O, "pm_corr": pmc != O}
    return circ, out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--circuits", help="comma list, default all 8 distance-5 circuits")
    ap.add_argument("--shots", type=int, default=1500, help="held-out shots per run length (default 1500, the paper's block)")
    ap.add_argument("--nproc", type=int, default=1)
    ap.add_argument("--out", default=os.path.join(HERE, "results"))
    a = ap.parse_args()
    circs = a.circuits.split(",") if a.circuits else [f"{p}_{b}" for p in PATCHES for b in "XZ"]
    fz = json.load(open(os.path.join(HERE, "frozen.json"))); cfg = fz["cfgs"][fz["primary"]]; t0 = time.time(); res = {}
    jobs = [(c, a.shots, cfg) for c in circs]
    if a.nproc > 1:
        import multiprocessing as mp
        with mp.Pool(a.nproc) as pool:
            for c, o in pool.imap_unordered(task, jobs): res[c] = o; print("done", c, round(time.time() - t0), "s", flush=True)
    else:
        for j in jobs: c, o = task(j); res[c] = o; print("done", c, round(time.time() - t0), "s", flush=True)
    os.makedirs(a.out, exist_ok=True); L = []; summary = {"circuits": circs, "shots_per_run": a.shots, "decoders": {}}
    L.append(f"Held-out shots: {sum(len(d['idx']) for o in res.values() for d in o.values()):,} ({len(circs)} circuits x 14 run lengths)")
    L.append(f"{'decoder':56s} {'error per cycle %':>18s} {'(se)':>9s} {'errors':>9s}")
    for k, lab in NAMES.items():
        tab = {tuple(c.rsplit('_', 1)): {r: (int(d[k].sum()), len(d[k])) for r, d in o.items()} for c, o in res.items()}
        pc = fit.per_cycle(tab)[5]; err = sum(v[0] for t in tab.values() for v in t.values())
        summary["decoders"][k] = {"per_cycle": pc[0], "se": pc[1], "errors": err}
        L.append(f"{lab:56s} {100 * pc[0]:18.4f} ({100 * pc[1]:.4f}) {err:9d}")
    L.append("")
    for k in ("google_corr", "pm_corr"):
        oa = sum(int((d["ours"] & ~d[k]).sum()) for o in res.values() for d in o.values())
        ob = sum(int((~d["ours"] & d[k]).sum()) for o in res.values() for d in o.values())
        z = (oa - ob) / math.sqrt(max(1, oa + ob)); summary["decoders"][k]["paired"] = [oa, ob, z]
        L.append(f"paired vs {NAMES[k]:48s}: only ours wrong {oa:7d}, only theirs wrong {ob:7d}, z = {z:+.2f}")
    L.append(f"\n{round(time.time() - t0)} s"); txt = "\n".join(L); print(txt)
    open(os.path.join(a.out, "d5_table.txt"), "w").write(txt + "\n"); json.dump(summary, open(os.path.join(a.out, "d5_table.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
