"""Per-shot predictions on the d=5 held-out shots (odd shots 1..2999 of each run) for this decoder (C model "F", which the
Verilog matches bit for bit; settings from d5/frozen.json), Google's stored correlated matcher, and PyMatching 2.4 two-pass and
plain matching on Google's stored error model. Writes results/preds/h_PATCH_BASIS_rR.npz, which table.py reads.
Usage: ours.py [--circuits d5_at_q6_5_X,...] [--runs 10,13,...] [--shots 1500] [--nproc 1]"""
import argparse, json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
D5 = os.path.join(REPO, "d5"); sys.path.insert(0, os.path.join(D5, "src")); sys.dont_write_bytecode = True
import model as M, run  # noqa: E402
from model import wdata  # noqa: E402
OUT = os.path.join(HERE, "..", "results", "preds")
PATCHES = ["d5_at_q4_7", "d5_at_q6_5", "d5_at_q6_9", "d5_at_q8_7"]


def task(a):
    circ, runs, n, cfg = a
    import pymatching
    patch, basis = circ.rsplit("_", 1); W, C, H, KC, KMAX, P, step = cfg; L = run.lib()
    for r in runs:
        m = M.Model(basis, r, patch); g = run.Graph(m)
        D, O, idx = M.load(basis, r, "odd", 0, n, patch=patch)
        wq = np.clip(np.round(run.weights(m, D) / step), 1, 63).astype(np.uint8)
        pr, _, _ = run.hw_decode(L, g, D[:, m.memdets].astype(np.uint8), wq, W, C, H, KC, KMAX, P)
        dem = wdata.dem(patch, basis, r); Dp = wdata.dets_packed(patch, basis, r)[idx]
        pmc = pymatching.Matching.from_detector_error_model(dem, enable_correlations=True).decode_batch(
            Dp, bit_packed_shots=True, enable_correlations=True)[:, 0]
        pmp = pymatching.Matching.from_detector_error_model(dem).decode_batch(Dp, bit_packed_shots=True)[:, 0]
        np.savez(os.path.join(OUT, f"h_{patch}_{basis}_r{r}.npz"), idx=idx, actual=O.astype(np.uint8), F=np.asarray(pr, np.uint8),
                 stored_google_corr=wdata.pred(patch, basis, r, wdata.RL)[idx], stored_pm_corr=pmc.astype(np.uint8),
                 stored_pm_plain=pmp.astype(np.uint8))
    return circ


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--circuits", help="comma list, default all 8 distance-5 circuits")
    ap.add_argument("--runs", help="comma list of run lengths, default all 14")
    ap.add_argument("--shots", type=int, default=1500)
    ap.add_argument("--nproc", type=int, default=1)
    a = ap.parse_args()
    circs = a.circuits.split(",") if a.circuits else [f"{p}_{b}" for p in PATCHES for b in "XZ"]
    runs = [int(x) for x in a.runs.split(",")] if a.runs else M.RUNS
    fz = json.load(open(os.path.join(D5, "frozen.json"))); cfg = fz["cfgs"][fz["primary"]]
    os.makedirs(OUT, exist_ok=True); jobs = [(c, runs, a.shots, cfg) for c in circs]
    if a.nproc > 1:
        import multiprocessing as mp
        with mp.Pool(a.nproc) as pool:
            for c in pool.imap_unordered(task, jobs): print("done", c, flush=True)
    else:
        for j in jobs: print("done", task(j), flush=True)


if __name__ == "__main__":
    main()
