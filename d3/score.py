"""Distance 3: logical error per cycle of the table + trellis decoder (C model, which the Verilog matches bit for bit) against
Google's stored correlated matcher and PyMatching's two-pass correlated matching, on held-out (odd-numbered) shots.

  python d3/score.py --circuits d3_at_q4_5_X --shots 2000     # small sample, about a minute
  python d3/score.py --nproc 4                                # full run: 18 circuits, all 6,300,000 held-out shots

Settings are read from d3/frozen.json; they were chosen on even-numbered shots of the 30- and 50-cycle runs only.
Error per cycle: per circuit, a weighted straight-line fit of ln(1 - 2 p_L) against cycles (runs of 10 to 250 cycles), then the
mean over circuits, as in Google's Willow paper. Paired z: (only ours wrong - only theirs wrong) / sqrt(sum), on identical shots.
"""
import argparse, json, math, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "src")); sys.dont_write_bytecode = True
import graph, ufmodel, trellis, corr2, lut1, fit  # noqa: E402
from graph import wdata  # noqa: E402

PG = dict(scale=9.0, mode=0, c_time=1, c_space=1, c_diag=1, c_bnd=1, capmax=63)
NAMES = {"ours": "Table + trellis decoder (this work; C model = Verilog)",
         "google_corr": "Google correlated matching (stored predictions)",
         "pm_corr": "PyMatching 2.4 correlated matching, two passes",
         "pm_plain": "PyMatching 2.4 plain matching"}


def task(a):
    circ, nshots, R = a
    import pymatching
    patch, basis = circ.rsplit("_", 1)
    T = graph.template(patch, basis); tabs, _ = lut1.build(patch, basis, R); prog = trellis.program(T, PG)
    out = {}
    for r in ufmodel.RUNS:
        pr = []; idxs = []; nodd = (len(wdata.obs(patch, basis, r)) + 1) // 2; n = min(nshots or nodd, nodd)
        for off in range(0, n, 5000):
            mem, oth, O, idx = ufmodel.load(patch, basis, r, "odd", min(5000, n - off), off)
            pr.append(trellis.run(prog, mem, corr2.weights(T, tabs, oth), wmode=1)); idxs.append(idx)
        idx = np.concatenate(idxs); act = wdata.obs(patch, basis, r)[idx]
        dem = wdata.dem(patch, basis, r); Dp = wdata.dets_packed(patch, basis, r)[idx]
        m = pymatching.Matching.from_detector_error_model(dem, enable_correlations=True)
        pmc = m.decode_batch(Dp, bit_packed_shots=True, enable_correlations=True)[:, 0].astype(np.uint8)
        m0 = pymatching.Matching.from_detector_error_model(dem)
        pmp = m0.decode_batch(Dp, bit_packed_shots=True)[:, 0].astype(np.uint8)
        g = wdata.pred(patch, basis, r, wdata.RL)[idx]
        out[r] = {"idx": idx, "ours": np.concatenate(pr) != act, "google_corr": g != act, "pm_corr": pmc != act, "pm_plain": pmp != act}
    return circ, out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--circuits", help="comma list, default all 18 distance-3 circuits")
    ap.add_argument("--shots", type=int, default=0, help="held-out shots per run length (default: all, 25,000)")
    ap.add_argument("--nproc", type=int, default=1)
    ap.add_argument("--out", default=os.path.join(HERE, "results"))
    a = ap.parse_args()
    circs = a.circuits.split(",") if a.circuits else [f"{p}_{b}" for p in ufmodel.patches(3) for b in "XZ"]
    R = json.load(open(os.path.join(HERE, "frozen.json")))["R"]; t0 = time.time(); res = {}
    jobs = [(c, a.shots, R) for c in circs]
    if a.nproc > 1:
        import multiprocessing as mp
        with mp.Pool(a.nproc) as pool:
            for c, o in pool.imap_unordered(task, jobs): res[c] = o; print("done", c, round(time.time() - t0), "s", flush=True)
    else:
        for j in jobs: c, o = task(j); res[c] = o; print("done", c, round(time.time() - t0), "s", flush=True)
    os.makedirs(a.out, exist_ok=True)
    np.savez_compressed(os.path.join(a.out, "d3_errors.npz"), **{f"{c}_r{r}_{k}": v for c, o in res.items() for r, d in o.items() for k, v in d.items()})
    L = []; summary = {"circuits": circs, "shots_per_run": a.shots or "all", "decoders": {}}
    tot_shots = sum(len(d["idx"]) for o in res.values() for d in o.values())
    L.append(f"Held-out shots: {tot_shots:,} ({len(circs)} circuits x 14 run lengths)")
    L.append(f"{'decoder':56s} {'error per cycle %':>18s} {'(se)':>9s} {'errors':>9s}")
    for k, lab in NAMES.items():
        tab = {tuple(c.rsplit('_', 1)): {r: (int(d[k].sum()), len(d[k])) for r, d in o.items()} for c, o in res.items()}
        pc = fit.per_cycle(tab)[3]; err = sum(v[0] for t in tab.values() for v in t.values())
        summary["decoders"][k] = {"per_cycle": pc[0], "se": pc[1], "errors": err}
        L.append(f"{lab:56s} {100 * pc[0]:18.4f} ({100 * pc[1]:.4f}) {err:9d}")
    L.append("")
    for k in ("google_corr", "pm_corr", "pm_plain"):
        oa = sum(int((d["ours"] & ~d[k]).sum()) for o in res.values() for d in o.values())
        ob = sum(int((~d["ours"] & d[k]).sum()) for o in res.values() for d in o.values())
        z = (oa - ob) / math.sqrt(max(1, oa + ob)); summary["decoders"][k]["paired"] = [oa, ob, z]
        L.append(f"paired vs {NAMES[k]:48s}: only ours wrong {oa:8d}, only theirs wrong {ob:8d}, z = {z:+.2f}")
    L.append(f"\n{round(time.time() - t0)} s")
    txt = "\n".join(L); print(txt)
    open(os.path.join(a.out, "d3_table.txt"), "w").write(txt + "\n")
    json.dump(summary, open(os.path.join(a.out, "d3_table.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
