"""Write the stimulus for one run (patch, basis, r) of held-out shots and the model's predictions on the same inputs.
Per window: mode (one-hot shape), raw syndrome bits of the window (no carries; the Verilog glue adds them) and the 6-bit weight of
every superset edge (0 where the shape has no such edge). Weights: d20's frozen one-iteration rule, step 0.25, clipped 1..63
(identical code to q02). The model is q02's hwm2.c with F's frozen settings.
Usage: stim.py PATCH BASIS R SPLIT START N OUTPREFIX
"""
import sys, os, json, ctypes, numpy as np
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); sys.path.insert(0, HERE)
import model as M, run
from gen_relax import window
from gen_core import keys_of
W, C, NL = 8, 4, 12

def windows_of(g):
    out = []; b = 0
    while True:
        fin = b + W >= g.nl; Wn = g.nl - b if fin else W
        sh = 0 if b == 0 else (1 if not fin else (2 if Wn == 7 else 3))
        out.append((b, Wn, sh));
        if fin: break
        b += C
    return out

def main(patch, basis, r, split, start, n, outp):
    mp = json.load(open(os.path.join(ROOT, "maps", f"map_{patch}_{basis}.json")))
    keys = [tuple(k) for k in mp["keys"]]; E = len(keys); eid = {k: i for i, k in enumerate(keys)}
    m = M.Model(basis, r, patch); g = run.Graph(m)
    D, O, idx = M.load(basis, r, split, start, n, patch=patch)
    syn = D[:, m.memdets].astype(np.uint8)
    wq = np.clip(np.round(run.weights(m, D) / 0.25), 1, 63).astype(np.uint8)
    # model predictions with F's settings on these exact inputs
    L = run.lib(); pr, st, wm = run.hw_decode(L, g, syn, wq, 8, 4, 8, -6, 24, 1)
    wins = windows_of(g); nw = len(wins); ns = len(O)
    rec = np.zeros((ns, nw, 12 + E), dtype=np.uint8); modes = np.zeros(nw, dtype=np.uint8)
    for wi, (b, Wn, sh) in enumerate(wins):
        V, cand, eidw = window(g, b, Wn); ks, order = keys_of(g, b, V, cand)
        assert all(k in eid for k in ks), "shape has an edge outside the superset"
        gidx = np.full(E, -1, dtype=np.int64)
        for k, e in ks.items(): gidx[eid[k]] = e
        v0 = int(g.lstart[b]); bits = np.zeros((ns, 96), dtype=np.uint8); bits[:, :V] = syn[:, v0:v0 + V]
        rec[:, wi, :12] = np.packbits(bits, axis=1, bitorder="little")
        ww = np.where(gidx[None, :] >= 0, wq[:, np.maximum(gidx, 0)], 0).astype(np.uint8)
        rec[:, wi, 12:] = ww; modes[wi] = 1 << sh
    with open(outp + ".stim", "wb") as f:
        f.write(np.array([ns, nw, E], dtype=np.int32).tobytes()); f.write(modes.tobytes()); f.write(rec.tobytes())
    np.savez_compressed(outp + ".model.npz", pred=pr, actual=O, idx=idx)
    print(patch, basis, r, "shots", ns, "windows/shot", nw, "E", E, "model errors", int((pr != O).sum()))

if __name__ == "__main__":
    a = sys.argv; main(a[1], a[2], int(a[3]), a[4], int(a[5]), int(a[6]), a[7])
