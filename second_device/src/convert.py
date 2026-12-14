"""Convert the Shenzhen feedback-module files (fb_data.npz, pickled lists of dicts) into plain arrays, one .npz per file index.
Usage: python -I src/convert.py EXTRACTED_DIR OUT_DIR
Output arrays per file (n shots, N QEC rounds):
  anc   uint8 [n, N, 8]   ancilla measurement results, ancilla order a0..a7 (names as in the feedback data)
  data  uint8 [n, 9]      final data-qubit measurements d0..d8
  logic uint8 [n]         logical measurement result as recorded by the feedback module
  syn   uint8 [n, N+1, 8] 'syndrome_from_decoder' (ancilla order a0..a7)
  pre   uint8 [n, N+1, 2] per-round flip output of the authors' decoder (z, x) before correction
  post  uint8 [n, N+1, 2] per-round 'postcorrection' flip output (z, x)
  names: ancilla names a0..a7 with their type suffix from the feedback data"""
import sys, os, glob, re, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import safeload

def conv(path):
    fb = safeload.load_npz(path)["fb_data"]; fb = fb.item() if hasattr(fb, "item") and not isinstance(fb, dict) else fb
    A = fb["ancilla_m_from_decoder"]; n = len(fb["logic_measure_from_decoder"]); N = len(A) // n
    names = sorted([k for k in A[0] if k != "round"], key=lambda s: int(s[1:].split("_")[0]))
    rnd = np.array([a["round"] for a in A]).reshape(n, N); assert (rnd == np.arange(1, N + 1)[None]).all(), "round order"
    anc = np.array([[a[k] for k in names] for a in A], dtype=np.uint8).reshape(n, N, 8)
    D = fb["dataqubit_m_from_decoder"]; data = np.array([[x[f"d{i}"] for i in range(9)] for x in D], dtype=np.uint8)
    L = fb["logic_measure_from_decoder"]; logic = np.array([x["logic_measure"] for x in L], dtype=np.uint8)
    ltype = L[0]["logic_measure_type"]
    S = fb["syndrome_from_decoder"]; M = len(S) // n
    syn = np.array([[s[k] for k in names] for s in S], dtype=np.uint8).reshape(n, M, 8)
    P = fb["precorrection_filp_from_decoder"]; pre = np.array([[p["z_filp_from_decoder"], p["x_filp_from_decoder"]] for p in P], dtype=np.uint8).reshape(n, -1, 2)
    Q = fb["postcorrection_filp_from_decoder"]; post = np.array([[p["z_postcorrection_filp"], p["x_postcorrection_filp"]] for p in Q], dtype=np.uint8).reshape(n, -1, 2)
    return dict(anc=anc, data=data, logic=logic, syn=syn, pre=pre, post=post, names=np.array(names), ltype=np.array(ltype))

if __name__ == "__main__":
    src, out = sys.argv[1], sys.argv[2]; os.makedirs(out, exist_ok=True)
    for f in sorted(glob.glob(os.path.join(src, "*fb_data.npz"))):
        idx = int(re.match(r"(\d+)", os.path.basename(f)).group(1)); o = os.path.join(out, f"{idx}.npz")
        if os.path.exists(o): continue
        np.savez_compressed(o, **conv(f)); print("converted", idx, flush=True)
