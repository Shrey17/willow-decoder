"""Fit the circuit noise model on EVEN shots only, by matching pairwise detector correlations (p_ij) and detection rates.
Usage: python -I src/fitdem.py ARR_DIR OUT_JSON   (uses the 20-round files of both logical states per basis)"""
import sys, os, json, itertools, numpy as np, stim
from scipy.optimize import minimize
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import model
FILES = {"Z": (42688, 42708), "X": (42728, 42748)}  # 20-round runs: 0_L, 1_L / +_L, -_L
N = 20

def data_stats(arr, basis):
    D = np.concatenate([model.detections(np.load(os.path.join(arr, f"{i}.npz")), basis)[0::2] for i in FILES[basis]]).astype(np.float64)
    n = len(D); m = D.mean(0); xx = D.T @ D / n
    num = 4 * (xx - np.outer(m, m)); den = 1 - 2 * m[:, None] - 2 * m[None, :] + 4 * xx
    pij = 0.5 - 0.5 * np.sqrt(np.clip(1 - num / den, 0, None))
    return m, pij, n

def model_stats(basis, p, sched):
    dem = model.circuit(basis, N, p, sched).detector_error_model(decompose_errors=False, approximate_disjoint_errors=True)
    nd = dem.num_detectors; P = np.zeros((nd, nd)); M = np.zeros(nd)
    for inst in dem.flattened():
        if inst.type != "error": continue
        q = inst.args_copy()[0]; ds = [t.val for t in inst.targets_copy() if t.is_relative_detector_id()]
        for i in ds: M[i] = M[i] + q - 2 * M[i] * q
        for i, j in itertools.combinations(ds, 2): P[i, j] = P[i, j] + q - 2 * P[i, j] * q
    return M, P + P.T

def layer_of(basis):
    c = model.circuit(basis, N, model.PAPER).get_detector_coordinates(); return np.array([c[i][2] for i in range(len(c))])

def objective(x, basis, sched, m_d, p_d, mask, bulk):
    p = dict(model.PAPER); p["p_cz"], p["p_m"], p["p_dd"], p["p_prep"] = np.exp(x)
    m_m, p_m = model_stats(basis, p, sched)
    e1 = ((p_m - p_d)[mask] ** 2).sum(); e2 = ((m_m - m_d)[bulk] ** 2).sum()
    return e1 + 0.25 * e2

if __name__ == "__main__":
    arr, out = sys.argv[1], sys.argv[2]; res = {}
    for basis in "ZX":
        m_d, p_d, n = data_stats(arr, basis); L = layer_of(basis)
        near = np.abs(L[:, None] - L[None, :]) <= 1; np.fill_diagonal(near, False)
        bulk = (L >= 3) & (L <= N - 3)
        for sched in "AB":
            _, p0 = model_stats(basis, model.PAPER, sched)
            mask = near & ((p0 > 0.002) | (p_d > 0.01)) & bulk[:, None] & bulk[None, :]
            x0 = np.log([model.PAPER[k] for k in ("p_cz", "p_m", "p_dd", "p_prep")])
            r = minimize(objective, x0, args=(basis, sched, m_d, p_d, mask, bulk), method="Nelder-Mead", options={"maxiter": 250, "xatol": 1e-3, "fatol": 1e-9})
            p = dict(model.PAPER); p["p_cz"], p["p_m"], p["p_dd"], p["p_prep"] = map(float, np.exp(r.x))
            m_m, p_m = model_stats(basis, p, sched)
            rms = float(np.sqrt(((p_m - p_d)[mask] ** 2).mean()))
            res[f"{basis}{sched}"] = {"basis": basis, "sched": sched, "params": p, "objective": float(r.fun), "pij_rms": rms,
                                      "npairs": int(mask.sum()), "shots": n, "mean_det_data": float(m_d[bulk].mean()), "mean_det_model": float(m_m[bulk].mean())}
            print(basis, sched, json.dumps(res[f"{basis}{sched}"]), flush=True)
    best = {b: min(("A", "B"), key=lambda s: res[f"{b}{s}"]["objective"]) for b in "ZX"}
    json.dump({"fits": res, "chosen": {b: res[f"{b}{s}"] for b, s in best.items()},
               "note": "fitted on even-numbered shots of the 20-round files only"}, open(out, "w"), indent=1)
    print("chosen", best)
