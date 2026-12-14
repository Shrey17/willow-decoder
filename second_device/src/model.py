"""Circuit-level noise model of the Shenzhen distance-3 memory experiment, built in stim.

Structure taken from the data itself (exact match on every shot):
  data qubits d0..d8 on a 3x3 grid (d = 3*row + col), Z checks a1{0,3} a3{1,2,4,5} a4{3,4,6,7} a6{5,8},
  X checks a0{1,2} a2{0,1,3,4} a5{4,5,7,8} a7{6,7}; Z_L = d0 d1 d2, X_L = d0 d3 d6.
  Ancillas are NOT reset: detection event at round t = m_t xor m_(t-2) (m_(-1) = 0); round 0 memory-basis event = m_0;
  final events = parity of the data qubits of each memory-basis check xor m_(N-1) xor m_(N-2).
Detector order (so that common code reads it like Google's files): round 0 memory-basis checks (4), then rounds 1..N-1 with
all 8 checks in ancilla order a0..a7, then the final 4. Coordinates (x, y, t)."""
import stim, numpy as np

ZCH = {1: (0, 3), 3: (1, 2, 4, 5), 4: (3, 4, 6, 7), 6: (5, 8)}
XCH = {0: (1, 2), 2: (0, 1, 3, 4), 5: (4, 5, 7, 8), 7: (6, 7)}
LOG = {"Z": (0, 1, 2), "X": (0, 3, 6)}
DPOS = {i: (2 * (i % 3) + 1, 2 * (i // 3) + 1) for i in range(9)}
APOS = {1: (0, 2), 6: (6, 4), 0: (4, 0), 7: (2, 6)}
for k, s in list(ZCH.items()) + list(XCH.items()):
    if len(s) == 4: APOS[k] = tuple(int(np.mean([DPOS[i][j] for i in s])) for j in (0, 1))
NW, NE, SW, SE = (-1, -1), (1, -1), (-1, 1), (1, 1)
SCHED = {"A": {"X": (NW, NE, SW, SE), "Z": (NW, SW, NE, SE)},   # hook errors perpendicular to the matching logical
         "B": {"X": (NW, SW, NE, SE), "Z": (NW, NE, SW, SE)}}   # the transposed order
PAPER = dict(p_cz=0.0132, p_1q=0.0010, p_m=0.0205, p_dd=0.0271, p_prep=0.005)  # medians from arXiv:2605.04892 (p_prep assumed)


def mem_checks(basis): return ZCH if basis == "Z" else XCH
def oth_checks(basis): return XCH if basis == "Z" else ZCH


def circuit(basis, N, p, sched="A"):
    """basis 'Z' (states 0_L/1_L) or 'X' (+_L/-_L); N QEC rounds; p: dict of noise strengths."""
    c = stim.Circuit()
    q = {("d", i): i for i in range(9)}; q.update({("a", k): 9 + k for k in range(8)})
    for i in range(9): c.append("QUBIT_COORDS", [q["d", i]], DPOS[i])
    for k in range(8): c.append("QUBIT_COORDS", [q["a", k]], APOS[k])
    D = [q["d", i] for i in range(9)]; A = [q["a", k] for k in range(8)]; XA = [q["a", k] for k in XCH]
    c.append("R", D + A); c.append("X_ERROR", D + A, p["p_prep"])
    if basis == "X": c.append("H", D); c.append("DEPOLARIZE1", D, p["p_1q"])
    where = {DPOS[i]: i for i in range(9)}
    nm = 0; rec = {}  # rec[(k, t)] = measurement index
    for t in range(N):
        c.append("H", XA); c.append("DEPOLARIZE1", XA, p["p_1q"])
        for step in range(4):
            pairs = []
            for k in range(8):
                typ = "Z" if k in ZCH else "X"; off = SCHED[sched][typ][step]
                pos = (APOS[k][0] + off[0], APOS[k][1] + off[1])
                if pos not in where: continue
                d = q["d", where[pos]]; a = q["a", k]
                pairs += [a, d] if typ == "X" else [d, a]
            c.append("CX", pairs); c.append("DEPOLARIZE2", pairs, p["p_cz"])
        c.append("H", XA); c.append("DEPOLARIZE1", XA, p["p_1q"])
        c.append("X_ERROR", A, p["p_m"]); c.append("M", A)
        c.append("DEPOLARIZE1", D, p["p_dd"])
        for k in range(8): rec[(k, t)] = nm + k
        nm += 8
        for k in range(8):
            ismem = k in mem_checks(basis)
            if t == 0 and not ismem: continue
            ids = [rec[(k, t)]] + ([rec[(k, t - 2)]] if t >= 2 else [])
            c.append("DETECTOR", [stim.target_rec(x - nm) for x in ids], (APOS[k][0], APOS[k][1], t))
    if basis == "X": c.append("H", D); c.append("DEPOLARIZE1", D, p["p_1q"])
    c.append("X_ERROR", D, p["p_m"]); c.append("M", D)
    dm = {i: nm + i for i in range(9)}; nm += 9
    for k, s in mem_checks(basis).items():
        ids = [dm[i] for i in s] + [rec[(k, N - 1)]] + ([rec[(k, N - 2)]] if N >= 2 else [])
        c.append("DETECTOR", [stim.target_rec(x - nm) for x in ids], (APOS[k][0], APOS[k][1], N))
    c.append("OBSERVABLE_INCLUDE", [stim.target_rec(dm[i] - nm) for i in LOG[basis]], 0)
    return c


def dem(basis, N, p, sched="A"):
    return circuit(basis, N, p, sched).detector_error_model(decompose_errors=True)


def detections(z, basis):
    """From one converted file (anc [n,N,8], data [n,9]) build detection events in the circuit's detector order: uint8 [n, 8N]."""
    anc = z["anc"].astype(np.uint8); data = z["data"].astype(np.uint8); n, N, _ = anc.shape
    cols = []
    for t in range(N):
        for k in range(8):
            if t == 0 and k not in mem_checks(basis): continue
            v = anc[:, t, k] ^ (anc[:, t - 2, k] if t >= 2 else 0); cols.append(v)
    for k, s in mem_checks(basis).items():
        v = np.bitwise_xor.reduce(data[:, list(s)], axis=1) ^ anc[:, N - 1, k] ^ (anc[:, N - 2, k] if N >= 2 else 0); cols.append(v)
    return np.stack(cols, 1).astype(np.uint8)


def observable(z, basis):
    """Actual logical flip = logical measurement xor the prepared eigenvalue (0 for 0_L/+_L, 1 for 1_L/-_L)."""
    return (np.bitwise_xor.reduce(z["data"][:, list(LOG[basis])].astype(np.uint8), axis=1))
