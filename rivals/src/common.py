"""Shared loaders for the rival comparison. Reads Google's Willow recordings through common/wdata.py (read only)."""
import os, sys, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(REPO, "common"))
import wdata  # noqa
DEC = "correlated_matching_decoder_with_rl_optimized_prior"
RUNS = [10, 13, 30, 50, 70, 90, 110, 130, 150, 170, 190, 210, 230, 250]
PATCHES = {5: ["d5_at_q4_7", "d5_at_q6_5", "d5_at_q6_9", "d5_at_q8_7"]}

def circuits(d):
    return [(p, b) for p in PATCHES[d] for b in "XZ"]

def has_decoder(patch, basis, r, dec):
    """True if Google stored this decoder's predictions for this run (Libra is missing for the 13-cycle runs)."""
    try:
        wdata.pred(patch, basis, r, dec); return True
    except (KeyError, FileNotFoundError):
        return False

def heldout_d5(patch, basis, r):
    """The paper's d=5 held-out set: odd shots 1,3,...,2999 (positions 0..1499). Returns idx, dets, actual."""
    idx = np.arange(1, 3000, 2)
    D = wdata.dets(patch, basis, r)[idx]
    a = wdata.obs(patch, basis, r)[idx]
    return idx, D, a
