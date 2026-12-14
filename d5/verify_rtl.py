"""Distance 5: bit-exact check of the board design (decoder + lean wrapper + UART shell, design q15b) against the C model.

  python d5/verify_rtl.py --circuit d5_at_q6_5_X --shots 50 --runs 10,50     # small sample, a few minutes (Verilator build ~2 min)
  python d5/verify_rtl.py --circuit d5_at_q6_9_Z --shots 1500                # full held-out block of one circuit (all 14 run lengths)
  python d5/verify_rtl.py --design q14f ...                                  # not supported here: q14f is the bare decoder (see README)

For each run length it writes the stimulus (the raw syndrome bits of every window plus the 6-bit weight of every edge, computed by
d5/src/model.py and run.py from Google's stored error model) and the C model's predictions on exactly those inputs (d5/src/hwm2.c,
frozen settings "F" in d5/frozen.json). It then streams the stimulus byte by byte through the board design's UART in Verilator
(d5/tb/tb_bench2.cpp) and compares every shot's logical prediction with the model. Exit status 0 only if there are no mismatches.
The weight table itself is computed in software here; it is the one part of the decoder not yet in Verilog.
"""
import argparse, json, os, subprocess, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "src")); sys.dont_write_bytecode = True
RUNS = [10, 13, 30, 50, 70, 90, 110, 130, 150, 170, 190, 210, 230, 250]


def build(tag, jobs):
    obj = os.path.join(HERE, "build", f"vb2_{tag}"); exe = os.path.join(obj, f"Vbench2_{tag}")
    if os.path.exists(exe): return exe
    os.makedirs(obj, exist_ok=True)
    rtl = os.path.join(HERE, "rtl")
    print(f"building the Verilator model of bench2_{tag} (one-off; about 10 s on the test machine) ...", flush=True)
    subprocess.check_call(["verilator", "--default-language", "1364-2005", "--cc", "--exe", "--build", "-j", jobs, "-O3", "--x-assign", "fast",
                           "--x-initial", "fast", "-Wno-fatal", "-Wno-lint", "-Wno-style", "-Wno-MULTIDRIVEN", "--top-module", f"benchcore2_{tag}",
                           "-Mdir", obj, "-CFLAGS", f"-O2 -DVTOP=Vbenchcore2_{tag} -DVTOP_H='\"Vbenchcore2_{tag}.h\"'",
                           os.path.join(rtl, "q15b_board", f"bench2_{tag}.v"), os.path.join(rtl, "q15b_board", f"dec_{tag}.v"),
                           os.path.join(rtl, "dppull6r.v"), os.path.join(rtl, "dppull6q.v"), os.path.join(HERE, "tb", "tb_bench2.cpp"),
                           "-o", f"Vbench2_{tag}"], stdout=subprocess.DEVNULL)
    return exe


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--circuit", default="d5_at_q6_5_X")
    ap.add_argument("--shots", type=int, default=50, help="held-out (odd) shots per run length, from the start of the block (max 1500 for the paper's block)")
    ap.add_argument("--runs", default=",".join(map(str, RUNS)))
    ap.add_argument("--jobs", default="2", help="Verilator build threads")
    a = ap.parse_args()
    patch, basis = a.circuit.rsplit("_", 1); tag = f"{patch}_{basis}_P1R8q15b"; t0 = time.time()
    exe = build(tag, a.jobs); sd = os.path.join(HERE, "build", "stim"); os.makedirs(sd, exist_ok=True)
    tot = dict(shots=0, windows=0, mismatches=0, model_errors=0, overflow=0); rows = {}
    for r in [int(x) for x in a.runs.split(",")]:
        pre = os.path.join(sd, f"{tag}_r{r}_{a.shots}")
        subprocess.check_call([sys.executable, "-B", os.path.join(HERE, "src", "mkstim.py"), patch, basis, str(r), "odd", "0", str(a.shots), pre], stdout=subprocess.DEVNULL)
        res = subprocess.run([exe, pre + ".stim", pre, "44", "2"], capture_output=True, text=True)
        if res.returncode != 0: raise SystemExit(f"simulation failed, run {r}: {res.stderr[-500:]}")
        mdl = np.load(pre + ".model.npz"); ns = len(mdl["pred"])
        obs = np.fromfile(pre + ".obs", dtype=np.uint8); cyc = np.fromfile(pre + ".cyc", dtype=np.uint16); ovf = np.fromfile(pre + ".ovf", dtype=np.uint8)
        d = dict(shots=ns, windows=int(len(cyc)), mismatches=int((obs != mdl["pred"]).sum()), model_errors=int((mdl["pred"] != mdl["actual"]).sum()),
                 overflow=int(ovf.sum()), clocks_mean=round(float(cyc.mean()), 2), clocks_max=int(cyc.max()))
        rows[r] = d
        for k in tot: tot[k] += d[k]
        for ext in (".stim", ".obs", ".cyc", ".ovf", ".model.npz"): os.remove(pre + ext)
        print(f"run {r:3d} cycles: {ns} shots, {d['windows']} windows, Verilog vs model mismatches {d['mismatches']}, decoder window counter mean {d['clocks_mean']} max {d['clocks_max']} clocks", flush=True)
    tot["seconds"] = round(time.time() - t0)
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    json.dump({"circuit": a.circuit, "design": "q15b", "total": tot, "runs": rows}, open(os.path.join(HERE, "results", f"verify_{tag}_{a.shots}.json"), "w"), indent=1)
    print("TOTAL", tot); ok = tot["mismatches"] == 0 and tot["overflow"] == 0
    print("PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
