"""Distance 3: bit-exact check of the chip's Verilog against the C model, on held-out Willow shots.

  python d3/verify_rtl.py --shots 500            # small sample: d3_at_q4_5_X (the chip's circuit), 500 shots per run length
  python d3/verify_rtl.py                        # full: all 350,000 held-out shots of the chip's circuit
  python d3/verify_rtl.py --circuit d3_at_q6_7_Z # another circuit: its core is regenerated from the same frozen settings
  python d3/verify_rtl.py --mutant               # negative control: one table entry changed, mismatches expected

What it does:
 1. Builds the one-iteration weight tables from Google's stored error model and d3/frozen.json, and regenerates the serial core.
    For the chip's circuit it checks that the regenerated core is byte-identical to d3/rtl/trser_d3_at_q4_5_X_lut1_b9.v.
 2. Simulates the Tiny Tapeout wrapper d3/rtl/project.v (top tt_um_qec_d3ser) with the core in Verilator, driving every shot
    through the chip's pins, and compares each prediction with the 9-bit C model (d3/src/trellis.c).
 3. Checks the 9-bit C model (the chip) against the 12-bit C model that was scored (they must agree on every shot).
Exit status 0 only if there are no mismatches (or, with --mutant, if mismatches appear).
"""
import argparse, hashlib, json, os, re, struct, subprocess, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "src")); sys.dont_write_bytecode = True
import graph, ufmodel, trellis, corr2, lut1, gen_serial  # noqa: E402

B, WB, IB = 9, 6, 160
PG = dict(scale=9.0, mode=0, c_time=1, c_space=1, c_diag=1, c_bnd=1, capmax=63)
CHIP = ("d3_at_q4_5", "X")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--circuit", default="d3_at_q4_5_X")
    ap.add_argument("--shots", type=int, default=0, help="held-out shots per run length (default all: 25,000)")
    ap.add_argument("--runs", default=",".join(map(str, ufmodel.RUNS)))
    ap.add_argument("--mode", type=int, default=0, help="0: one-clock input pulses, 1: random host holds and gaps")
    ap.add_argument("--mutant", action="store_true", help="negative control: change one table entry in the Verilog")
    ap.add_argument("--jobs", default="2", help="Verilator build threads")
    a = ap.parse_args()
    patch, basis = a.circuit.rsplit("_", 1); runs = [int(x) for x in a.runs.split(",")]
    R = json.load(open(os.path.join(HERE, "frozen.json")))["R"]; t0 = time.time()
    tabs, _ = lut1.build(patch, basis, R); T = graph.template(patch, basis); prog = trellis.program(T, PG)
    v, meta = gen_serial.gen(prog, tabs, B, WB, IB); tag = f"{patch}_{basis}_lut1_b9"
    os.makedirs(os.path.join(HERE, "build"), exist_ok=True)
    gen_sha = hashlib.sha256(v.encode()).hexdigest(); chip = os.path.join(HERE, "rtl", f"trser_{tag}.v")
    same_as_chip = None
    if (patch, basis) == CHIP:
        same_as_chip = hashlib.sha256(open(chip, "rb").read()).hexdigest() == gen_sha
        print("regenerated core byte-identical to the taped-out core:", same_as_chip, flush=True)
        if not same_as_chip: raise SystemExit("FAIL: regenerated core differs from d3/rtl/" + os.path.basename(chip))
    if a.mutant:  # change the first 6-bit table constant 39 to 41 (the negative control used in the original checks)
        v2, n = re.subn(r"6'd39\b", "6'd41", v, count=1); assert n == 1, "no 6'd39 constant found"; v = v2; tag += "_mutant"
    core = os.path.join(HERE, "build", f"trser_{tag}.v"); open(core, "w").write(v)
    obj = os.path.join(HERE, "build", f"obj_{tag}")
    print("building the Verilator model ...", flush=True)
    subprocess.check_call(["verilator", "--cc", os.path.join(HERE, "rtl", "project.v"), core, "--top-module", "tt_um_qec_d3ser",
                           "--exe", os.path.join(HERE, "tb", "tb_q10.cpp"), "--build", "-j", a.jobs, "-O3", "--x-assign", "fast",
                           "--x-initial", "fast", "-Wno-fatal", "-Wno-lint", "-CFLAGS", "-O2", "--Mdir", obj], stdout=subprocess.DEVNULL)
    exe = os.path.join(obj, "Vtt_um_qec_d3ser"); rows = []
    for r in runs:
        stim = os.path.join(HERE, "build", f"stim_{tag}_r{r}.bin"); k = errs = d12 = 0
        nodd = (len(graph.wdata.obs(patch, basis, r)) + 1) // 2; n = min(a.shots or nodd, nodd)
        with open(stim, "wb") as f:
            f.write(struct.pack("<2i", n, T["h"]))
            for off in range(0, n, 5000):
                mem, oth, O, idx = ufmodel.load(patch, basis, r, "odd", min(5000, n - off), off)
                w = corr2.weights(T, tabs, oth)
                pred = trellis.run(prog, mem, w, nbits=B, init_big=IB, wmode=1)
                p12 = trellis.run(prog, mem, w, wmode=1)
                d12 += int((p12 != pred).sum()); errs += int((pred != O).sum()); k += len(O)
                for i in range(len(O)):
                    f.write(struct.pack("<i", r + 1)); f.write(mem[i].tobytes()); f.write(oth[i].tobytes()); f.write(struct.pack("<B", int(pred[i])))
        out = subprocess.run([exe, stim, str(a.mode)], capture_output=True, text=True); os.remove(stim)
        line = out.stdout.strip()
        mism = sum(int(line.split(key)[1].split()[0]) for key in ("pred_mismatch ", "missing_valid ", "stuck "))
        rows.append({"run": r, "shots": k, "c9_vs_c12": d12, "c_model_errors": errs, "mismatches": mism, "tb": line})
        print(f"run {r:3d} cycles: {k:6d} shots, Verilog vs C model mismatches {mism}, 9-bit vs 12-bit C model differences {d12}", flush=True)
    tot = {"shots": sum(x["shots"] for x in rows), "mismatches": sum(x["mismatches"] for x in rows), "c9_vs_c12": sum(x["c9_vs_c12"] for x in rows),
           "rounds": sum(int(x["tb"].split("layers ")[1].split()[0]) for x in rows if "layers " in x["tb"]), "seconds": round(time.time() - t0)}
    res = {"circuit": a.circuit, "mutant": a.mutant, "mode": a.mode, "core_sha256": gen_sha, "core_equals_taped_out": same_as_chip,
           "clocks_per_round": meta.get("clocks_per_round"), "total": tot, "rows": rows}
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    json.dump(res, open(os.path.join(HERE, "results", f"verify_{tag}_m{a.mode}.json"), "w"), indent=1)
    print("TOTAL", tot)
    ok = (tot["mismatches"] > 0) if a.mutant else (tot["mismatches"] == 0 and tot["c9_vs_c12"] == 0)
    print("PASS" if ok else "FAIL", "(negative control: mismatches expected)" if a.mutant else "")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
