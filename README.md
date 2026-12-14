# Open hardware decoders for Google's Willow surface-code data

A quantum computer that corrects its own errors measures a set of checks every cycle, about once a microsecond, and a
classical decoder has to work out from those checks what went wrong, fast enough to keep up. This repository holds two
small decoders written as hardware description code (Verilog), together with their reference models, and scripts that
score them on Google's public recordings from its Willow chip.

- **Distance 3:** on all 6,300,000 held-out Willow shots (18 circuits) it is level with Google's own correlated matching
  decoder, and clearly ahead of PyMatching's two-pass correlated matching. Its Verilog matches the model bit for bit, and the
  copy built for one of those circuits is a complete chip layout for Tiny Tapeout (IHP 130 nm, 6 tiles), ready to manufacture.
- **Distance 5:** level with Google's correlated matcher and ahead of PyMatching on 168,000 held-out shots. Everything after
  the weight table (computed in software) is integer logic in Verilog that matches the model bit for bit and fits one Gowin
  GW5AST-138 FPGA.

Everything here reproduces from public data. A laptop can re-run the key checks on a small sample in a few minutes, and
the full scoring in a few minutes more on a desktop.

## Results

Error per cycle is fitted the way the Willow paper does it: per circuit, a weighted straight-line fit of ln(1 − 2 p_L)
against the number of cycles (runs of 10 to 250 cycles), then the mean over circuits. "Paired z" compares two decoders
on identical shots: (shots only this decoder gets wrong − shots only the other gets wrong) / √(sum). |z| < 2 is a tie.

**Distance 3**, 18 circuits (9 patches × X and Z), all odd-numbered shots of all 14 run lengths: 6,300,000 shots.

| Decoder | Error per cycle, % (se) | Wrong shots | Paired z, this work against it |
|---|---|---|---|
| **This work: one-iteration weight table + exact trellis matcher (Verilog = C model)** | **0.7587 (0.0017)** | **2,218,202** | |
| Google correlated matching (Google's stored predictions) | 0.7597 (0.0017) | 2,218,160 | +0.04 (tie) |
| PyMatching 2.4 correlated matching, two passes | 0.8093 (0.0019) | 2,262,094 | −34.75 |
| PyMatching 2.4 plain matching | 0.9887 (0.0026) | 2,394,576 | −126.29 |

**Distance 5**, 8 circuits (4 patches × X and Z), odd-numbered shots 0 to 1,499 of all 14 run lengths: 168,000 shots.

| Decoder | Error per cycle, % (se) | Wrong shots | Paired z, this work against it |
|---|---|---|---|
| **This work: logic decoder "F" (Verilog = C model)** | **0.4028 (0.0037)** | **45,756** | |
| Google correlated matching (Google's stored predictions) | 0.4026 (0.0038) | 45,891 | −0.74 (tie) |
| PyMatching 2.4 correlated matching, two passes | 0.4171 (0.0039) | 46,836 | −5.64 |

Both tables are the exact output of `d3/score.py` and `d5/score.py` in this repository (see `VERIFY.md`).

![Errors per cycle at distance 5: this decoder, Google's decoders and open-source decoders](rivals/chart.png)

*Errors per cycle on Google's public Willow data at distance 5: our FPGA board design, checked in simulation, is level with Google's own correlated matching decoder and ahead of the standard open-source tool; Google's offline ensembles and neural decoder make fewer errors.*

The chart's data and the scripts for every same-shot point are in `rivals/`.

**Hardware status**

| | Distance 3 | Distance 5 |
|---|---|---|
| Verilog against the C model | 0 mismatches on all 6,300,000 held-out shots (all 18 circuits) for the chip's serial version in Verilator | 0 mismatches on all 168,000 held-out shots (everything after the weight table); 60,000 shots through the board design |
| Target | Tiny Tapeout TTIHP27a, IHP SG13 130 nm, 3×2 tiles | Gowin GW5AST-138 FPGA (Sipeed Tang Mega 138K Pro) |
| Implementation | Full LibreLane flow: 0 DRC, 0 antenna, LVS match, timing met at all three corners at 33.3 MHz (slow-corner slack +4.39 ns), Tiny Tapeout precheck 10 of 10; routed gate-level netlist = C model on 350,000 shots | Routed with open tools (nextpnr-himbaechel): decoder 34.35 MHz, full board design (UART, record memory, timers) 32.26 MHz |
| Speed against Willow's 1.1 µs cycle | About 23 clocks per round: 0.69 µs per round at 33.3 MHz | Needs 33.97 MHz on the hardest circuit (34.99 MHz with 3% margin); at 32.26 MHz, 6 of 8 circuits keep up on average |

The chip-flow and routing figures come from the original runs and their re-checks. The Tiny Tapeout repository's `gds` workflow
repeats the chip flow on GitHub's servers, and `d5/src/synth_bench2.sh` with `d5/src/pnr_seed.sh` repeat the FPGA routing.

**Limits, stated once.** Both designs are level with Google's correlated matcher, not better; Google's stronger decoders on the
same data (Libra 0.7113%, Harmony 0.7290% at distance 3, from the original analysis) are better still. Nothing here has run on a
physical chip or board yet: the timing figures are the tools' estimates. The distance-3 chip decodes one circuit
(`d3_at_q4_5`, X basis), because its weight tables are fixed at build time. At distance 5, the weight table is computed in
software (from Google's stored error model) and fed to the Verilog; everything after it is Verilog. Google's Willow paper
(supplement, Section III.4.2) already describes a one-pass "preweight correlations" matcher; what is new here is a small,
cheap, open hardware version, scored shot by shot on the real data.

**Data notes.** Every decoder here, including the PyMatching baselines, uses Google's stored error model
(`correlated_matching_decoder_with_rl_optimized_prior`), which Google fitted on its own 13-cycle calibration runs; those runs
are inside the held-out set. Without the 13-cycle runs the distance-3 result is still a tie (0.7580% against 0.7588%, from the original analysis; not
scripted here).
Settings were chosen on even-numbered shots of the 30- and 50-cycle runs only and frozen (`d3/frozen.json`, `d5/frozen.json`)
before any odd-numbered shot was decoded.

### Second device

Tested in software on a second quantum computer's public data (a distance-3 surface code run by a group in Shenzhen; data by X. Sun, Zenodo record 19908642, CC BY 4.0), the same decoder design, with its settings unchanged from Willow, made 4.6% fewer logical errors per cycle than PyMatching's correlated matching on 400,000 held-out shots (7.65% against 8.02%) and was level with the group's own FPGA neural-network decoder, which was trained on that machine.

To reproduce it, run `second_device/run.sh`: it downloads one 148 MB archive from Zenodo record 19908642 and prints the table in about 6 minutes on a desktop (5.5 minutes on 5 processes, Apple M5 Ultra), plus the download; it needs `bsdtar` (built into macOS) and a C compiler.

## How the decoders work

**Distance 3** (`d3/`). For every edge of the matching graph, a lookup table indexed by up to 6 raw bits of the other
basis gives a 6-bit weight. The table is one iteration of belief propagation over Google's error model, computed in advance.
An exact minimum-weight matcher then sweeps the rounds as a trellis with 16 states, one round at a time. The chip version
is serial: 32 state slots, 9-bit costs, about 23 clocks per round, and a simple pin protocol (`d3/rtl/project.v`).

**Distance 5** (`d5/`). The same one-iteration weights (rounded to 6 bits) feed a sliding window of 8 rounds that commits 4.
Inside a window, an array with one cell per vertex finds shortest paths in parallel (synchronous Bellman-Ford, at most 8
steps), an exact rule splits the detection events into independent groups, a banded exact matcher pairs them, and a tracer
reads off the logical flip. Every step is fixed-width integer logic with a bounded clock count. Shortest paths are limited
to 8 hops (raising it to 16 changed no prediction), and pairs more than 6 events apart fall outside the matcher's band and are dropped
(this happens in 4.9% of groups).

## Reproduce

### Tools

| Tool | Needed for | Tested version | How to get it |
|---|---|---|---|
| Python 3.12 or 3.13 | everything | 3.12.13 | python.org, or your package manager (3.14 works, but pip then compiles numpy 2.2.6 from source) |
| numpy, scipy, stim, pymatching | models and baselines | 2.2.6, 1.18.1, 1.16.0, 2.4.0 | `pip install -r requirements.txt` |
| A C compiler (`cc`: clang or gcc) | the C reference models | Apple clang 21.0.0 (arm64) | Xcode command-line tools, or `apt install build-essential` |
| Verilator 5 | bit-exact Verilog checks | 5.054 | `brew install verilator`, `apt install verilator`, or the OSS CAD Suite |
| Icarus Verilog + cocotb (optional) | the Tiny Tapeout test bench | 13.0, cocotb 2.1.0 | see the Tiny Tapeout repository |
| Yosys + nextpnr-himbaechel (optional) | FPGA synthesis and routing | OSS CAD Suite, Dec 2026 | github.com/YosysHQ/oss-cad-suite-build releases |

Tested on macOS (Apple silicon). The code uses only portable C, Python and Verilator, so Linux should work, but it has
not been tested there. The distance-5 weights use float32 arithmetic; on a different CPU or compiler a weight could round
differently on rare shots, which would move the error count slightly. The bit-exact checks are unaffected, because they
compare the Verilog and the model on the same weights.

### Quick check on a laptop (a few minutes, about 36 MB download)

```sh
python3 -m venv .venv && . .venv/bin/activate
pip install -r requirements.txt

# 1. Fetch one distance-3 circuit and part of one distance-5 circuit straight from Zenodo (byte-range downloads)
python common/fetch_willow.py --circuits d3_at_q4_5_X                 # 32 MB
python common/fetch_willow.py --circuits d5_at_q6_5_X --runs 10,50    # 4 MB

# 2. Distance 3: the chip's Verilog against the C model (and the core regenerated byte for byte), 500 shots per run length
python d3/verify_rtl.py --shots 500
python d3/verify_rtl.py --shots 500 --mutant      # negative control: one table entry changed, so it must report mismatches

# 3. Distance 3: error per cycle on the chip's circuit, all 350,000 held-out shots, against Google and PyMatching
python d3/score.py --circuits d3_at_q4_5_X

# 4. Distance 5: the board design's Verilog against the C model, 50 shots of two run lengths
python d5/verify_rtl.py --circuit d5_at_q6_5_X --shots 50 --runs 10,50
```

Each verify script prints `PASS` and exits with status 0 only if every shot matches. Expected output is in `VERIFY.md`.
Step 3 scores one circuit only. On this circuit the decoder happens to be ahead of Google's matcher (0.6608% against
0.6904%, paired z = −7.0); over all 18 circuits it is level, and that is the result this repository claims.
The downloaded files take about 100 MB on disk once unpacked.

### Full run (about 1.5 GB download; a few minutes each on a desktop)

```sh
python common/fetch_willow.py --distance 3       # 0.6 GB: all 18 distance-3 circuits
python common/fetch_willow.py --distance 5       # 0.9 GB: all 8 distance-5 circuits
python d3/score.py --nproc 4                     # table above, 6,300,000 shots (141 s on 3 processes, Apple M5 Ultra)
python d5/score.py --nproc 4                     # table above, 168,000 shots (151 s on 3 processes)
python d3/verify_rtl.py                          # chip Verilog on all 350,000 held-out shots of its circuit
python d3/verify_rtl.py --circuit d3_at_q6_7_Z   # any other circuit: core regenerated from the same frozen settings
python d5/verify_rtl.py --circuit d5_at_q6_9_Z --shots 1500   # board design on the hardest circuit's full held-out block
```

Or download the whole archive once (5.7 GB, MD5-checked): `python common/fetch_willow.py --full`. The scripts read
files from `data/members/` first and fall back to the whole zip. Set `WILLOW_DATA` to keep the data elsewhere.

### Regenerate the Verilog from the models

Every hardware file here is generated from the frozen settings and Google's stored error model, and regenerates byte for byte:

```sh
python d3/verify_rtl.py --shots 10            # regenerates the chip core and compares it with d3/rtl/ (prints True)
python common/fetch_willow.py --circuits d5_at_q6_5_X --runs 13,30    # the d5 generators also read these two runs
export Q14_DDB=1 Q14_BAL=1 Q14_DPQ=1 Q14_MB=1 Q14_OH=1 Q13_PMEM=bram Q13_LITE=1
Q13_SFX=q15b python d5/src/gen_core6.py d5_at_q6_5 X 1 8    # -> d5/rtl/dec_d5_at_q6_5_X_P1R8q15b.v (board decoder)
python d5/src/gen_bench2.py d5_at_q6_5_X_P1R8q15b 12         # -> d5/rtl/bench2_d5_at_q6_5_X_P1R8q15b.v (board shell)
python d5/src/gen_core4.py d5_at_q6_5 X 1 8                  # -> d5/rtl/dec_d5_at_q6_5_X_P1R8q14f.v (routed decoder)
cmp d5/rtl/dec_d5_at_q6_5_X_P1R8q15b.v d5/rtl/q15b_board/dec_d5_at_q6_5_X_P1R8q15b.v       # no output = identical
cmp d5/rtl/bench2_d5_at_q6_5_X_P1R8q15b.v d5/rtl/q15b_board/bench2_d5_at_q6_5_X_P1R8q15b.v
cmp d5/rtl/dec_d5_at_q6_5_X_P1R8q14f.v d5/rtl/q14f_decoder/dec_d5_at_q6_5_X_P1R8q14f.v
```

### FPGA (optional)

`d5/src/synth_bench2.sh TAG` synthesises the board design for the GW5A family with Yosys, and `d5/src/pnr_seed.sh` places and
routes it with nextpnr-himbaechel (`FREQ`, `SEED` and `CST` environment variables; pin files in `d5/fpga/`). The open flow has no PLL
for this part yet, so a board run needs Gowin's own tools for the PLL, or an external clock.

## What is in the repository

```
common/fetch_willow.py   downloads Google's recordings from Zenodo (all of it, or only the files needed)
common/wdata.py          reads them (from single files or from the zip, without unpacking)
d3/rtl/                  the taped-out distance-3 design: Tiny Tapeout wrapper project.v + core (weight tables inside)
                         and SHA256SUMS (the hashes of the files that passed the chip flow)
d3/src/                  C and Python models: table builder lut1.py, trellis matcher trellis.c, Verilog generator gen_serial.py
d3/tb/tb_q10.cpp         Verilator test bench that drives shots through the chip's pins
d3/frozen.json           the three settings chosen on tuning shots
d3/score.py, verify_rtl.py
d5/rtl/q14f_decoder/     the distance-5 decoder for all 8 circuits (the version that routes at 34.35 MHz)
d5/rtl/q15b_board/       the board design: decoder + lean wrapper + UART shell (bench2_*.v), for all 8 circuits
d5/rtl/dppull6*.v        the banded exact matcher
d5/src/                  C model hwm2.c, weights model.py and bp.c, stimulus writer mkstim.py, Verilog generators gen_*.py
                         (gen_core4.py makes q14f, gen_core6.py and gen_bench2.py make q15b),
                         synthesis and routing scripts
d5/maps/                 edge maps the stimulus writer needs
d5/tb/tb_bench2.cpp      Verilator test bench that streams shots through the board design's UART
d5/frozen.json, score.py, verify_rtl.py
rivals/                  same-shot comparison with rival decoders at distance 5: chart, rivals.csv, scorer
second_device/           the distance-3 decoder scored on the Shenzhen group's public data (Zenodo 19908642)
```

Labels such as `q14f`, `q15b`, `q13`, `g08` and `tb_q10` in file names, module names, environment variables and code
comments are version labels from the development log. They stay because the generators write them into module names and
every file is checked byte for byte against its regenerated copy. The two `frozen.json` files are kept exactly as they were
frozen before testing; the tuning logs they name are not included. The tuning scripts (`d3/src/tune.py` and the command-line
modes of `d5/src/run.py`) are kept as a record and expect development files that are not shipped; the supported entry points
are `score.py`, `verify_rtl.py`, `common/fetch_willow.py` and the generators shown above.

The Tiny Tapeout submission itself (template, CI actions, cocotb test) is a separate repository,
https://github.com/Shrey17/tt-qec-d3-decoder. Its top module is renamed `tt_um_shrey17_qec_d3`, as Tiny Tapeout requires;
the logic is identical to `d3/rtl/`.

## How this was made

I built this by directing AI coding agents; I did not write the Verilog by hand. Every positive result was then
re-checked from scratch by a separate agent that had not seen the first one's reasoning: re-decoding from source, a second
simulator (Yosys CXXRTL or Icarus) with its own test bench and its own reader of Google's files, re-running place and route,
and negative controls (one changed table entry must cause mismatches). Where a re-check narrowed a claim, this README uses
the narrowed version.

## Licence

Code and hardware descriptions: Apache License 2.0 (`LICENSE`), the same licence as Tiny Tapeout's templates.
Documentation (`README.md`, `VERIFY.md`): Creative Commons Attribution 4.0 (`LICENSE-docs`).

Third-party work, credited in `NOTICE`: the Willow recordings are not included; they are Google Quantum AI's, published
under CC BY 4.0 on Zenodo, downloaded by `common/fetch_willow.py`, and must be credited as below if you use them.
`common/wdata.py` reads Google's published file formats with its own code. PyMatching and Stim (both Apache-2.0), NumPy
and SciPy (both BSD-3-Clause) are installed from PyPI, not copied here.

## How to cite

This repository: see `CITATION.cff`. The data and the baseline decoders:

- Google Quantum AI and Collaborators, "Quantum error correction below the surface code threshold", *Nature* 638, 920–926
  (2025), doi:10.1038/s41586-024-08449-y.
- Google Quantum AI, data for the above, Zenodo record 13273331, doi:10.5281/zenodo.13273331 (CC BY 4.0).
- O. Higgott and C. Gidney, PyMatching (version 2.4.0), https://github.com/oscarhiggott/PyMatching.
- X. Sun, data for Yang, Sun et al., arXiv:2605.04892, Zenodo record 19908642, doi:10.5281/zenodo.19908642 (CC BY 4.0),
  used by `second_device/` and downloaded by its script.
- C. Gidney, "Stim: a fast stabilizer circuit simulator", *Quantum* 5, 497 (2021), doi:10.22331/q-2021-07-06-497.

No affiliation with Google is implied.

## Author

Shrey Patel, University of Cambridge. GitHub: Shrey17.
