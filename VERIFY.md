# VERIFY: following this README from a fresh copy

On 14 December 2026 the repository folder was copied to an empty scratch directory and the README's "Quick check on a laptop"
block was run from the top, command by command, with nothing pre-installed in the copy: a new virtual environment, a new
download from Zenodo, and new Verilator builds. The script that did this ran each command exactly as written in the README and
recorded its output, exit status and wall time. Paths are shortened to `<copy>` below; nothing else is edited.

Result: every step exited with status 0, and every check printed `PASS`. Total time 3 minutes 8 seconds, of which 2 minutes
were the Zenodo download.

Since this run, only README wording, one checksum file (`d3/rtl/SHA256SUMS`), `NOTICE`, `CITATION.cff` and the added
`LICENSE-docs` changed; no command, script or design file did. A second fresh-copy run on Python 3.12 is at the end of this file.

## Environment

    date: Mon 14 Dec 2026 14:00:33 GMT
    machine: Darwin arm64, Apple M5 Ultra
    python3: Python 3.14.6
    verilator: Verilator 5.054 2026-11-01 rev vUNKNOWN-built20261101
    cc: Apple clang version 21.0.0 (clang-2100.4.1.1)

## Commands and output

    
    $ python3 -m venv .venv && . .venv/bin/activate && pip install -q -r requirements.txt
    
    [exit 0, 8 s]
    
    $ pip list 2>/dev/null | grep -iE '^(numpy|scipy|stim|pymatching) '
    numpy           2.2.6
    PyMatching      2.4.0
    scipy           1.18.1
    stim            1.16.0
    [exit 0, 0 s]
    
    $ python common/fetch_willow.py --circuits d3_at_q4_5_X
    reading the zip's table of contents from Zenodo (about 1.5 MB) ...
      1/56 files, 0.2 MB, 1 s
      21/56 files, 5.1 MB, 41 s
      41/56 files, 19.1 MB, 83 s
    done: 56 files present under <copy>/data/members (32.1 MB downloaded now)
    [exit 0, 117 s]
    
    $ python common/fetch_willow.py --circuits d5_at_q6_5_X --runs 10,50
      1/8 files, 0.6 MB, 2 s
    done: 8 files present under <copy>/data/members (4.0 MB downloaded now)
    [exit 0, 14 s]
    
    $ python d3/verify_rtl.py --shots 500
    regenerated core byte-identical to the taped-out core: True
    building the Verilator model ...
    run  10 cycles:    500 shots, Verilog vs C model mismatches 0, 9-bit vs 12-bit C model differences 0
    run  13 cycles:    500 shots, Verilog vs C model mismatches 0, 9-bit vs 12-bit C model differences 0
    run  30 cycles:    500 shots, Verilog vs C model mismatches 0, 9-bit vs 12-bit C model differences 0
    run  50 cycles:    500 shots, Verilog vs C model mismatches 0, 9-bit vs 12-bit C model differences 0
    run  70 cycles:    500 shots, Verilog vs C model mismatches 0, 9-bit vs 12-bit C model differences 0
    run  90 cycles:    500 shots, Verilog vs C model mismatches 0, 9-bit vs 12-bit C model differences 0
    run 110 cycles:    500 shots, Verilog vs C model mismatches 0, 9-bit vs 12-bit C model differences 0
    run 130 cycles:    500 shots, Verilog vs C model mismatches 0, 9-bit vs 12-bit C model differences 0
    run 150 cycles:    500 shots, Verilog vs C model mismatches 0, 9-bit vs 12-bit C model differences 0
    run 170 cycles:    500 shots, Verilog vs C model mismatches 0, 9-bit vs 12-bit C model differences 0
    run 190 cycles:    500 shots, Verilog vs C model mismatches 0, 9-bit vs 12-bit C model differences 0
    run 210 cycles:    500 shots, Verilog vs C model mismatches 0, 9-bit vs 12-bit C model differences 0
    run 230 cycles:    500 shots, Verilog vs C model mismatches 0, 9-bit vs 12-bit C model differences 0
    run 250 cycles:    500 shots, Verilog vs C model mismatches 0, 9-bit vs 12-bit C model differences 0
    TOTAL {'shots': 7000, 'mismatches': 0, 'c9_vs_c12': 0, 'rounds': 858500, 'seconds': 6}
    PASS 
    [exit 0, 7 s]
    
    $ python d3/verify_rtl.py --shots 500 --mutant
    regenerated core byte-identical to the taped-out core: True
    building the Verilator model ...
    run  10 cycles:    500 shots, Verilog vs C model mismatches 0, 9-bit vs 12-bit C model differences 0
    run  13 cycles:    500 shots, Verilog vs C model mismatches 0, 9-bit vs 12-bit C model differences 0
    run  30 cycles:    500 shots, Verilog vs C model mismatches 0, 9-bit vs 12-bit C model differences 0
    run  50 cycles:    500 shots, Verilog vs C model mismatches 1, 9-bit vs 12-bit C model differences 0
    run  70 cycles:    500 shots, Verilog vs C model mismatches 1, 9-bit vs 12-bit C model differences 0
    run  90 cycles:    500 shots, Verilog vs C model mismatches 4, 9-bit vs 12-bit C model differences 0
    run 110 cycles:    500 shots, Verilog vs C model mismatches 5, 9-bit vs 12-bit C model differences 0
    run 130 cycles:    500 shots, Verilog vs C model mismatches 8, 9-bit vs 12-bit C model differences 0
    run 150 cycles:    500 shots, Verilog vs C model mismatches 8, 9-bit vs 12-bit C model differences 0
    run 170 cycles:    500 shots, Verilog vs C model mismatches 5, 9-bit vs 12-bit C model differences 0
    run 190 cycles:    500 shots, Verilog vs C model mismatches 11, 9-bit vs 12-bit C model differences 0
    run 210 cycles:    500 shots, Verilog vs C model mismatches 5, 9-bit vs 12-bit C model differences 0
    run 230 cycles:    500 shots, Verilog vs C model mismatches 10, 9-bit vs 12-bit C model differences 0
    run 250 cycles:    500 shots, Verilog vs C model mismatches 7, 9-bit vs 12-bit C model differences 0
    TOTAL {'shots': 7000, 'mismatches': 65, 'c9_vs_c12': 0, 'rounds': 858500, 'seconds': 6}
    PASS (negative control: mismatches expected)
    [exit 0, 5 s]
    
    $ python d3/score.py --circuits d3_at_q4_5_X
    done d3_at_q4_5_X 23 s
    Held-out shots: 350,000 (1 circuits x 14 run lengths)
    decoder                                                   error per cycle %      (se)    errors
    Table + trellis decoder (this work; C model = Verilog)               0.6608 (0.0052)    119427
    Google correlated matching (stored predictions)                      0.6904 (0.0055)    121101
    PyMatching 2.4 correlated matching, two passes                       0.7130 (0.0058)    122506
    PyMatching 2.4 plain matching                                        0.8380 (0.0076)    128859
    
    paired vs Google correlated matching (stored predictions) : only ours wrong    27918, only theirs wrong    29592, z = -6.98
    paired vs PyMatching 2.4 correlated matching, two passes  : only ours wrong    34599, only theirs wrong    37678, z = -11.45
    paired vs PyMatching 2.4 plain matching                   : only ours wrong    45935, only theirs wrong    55367, z = -29.63
    
    23 s
    [exit 0, 27 s]
    
    $ python d5/verify_rtl.py --circuit d5_at_q6_5_X --shots 50 --runs 10,50
    building the Verilator model of bench2_d5_at_q6_5_X_P1R8q15b (one-off; about 10 s on the test machine) ...
    run  10 cycles: 50 shots, 100 windows, Verilog vs model mismatches 0, decoder window counter mean 99.19 max 260 clocks
    run  50 cycles: 50 shots, 600 windows, Verilog vs model mismatches 0, decoder window counter mean 126.78 max 352 clocks
    TOTAL {'shots': 100, 'windows': 700, 'mismatches': 0, 'model_errors': 4, 'overflow': 0, 'seconds': 10}
    PASS
    [exit 0, 10 s]
    
    $ du -sh data
    103M	data
    [exit 0, 0 s]
    
    all done Mon 14 Dec 2026 14:03:41 GMT

## What the numbers mean

- `d3/verify_rtl.py`: the chip's core, regenerated from `d3/frozen.json` and Google's error model, is byte-identical to the
  taped-out file in `d3/rtl/`. Driving 7,000 held-out shots (858,500 rounds) through the Tiny Tapeout wrapper in Verilator gives
  the same prediction as the C model on every shot, and the chip's 9-bit model equals the 12-bit model that was scored.
- `--mutant`: one table entry changed from 39 to 41 (the negative control used in the original checks) gives 65 mismatches,
  so the comparison can see a one-entry error.
- `d3/score.py` on the chip's circuit reproduces the bench prediction fixed before fabrication: 0.6608% (119,427 errors in
  350,000 shots). This is one circuit; over all 18 the decoder ties Google's matcher (README).
- `d5/verify_rtl.py`: the distance-5 board design (decoder, wrapper and UART shell) agrees with the C model on all 100 shots
  (700 windows), with no buffer overflow.

## Full runs (same code, whole dataset)

Run on the same machine with the whole zip (3 processes). Output files are not part of the repository.

    $ python d3/score.py --nproc 3
    Held-out shots: 6,300,000 (18 circuits x 14 run lengths)
    decoder                                                   error per cycle %      (se)    errors
    Table + trellis decoder (this work; C model = Verilog)               0.7587 (0.0017)   2218202
    Google correlated matching (stored predictions)                      0.7597 (0.0017)   2218160
    PyMatching 2.4 correlated matching, two passes                       0.8093 (0.0019)   2262094
    PyMatching 2.4 plain matching                                        0.9887 (0.0026)   2394576

    paired vs Google correlated matching (stored predictions) : only ours wrong   642165, only theirs wrong   642123, z = +0.04
    paired vs PyMatching 2.4 correlated matching, two passes  : only ours wrong   775891, only theirs wrong   819783, z = -34.75
    paired vs PyMatching 2.4 plain matching                   : only ours wrong   887059, only theirs wrong  1063433, z = -126.29

    141 s

    $ python d5/score.py --nproc 3
    Held-out shots: 168,000 (8 circuits x 14 run lengths)
    decoder                                                   error per cycle %      (se)    errors
    Logic decoder F (this work; C model = Verilog)                       0.4028 (0.0037)     45756
    Google correlated matching (stored predictions)                      0.4026 (0.0038)     45891
    PyMatching 2.4 correlated matching, two passes                       0.4171 (0.0039)     46836

    paired vs Google correlated matching (stored predictions) : only ours wrong   16568, only theirs wrong   16703, z = -0.74
    paired vs PyMatching 2.4 correlated matching, two passes  : only ours wrong   17794, only theirs wrong   18874, z = -5.64

    151 s

Both tables equal the original experiment logs to the last error count.

## Regeneration (fresh copy, after fetching runs 13 and 30 of `d5_at_q6_5_X`)

    $ Q13_SFX=q15b python d5/src/gen_core6.py d5_at_q6_5 X 1 8      (with the README's export line)
    d5_at_q6_5_X_P1R8q15b superset edges 448 max candidates 12
    $ cmp d5/rtl/dec_d5_at_q6_5_X_P1R8q15b.v d5/rtl/q15b_board/dec_d5_at_q6_5_X_P1R8q15b.v   -> identical
    $ python d5/src/gen_bench2.py d5_at_q6_5_X_P1R8q15b 12
    bench2 written d5_at_q6_5_X_P1R8q15b
    $ cmp d5/rtl/bench2_d5_at_q6_5_X_P1R8q15b.v d5/rtl/q15b_board/bench2_d5_at_q6_5_X_P1R8q15b.v -> identical
    $ python d5/src/gen_core4.py d5_at_q6_5 X 1 8
    d5_at_q6_5_X_P1R8q14f superset edges 448 max candidates 12
    $ cmp d5/rtl/dec_d5_at_q6_5_X_P1R8q14f.v d5/rtl/q14f_decoder/dec_d5_at_q6_5_X_P1R8q14f.v   -> identical

## Not tested

- Linux and Windows (only macOS on Apple silicon was available).
- The FPGA synthesis and routing scripts and the Tiny Tapeout harden were not re-run for this repository; their results come
  from the original experiments and their re-checks by separate AI agents.

## Second fresh-copy run (Python 3.12, no pip cache, 14 December 2026)

A separate check copied the final repository to an empty directory and followed the README as a stranger would, with
`python3` = Python 3.12.13 and pip's cache switched off (`PIP_NO_CACHE_DIR=1`), so every package came from PyPI's prebuilt
wheels. Verilator 5.054, Apple clang 21.0.0.

- Quick check, every command exactly as in the README: all exit 0, all `PASS`. Same numbers as above: 0 mismatches on 7,000
  shots, 65 for the mutant, 0.6608% (119,427 errors) on the chip's circuit, 0 mismatches on 100 distance-5 shots (700
  windows). Install 11 s, downloads 62 s, checks 48 s.
- Full run with the whole zip in `data/` (MD5 `21fa6ad35b395d838ebcdbc92e364a12`, equal to Zenodo's): `d3/score.py --nproc 6`
  and `d5/score.py --nproc 6` printed exactly the two tables above (2,218,202 against 2,218,160, z = +0.04; 45,756 against
  45,891, z = -0.74), in 77 s and 100 s.
- Regeneration block: the chip core is byte-identical, `shasum -a 256 -c d3/rtl/SHA256SUMS` passes, and all three `cmp`
  commands report the distance-5 files identical.
- In the used copy (441 MB with data, builds and results), `git add -n .` still stages exactly the 81 repository files.

