# Rival decoders on the same distance-5 shots

`rivals.csv` is the data behind the comparison chart (`chart.png`, shown in the main README); `results/table_d5.json` holds the same-shot rows, computed on the 168,000 held-out distance-5 shots with Google's stored error model and nothing tuned. To rerun, fetch the distance-5 data (`python common/fetch_willow.py --distance 5`), then from the repository root:

    python rivals/src/ours.py --nproc 4                   # this decoder, Google's stored matcher, PyMatching two-pass and plain
    for c in d5_at_q4_7:X d5_at_q4_7:Z d5_at_q6_5:X d5_at_q6_5:Z d5_at_q6_9:X d5_at_q6_9:Z d5_at_q8_7:X d5_at_q8_7:Z; do
      python rivals/src/run_rival.py pw ${c%%:*} ${c##*:}; python rivals/src/run_rival.py uf ${c%%:*} ${c##*:}
      python rivals/src/run_rival.py bposd ${c%%:*} ${c##*:} 10,13,30 500; done
    python rivals/src/table.py                            # writes results/table_d5.json

Quick check (seconds): `python rivals/src/ours.py --circuits d5_at_q6_5_X --runs 10 --shots 100` and `python rivals/src/run_rival.py pw d5_at_q6_5 X 10 100`. Outside tools: the packages in `requirements.txt`, plus `pip install ldpc==2.4.1` for union-find (`uf`) and BP+OSD (`bposd`). On one CPU core the one-pass rebuild took about 10 minutes, union-find about 6 and the BP+OSD subset about 17.

`pw` is our rebuild of the one-pass "preweight" step from the Willow paper's supplement, not Google's code. Rows marked "published" in `rivals.csv` are copied from the papers named in its source column, not rerun here.
