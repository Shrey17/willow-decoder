#!/bin/sh
# Usage: synth_bench.sh TAG : synth_gowin GW5A (-nowidelut -nolutram) of the board shell bench_TAG (UART + record memory + lean wrapper + decoder)
cd "$(dirname "$0")/.."
[ -n "$OSS_CAD_SUITE" ] && . "$OSS_CAD_SUITE/environment"   # optional: path to an unpacked OSS CAD Suite
TAG=$1
/usr/bin/time -l yosys -q -l results/yosys_bench2_$TAG.log -p "read_verilog rtl/bench2_$TAG.v rtl/dec_$TAG.v rtl/dppull6r.v rtl/dppull6q.v; synth_gowin -family gw5a -nowidelut -nolutram -top bench2_$TAG -json build/gw5a_bench2_$TAG.json; tee -o results/stat_bench2_$TAG.txt stat" > /dev/null 2> results/yosys_bench2_time_$TAG.txt
echo "exit $?"
