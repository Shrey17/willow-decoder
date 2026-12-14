#!/bin/sh
# Usage: pnr.sh NAME JSON THREADS [extra nextpnr args...] : place and route on GW5AST-LV138FPG676AC1/I0 (Tang Mega 138K Pro Dock part),
# clock pin P16, target freq given by FREQ (default 40), seed 1, report JSON with critical paths. Wall-clock limit LIMIT seconds (default 5400).
cd "$(dirname "$0")/.."
[ -n "$OSS_CAD_SUITE" ] && . "$OSS_CAD_SUITE/environment"   # optional: path to an unpacked OSS CAD Suite
NAME=$1; J=$2; TH=$3; shift 3
F=${FREQ:-40}; L=${LIMIT:-5400}
echo "start $(date)" > results/nextpnr_$NAME.log
/usr/bin/time -l timeout $L nextpnr-himbaechel --device GW5AST-LV138FPG676AC1/I0 --vopt family=GW5AST-138C --vopt cst=${CST:-build/bench_fpg676.cst} \
  --json $J --freq $F --timing-allow-fail --seed ${SEED:-1} --threads $TH --report results/pnr_$NAME.json --write build/routed_$NAME.json "$@" \
  >> results/nextpnr_$NAME.log 2>&1
echo "exit $? end $(date)" >> results/nextpnr_$NAME.log
