#!/bin/bash
# Second device: score the distance-3 decoder on the Shenzhen group's public distance-3 memory data
# (Zenodo record 19908642, data by X. Sun, CC BY 4.0; paper: Yang, Sun et al., arXiv:2605.04892).
# Downloads one archive (148 MB), unpacks it with bsdtar (built into macOS; on Linux install libarchive-tools),
# fits the noise model on even-numbered shots, then scores every decoder on the odd-numbered shots.
# Run from the repository's Python environment (pip install -r requirements.txt). Uses NPROC processes (default 6).
set -euo pipefail
cd "$(dirname "$0")"
F=01_data_for_Fig2d_FigS3a.rar
mkdir -p data/raw results
[ -f data/raw/$F ] || curl -sL -C - --retry 8 --retry-all-errors -o data/raw/$F "https://zenodo.org/api/records/19908642/files/$F/content"
python -c "import hashlib,sys; h=hashlib.md5(open(sys.argv[1],'rb').read()).hexdigest(); assert h=='beb4505ec7e0c085b10ea9c1e761169e', h" data/raw/$F
[ -d data/x01/01_data_for_Fig2d_FigS3a ] || (mkdir -p data/x01 && bsdtar -xf data/raw/$F -C data/x01)
python -I src/convert.py data/x01/01_data_for_Fig2d_FigS3a data/arr01      # pickled lists -> arrays (restricted unpickler)
python -I src/fitdem.py data/arr01 results/fit.json                         # noise model, fitted on even shots only
python -I src/score.py data/arr01 results/fit.json .. results --nproc "${NPROC:-6}" | tee results/score_main.log
