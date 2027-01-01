#!/bin/sh
set -eu
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
export MPLCONFIGDIR="${MPLCONFIGDIR:-$PWD/.mpl}"
export HDF5_PLUGIN_PATH=/dev/null
python3 -B figure.py > figure.log
python3 -B check_data.py > results.txt
python3 -B verify_cycles.py
python3 -B decisions.py > decision.txt
python3 -B pairs.py
tail -1 results.txt
tail -1 decision.txt
