#!/bin/sh
set -eu
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cp -R z_state "$tmp/"
cd "$tmp/z_state/paper3"
(cd 01-timing && python3 pilot.py)
(cd 02-proof && python3 verify.py)
(cd 03-max-gap && python3 bounds.py)
(cd 04-regimes && python3 certificate.py)
(cd 05-threshold && python3 certificate.py && python3 simulate.py)
echo 'PASS 01-05'
