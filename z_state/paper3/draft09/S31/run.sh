#!/bin/sh
set -eu
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
python3 -B interval.py > interval.txt
python3 -B audit.py > audit.txt
python3 -B joint.py > joint.txt
python3 -B tables.py > tables.txt
tail -n 1 interval.txt
for n in audit joint tables;do echo "$n $(tail -1 "$n.txt")";done
