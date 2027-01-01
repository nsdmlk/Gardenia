#!/bin/sh
set -eu
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
for name in scalars cells recheck late; do
 python -B "$name.py" > "$name.txt"
 grep -q '^PASS$' "$name.txt"
 echo "$name OK"
done

