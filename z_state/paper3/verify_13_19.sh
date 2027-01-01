#!/bin/sh
set -eu
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
unset PYTHONOPTIMIZE
target=$(mktemp -d)
trap 'rm -rf "$target"' EXIT
for part in 13-boundary 14-constant-chi 15-temporal-chi 16-spatial-chi 17-channels 18-information 19-phase
do
    cp -R "$part" "$target/"
    (
        cd "$target/$part"
        case "$part" in
            13-*) sh verify.sh > repeat.txt && diff -u results.txt repeat.txt || exit 1 ;;
            *) sh run.sh ;;
        esac
        echo "PASS $part"
    )
done
