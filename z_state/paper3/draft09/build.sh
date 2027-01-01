#!/bin/sh
set -eu
cd "$(dirname "$0")"
root="$PWD"
t=$(mktemp -d)
echo "Build location $t"
unzip -q DRAFT09/*Overleaf.zip -d "$t/DRAFT09"
cp -R S33 "$t/"
(cd "$t/DRAFT09" && for i in 1 2 3; do pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode main.tex >run.txt;done)
(cd "$t/S33" && for i in 1 2; do xelatex -no-shell-escape -halt-on-error -interaction=nonstopmode map.tex >run.txt;done)
for f in DRAFT09 S33;do
 if grep -E 'undefined references|Citation .* undefined|Reference .* undefined|Missing character|Overfull' "$t/$f/run.txt";then exit 1;fi
done
pdftotext -layout "$t/DRAFT09/main.pdf" "$t/check.txt"
pdftotext -layout "$root/DRAFT09/Gardenia_Paper3_DRAFT09.pdf" "$t/original.txt"
cmp "$t/check.txt" "$t/original.txt"
pdftotext -layout "$t/S33/map.pdf" "$t/checkmap.txt"
pdftotext -layout "$root/S33/Gardenia_S33_Literature_RU.pdf" "$t/originalmap.txt"
cmp "$t/checkmap.txt" "$t/originalmap.txt"
echo "Build and extracted texts PASS"
