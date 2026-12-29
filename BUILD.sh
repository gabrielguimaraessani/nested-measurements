#!/bin/sh
set -eu
cd "$(dirname "$0")"
out=$(mktemp -d)
trap 'rm -rf "$out"' EXIT
for i in 1 2; do
  pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode -output-directory="$out" main.tex > "$out/output.txt" || { tail -40 "$out/output.txt"; exit 1; }
done
if grep -Ei 'Overfull|undefined references|undefined citations|multiply defined' "$out/main.log"; then exit 1; fi
cp "$out/main.pdf" main.pdf
echo "Built main.pdf"
