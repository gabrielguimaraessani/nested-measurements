#!/bin/sh
# Compare exact finite checks. With --full, regenerate the input proposals too.
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
unset PYTHONOPTIMIZE
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
case "${1:-}" in
  --full)
    cp -R checks "$work/checks"
    python3 -B "$work/checks/propose.py"
    echo "0691c1c28c05ff7ab5b043c8d03f8752708e7d05afc54150527581299baacedd  $work/checks/candidates.npz" | sha256sum -c -
    python3 -B "$work/checks/centers.py" "$work"
    python3 -B checks/compare.py source/baseline.csv "$work/constants.csv"
    python3 -B "$work/checks/paths.py" "$work"
    python3 -B "$work/checks/bounds.py" "$work"
    for f in constants.csv paths.csv thresholds.csv
    do
      cmp "results/$f" "$work/$f"
    done
    ;;
  '') ;;
  *) echo "Use sh VERIFY.sh [--full]" >&2; exit 2 ;;
esac
python3 -B checks/flags.py > "$work/flags.txt"
cmp results/flags.txt "$work/flags.txt"
cat "$work/flags.txt"
python3 -B checks/summary.py results > "$work/summary.txt"
cmp results/summary.txt "$work/summary.txt"
cat "$work/summary.txt"
python3 -B checks/sharp.py > "$work/sharp.csv"
cmp results/sharp.csv "$work/sharp.csv"
echo 'Dimension constants, exact rotation witness and finite data verified.'
