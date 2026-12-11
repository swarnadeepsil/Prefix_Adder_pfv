#!/usr/bin/env bash
# One command for everything:  ./run_all.sh [n1 n2 ...]     (default 16 ... 1024, powers of two)
#   env: CUDD_DIR=/path/to/built/cudd (default ~/cudd)   NEG=1 runs the negative (fault-injection) test
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export CUDD_DIR="${CUDD_DIR:-$HOME/cudd}"
SIZES=("$@"); [ ${#SIZES[@]} -eq 0 ] && SIZES=(16 32 64 128 256 512 1024)

for t in yosys g++ make python3; do command -v $t >/dev/null || { echo "missing tool: $t"; exit 1; }; done
python3 -c "import numpy, matplotlib" || { echo "pip install numpy matplotlib"; exit 1; }
[ -d "$CUDD_DIR" ] || { echo "CUDD_DIR=$CUDD_DIR not found (clone https://github.com/ivmai/cudd, ./configure && make)"; exit 1; }

make -C "$ROOT/common/cpp" CUDD_DIR="$CUDD_DIR" -s

for a in kogge_stone brent_kung ladner_fischer; do
  echo "=== $a ==="; "$ROOT/$a/script/run_$a.sh" "${SIZES[@]}"
done
python3 "$ROOT/common/plot_results.py" --outdir "$ROOT/plots_compare" \
  --compare "$ROOT/kogge_stone/results.csv" "$ROOT/brent_kung/results.csv" "$ROOT/ladner_fischer/results.csv"

if [ "${NEG:-0}" = "1" ]; then   # the verifier must REJECT a faulty adder
  echo "=== negative test ==="; N=32
  python3 "$ROOT/brent_kung/rtl/gen_brent_kung.py" -n $N --bug -o /tmp/bk_bug.v
  sed "s|@IN@|/tmp/bk_bug.v|;s|@TOP@|pfx_adder|;s|@OUT@|/tmp/bk_bug.aag|" "$ROOT/common/yosys/to_aig.ys.in" > /tmp/bk_bug.ys; yosys -q -s /tmp/bk_bug.ys >/dev/null
  "$ROOT/common/cpp/pfv_bdd" --dut /tmp/bk_bug.aag --ref "$ROOT/common/aig_ref/ref_$N.aag" --n $N --arch bug && echo "ERROR: bug not detected" || echo "OK: fault detected"
fi
echo "done. results: */results.csv   plots: */plots  and plots_compare/"
