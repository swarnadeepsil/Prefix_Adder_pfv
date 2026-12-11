#!/usr/bin/env bash
# Full flow for ladner_fischer:  RTL -> Yosys AIG -> CUDD ROBDD equivalence vs. ripple-carry reference -> CSV -> plots
# usage: run_ladner_fischer.sh [n1 n2 ...]      (default: $SIZES or 16 32 64 128 256 512 1024)
set -euo pipefail
ARCH=ladner_fischer
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"; DIR="$HERE/.."; ROOT="$DIR/.."; COM="$ROOT/common"
SIZES=("$@"); [ ${#SIZES[@]} -eq 0 ] && read -r -a SIZES <<< "${SIZES_ENV:-${SIZES:-16 32 64 128 256 512 1024}}"
VERIFIER="$COM/cpp/pfv_bdd"; CSV="$DIR/results.csv"; rm -f "$CSV"
to_aig() {  # to_aig <verilog> <top> <out.aag>
  sed "s|@IN@|$1|;s|@TOP@|$2|;s|@OUT@|$3|" "$COM/yosys/to_aig.ys.in" > "$3.ys"
  yosys -q -s "$3.ys" > "$3.log" 2>&1 || { echo "yosys failed, see $3.log"; exit 1; }
}
for n in "${SIZES[@]}"; do
  V="$DIR/rtl/${ARCH}_$n.v"; A="$DIR/aig/${ARCH}_$n.aag"; RV="$COM/rtl_ref/ref_$n.v"; RA="$COM/aig_ref/ref_$n.aag"
  python3 "$DIR/rtl/gen_$ARCH.py" -n "$n" -o "$V"
  [ -f "$RA" ] || { python3 "$COM/prefix_lib.py" -n "$n" --style maj -o "$RV"; to_aig "$RV" ref_adder "$RA"; }
  to_aig "$V" pfx_adder "$A"
  "$VERIFIER" --dut "$A" --ref "$RA" --n "$n" --arch "$ARCH" --csv "$CSV"
done
python3 "$COM/plot_results.py" --arch "$ARCH" --csv "$CSV" --outdir "$DIR/plots"
