# BDD-Based Polynomial Formal Verification of Prefix Adders

Step-by-step report on the Kogge-Stone, Brent-Kung and Ladner-Fischer flow (CUDD + Yosys), recreating Mahzoon and Drechsler, with Brent-Kung added.

## 1. Overview

The goal is to verify prefix adders with Binary Decision Diagrams (BDDs) and to measure how the cost grows with the operand width n. For every architecture and every n the flow is:

1. Generate the adder RTL (structural Verilog) from a prefix schedule.
2. Generate a reference adder with different equations.
3. Convert both to And-Inverter Graphs (AIG) with Yosys.
4. Parse the AIGs, build one ROBDD per sum bit with CUDD.
5. Compare the ROBDD roots (equivalence check).
6. Record runtime and node counts, then plot them against n.
7. Inject a fault and confirm that the checker rejects it.

```
gen_<arch>.py --> <arch>_N.v --> Yosys --> <arch>_N.aag --\
                                                           >--> pfv_bdd (CUDD) --> EQUIVALENT / NOT + CSV --> plots
prefix_lib.py --> ref_N.v    --> Yosys --> ref_N.aag    ---/
```

Because a ROBDD is canonical for a fixed variable order, two circuits compute the same function exactly when their output ROBDDs are the same node. The check is therefore a pointer comparison after the BDDs are built.

## 2. Folder structure

```
prefix_adder_pfv/
  run_all.sh                      one command for everything
  common/
    prefix_lib.py                 Verilog emitter, reference adders, schedule checker
    complexity.py                 cost model and closed forms
    plot_results.py               runtime / node plots
    yosys/to_aig.ys.in            Yosys script template
    cpp/pfv_bdd.cpp, Makefile     AIG parser + CUDD verifier
    rtl_ref/, aig_ref/            reference Verilog and AIGs (cache)
  kogge_stone/ brent_kung/ ladner_fischer/
    rtl/gen_<arch>.py             schedule + generated Verilog
    aig/                          generated .aag files
    plots/                        PNG plots
    python/theory_<arch>.py       cost-model complexity
    script/run_<arch>.sh          full flow for one architecture
    results.csv                   measurements
```

The C++ verifier is shared in `common/cpp`, so each architecture folder does not need its own copy.

## 3. Prerequisites

- Yosys (tested with 0.52), Python 3 with numpy and matplotlib, g++ and make.
- A built CUDD source tree (`./configure && make`). Set `CUDD_DIR` to it. The Makefile uses the include directories of the source tree and `cudd/.libs/libcudd.a`.
- Build the verifier once:

```bash
make -C common/cpp CUDD_DIR=$HOME/cudd
```

All commands below are run from the project root. They use these variables:

```bash
ARCH=kogge_stone        # or brent_kung, ladner_fischer
N=16                    # operand width
to_aig() { sed "s|@IN@|$1|;s|@TOP@|$2|;s|@OUT@|$3|" common/yosys/to_aig.ys.in > /tmp/t.ys; yosys -q -s /tmp/t.ys; }
```

## 4. Step 1: Generate the RTL

**Idea.** A prefix adder computes the carries with the associative operator (G,P) o (G',P') = (G | (P & G'), P & P'). The three architectures differ only in which pairs are combined at each level. Each generator therefore returns a schedule: a list of levels, each a list of pairs (i, j) meaning node i is combined with node j below it. The emitter turns the schedule into Verilog with three stages: half adders (g = a & b, p = a ^ b), the prefix network, and the sum XORs (s\[i\] = p\[i\] ^ carry).

| Architecture | Levels | Operators | Fan-out |
| --- | --- | --- | --- |
| Kogge-Stone | log2 n | n log2 n - n + 1 | at most 2 |
| Brent-Kung | 2 log2 n - 1 | 2n - log2 n - 2 | at most 2 |
| Ladner-Fischer | log2 n | (n/2) log2 n | high |

Before writing any Verilog the emitter simulates the schedule and asserts that every operand pair is adjacent and that all prefixes G\[i:0\] are produced. A wrong schedule is rejected immediately.

```bash
python3 $ARCH/rtl/gen_$ARCH.py -n $N -o $ARCH/rtl/${ARCH}_$N.v
```

The generated module is `pfx_adder(input [N-1:0] a, b, output [N:0] s)`. The top module name and port names are fixed because the verifier matches signals by name.

## 5. Step 2: Generate the reference circuit

The reference must compute the same function with different equations. Two styles are available:

- `rca`: ripple-carry, carry = (a & b) | (c & (a ^ b)). This is the same recurrence as the prefix adders, only with a different topology.
- `maj`: carry as a majority function written as a NAND-NAND network, ~~(~~(a&b) & \~(a&c) & \~(b&c)), and the sum in XNOR form. It uses no g/p terms, so its equations are different. This is the style used in the final runs.

```bash
python3 common/prefix_lib.py -n $N --style maj -o common/rtl_ref/ref_$N.v
```

A note on De Morgan: writing A|B in one circuit and \~(\~A & \~B) in the other makes no difference to the tool flow, because Yosys converts every OR into AND plus NOT in the AIG, and both forms give the identical AIG. A different carry formulation, such as majority, is what makes the reference structurally independent.

## 6. Step 3: Verilog to AIG with Yosys

The script template `common/yosys/to_aig.ys.in` runs: `read_verilog`, `hierarchy -top`, `proc`, `flatten`, `opt_expr`, `opt_clean`, `techmap`, `aigmap`, `opt_clean`, `write_aiger -ascii -symbols`.

- `techmap` turns word-level operators into single-bit gates.
- `aigmap` rewrites every gate as AND and NOT.
- `abc` and `synth` are deliberately not used. They would restructure the prefix tree before it is verified, and the experiment is about the BDD cost of the given structure.
- `-ascii` writes a readable `.aag` file, and `-symbols` keeps the port names (`a[3]`, `s[7]`).

```bash
to_aig $ARCH/rtl/${ARCH}_$N.v pfx_adder $ARCH/aig/${ARCH}_$N.aag
to_aig common/rtl_ref/ref_$N.v ref_adder common/aig_ref/ref_$N.aag
head -1 $ARCH/aig/${ARCH}_$N.aag      # aag M I L O A
```

The header `aag M I L O A` gives the maximum variable index, inputs, latches (0), outputs and AND gates. For n = 16 expect 32 inputs and 17 outputs; the AND count is 241 for Kogge-Stone, 172 for Brent-Kung, 190 for Ladner-Fischer and 169 for the majority-form reference.

## 7. Step 4: AIG to ROBDD with CUDD

The verifier `common/cpp/pfv_bdd.cpp` does the following:

1. **Parse** the `.aag` file: input literals, output literals, and one line per AND gate (lhs, rhs0, rhs1). The symbol table maps AIG inputs and outputs to names.
2. **Variable order.** Inputs are interleaved with the LSB first: a0, b0, a1, b1, and so on. Dynamic reordering is switched off. For adders this order gives BDDs that grow linearly with the bit position, which is what the paper relies on.
3. **Symbolic simulation.** The AND gates are processed in order. Each gate becomes `Cudd_bddAnd` of its two operand BDDs; an odd literal is a complemented edge, which is free in CUDD.
4. **Memory.** Each intermediate BDD is released (`Cudd_RecursiveDeref`) after its last use, so only live signals occupy nodes.
5. **Statistics.** After every AND the DAG size is recorded (largest single BDD), and CUDD's peak live node count is read after the adder stage.

The DUT is simulated first in a fresh manager, so its peak count is not influenced by the reference. The reference is then built in the same manager.

## 8. Step 5: Equivalence check

For every sum bit s\[0\] to s\[n\] the verifier compares the DUT root with the reference root of the same name. Equal pointers mean the functions are identical. The program prints EQUIVALENT and exits with code 0, or prints `MISMATCH on s[k]`, reports NOT EQUIVALENT and exits with code 1. It also fails if the number of compared outputs is not n + 1.

```bash
common/cpp/pfv_bdd --dut $ARCH/aig/${ARCH}_$N.aag --ref common/aig_ref/ref_$N.aag \
    --n $N --arch $ARCH --csv $ARCH/results.csv
```

Example line for n = 16: `kogge_stone n=16 gates(dut/ref)=241/169 ... peak_live=534 max_bdd=48 => EQUIVALENT`. Each call appends one row to `results.csv` (arch, n, gate counts, t\_dut, t\_ref, t\_cmp, t\_verify, peak\_live\_dut, peak\_live\_total, max\_bdd\_dut, equivalent).

## 9. Step 6: Runtime measurement and plot

Three times are measured with a steady clock: symbolic simulation of the DUT (`t_dut`), of the reference (`t_ref`) and the comparison (`t_cmp`). The verification time is `t_verify = t_dut + t_cmp`, which matches the paper's idea of verifying the adder against a precomputed specification.

To sweep several sizes, repeat Steps 1, 3 and 5 for each N (clear the CSV first because the verifier appends):

```bash
rm -f $ARCH/results.csv
for N in 16 32 64 128 256 512 1024; do
  python3 $ARCH/rtl/gen_$ARCH.py -n $N -o $ARCH/rtl/${ARCH}_$N.v
  [ -f common/aig_ref/ref_$N.aag ] || { python3 common/prefix_lib.py -n $N --style maj -o common/rtl_ref/ref_$N.v; to_aig common/rtl_ref/ref_$N.v ref_adder common/aig_ref/ref_$N.aag; }
  to_aig $ARCH/rtl/${ARCH}_$N.v pfx_adder $ARCH/aig/${ARCH}_$N.aag
  common/cpp/pfv_bdd --dut $ARCH/aig/${ARCH}_$N.aag --ref common/aig_ref/ref_$N.aag --n $N --arch $ARCH --csv $ARCH/results.csv
done
```

Plotting:

```bash
python3 common/plot_results.py --arch $ARCH --csv $ARCH/results.csv --outdir $ARCH/plots
```

`<arch>_runtime.png` is a log-log plot of `t_verify` against n. The legend shows the fitted exponent (slope of log time against log n) and a dashed curve of the paper's cost model for the same RTL, scaled by a least-squares factor, so the shape of measurement and theory can be compared.

## 10. Step 7: Node-count plot

`<arch>_nodes.png` shows the largest single BDD created during symbolic simulation (`max_bdd_dut`, the DAG size of the biggest intermediate result). This is the quantity that governs the cost of one ITE operation. In all three adders it equals exactly 3n, which is linear and agrees with the BDD size formulas used in the paper (3(i+1) per carry bit).

## 11. Step 8: Peak-node plot

The same figure also plots the peak number of live nodes in the CUDD manager after the adder stage (`peak_live_dut`). This measures memory. It grows about quadratically (exponent near 1.9) and is almost the same for the three adders, because most of the live nodes are the n + 1 sum-bit BDDs, which are about 3i nodes each (roughly 1.5 n squared in total). It is not caused by intermediate results of the prefix network. The comparison plots over all three adders are written by:

```bash
python3 common/plot_results.py --outdir plots_compare --compare kogge_stone/results.csv brent_kung/results.csv ladner_fischer/results.csv
```

This produces `compare_runtime.png`, `compare_peak_nodes.png` and `compare_max_bdd.png`.

## 12. Step 9: Fault injection and checking

A formal checker is only trustworthy if it rejects wrong circuits. Every generator accepts `--bug`, which replaces the OR in the last prefix operator by an AND. The faulty adder is then converted and compared exactly like a correct one:

```bash
python3 brent_kung/rtl/gen_brent_kung.py -n 32 --bug -o /tmp/bk_bug.v
to_aig /tmp/bk_bug.v pfx_adder /tmp/bk_bug.aag
common/cpp/pfv_bdd --dut /tmp/bk_bug.aag --ref common/aig_ref/ref_32.aag --n 32 --arch bug
echo exit code $?
```

Expected: `MISMATCH on s[31]`, `NOT EQUIVALENT`, exit code 1. Our run printed exactly this. The script `run_all.sh` automates it when `NEG=1`.

## 13. Complexity model (theory)

The paper estimates the cost of an ITE operation as the product of the operand BDD sizes, with |G\[m:n\]| = 3(m-n)+4 and |P\[m:n\]| = 3(m-n)+5. For a prefix operator whose upper operand has width u and lower operand width w:

C(u,w) = (3u+1)(3u+2)(3w+1) + (3u+2)(3w+2)

The half-adder stage costs 36n and the sum-XOR stage 75/2 n^2 + 75/2 n - 75. Summing C over all operators of a schedule gives the prefix-network cost. `complexity.py` does this directly from the generated schedule and reproduces the paper's closed forms for Kogge-Stone and Ladner-Fischer (Eq. 41 and Eq. 37) exactly.

**Brent-Kung (n = 2^m).** In the up-sweep, level l has n/2^l operators with u = w = 2^(l-1), each costing 27s^3 + 45s^2 + 27s + 6 with s = 2^(l-1). Summing gives U = 9/2 n^3 + 45/2 n^2 + 27/2 n m - 21n - 6. In the down-sweep at step d the upper operand has width d and the lower operand width 2dr for r = 1..n/(2d) - 1, which gives (3d+2)(n-2d)\[(9d+6)n+6d+6\]/(4d) per step and a sum D = 9/4 n^3 + 9 n^2 m - 69/4 n^2 + 3/2 n m + 3n - 6m + 12. The result is

- Prefix network: 27/4 n^3 + 9 n^2 log2 n + 21/4 n^2 + 15 n log2 n - 18n - 6 log2 n + 6
- Total with both outer stages: 27/4 n^3 + 9 n^2 log2 n + 171/4 n^2 + 15 n log2 n + 111/2 n - 6 log2 n - 69

This is O(n^3), against O(n^4) for Kogge-Stone and Ladner-Fischer in the same model. The closed form was checked against brute-force enumeration for n = 4 to 1024 (for example n = 16 gives 49563). The full derivation is in `brent_kung/BRENT_KUNG_COMPLEXITY.md`.

## 14. Running everything with one script

`run_all.sh` checks the tools, builds the verifier, runs the full flow for the three architectures, writes the comparison plots and, with `NEG=1`, runs the fault test.

```bash
chmod +x run_all.sh */script/run_*.sh
CUDD_DIR=$HOME/cudd NEG=1 ./run_all.sh 16 32 64 128 256 512 1024
```

It writes `*/results.csv`, `*/plots/*.png`, `plots_compare/*.png` and the AIGs and RTL files. A single architecture can be run with `kogge_stone/script/run_kogge_stone.sh 16 32 64` (and the same for the other two). If no sizes are given the default is 16 to 1024 in powers of two.

## 15. Results of the run (n = 16 to 1024, majority-form reference)

All 21 comparisons (3 adders by 7 sizes) were EQUIVALENT and the fault test printed NOT EQUIVALENT.

| Adder | AIG gates at n=1024 | Verification time at n=1024 | Runtime exponent | Peak live nodes at n=1024 | Peak-node exponent | Largest single BDD |
| --- | --- | --- | --- | --- | --- | --- |
| Kogge-Stone | 33793 | 2.17 s | about 2.30 | 1,678,595 | about 1.94 | 3072 (3n) |
| Brent-Kung | 12250 | 1.43 s | about 2.22 | 1,584,072 | about 1.93 | 3072 (3n) |
| Ladner-Fischer | 21502 | 1.68 s | about 2.21 | 1,584,072 | about 1.93 | 3072 (3n) |

The reference had 11257 AIG gates at n = 1024.

**Observations.**

- Runtime grows roughly quadratically in this range for all three adders, well below the worst-case cost model (about n^3 for Brent-Kung and n^4 for the other two). The paper also finds that practice lies below the worst-case bound.
- Runtime follows the gate count: Brent-Kung is fastest and Kogge-Stone slowest.
- The largest single BDD is exactly linear (3n), and the peak live node count is dominated by the stored sum-bit BDDs.
- Small-n timings are noisy, so the fitted exponents mostly reflect n of 256 and above. Larger sizes (2048 and 4096) would make the trend clearer.

## 16. Limitations and notes

- n is limited to powers of two for the closed forms. The generators accept any n, but the paper's sizes (3072, 5120, ...) are not powers of two, so absolute times are not directly comparable. The serial prefix adder of the paper is not included.
- The BDD variable order is fixed (interleaved, LSB first). A different order can change the BDD sizes drastically.
- Timings depend on the machine, the CUDD build and the compiler flags.
- The comparison is performed between two ROBDD roots in one manager, which is sound only because the order is fixed and the same for both circuits.
