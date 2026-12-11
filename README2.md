# prefix_adder_pfv
BDD-based polynomial formal verification of prefix adders (Mahzoon & Drechsler) with CUDD, + Brent-Kung.
Flow per (arch, n):  gen_<arch>.py -> Verilog -> Yosys (techmap+aigmap, no abc) -> .aag
 -> common/cpp/pfv_bdd (CUDD, order a0 b0 a1 b1 ..., no reordering) <- ripple-carry reference AIG -> compare roots.
Run everything: `CUDD_DIR=/path/to/built/cudd ./run_all.sh [sizes]`  (NEG=1 adds a fault-injection test).
Per-arch: <arch>/{rtl,aig,plots,python,script}, results.csv.  Shared: common/{cpp,yosys,prefix_lib.py,complexity.py,plot_results.py}.
