#!/usr/bin/env python3
"""
Shared helpers for the prefix-adder PFV experiment.

A prefix adder is described ONLY by its schedule:
    schedule = [ level0, level1, ... ]      level = [(i, j), ...]
meaning node i is replaced by   (G,P)[i] <- (G,P)[i] • (G,P)[j]   (j < i)
with all reads in a level taken from the *previous* level's values.

From the schedule we (1) emit structural Verilog and (2) compute, for every
prefix operator, the widths of its two operands -> inputs of the cost model
C(i-k, k-j) used in the paper (see complexity.py).
"""
import argparse, math, os, sys


def ceil_log2(n):
    return max(1, math.ceil(math.log2(n)))


def simulate(n, schedule):
    """Walk the schedule, check it really computes all prefixes [i:0], and return
    one record per prefix operator: dict(level,i,j,uw,lw,final)
      uw = width (#bits) of the upper operand  [i : i-uw+1]
      lw = width of the lower operand          [j : j-lw+1]
      final = True if the result is G[i:0] (its P output is not needed)."""
    lo = list(range(n))                       # node i currently covers [i : lo[i]]
    ops = []
    for lvl, level in enumerate(schedule):
        new_lo = lo[:]
        for (i, j) in level:
            assert j < i, f"bad op {(i, j)}"
            assert j == lo[i] - 1, f"level {lvl}: node {i} covers [{i}:{lo[i]}], partner {j} is not adjacent"
            ops.append(dict(level=lvl, i=i, j=j, uw=i - lo[i] + 1, lw=j - lo[j] + 1, final=(lo[j] == 0)))
            new_lo[i] = lo[j]
        lo = new_lo
    assert all(l == 0 for l in lo), "schedule does not compute every prefix G[i:0]"
    return ops


def emit_verilog(n, schedule, top="pfx_adder", bug=False):
    """Structural Verilog: HA stage -> PC block (prefix operators) -> XOR stage."""
    simulate(n, schedule)                      # self-check
    L = []
    w = L.append
    w(f"// {top}: n={n}, prefix operators={sum(len(l) for l in schedule)}, depth={len(schedule)}")
    w(f"module {top} (input [{n-1}:0] a, input [{n-1}:0] b, output [{n}:0] s);")
    w(f"  wire [{n-1}:0] g = a & b;   // stage 1: half adders")
    w(f"  wire [{n-1}:0] p = a ^ b;")
    cg = [f"g[{i}]" for i in range(n)]
    cp = [f"p[{i}]" for i in range(n)]
    lo = list(range(n))
    nops = sum(len(l) for l in schedule)
    k = 0
    for lvl, level in enumerate(schedule):
        ng, np_, nlo = cg[:], cp[:], lo[:]
        for (i, j) in level:
            k += 1
            G = f"G_{lvl}_{i}"
            w(f"  // level {lvl}: [{i}:{lo[i]}] • [{j}:{lo[j]}]")
            op = "&" if (bug and k == nops) else "|"        # --bug: inject a fault in the last operator
            w(f"  wire {G} = {cg[i]} {op} ({cp[i]} & {cg[j]});")
            ng[i] = G
            nlo[i] = lo[j]
            if lo[j] != 0:                                   # P is only needed if the span does not reach bit 0
                P = f"P_{lvl}_{i}"
                w(f"  wire {P} = {cp[i]} & {cp[j]};")
                np_[i] = P
            else:
                np_[i] = None
        cg, cp, lo = ng, np_, nlo
    w("  // stage 3: sum bits")
    w("  assign s[0] = p[0];")
    for i in range(1, n):
        w(f"  assign s[{i}] = p[{i}] ^ {cg[i-1]};")
    w(f"  assign s[{n}] = {cg[n-1]};")
    w("endmodule")
    return "\n".join(L) + "\n"


def emit_ref_rca(n, top="ref_adder"):
    """Reference: plain ripple-carry adder (architecturally unrelated to the prefix trees)."""
    L = [f"module {top} (input [{n-1}:0] a, input [{n-1}:0] b, output [{n}:0] s);",
         f"  wire [{n}:0] c;", "  assign c[0] = 1'b0;"]
    for i in range(n):
        L.append(f"  assign s[{i}] = a[{i}] ^ b[{i}] ^ c[{i}];")
        L.append(f"  assign c[{i+1}] = (a[{i}] & b[{i}]) | (c[{i}] & (a[{i}] ^ b[{i}]));")
    L.append(f"  assign s[{n}] = c[{n}];")
    L.append("endmodule")
    return "\n".join(L) + "\n"


def cli(arch_name, schedule_fn):
    ap = argparse.ArgumentParser(description=f"Generate {arch_name} adder Verilog")
    ap.add_argument("-n", type=int, required=True, help="operand width")
    ap.add_argument("-o", "--out", required=True)
    ap.add_argument("--bug", action="store_true", help="inject a fault (negative test)")
    a = ap.parse_args()
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    with open(a.out, "w") as f:
        f.write(emit_verilog(a.n, schedule_fn(a.n), bug=a.bug))

def emit_ref_maj(n, top="ref_adder"):
    """Alternative reference: carry = majority(a,b,c) as a NAND-NAND network (no g/p terms),
    sum = XNOR form.  Same function, different equations than the prefix adders."""
    L = [f"module {top} (input [{n-1}:0] a, input [{n-1}:0] b, output [{n}:0] s);",
         f"  wire [{n}:0] c;", "  assign c[0] = 1'b0;"]
    for i in range(n):
        L.append(f"  assign s[{i}] = ~((a[{i}] ~^ b[{i}]) ^ c[{i}]);")
        L.append(f"  assign c[{i+1}] = ~(~(a[{i}] & b[{i}]) & ~(a[{i}] & c[{i}]) & ~(b[{i}] & c[{i}]));")
    L.append(f"  assign s[{n}] = c[{n}];")
    L.append("endmodule")
    return "\n".join(L) + "\n"

if __name__ == "__main__":      # generate the reference adder
    ap = argparse.ArgumentParser()
    ap.add_argument("-n", type=int, required=True)
    ap.add_argument("-o", "--out", required=True)
    ap.add_argument("--style", choices=["rca", "maj"], default="rca", help="reference equations")
    a = ap.parse_args()
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    open(a.out, "w").write((emit_ref_maj if a.style == "maj" else emit_ref_rca)(a.n))

# if __name__ == "__main__":      # generate the reference adder
#     ap = argparse.ArgumentParser()
#     ap.add_argument("-n", type=int, required=True)
#     ap.add_argument("-o", "--out", required=True)
#     a = ap.parse_args()
#     os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
#     open(a.out, "w").write(emit_ref_rca(a.n))
