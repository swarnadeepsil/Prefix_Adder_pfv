#!/usr/bin/env python3
"""Cost-model complexity of the ladner_fischer adder: exact enumeration over the generated schedule
vs. closed form (n = 2^m).  Usage: theory_ladner_fischer.py [n ...]"""
import os, sys, importlib.util
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "common"))
import complexity as cx
from prefix_lib import simulate
spec = importlib.util.spec_from_file_location("gen", os.path.join(HERE, "..", "rtl", "gen_ladner_fischer.py"))
gen = importlib.util.module_from_spec(spec); spec.loader.exec_module(gen)


def total(n, final_P=True):
    """Stage1 + PC + Stage3 for the schedule that is actually emitted as RTL."""
    return cx.total(simulate(n, gen.schedule(n)), n, final_P)


if __name__ == "__main__":
    for n in [int(x) for x in sys.argv[1:]] or [4, 8, 16, 32, 64, 128, 256]:
        pc = cx.pc_complexity(simulate(n, gen.schedule(n)), True)
        print(f"n={n:5d}  PC enumerated={pc:>16}  closed form={cx.pc_ladner_fischer_paper(n):>20.1f}  total={total(n)}")
