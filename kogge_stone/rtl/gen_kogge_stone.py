#!/usr/bin/env python3
"""Kogge-Stone: log2(n) levels, n-2^l operators in level l, fan-out <= 2."""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "common"))
from prefix_lib import cli, ceil_log2


def schedule(n):
    return [[(i, i - (1 << l)) for i in range(n - 1, (1 << l) - 1, -1)] for l in range(ceil_log2(n))]


if __name__ == "__main__":
    cli("kogge_stone", schedule)
