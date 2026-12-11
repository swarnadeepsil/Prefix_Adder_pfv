#!/usr/bin/env python3
"""Ladner-Fischer (minimum depth, Zimmermann's fan-out form): log2(n) levels, n/2 operators
per level.  In level l every node i whose bit l is 1 combines with the LAST node of the
lower half-block:  j = ((i >> l) << l) - 1   (high fan-out of that node)."""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "common"))
from prefix_lib import cli, ceil_log2


def schedule(n):
    return [[(i, ((i >> l) << l) - 1) for i in range(n) if (i >> l) & 1] for l in range(ceil_log2(n))]


if __name__ == "__main__":
    cli("ladner_fischer", schedule)
